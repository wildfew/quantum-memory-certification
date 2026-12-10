"""Audit logical readout, detector probabilities, and matching SI1000 model structure."""

import argparse
from collections import deque
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter
import stim

from fetch_willow import DECODER
from verify_willow import (NUM_BLOCKS, bernoulli_bound, detector_penalty,
                           parity_coupling_lower, verify_files)


def model_columns(dem):
    """Read each error instruction as one mechanism, including any ^ separators."""
    columns = []
    for instruction in dem.flattened():
        if instruction.type != 'error':
            continue
        support = set()
        logical = 0
        for target in instruction.targets_copy():
            if target.is_relative_detector_id():
                support.symmetric_difference_update({target.val})
            elif target.is_logical_observable_id():
                if target.val != 0:
                    raise ValueError('Expected one logical observable')
                logical ^= 1
        columns.append((support, logical))
    return columns


def model_rank(columns, num_detectors):
    pivots = {}
    for support, logical in columns:
        column = sum(1 << detector for detector in support) | (logical << num_detectors)
        while column:
            pivot = column.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = column
                break
            column ^= pivots[pivot]
    return len(pivots)


def odd_cycle(edges, num_detectors, max_steps):
    """Shortest walk returning to its start with odd logical parity, up to max_steps."""
    boundary = num_detectors
    adjacency = [{} for _ in range(num_detectors + 1)]
    for index, detectors, logical in edges:
        if len(detectors) > 2:
            raise ValueError('A graph edge has more than two detector endpoints')
        endpoints = sorted(detectors) + [boundary] * (2 - len(detectors))
        a, b = endpoints
        adjacency[a][2 * b + logical] = index
        adjacency[b][2 * a + logical] = index

    best = None
    for vertex, neighbors in enumerate(adjacency):
        if not neighbors:
            continue
        start, goal = 2 * vertex, 2 * vertex + 1
        previous = {start: (-1, -1)}
        queue = deque([(start, 0)])
        while queue:
            state, distance = queue.popleft()
            if state == goal:
                path = []
                while state != start:
                    state, index = previous[state]
                    path.append(index)
                best = path[::-1]
                max_steps = len(best) - 1
                break
            if distance == max_steps:
                continue
            for neighbor, index in adjacency[state // 2].items():
                new_state = neighbor ^ (state % 2)
                if new_state not in previous:
                    previous[new_state] = (state, index)
                    queue.append((new_state, distance + 1))
    return best


def circuit_certificate(columns, coords, metadata):
    num_detectors = len(coords)
    nominal_distance = metadata['distance']
    graphlike = [(index, support, logical)
                 for index, (support, logical) in enumerate(columns) if len(support) <= 2]
    witness = odd_cycle(graphlike, num_detectors, nominal_distance)
    if witness is None:
        raise ValueError('The original graphlike subset did not attain the proposed distance')
    parity = set()
    for index in witness:
        parity.symmetric_difference_update(columns[index][0])
    if parity or sum(columns[index][1] for index in witness) % 2 != 1:
        raise ValueError('Invalid witness in the full detector model')

    # Terminal detectors list final data qubits first, rather than a check coordinate.
    check_parity = 1 if metadata['basis'] == 'X' else 0
    keep = {index for index, coordinate in coords.items()
            if int(coordinate[0]) % 2 == check_parity or coordinate[2] == metadata['rounds']}
    projected = [(index, support & keep, logical)
                 for index, (support, logical) in enumerate(columns)]
    if odd_cycle(projected, num_detectors, len(witness) - 1) is not None:
        raise ValueError('The projected model permits a shorter undetected logical fault')
    return witness, len(keep)


def read_bits(path, shots, bits_per_shot):
    raw = np.fromfile(path, dtype=np.uint8).reshape(shots, (bits_per_shot + 7) // 8)
    bits = np.unpackbits(raw, axis=1, bitorder='little')
    if np.any(bits[:, bits_per_shot:]):
        raise ValueError(f'Nonzero b8 padding in {path}')
    return bits[:, :bits_per_shot]


def read_experiment(path):
    metadata = json.loads((path / 'metadata.json').read_text(encoding='utf-8'))
    decoder_path = path / 'decoding_results' / DECODER
    circuit = stim.Circuit((path / 'circuit_noisy_si1000.stim').read_text(encoding='utf8'))
    dem = stim.DetectorErrorModel((decoder_path / 'error_model.dem').read_text(encoding='utf8'))
    if (circuit.num_detectors != dem.num_detectors or circuit.num_observables != 1
            or dem.num_observables != 1):
        raise ValueError(f'Circuits and decoder readout disagree in {path}')

    shots = metadata['shots']
    detectors = read_bits(path / 'detection_events.b8', shots, circuit.num_detectors)
    detector_counts = detectors.sum(axis=0, dtype=np.int64)
    actual = read_bits(path / 'obs_flips_actual.b8', shots, 1)
    prediction = read_bits(decoder_path / 'obs_flips_predicted.b8', shots, 1)
    failures = np.bitwise_xor(actual, prediction).ravel()
    return path, metadata, dem, detectors, detector_counts, failures


def summarize(experiment, tests):
    path, metadata, dem, detectors, detector_counts, failures = experiment
    shots = metadata['shots']
    detector_count = dem.num_detectors
    coords = dem.get_detector_coordinates()
    columns = model_columns(dem)
    witness, projection_detectors = circuit_certificate(columns, coords, metadata)
    incidence = [set() for _ in range(detector_count)]
    for index, (support, _) in enumerate(columns):
        for detector in support:
            incidence[detector].add(index)

    failure_count = int(failures.sum())
    worst_detector = int(np.argmax(detector_counts))
    detector_max_count = int(detector_counts[worst_detector])
    runner_up_count = int(np.partition(detector_counts, -2)[-2])
    max_upper = bernoulli_bound(detector_max_count, shots, 0.05 / tests, upper=True)
    runner_up_upper = bernoulli_bound(runner_up_count, shots, 0.05 / tests, upper=True)
    block_shots = shots // NUM_BLOCKS
    counts_by_block = detectors.reshape(NUM_BLOCKS, block_shots, detector_count).sum(axis=1)
    block_index, block_detector = np.unravel_index(np.argmax(counts_by_block), counts_by_block.shape)
    block_count = int(counts_by_block[block_index, block_detector])
    block_lower = bernoulli_bound(block_count, block_shots, 0.05 / (NUM_BLOCKS * tests), upper=False)
    incident_min_count = max(min(int(detector_counts[i]) for i in support)
                             for support, _ in columns if support)
    degree = max(len(set.union(*(incidence[detector] for detector in support))) - 1
                 for support, _ in columns if support)
    return {
        'path': '/'.join(path.parts[-3:]),
        'distance': metadata['distance'], 'basis': metadata['basis'],
        'rounds': metadata['rounds'], 'shots': shots, 'detectors': detector_count,
        'failure_count': failure_count, 'logical_shot_rate': failure_count / shots,
        'logical_lower': bernoulli_bound(failure_count, shots, 0.025, upper=False),
        'logical_upper': bernoulli_bound(failure_count, shots, 0.025, upper=True),
        'detector_mean': float(detector_counts.mean() / shots),
        'max_detector_index': worst_detector, 'max_detector_coords': coords[worst_detector],
        'max_detector_rate': detector_max_count / shots, 'max_detector_upper': max_upper,
        'max_detector_count': detector_max_count,
        'runner_up_detector_rate': runner_up_count / shots,
        'runner_up_detector_upper': runner_up_upper,
        'incident_min_upper': bernoulli_bound(incident_min_count, shots, 0.05 / tests, upper=True),
        'max_detector_ten_block_rates': (counts_by_block[:, worst_detector] / block_shots).tolist(),
        'logical_ten_block_rates': failures.reshape(NUM_BLOCKS, -1).mean(axis=1).tolist(),
        'peak_block_shots': block_shots, 'peak_block_index': int(block_index + 1),
        'peak_block_detector_index': int(block_detector), 'peak_block_detector_count': block_count,
        'peak_block_detector_lower': block_lower,
        'peak_block_J_lower': parity_coupling_lower(block_lower),
        'mechanisms': len(columns), 'max_degree': degree,
        'max_detector_support': max(len(support) for support, _ in columns),
        'no_detector_mechanisms': sum(not support for support, _ in columns),
        'max_detector_singleton_mechanisms': sum(support == {worst_detector} for support, _ in columns),
        'joint_map_rank': model_rank(columns, detector_count),
        'projected_detectors': projection_detectors,
        'circuit_distance': len(witness),
        'witness': [{'column': index, 'detectors': sorted(columns[index][0]),
                     'logical': columns[index][1]} for index in witness],
        'counting_z_at_zero': detector_penalty(max_upper, 0.0, degree),
    }


def mechanism_bound(max_upper, coupling):
    return np.minimum(0.5, 1 / (1 + ((1 - max_upper) / max_upper) * np.exp(-2 * coupling)))


def logical_bound(row, couplings):
    u = mechanism_bound(row['max_detector_upper'], couplings)
    degree = row['max_degree']
    z = 2 * degree**2 * np.sqrt(u * (1 - u))
    bound = np.full_like(couplings, 0.5, dtype=float)
    valid = z < 1
    bound[valid] = np.minimum(0.5, row['mechanisms'] / degree**2
                              * z[valid]**row['circuit_distance'] / (1 - z[valid]))
    return bound


def write_figure(rows, output):
    colors = {3: '#0072B2', 5: '#D55E00', 7: '#008162'}
    basis_styles = {'X': '-', 'Z': '--'}
    couplings = np.linspace(0, 1, 401)
    plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False,
                         'axes.spines.right': False, 'pdf.fonttype': 42})
    fig, axes = plt.subplots(1, 2, figsize=(7.12, 3.1), constrained_layout=True)
    for row in rows:
        color = colors[row['distance']]
        style = basis_styles[row['basis']]
        name = f"$d={row['distance']}$, {row['basis']}"
        axes[0].plot(couplings, mechanism_bound(row['max_detector_upper'], couplings),
                     color=color, ls=style, linewidth=1.4, label=name)
        axes[1].plot(couplings, np.full_like(couplings, row['logical_shot_rate']),
                     color=color, ls=style, linewidth=1.4)
        axes[1].fill_between(couplings, row['logical_lower'], row['logical_upper'],
                             color=color, alpha=0.12, linewidth=0)
    all_bounds = np.stack([logical_bound(row, couplings) for row in rows])
    if not np.allclose(all_bounds, all_bounds[0]):
        raise ValueError('Configurations now require separate logical bound curves')
    axes[1].plot(couplings, all_bounds[0], lw=1.7, color='#272a33')
    axes[1].text(0.97, 0.482, 'Conditional counting bound', ha='right', va='top', fontsize=7.6)
    peak = max(rows, key=lambda row: row['peak_block_J_lower'])
    if peak['peak_block_J_lower'] > 0:
        lower = peak['peak_block_J_lower']
        axes[1].annotate('', xy=(0.01, 0.34), xytext=(lower, 0.34),
                         arrowprops={'arrowstyle': '|-|', 'lw': 0.95, 'color': '#444a51'})
        axes[1].text(lower / 2, 0.352, f"{peak['basis']} block excludes $J < {lower:.3f}$",
                     ha='center', va='bottom', fontsize=7.1, color='#444a51')
    axes[0].set_ylabel('Conditional mechanism cap $u$')
    axes[0].set_ylim(0.10, 0.53)
    axes[0].legend(loc='lower right', ncol=2, fontsize=7.2, frameon=False)
    axes[1].set_ylabel('Logical error per 30-cycle shot')
    axes[1].set_ylim(0, 0.55)
    for index, panel in enumerate(axes):
        panel.set_xlim(0, 1)
        panel.set_xlabel('Assumed coupling $J$')
        panel.set_xticks(np.arange(5) / 4)
        panel.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        panel.grid(axis='y', alpha=0.20, linewidth=0.6)
        panel.set_title(f'({chr(97 + index)})', loc='left', fontweight='bold', fontsize=9)
    for extension, kwargs in [('pdf', {}), ('png', {'dpi': 330})]:
        fig.savefig(output / f'willow_device.{extension}', **kwargs)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=Path('inputs'))
    parser.add_argument('--out', type=Path, default=Path('results'))
    args = parser.parse_args()
    manifest = verify_files(args.inputs)
    experiments = [read_experiment(args.inputs / Path(member).parent)
                   for member in manifest['members'] if member.endswith('/metadata.json')]
    tests = sum(experiment[2].num_detectors for experiment in experiments)
    rows = [summarize(experiment, tests) for experiment in experiments]
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / 'willow_summary.json').write_text(json.dumps(rows, indent=2) + '\n', encoding='utf-8')
    keys = [key for key, value in rows[0].items() if not isinstance(value, list)]
    with (args.out / 'willow_summary.csv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, keys, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    write_figure(rows, args.out)
    for row in rows:
        print(f"{row['path']}: {row['failure_count']}/{row['shots']} logical failures, "
              f"max detector {row['max_detector_rate']:.2%}, "
              f"upper {row['max_detector_upper']:.2%}, "
              f"d_c={row['circuit_distance']}, degree={row['max_degree']}")


if __name__ == '__main__':
    main()

