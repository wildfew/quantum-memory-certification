"""Verify or time full and projected ordinary matching on six pinned Willow files."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
import multiprocessing
from pathlib import Path
import platform
from statistics import median
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import perf_counter_ns
from zipfile import ZipFile

import numpy as np
import pymatching
import stim

from run_willow import HELDOUT_START, config_rows, nominal_greedy_decoder, read_observables
from willow_label_bounds import projected_matching
from willow_paths import DECODER, verify_inputs

DEVICE = Path(__file__).resolve().parent
REFERENCE = DEVICE / 'results' / 'willow_projection_benchmark.json'
PASSES = 8
WARMUP = 1000
PATHS = ('full', 'projected')


def digest(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def check_full_model(model):
    """The full matcher requires graphlike components; check the supplied decompositions."""
    component_counts = Counter()
    labels = {}
    for event in model.flattened():
        if event.type != 'error':
            continue
        detectors, label = [], 0
        for target in [*event.targets_copy(), None]:
            if target is None or target.is_separator():
                edge = tuple(sorted(detectors))
                if len(edge) not in (1, 2) or len(set(edge)) != len(edge):
                    raise ValueError('Unexpected non-graphlike component')
                if labels.setdefault(edge, label) != label:
                    raise ValueError('Conflicting logical labels on parallel component edges')
                component_counts[len(edge)] += 1
                detectors, label = [], 0
            elif target.is_relative_detector_id():
                detectors.append(target.val)
            elif target.is_logical_observable_id():
                if target.val != 0:
                    raise ValueError('Expected a single logical observable')
                label ^= 1
    return {str(k): v for k, v in sorted(component_counts.items())}, len(labels)


def decode(graph, shots):
    return graph.decode_batch(shots, bit_packed_shots=True, bit_packed_predictions=True,
                              enable_correlations=False)[:, 0]


def check_retained_edges(full, subset, columns):
    """Compare the retained part of the full ordinary matching graph to the projected one."""
    dense = {int(vertex): i for i, vertex in enumerate(columns)}

    def endpoints(i, j):
        return (i,) if j is None else tuple(sorted((i, j)))

    retained = {}
    types = Counter()
    for i, j, data in full.edges():
        edge = endpoints(i, j)
        flags = [v in dense for v in edge]
        if all(flags):
            kind = 'retained'
            retained[tuple(sorted(dense[v] for v in edge))] = data
        else:
            kind = 'mixed' if any(flags) else 'discarded'
        types[kind] += 1
        if data['fault_ids']:
            types[kind+'_logical'] += 1
    projected = {endpoints(i, j): data for i, j, data in subset.edges()}
    if retained.keys() != projected.keys():
        raise ValueError('The projected and retained ordinary-matching graphs have different topology')
    if any(retained[e]['fault_ids'] != projected[e]['fault_ids'] for e in projected):
        raise ValueError('The observable labels differ on corresponding edges')
    return {'full_retained_edges': types['retained'], 'full_discarded_edges': types['discarded'],
            'full_mixed_edges': types['mixed'], 'logical_labeled_retained_edges': types['retained_logical'],
            'logical_labeled_discarded_edges': types['discarded_logical'],
            'logical_labeled_mixed_edges': types['mixed_logical'],
            'max_abs_retained_vs_projected_log_odds_weight_difference':
                max(abs(retained[e]['weight']-projected[e]['weight']) for e in projected)}


def decoder_record(row, expected, session_number):
    dem_path = row['source'] / 'decoding_results' / DECODER / 'error_model.dem'
    model = stim.DetectorErrorModel(dem_path.read_text(encoding='utf8'))
    components, full_edges = check_full_model(model)
    full = pymatching.Matching.from_detector_error_model(model, enable_correlations=False)
    greedy, weights = nominal_greedy_decoder(
        row['graph'], row['group_members'], row['probabilities'], row['retained'])
    projected = projected_matching(row, weights, greedy.retained)
    columns = np.asarray(greedy.retained)
    width = len(row['coordinates'])
    if full.num_edges != full_edges or full.num_detectors != width:
        raise ValueError('The full graph omits a source detector or component edge')
    raw = np.fromfile(row['source'] / 'detection_events.b8', dtype=np.uint8)
    raw = raw.reshape(50000, (width+7)//8)[HELDOUT_START:]
    truth, harmony = (stream[HELDOUT_START:] for stream in read_observables(row))

    def select(shots):
        bits = np.unpackbits(shots, axis=1, count=width, bitorder='little')
        chosen = np.ascontiguousarray(bits[:, columns])
        return np.packbits(chosen, axis=1, bitorder='little')

    graphs = {'full': full, 'projected': projected}
    estimates = {}
    timings = []
    if session_number is None:
        estimates = {'full': decode(full, raw), 'projected': decode(projected, select(raw))}
    else:
        for name in PATHS:
            shots = raw[:WARMUP]
            decode(graphs[name], shots if name == 'full' else select(shots))
        for rep in range(PASSES):
            order = PATHS if (rep+session_number) % 2 == 0 else PATHS[::-1]
            times = {'first': order[0]}
            for name in order:
                graph = graphs[name]
                start = perf_counter_ns()
                packed = raw if name == 'full' else select(raw)
                ready = perf_counter_ns()
                prediction = decode(graph, packed)
                stop = perf_counter_ns()
                del packed
                if name in estimates and not np.array_equal(estimates[name], prediction):
                    raise ValueError('Predictions changed when decoding identical shots')
                estimates[name] = prediction
                times[name] = {'batch_ns': stop-start, 'decode_ns': stop-ready}
            timings.append(times)

    misses = {name: int(np.count_nonzero(pred != truth)) for name, pred in estimates.items()}
    if misses['projected'] != expected['projected_matching']['pooled']['misses']:
        raise ValueError('Projected errors differ from the archived labeled replay')
    if int(np.count_nonzero(harmony != truth)) != expected['archived_harmony']['pooled']['misses']:
        raise ValueError('Harmony errors differ from the archived labeled replay')
    differing = np.flatnonzero(estimates['full'] != estimates['projected'])
    checks = {'config': row['path'], 'distance': row['metadata']['distance'],
              'basis': row['metadata']['basis'], 'shots': len(raw), 'misses': misses,
              'disagreements': int(differing.size),
              'first_ten_differing_archive_rows': (differing[:10]+HELDOUT_START+1).tolist(),
              'prediction_sha256': {name: digest(a) for name, a in estimates.items()},
              'input_sha256': digest(raw), 'logical_labels_sha256': digest(truth),
              'graph_sizes': {n: {'bits': g.num_detectors, 'edges': g.num_edges}
                              for n, g in graphs.items()},
              'source_component_endpoint_counts': components,
              'retained_graph_check': check_retained_edges(full, projected, columns)}
    return checks, timings


def run_session(inputs, configs, session_number):
    archived = json.loads((DEVICE/'results/willow_label_bounds.json').read_text())
    expected = {r['config']: r['by_decoder'] for r in archived['records']}
    ordered = list(reversed(configs)) if session_number == 1 else configs
    return {row['path']: decoder_record(row, expected[row['path']], session_number)
            for row in config_rows(inputs, ordered)}


def summarize(sessions):
    rows = [t for session in sessions for t in session]
    medians = {name: {key: median(t[name][key] for t in rows)/1e6
                      for key in ('batch_ns', 'decode_ns')} for name in PATHS}
    full = medians['full']['batch_ns']
    projected = medians['projected']['batch_ns']
    return {'median_batch_ms': {n: medians[n]['batch_ns'] for n in PATHS},
            'median_decode_only_ms': {n: medians[n]['decode_ns'] for n in PATHS},
            'time_saved_percent': 100*(1-projected/full), 'speedup': full/projected}


def verify(inputs, configs, reference):
    actual = run_session(inputs, configs, None)
    stored = json.loads(reference.read_text(encoding='utf8'))
    if [r['check']['config'] for r in stored['records']] != configs:
        raise ValueError('Missing, repeated or reordered reference configuration')
    for row in stored['records']:
        checks, _ = actual[row['check']['config']]
        # Allow negligible machine differences in floating-point weight construction.
        key = 'max_abs_retained_vs_projected_log_odds_weight_difference'
        reference_check = row['check']
        if not math.isclose(checks['retained_graph_check'][key],
                            reference_check['retained_graph_check'][key], abs_tol=2e-13):
            raise ValueError('The retained and projected weight comparison changed')
        checks['retained_graph_check'][key] = reference_check['retained_graph_check'][key]
        if checks != reference_check:
            raise ValueError(f"Shotwise or graph verification failed for {checks['config']}")
        sessions = row['timing_sessions']
        if len(sessions) != 2 or any(len(s) != PASSES for s in sessions):
            raise ValueError('Missing timing passes')
        for i, session in enumerate(sessions):
            for j, sample in enumerate(session):
                if sample['first'] != PATHS[(i+j)%2]:
                    raise ValueError('Unbalanced path order')
                if any(not (0 < sample[n]['decode_ns'] <= sample[n]['batch_ns']) for n in PATHS):
                    raise ValueError('Invalid measured duration')
        if summarize(sessions) != row['summary']:
            raise ValueError('Timing summary differs from recorded passes')
    print(f'Verified {sum(s[0]["shots"] for s in actual.values()):,} paired predictions, '
          f'{len(configs)} graph comparisons, and the archived timing summaries.')


def measure(inputs, configs, destination):
    sessions = []
    for run in range(2):
        # Each session runs in a fresh interpreter. Never time sessions concurrently.
        with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context('spawn')) as pool:
            sessions.append(pool.submit(run_session, inputs, configs, run).result())
    records = []
    for config in configs:
        checks, times0 = sessions[0][config]
        repeated, times1 = sessions[1][config]
        if repeated != checks:
            raise ValueError(f'Deterministic results changed between processes for {config}')
        timings = [times0, times1]
        records.append({'check': checks, 'summary': summarize(timings), 'timing_sessions': timings})
    cpu = platform.processor()
    if platform.system() == 'Darwin':
        cpu = subprocess.check_output(['sysctl', '-n', 'machdep.cpu.brand_string'], text=True).strip()
    report = {'source_doi': '10.5281/zenodo.13273331', 'archive_rows_one_based': [HELDOUT_START+1, 50000],
              'platform': {'cpu': cpu, 'os': platform.platform(), 'python': platform.python_version(),
                           'numpy': np.__version__, 'stim': stim.__version__, 'pymatching': pymatching.__version__},
              'protocol': {'fresh_sequential_processes': 2, 'paired_passes_per_process': PASSES,
                           'warmup_shots_per_path_per_file': WARMUP,
                           'method': 'Ordinary matching without correlations. Full uses every detector and the supplied graphlike decomposition. Projected uses the manuscript retained bits and nominal group weights.',
                           'batch_time': 'Elapsed from the same in-memory packed shots to the output array. Includes unpack/select/repack on the projected path. Excludes disk I/O, graph construction, and scoring.',
                           'aggregation': 'Separate medians of 16 batch durations per path. Percent saved = 100*(1 - projected/full). Values of the perf_counter_ns clock are durations, in nanoseconds.',
                           'order': 'Reverse configuration order between processes and alternate the first decoder within each process; the second process starts with the projected decoder.'},
              'records': records}
    destination.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile('w', dir=destination.parent, delete=False, encoding='utf8') as f:
        json.dump(report, f, indent=2)
        f.write('\n')
    Path(f.name).replace(destination)
    print(f'Wrote {len(records)} configurations with paired counts and raw timing samples to {destination}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, help='Optional extracted pinned inputs directory')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--verify', type=Path, default=REFERENCE, metavar='JSON',
                      help='Verify deterministic outputs and stored timing arithmetic (default: bundled result)')
    mode.add_argument('--measure', type=Path, metavar='OUTPUT_JSON', help='Run the two timed sessions locally')
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        inputs = args.inputs
        if inputs is None:
            root = Path(temp).resolve()
            with ZipFile(DEVICE/'willow_subset.zip') as archive:
                if any(not (root/n).resolve().is_relative_to(root) for n in archive.namelist()):
                    raise ValueError('Unexpected archive path')
                archive.extractall(root)
            inputs = root/'inputs'
        configs = verify_inputs(inputs, DEVICE/'willow_source_manifest.json')
        if args.measure is None:
            verify(inputs, configs, args.verify)
        else:
            measure(inputs, configs, args.measure)


if __name__ == '__main__':
    main()
