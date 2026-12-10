"""Rebuild the matched-decoder and initialization comparisons from packed shots."""

import argparse
from collections import defaultdict
import csv
from decimal import Decimal
import hashlib
from io import StringIO
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np
import stim

from run_willow import (BLOCK_SIZE, HELDOUT_START, binary_parity_inputs, binomial_upper,
                        config_rows, nominal_greedy_decoder, read_observables)
from willow_paths import DECODER, verify_inputs


HERE = Path(__file__).resolve().parent
SIM_SHOTS = 6000
ROUNDS = (30, 10, 13, 50, 70)
LOCAL_BITS = (28, 29, 35, 36)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def write_member(archive, name, content):
    info = ZipInfo(name)
    info.compress_type = ZIP_DEFLATED
    info.external_attr = 0o100644 << 16
    archive.writestr(info, content)


def draw_nominal(inputs, configs, destination):
    """Save the actual draw: Stim streams can depend on build and SIMD support."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        path = Path(tmp) / 'shots.zip'
        manifest = {'stim_version': stim.__version__, 'shots': SIM_SHOTS, 'records': {}}
        with ZipFile(path, 'w') as archive:
            for i, config in enumerate(configs):
                dem_path = inputs / config / 'decoding_results' / DECODER / 'error_model.dem'
                dem_bytes = dem_path.read_bytes()
                model = stim.DetectorErrorModel(dem_bytes.decode('utf8'))
                seed = 729001 + i
                det, obs, _ = model.compile_sampler(seed=seed).sample(shots=SIM_SHOTS)
                record = {'seed': seed, 'model_sha256': sha(dem_bytes), 'members': {}}
                for filename, matrix in [('detectors.b8', det), ('observable.b8', obs)]:
                    data = np.packbits(matrix, axis=1, bitorder='little').tobytes()
                    write_member(archive, config + '/' + filename, data)
                    record['members'][filename] = sha(data)
                manifest['records'][config] = record
            write_member(archive, 'manifest.json', json.dumps(manifest, indent=2).encode('utf8'))
        path.replace(destination)


def packed_matrix(data, shots, columns):
    packed = np.frombuffer(data, np.uint8).reshape(shots, (columns+7)//8)
    bits = np.unpackbits(packed, axis=1, bitorder='little')
    if np.any(bits[:, columns:]):
        raise ValueError('Nonzero padding in a packed shot record')
    return bits[:, :columns]


def graph_degrees(columns):
    """Count incidence at a detector, and adjacency between distinct mechanisms."""
    incident = defaultdict(set)
    for edge, (endpoints, _) in enumerate(columns):
        for vertex in endpoints:
            incident[vertex].add(edge)
    adjacency = max(len(set().union(*(incident[v] for v in ends)))-1 for ends, _ in columns if ends)
    return {'detector_incidence': max(map(len, incident.values())), 'mechanism_adjacency': adjacency}


def decoder_record(row, archive, record):
    config = row['path']
    model_path = row['source'] / 'decoding_results' / DECODER / 'error_model.dem'
    if sha(model_path.read_bytes()) != record['model_sha256']:
        raise ValueError('Nominal shot dictionary differs from the hardware configuration')
    decoder, _ = nominal_greedy_decoder(row['graph'], row['group_members'],
                                        row['probabilities'], row['retained'])
    detectors = len(row['coordinates'])
    def archived(name, columns):
        data = archive.read(config + '/' + name)
        if sha(data) != record['members'][name]:
            raise ValueError(f'Modified model shots in {config}/{name}')
        return packed_matrix(data, SIM_SHOTS, columns)
    simulated = archived('detectors.b8', detectors)
    sim_labels = archived('observable.b8', 1)[:, 0]
    sim_misses = int(np.count_nonzero(decoder.predict(simulated[:, decoder.retained]) != sim_labels))
    raw = binary_parity_inputs(row['source'], row['metadata']['shots'], detectors)[HELDOUT_START:]
    actual, harmony = read_observables(row)
    greedy_bad = decoder.predict(raw[:, decoder.retained]) != actual[HELDOUT_START:]
    harmony_bad = harmony[HELDOUT_START:] != actual[HELDOUT_START:]
    both = int(np.count_nonzero(greedy_bad & harmony_bad))
    g, h = int(greedy_bad.sum()), int(harmony_bad.sum())
    return {'config': config, 'distance': row['metadata']['distance'], 'basis': row['metadata']['basis'],
            'sim_shots': SIM_SHOTS, 'sim_seed': record['seed'], 'sim_greedy_misses': sim_misses,
            'sim_upper_95': binomial_upper(sim_misses, SIM_SHOTS, Decimal('0.05')/6),
            'hardware_start_zero_index': HELDOUT_START, 'hardware_shots': len(raw),
            'hardware_greedy_misses': g, 'hardware_harmony_misses': h,
            'paired': {'both_correct': len(raw)-g-h+both, 'only_greedy_wrong': g-both,
                       'only_harmony_wrong': h-both, 'both_wrong': both},
            'original_degrees': graph_degrees(row['columns']),
            'projected_degrees': graph_degrees(row['signatures'])}


def verified_member(archive, manifest, name):
    contents = archive.read(name)
    if len(contents) != manifest[name]['bytes'] or sha(contents) != manifest[name]['sha256']:
        raise ValueError(f'Modified preparation source {name}')
    return contents


def full_file_preparations(supplement, manifest, records):
    with ZipFile(supplement) as source:
        for r in records:
            name = r['config'] + '/sweep_bits.b8'
            settings = np.frombuffer(verified_member(source, manifest, name), np.uint8).reshape(50000, -1)
            groups = settings.reshape(50000//BLOCK_SIZE, BLOCK_SIZE, -1)
            starts = [g[0].tobytes() for g in groups]
            if len(set(starts)) != len(groups) or any(not np.all(g == g[0]) for g in groups):
                raise ValueError(f'Unexpected preparation order in {name}')
            r['full_file_preparations'] = len(set(starts))
            r['hardware_evaluation_preparations'] = len(set(starts[HELDOUT_START//BLOCK_SIZE:]))


def d56_blocks(inputs, supplementary_archive, manifest):
    blocks = []
    with ZipFile(supplementary_archive) as sources:
        if sorted(sources.namelist()) != sorted(manifest):
            raise ValueError('Unexpected D56 supplement members')
        for rounds in ROUNDS:
            config = f'd7_at_q6_7/Z/r{rounds:02}'
            def source(filename):
                name = config + '/' + filename
                if rounds == 30 and filename != 'sweep_bits.b8':
                    return (inputs / name).read_bytes()  # verify_inputs authenticates these.
                return verified_member(sources, manifest, name)
            circuit = stim.Circuit(source('circuit_noisy_si1000.stim').decode())
            if circuit.get_detector_coordinates(only=[56])[56][:3] != [5, 11, 1]:
                raise ValueError(f'Detector 56 changed coordinates in {config}')
            settings = np.frombuffer(source('sweep_bits.b8'), np.uint8).reshape(50000, (circuit.num_sweep_bits+7)//8)
            hits = np.frombuffer(source('detection_events.b8'), np.uint8).reshape(50000, (circuit.num_detectors+7)//8)
            fired = (hits[:, 56//8] >> (56%8)) & 1
            seen = set()
            for start in range(0, len(settings), BLOCK_SIZE):
                group = settings[start:start+BLOCK_SIZE]
                setting = group[0].tobytes()
                if not np.all(group == group[0]) or setting in seen:
                    raise ValueError(f'Expected one distinct preparation per block of {config}')
                seen.add(setting)
                bits = int.from_bytes(setting, 'little')
                values = {f'bit_{i}': (bits >> i) & 1 for i in LOCAL_BITS}
                blocks.append({'rounds': rounds, 'block': start//BLOCK_SIZE+1, 'start_zero_index': start,
                               'sweep_hex_le': setting.hex(), **values,
                               'bits_28_35_equal': int(values['bit_28'] == values['bit_35']),
                               'd56_fires': int(fired[start:start+BLOCK_SIZE].sum()), 'shots': len(group)})
    return blocks


def make_outputs(inputs, simulated, supplement, pinned_supplement):
    configs = sorted(verify_inputs(inputs, HERE / 'willow_source_manifest.json'))
    with ZipFile(simulated) as archive:
        meta = json.loads(archive.read('manifest.json'))
        if meta['shots'] != SIM_SHOTS or sorted(meta['records']) != configs:
            raise ValueError('Nominal shot configurations or sample size changed')
        records = [decoder_record(row, archive, meta['records'][row['path']])
                   for row in config_rows(inputs, configs)]
    manifest = json.loads(pinned_supplement.read_text(encoding='utf8'))['members']
    full_file_preparations(supplement, manifest, records)
    blocks = d56_blocks(inputs, supplement, manifest)
    def high(block):
        return 2*block['d56_fires'] > block['shots']
    discovery = [block for block in blocks if block['rounds'] == 30]
    matches = [[i, j, 'equal' if equal else 'unequal'] for i, j in combinations(LOCAL_BITS, 2)
               for equal in (True, False)
               if all(((b[f'bit_{i}'] == b[f'bit_{j}']) == equal) == high(b) for b in discovery)]
    by_duration = {}
    for rounds in ROUNDS:
        rows = [b for b in blocks if b['rounds'] == rounds]
        by_duration[str(rounds)] = {'blocks': len(rows),
                                    'high': sum(map(high, rows)),
                                    'matching_blocks': sum(high(b) == b['bits_28_35_equal'] for b in rows)}
    result = {'records': records, 'preparation': {'detector': 56, 'discovery_rounds': 30,
              'tested_rules': 2*len(list(combinations(LOCAL_BITS, 2))), 'matching_rules': matches,
              'frozen_rule': 'sweep[28] == sweep[35]', 'by_duration': by_duration}}
    csv_buffer = StringIO()
    writer = csv.DictWriter(csv_buffer, fieldnames=list(blocks[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(blocks)
    return result, csv_buffer.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--simulated', type=Path, default=HERE/'willow_nominal_shots.zip')
    parser.add_argument('--supplement', type=Path, default=HERE/'willow_d56_subset.zip')
    parser.add_argument('--supplement-manifest', type=Path, default=HERE/'willow_d56_manifest.json')
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument('--draw-nominal', type=Path, metavar='ZIP')
    actions.add_argument('--out', type=Path, metavar='DIR')
    actions.add_argument('--verify', type=Path, metavar='DIR')
    args = parser.parse_args()
    if args.draw_nominal:
        configs = sorted(verify_inputs(args.inputs, HERE/'willow_source_manifest.json'))
        draw_nominal(args.inputs, configs, args.draw_nominal)
        return
    result, table = make_outputs(args.inputs, args.simulated, args.supplement, args.supplement_manifest)
    folder = args.out or args.verify
    json_file, table_file = folder/'willow_comparison.json', folder/'willow_d56_blocks.csv'
    if args.verify:
        if result != json.loads(json_file.read_text()) or table != table_file.read_text():
            raise SystemExit('Decoder or preparation replay differs from the recorded result')
        print('Verified six fixed-decoder comparisons and 50 preparation blocks.')
    else:
        folder.mkdir(exist_ok=True, parents=True)
        json_file.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf8')
        table_file.write_text(table, encoding='utf8')


if __name__ == '__main__':
    main()
