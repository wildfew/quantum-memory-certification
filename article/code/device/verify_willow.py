"""Verify the archived input hashes, counts, and confidence limits using Python only."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from fetch_willow import DECODER


BIT_TABLES = tuple(bytes((x >> index) & 1 for x in range(256)) for index in range(8))
NUM_BLOCKS = 10


def bernoulli_bound(count, shots, alpha, *, upper):
    """Invert the Chernoff bound for independent Bernoulli shots with unequal means."""
    observed = count / shots
    if (upper and count == shots) or (not upper and count == 0):
        return observed
    target = math.log(1 / alpha) / shots
    left, right = (observed, 1.0) if upper else (0.0, observed)
    for _ in range(52):
        mean = (left + right) / 2
        divergence = 0.0
        if count:
            divergence += observed * math.log(observed / mean)
        if count < shots:
            divergence += (1 - observed) * math.log((1 - observed) / (1 - mean))
        if (divergence < target) == upper:
            left = mean
        else:
            right = mean
    return right if upper else left


def detector_penalty(max_upper, coupling, degree):
    u = min(0.5, 1 / (1 + (1 - max_upper) / max_upper * math.exp(-2 * coupling)))
    return 2 * degree**2 * math.sqrt(u * (1 - u))


def parity_coupling_lower(lower):
    return max(0.0, 0.5 * math.log(lower / (1 - lower))) if lower > 0.5 else 0.0


def verify_files(inputs, reference_manifest=None):
    manifest = json.loads((inputs / 'source_manifest.json').read_text(encoding='utf-8'))
    if reference_manifest is not None:
        expected = json.loads(reference_manifest.read_text(encoding='utf-8'))
        require(manifest == expected, 'Input manifest differs from the pinned manifest')
    for member, details in manifest['members'].items():
        data = (inputs / member).read_bytes()
        require(len(data) == details['bytes'], f'Unexpected byte length for {member}')
        require(hashlib.sha256(data).hexdigest() == details['sha256'], f'SHA-256 mismatch for {member}')
    return manifest


def require(condition, description):
    if not condition:
        raise ValueError(description)


def verify_results(inputs, summary, reference_manifest=None):
    manifest = verify_files(inputs, reference_manifest)
    records = json.loads(summary.read_text(encoding='utf-8'))
    configurations = {str(Path(member).parent.as_posix())
                      for member in manifest['members'] if member.endswith('/metadata.json')}
    require(configurations == {row['path'] for row in records} and len(records) == len(configurations),
            'The summary must contain each selected configuration once')
    tests = sum(row['detectors'] for row in records)
    for row in records:
        source = inputs / row['path']
        metadata = json.loads((source / 'metadata.json').read_text(encoding='utf-8'))
        for key in ('shots', 'rounds', 'basis', 'distance'):
            require(row[key] == metadata[key], f'Metadata mismatch for {row["path"]}: {key}')
        shots = row['shots']
        actual = (source / 'obs_flips_actual.b8').read_bytes()
        prediction = (source / 'decoding_results' / DECODER / 'obs_flips_predicted.b8').read_bytes()
        require(len(actual) == len(prediction) == shots, 'Unexpected observable bytes per shot')
        require(set(actual) | set(prediction) <= {0, 1}, 'Nonzero padding in observable readout')
        failures = sum(a != p for a, p in zip(actual, prediction))
        require(failures == row['failure_count'], 'Incorrect logical failure count')

        num_detectors = row['rounds'] * (row['distance']**2 - 1)
        require(row['detectors'] == num_detectors, 'Detector count differs from circuit layout')
        stride = (num_detectors + 7) // 8
        detectors = (source / 'detection_events.b8').read_bytes()
        require(len(detectors) == stride * shots, 'Unexpected detector bytes per shot')
        block_shots = shots // NUM_BLOCKS
        require(block_shots * NUM_BLOCKS == shots, 'Shot count divides into equal blocks')
        block_bytes = block_shots * stride
        by_block = []
        for start in range(0, len(detectors), block_bytes):
            block_counts = []
            for index in range(stride):
                column = detectors[start + index:start + block_bytes:stride]
                block_counts.extend(sum(column.translate(table)) for table in BIT_TABLES)
            by_block.append(block_counts)
        counts = [sum(column) for column in zip(*by_block)]
        require(not any(counts[num_detectors:]), 'Nonzero padding in detector readout')
        counts = counts[:num_detectors]
        require(max(counts) == row['max_detector_count'], 'Incorrect maximum detector count')
        require(counts.index(max(counts)) == row['max_detector_index'], 'Incorrect argmax detector')

        block_max = max(max(block) for block in by_block)
        peak_block = next(index for index, block in enumerate(by_block) if max(block) == block_max)
        peak_detector = by_block[peak_block].index(block_max)
        block_lower = bernoulli_bound(block_max, block_shots, 0.05 / (NUM_BLOCKS * tests),
                                     upper=False)

        row_values = {
            'logical_shot_rate': failures / shots,
            'logical_lower': bernoulli_bound(failures, shots, 0.025, upper=False),
            'logical_upper': bernoulli_bound(failures, shots, 0.025, upper=True),
            'detector_mean': sum(counts) / (shots * num_detectors),
            'max_detector_rate': max(counts) / shots,
            'max_detector_upper': bernoulli_bound(max(counts), shots, 0.05 / tests, upper=True),
            'peak_block_shots': block_shots, 'peak_block_index': peak_block + 1,
            'peak_block_detector_index': peak_detector, 'peak_block_detector_count': block_max,
            'peak_block_detector_lower': block_lower,
            'peak_block_J_lower': parity_coupling_lower(block_lower),
        }
        for key, value in row_values.items():
            require(math.isclose(row[key], value, abs_tol=1e-12), f'Summary mismatch for {key}')
        parity = set()
        logical = 0
        for mechanism in row['witness']:
            parity.symmetric_difference_update(mechanism['detectors'])
            logical ^= mechanism['logical']
        require(not parity and logical and len(row['witness']) == row['circuit_distance'],
                'Recorded undetected logical witness has incorrect parity or weight')
        require(math.isclose(row['counting_z_at_zero'], detector_penalty(
            row['max_detector_upper'], 0.0, row['max_degree'])), 'Incorrect counting factor')
        print(f"{row['path']}: {failures:,}/{shots:,} logical failures, "
              f"{max(counts):,}/{shots:,} maximum detector count")
    print(f'Verified {len(records)} configurations and {tests:,} detector marginals.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=Path('inputs'))
    parser.add_argument('--summary', type=Path, default=Path('results/willow_summary.json'))
    parser.add_argument('--reference-manifest', type=Path, default=Path('willow_source_manifest.json'))
    args = parser.parse_args()
    verify_results(args.inputs, args.summary, args.reference_manifest)


if __name__ == '__main__':
    main()
