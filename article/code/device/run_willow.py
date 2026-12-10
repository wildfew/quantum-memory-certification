"""Reproduce the six Willow controls and heldout parity-budget checks."""

import argparse
from collections import Counter
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.stats import beta as beta_distribution

from willow_intervals import alpha_per_tail, kl_enclosure
from willow_paths import (BoundaryGraph, DECODER, beta_enclosure, group_columns,
                          independent_weights, projection, read_dem, verify_inputs,
                          zero_weight_logical)


HERE = Path(__file__).resolve().parent
BLOCK_SIZE = 5000
HELDOUT_START = 25000
INTERACTIONS = ('0', '0.1', '0.7')
SCALES = ('0.125', '0.25', '0.375', '0.5', '0.625', '0.75', '1')


def binary_parity_inputs(source, shots, detectors):
    stride = (detectors + 7) // 8
    raw = np.frombuffer((source / 'detection_events.b8').read_bytes(), dtype=np.uint8)
    bits = np.unpackbits(raw.reshape(shots, stride), axis=1, bitorder='little')
    if np.any(bits[:, detectors:]):
        raise ValueError('Nonzero padding in detector record')
    return bits[:, :detectors]


def parity_family(coordinates, columns, signatures, group_members):
    queries = {(index,) for index in range(len(coordinates))}
    queries.update(endpoints for endpoints, _ in signatures if len(endpoints) == 2)
    positions = {tuple(coordinate[:3]): index for index, coordinate in enumerate(coordinates)}
    for (x, y, t), index in positions.items():
        other = positions.get((x, y, t + 1))
        if other is not None:
            queries.add(tuple(sorted((index, other))))
    queries = sorted(queries, key=lambda item: (len(item), item))
    by_detector = [set() for _ in coordinates]
    for index, (detectors, _) in enumerate(columns):
        for detector in detectors:
            by_detector[detector].add(index)
    group_index = {index: group for group, members in enumerate(group_members) for index in members}
    coverage = [[] for _ in group_members]
    for query_index, query in enumerate(queries):
        support = by_detector[query[0]]
        if len(query) == 2:
            support = support ^ by_detector[query[1]]
        covered = Counter(group_index[mechanism] for mechanism in support if mechanism in group_index)
        for group, count in covered.items():
            if count == len(group_members[group]):
                coverage[group].append(query_index)
    return queries, coverage


def count_parities(block, queries):
    result = np.empty(len(queries), dtype=int)
    padded = np.column_stack([block, np.zeros(len(block), dtype=np.uint8)])
    for offset in range(0, len(queries), 96):
        batch = queries[offset:offset + 96]
        first = [query[0] for query in batch]
        second = [query[1] if len(query) == 2 else block.shape[1] for query in batch]
        result[offset:offset + len(batch)] = np.sum(padded[:, first] ^ padded[:, second], axis=0)
    return result


def group_budget_weights(counts, queries, coverage, limits, coupling):
    probabilities = []
    selected_queries = []
    with localcontext() as context:
        context.prec = 55
        interaction = (2 * coupling).exp()
        for covers in coverage:
            if not covers:
                selected_queries.append(None)
                probabilities.append(Decimal('0.5'))
                continue
            query_index = min(covers, key=lambda index: (counts[index], index))
            selected_queries.append(queries[query_index])
            confidence = limits[int(counts[query_index])]
            # The common recurrence factor 1-l_i-h_i gives q_g <= a*m_y
            # for any covering parity, before the weight clips at 1/2.
            group_cap = interaction * confidence + Decimal('1e-48')
            probabilities.append(min(Decimal('0.5'), group_cap))
    beta = np.array([beta_enclosure(value, value) for value in probabilities]).T
    return beta, probabilities, selected_queries


def nominal_anchored_weights(group_members, probabilities, coupling):
    with localcontext() as context:
        context.prec = 55
        interaction = (2 * coupling).exp()
        caps = [min(Decimal('0.5'), interaction * p / (1 - p + interaction * p))
                for p in probabilities]
        cap_by_group = [min(Decimal('0.5'), 1 - math.prod(1 - caps[index] for index in group)
                            + Decimal('1e-45')) for group in group_members]
    return np.array([beta_enclosure(prob, prob) for prob in cap_by_group]).T


class GreedyBoundaryDecoder:
    """Fixed decoder matching positive savings before routing to a nearest boundary."""

    def __init__(self, graph, group_probability, retained):
        self.retained = sorted(retained)
        self.gauge = np.array([graph.phi.get(vertex, 0) for vertex in self.retained], dtype=bool)
        index_by_detector = {vertex: index for index, vertex in enumerate(self.retained)}
        size = len(self.retained)
        cost = np.log((1 - group_probability) / np.maximum(group_probability, np.finfo(float).tiny))
        # Zero-length entries would disappear if converted from dense to CSR.
        rows, cols, data = [], [], []
        for edge, (endpoints, _) in enumerate(graph.signatures):
            if len(endpoints) == 2:
                a, b = (index_by_detector[vertex] for vertex in endpoints)
                rows.extend([a, b])
                cols.extend([b, a])
                data.extend([cost[edge], cost[edge]])
        metric = dijkstra(csr_matrix((data, (rows, cols)), shape=(size, size)), directed=False)
        distance_to_boundary = []
        for boundary in [graph.left, graph.right]:
            terminals = [index_by_detector[vertex] for vertex, _ in boundary]
            terminal_edges = [edge for _, edge in boundary]
            distance_to_boundary.append(np.min(metric[:, terminals] + cost[terminal_edges], axis=1))
        self.nearest_distance = np.min(distance_to_boundary, axis=0)
        self.nearest_right = distance_to_boundary[1] < distance_to_boundary[0]
        if not np.isfinite(self.nearest_distance).all():
            raise ValueError('Some detector events cannot be routed to either boundary')
        self.savings = self.nearest_distance[:, None] + self.nearest_distance[None, :] - metric

    def predict(self, syndromes):
        logical = np.zeros(len(syndromes), dtype=bool)
        for shot, syndrome in enumerate(syndromes):
            hits = np.flatnonzero(syndrome)
            savings = self.savings[np.ix_(hits, hits)]
            first, second = np.where(np.triu(savings > 0, k=1))
            order = np.argsort(-savings[first, second], kind='stable')
            free = np.ones(len(hits), dtype=bool)
            for pair in order:
                a, b = first[pair], second[pair]
                if free[a] and free[b]:
                    free[a] = free[b] = False
            logical[shot] = (np.count_nonzero(self.nearest_right[hits[free]]) +
                             np.count_nonzero(self.gauge[hits])) % 2
        return logical


def nominal_greedy_decoder(graph, group_members, probabilities, retained):
    with localcontext() as context:
        context.prec = 55
        group_probability = np.array([
            float((1 - math.prod(1 - 2 * probabilities[i] for i in members)) / 2)
            for members in group_members
        ])
    return GreedyBoundaryDecoder(graph, group_probability, retained), group_probability


def independent_simulation(graph, group_members, probabilities, retained, shots, seed):
    # Allow for discretization on the simulator's 53-bit probability grid.
    decoder, group_probability = nominal_greedy_decoder(graph, group_members, probabilities, retained)
    index_by_detector = {vertex: index for index, vertex in enumerate(decoder.retained)}
    rows, cols = [], []
    for edge, (vertices, _) in enumerate(graph.signatures):
        for vertex in vertices:
            rows.append(index_by_detector[vertex])
            cols.append(edge)
    incidence = csr_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)),
                           shape=(len(retained), len(group_members)))
    labels = np.array([label for _, label in graph.signatures], dtype=np.uint8)
    rng = np.random.default_rng(seed)
    failures = 0
    for offset in range(0, shots, 160):
        count = min(160, shots - offset)
        faults = (rng.random((count, len(group_members))) < group_probability).astype(np.uint8)
        syndromes = (incidence @ faults.T).T & 1
        actual = (faults @ labels) & 1
        failures += int(np.count_nonzero(actual != decoder.predict(syndromes)))
    mc_upper = binomial_upper(failures, shots, Decimal('0.05') / 6)
    grid_allowance = len(group_members) * 2.0**-52
    return {'shots': shots, 'failures': failures, 'failure_rate': failures / shots,
            'upper_95_simultaneous': min(1, mc_upper + grid_allowance + 1e-14),
            'bernoulli_grid_allowance': grid_allowance, 'seed': seed}


def binomial_upper(failures, shots, alpha):
    """Validate an outward grid rounding of the exact Clopper–Pearson endpoint."""
    if failures == shots:
        return 1.0
    approximation = beta_distribution.ppf(1 - float(alpha), failures + 1, shots - failures)
    candidate = Decimal(math.ceil(10**8 * approximation) + 1) / 10**8
    with localcontext() as context:
        context.prec = 55
        context.rounding = ROUND_CEILING
        while candidate < 1:
            complement = 1 - candidate
            power = complement
            mass = Decimal(1)
            exponent = shots
            while exponent:
                if exponent & 1:
                    mass *= power
                exponent >>= 1
                power *= power
            tail = mass
            for count in range(failures):
                mass = mass * (shots - count) * candidate / ((count + 1) * complement)
                tail += mass
            if tail < alpha:
                return math.nextafter(float(candidate), math.inf)
            candidate += Decimal('1e-8')
    return 1.0


def config_rows(inputs, configs):
    for config in configs:
        source = inputs / config
        metadata = json.loads((source / 'metadata.json').read_text(encoding='utf-8'))
        coordinates, columns, p = read_dem(source / 'decoding_results' / DECODER / 'error_model.dem')
        retained = projection(coordinates, metadata['basis'], metadata['rounds'])
        signatures, members, invisible = group_columns(columns, retained)
        yield {'path': config, 'source': source, 'metadata': metadata, 'coordinates': coordinates,
               'columns': columns, 'probabilities': p, 'retained': retained,
               'signatures': signatures, 'group_members': members, 'invisible': invisible,
               'graph': BoundaryGraph(signatures)}


def read_observables(row):
    source = row['source']
    actual = np.frombuffer((source / 'obs_flips_actual.b8').read_bytes(), dtype=np.uint8)
    predicted = np.frombuffer((source / 'decoding_results' / DECODER /
                               'obs_flips_predicted.b8').read_bytes(), dtype=np.uint8)
    shots = row['metadata']['shots']
    if len(actual) != shots or len(predicted) != shots or (np.max(actual | predicted) > 1):
        raise ValueError('Unexpected observable size or nonzero padding')
    return actual, predicted


def evaluate_group_caps(graph, lower, upper, caps):
    if zero_weight_logical(graph.signatures, [cap == Decimal('0.5') for cap in caps]):
        return {'risk_upper': 0.5, 'zero_weight_logical_cycle': True}
    return dict(graph.evaluate(lower, upper), zero_weight_logical_cycle=False)


def heldout_row(row, alpha):
    graph, signatures, members = (row[key] for key in ('graph', 'signatures', 'group_members'))
    coverage = row['coverage']
    queries = row['queries']
    shots = row['metadata']['shots']
    actual, harmony = read_observables(row)
    bits = binary_parity_inputs(row['source'], shots, len(row['coordinates']))
    output = []
    for start in range(HELDOUT_START, shots, BLOCK_SIZE):
        stop = start + BLOCK_SIZE
        if stop > shots:
            raise ValueError('Heldout shots must divide into 5,000-shot blocks')
        counts = count_parities(bits[start:stop], queries)
        unique = np.unique(counts)
        upper_limits = kl_enclosure(unique, BLOCK_SIZE, alpha, upper=True)
        lower_limits = kl_enclosure([counts.max()], BLOCK_SIZE, alpha, upper=False)
        highest_count = int(counts.max())
        max_lower = float(lower_limits[highest_count])
        block = {'start_zero_index': start, 'stop_exclusive': stop,
                 'harmony_failures': int(np.count_nonzero(actual[start:stop] != harmony[start:stop])),
                 'peak_parity': queries[int(counts.argmax())], 'peak_parity_count': highest_count,
                 'peak_parity_lower': max_lower,
                 'interaction_lower': 0.5 * math.log(max_lower / (1 - max_lower)) if max_lower > 0.5 else 0,
                 'by_interaction': {}}
        for coupling_text in INTERACTIONS:
            coupling = Decimal(coupling_text)
            (l, u), caps, by_query = group_budget_weights(counts, queries, coverage, upper_limits, coupling)
            result = evaluate_group_caps(graph, l, u, caps)
            shortest = graph.shortest_paths(l)
            edges = shortest.pop('largest_path_edges', [])
            result.update({'minimum_cap': float(min(caps)), 'median_cap': float(np.median(caps)),
                           'maximum_cap': float(max(caps)), 'unweighted_groups': int(sum(cap == Decimal('0.5') for cap in caps)),
                           'groups_using_pairs': sum(query is not None and len(query) == 2 for query in by_query),
                           'shortest_paths': shortest,
                           'representative_path': [{'endpoints': signatures[edge][0], 'logical': signatures[edge][1],
                                                    'mechanism_count': len(members[edge]), 'cover': by_query[edge],
                                                    'cap': float(caps[edge])} for edge in edges]})
            block['by_interaction'][coupling_text] = result
        output.append(block)
    return output


def independent_row(row, mc_shots, seed, *, refine):
    graph, probabilities, members = (row[key] for key in ('graph', 'probabilities', 'group_members'))
    results = {'independent_scale': {}, 'conditional_cap_control': {}}
    for text in SCALES:
        l, u = independent_weights(members, probabilities, Decimal(text))
        results['independent_scale'][text] = graph.evaluate(l, u)
        if text == '1':
            results['independent_scale'][text]['shortest_paths'] = graph.shortest_paths(l)
            results['independent_scale'][text]['full_resolvent'] = graph.evaluate(l, u, stop_at=None)
    for coupling_text in ('0', '0.1'):
        l, u = nominal_anchored_weights(members, probabilities, Decimal(coupling_text))
        results['conditional_cap_control'][coupling_text] = graph.evaluate(l, u)
        results['conditional_cap_control'][coupling_text]['shortest_paths'] = graph.shortest_paths(l)
    if refine:
        crossings = {}
        for threshold in (0.1, 0.5):
            evaluations = results['independent_scale']
            lower = max(Decimal(scale) for scale, value in evaluations.items()
                        if value['risk_upper'] < threshold)
            upper = min(Decimal(scale) for scale, value in evaluations.items()
                        if value['prefix_lower'] >= threshold)
            for _ in range(10):
                mid = (lower + upper) / 2
                l, u = independent_weights(members, probabilities, mid)
                value = graph.evaluate(l, u, stop_at=threshold)
                if value['risk_upper'] < threshold:
                    lower = mid
                elif value['prefix_lower'] >= threshold:
                    upper = mid
                else:
                    break
            crossings[str(threshold)] = {'strictly_below': float(lower), 'at_or_above': float(upper)}
        results['scale_crossing_brackets'] = crossings
    if mc_shots:
        results['nominal_greedy_decoder_simulation'] = independent_simulation(
            graph, members, probabilities, row['retained'], mc_shots, seed)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=HERE / 'inputs')
    parser.add_argument('--pinned-manifest', type=Path)
    parser.add_argument('--out', type=Path, default=HERE / 'results' / 'willow_v8_results.json')
    parser.add_argument('--mc-shots', type=int, default=6000)
    parser.add_argument('--mode', choices=['independent', 'heldout', 'all'], default='all')
    parser.add_argument('--skip-refinement', action='store_true')
    args = parser.parse_args()
    configs = verify_inputs(args.inputs, args.pinned_manifest)
    rows = list(config_rows(args.inputs, configs))
    for row in rows:
        row['queries'], row['coverage'] = parity_family(row['coordinates'], row['columns'],
                                                       row['signatures'], row['group_members'])
    tests = sum(len(row['queries']) * (row['metadata']['shots'] - HELDOUT_START) // BLOCK_SIZE for row in rows)
    alpha = alpha_per_tail(tests)
    output = {'familywise_parity_alpha': 0.05, 'heldout_parity_block_tests': tests,
              'alpha_per_parity_per_tail': str(alpha), 'records': []}
    for index, row in enumerate(rows):
        graph = row['graph']
        actual, harmony = read_observables(row)
        result = {'config': row['path'], 'distance': row['metadata']['distance'],
                  'basis': row['metadata']['basis'], 'rounds': row['metadata']['rounds'],
                  'shots': row['metadata']['shots'], 'mechanisms': len(row['columns']),
                  'retained_detectors': len(row['retained']), 'projected_groups': len(row['group_members']),
                  'invisible_trivial_mechanisms': row['invisible'],
                  'invisible_logical_groups': len(graph.direct),
                  'gauge_nonzero_vertices': sum(graph.phi.values()),
                  'boundary_edges': [len(graph.left), len(graph.right)],
                  'max_group_size': max(map(len, row['group_members'])),
                  'max_detection_degree': max(Counter(vertex for endpoints, _ in graph.signatures
                                                      for vertex in endpoints).values()),
                  'parities': len(row['queries']), 'covered_groups': sum(bool(c) for c in row['coverage']),
                  'harmony_failures': int(np.count_nonzero(actual != harmony)),
                  'heldout_harmony_failures': int(np.count_nonzero(actual[HELDOUT_START:] != harmony[HELDOUT_START:]))}
        if args.mode in ['independent', 'all']:
            result.update(independent_row(row, args.mc_shots, 20261207 + index,
                                          refine=not args.skip_refinement))
        if args.mode in ['heldout', 'all']:
            result['heldout_blocks'] = heldout_row(row, alpha)
        output['records'].append(result)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n', encoding='utf-8')
        print(f"{row['path']} completed", flush=True)


if __name__ == '__main__':
    main()
