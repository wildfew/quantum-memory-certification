"""Rerun the V8 Willow parity families with exact weighted half-tail path charges."""

import argparse
from collections import defaultdict, deque
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

from willow_intervals import PLACES, alpha_per_tail, kl_enclosure
from willow_union import shortest_union


HERE = Path(__file__).resolve().parent
HALF = Decimal('0.5')
GRID_DIGITS = 20
GRID = 10**GRID_DIGITS


def grid_text(units):
    return f'{units // GRID}.{units % GRID:0{GRID_DIGITS}d}'


@lru_cache(maxsize=16384)
def weighted_tail_grid(probabilities):
    """Enclose the exact rational tail at the stored decoder caps."""
    if not probabilities:
        return GRID, GRID
    masses = [1]
    denominator = 1
    for p, d in probabilities:
        masses = [mass * (d - p) for mass in masses] + [mass * p for mass in masses]
        denominator *= d
    # The weighted event holds iff a pattern has at most the mass of its complement.
    # Each complement pair contributes its smaller mass, with both included at a tie.
    tail = 0
    for index in range(len(masses) // 2):
        first = masses[index]
        second = masses[-index - 1]
        tail += first + second if first == second else min(first, second)
    lower, remainder = divmod(GRID * tail, denominator)
    return lower, lower + int(bool(remainder))


def shortest_path_structure(graph):
    """Construct the DAG of shortest odd boundary routes and count its paths."""
    exits = defaultdict(list)
    for vertex, edge in graph.right:
        exits[int(vertex)].append(int(edge))
    distance = dict.fromkeys(exits, 1)
    suffix_counts = {vertex: len(edges) for vertex, edges in exits.items()}
    next_edges = defaultdict(list)
    todo = deque(distance)
    while todo:
        vertex = todo.popleft()
        for arc in graph.interior[vertex]:
            other = int(graph.ends[arc])
            if other not in distance:
                distance[other] = distance[vertex] + 1
                suffix_counts[other] = 0
                todo.append(other)
            if distance[other] == distance[vertex] + 1:
                next_edges[other].append((int(graph.edge_of_arc[arc]), vertex))
                suffix_counts[other] += suffix_counts[vertex]
    if graph.direct:
        return 1, len(graph.direct), ([int(edge)] for edge in graph.direct)
    length = min((distance[vertex] + 1 for vertex, _ in graph.left if vertex in distance),
                 default=None)
    if length is None:
        return None, 0, iter(())
    entries = [(int(edge), int(vertex)) for vertex, edge in graph.left
               if distance.get(vertex, math.inf) + 1 == length]

    def suffixes(vertex, prefix):
        for edge in exits[vertex]:
            yield prefix + [edge]
        for edge, other in next_edges[vertex]:
            yield from suffixes(other, prefix + [edge])

    def paths():
        for edge, vertex in entries:
            yield from suffixes(vertex, [edge])

    return length, sum(suffix_counts[vertex] for _, vertex in entries), paths()


def shortest_path_certificate(graph, caps, zero_weight_cycle):
    if len(caps) != len(graph.signatures) or any(not 0 < cap <= HALF for cap in caps):
        raise ValueError('Expected one positive clipped cap for each group')
    length, count, paths = shortest_path_structure(graph)
    probabilities = [cap.as_integer_ratio() for cap in caps]
    chernoff_grid_lower = [math.isqrt(4 * p * (d - p) * GRID**2 // d**2)
                           for p, d in probabilities]
    cap_digest = hashlib.sha256(json.dumps(probabilities, separators=(',', ':')).encode()).hexdigest()
    digest = hashlib.sha256()
    lower = upper = used = chernoff_lower = chernoff_upper = 0
    first = None
    for used, path in enumerate(paths, start=1):
        key = tuple(sorted(probabilities[edge] for edge in path if caps[edge] < HALF))
        lo, hi = weighted_tail_grid(key)
        lower += lo
        upper += hi
        chernoff_lower += math.prod(chernoff_grid_lower[edge] for edge in path) // GRID**(length - 1)
        chernoff_upper += -(-math.prod(chernoff_grid_lower[edge]+1 for edge in path) // GRID**(length - 1))
        digest.update(f'{",".join(map(str, path))}:{lo}:{hi}\n'.encode('ascii'))
        if first is None and lower >= GRID // 2:
            first = used
    if used != count:
        raise ValueError('Shortest path enumeration disagrees with the DAG count')
    reason = None
    risk_upper = None
    if zero_weight_cycle:
        reason = 'zero_weight_logical_cycle'
        risk_upper = 0.5
    elif lower >= GRID // 2:
        reason = 'shortest_path_sum'
        risk_upper = 0.5
    elif length is None:
        reason = 'no_logical_cycle'
        risk_upper = 0.0
    return {
        'shortest_length': length,
        'shortest_path_count': count,
        'paths_evaluated': used,
        'first_prefix_at_half': first,
        'chernoff_sum_upper': grid_text(chernoff_upper),
        'weighted_sum_lower': grid_text(lower),
        'weighted_sum_upper': grid_text(upper),
        'chernoff_sum_lower': grid_text(chernoff_lower),
        'caps_sha256': cap_digest,
        'weighted_sum_sha256': digest.hexdigest(),
        'zero_weight_logical_cycle': zero_weight_cycle,
        'risk_upper': risk_upper,
        'certificate': reason,
    }


def pooled_caps(signatures, counts, upper, lower, interaction):
    """Outward upper caps for the single-detector and two-detector contrast formulas."""
    with localcontext() as context:
        context.prec = 55
        a_upper = (2 * interaction).exp().next_plus() if interaction else Decimal(1)
        context.rounding = ROUND_CEILING
        sum_upper = 1 + a_upper
        scaled_upper = {query: sum_upper * upper[count] for query, count in counts.items()
                        if len(query) == 1}
        context.rounding = ROUND_FLOOR
        inverse_sum_lower = 1 / sum_upper
        contrast_factor_lower = 1 + 1 / a_upper
        scaled_lower = {query: contrast_factor_lower * lower[count] for query, count in counts.items()
                        if len(query) == 2}
        # These enclose exp(-U_b) from below and exp(-L_{b+c}) from above.
        qu = {query: max(Decimal(0), 1 - value) for query, value in scaled_upper.items()}
        context.rounding = ROUND_CEILING
        ql = {query: 1 - value for query, value in scaled_lower.items()}
        factor_upper = 1 - inverse_sum_lower
        if any(lower[count] > factor_upper for count in counts.values()):
            raise ValueError('Pooled parity interval excludes the low-fault branch')

        single_caps = []
        pair_caps = []
        for endpoints, _ in signatures:
            if not endpoints:
                single_caps.append(HALF)
                pair_caps.append(HALF)
                continue
            singles = max(qu[(vertex,)] for vertex in endpoints)
            single_caps.append(min(HALF, factor_upper * (1 - singles)))
            contrast = singles
            if len(endpoints) == 2 and ql[endpoints] > 0:
                context.rounding = ROUND_FLOOR
                ratio = qu[endpoints[:1]] * qu[endpoints[1:]] / ql[endpoints]
                root = ratio.sqrt()
                if root:
                    root = root.next_minus()
                contrast = min(Decimal(1), max(singles, root))
                context.rounding = ROUND_CEILING
            pair_caps.append(min(HALF, factor_upper * (1 - contrast)))
    return single_caps, pair_caps


def experiment(inputs, pinned_manifest):
    import run_willow as base

    configs = base.verify_inputs(inputs, pinned_manifest)
    rows = list(base.config_rows(inputs, configs))
    for row in rows:
        if row['metadata']['rounds'] != 30 or row['metadata']['shots'] != 50000:
            raise ValueError('Expected the pinned V8 30-round, 50,000-shot configurations')
        row['queries'], row['coverage'] = base.parity_family(
            row['coordinates'], row['columns'], row['signatures'], row['group_members'])
        pairs = [endpoints for endpoints, _ in row['signatures'] if len(endpoints) == 2]
        if len(pairs) != len(set(pairs)):
            raise ValueError('Repeated interior endpoint pair in pooled contrasts')
        row['pooled_queries'] = [(vertex,) for vertex in sorted(row['retained'])] + pairs
    tests = sum(len(row['queries']) * (row['metadata']['shots'] - base.HELDOUT_START)
                // base.BLOCK_SIZE for row in rows)
    pooled_tests = sum(len(row['pooled_queries']) for row in rows)
    if len(rows) != 6 or tests != 87930 or pooled_tests != 13026:
        raise ValueError('Unexpected V8 confidence-family size')
    alpha = alpha_per_tail(tests)
    pooled_alpha = alpha_per_tail(pooled_tests)
    output = {'grid_digits': GRID_DIGITS, 'kl_endpoint_decimal_places': PLACES, 'familywise_parity_alpha': '0.05',
              'heldout_parity_block_tests': tests, 'heldout_alpha_per_parity_per_tail': str(alpha),
              'pooled_parity_tests': pooled_tests, 'pooled_alpha_per_parity_per_tail': str(pooled_alpha),
              'records': []}
    for row in rows:
        source = row['source']
        metadata = row['metadata']
        graph = row['graph']
        name = row['path']
        actual, predicted = base.read_observables(row)
        bits = base.binary_parity_inputs(source, metadata['shots'], len(row['coordinates']))

        def certify(caps):
            return shortest_path_certificate(
                graph, caps, base.zero_weight_logical(graph.signatures, [cap == HALF for cap in caps]))

        record = {'config': name, 'distance': metadata['distance'], 'basis': metadata['basis'],
                  'rounds': metadata['rounds'], 'shots': metadata['shots'],
                  'blocks': [], 'pooled': {}}
        for start in range(base.HELDOUT_START, metadata['shots'], base.BLOCK_SIZE):
            stop = start + base.BLOCK_SIZE
            counts = base.count_parities(bits[start:stop], row['queries'])
            upper = kl_enclosure(np.unique(counts), base.BLOCK_SIZE, alpha, upper=True)
            results = {}
            for coupling in base.INTERACTIONS:
                _, caps, _ = base.group_budget_weights(
                    counts, row['queries'], row['coverage'], upper, Decimal(coupling))
                results[coupling] = certify(caps)
            record['blocks'].append({
                'start_zero_index': start, 'stop_exclusive': stop,
                'harmony_failures': int(np.count_nonzero(actual[start:stop] != predicted[start:stop])),
                'by_interaction': results})
        pooled_shots = metadata['shots'] - base.HELDOUT_START
        queries = row['pooled_queries']
        pooled_counts = base.count_parities(bits[base.HELDOUT_START:], queries)
        upper = kl_enclosure(pooled_counts, pooled_shots, pooled_alpha, upper=True)
        lower = kl_enclosure(pooled_counts, pooled_shots, pooled_alpha, upper=False)
        counts = dict(zip(queries, pooled_counts.tolist()))
        for coupling in ('0', '0.1'):
            single_caps, pair_caps = pooled_caps(row['signatures'], counts, upper, lower, Decimal(coupling))
            record['pooled'][coupling] = {
                'singleton_only': certify(single_caps),
                'with_xor_contrast': certify(pair_caps),
            }
            if metadata['distance'] == 3 and coupling == '0.1':
                length, count, routes = shortest_path_structure(graph)
                if length != 3 or count != 183:
                    raise ValueError('Unexpected distance-three shortest-path family')
                chance = shortest_union(list(routes), pair_caps)
                lo, rem = divmod(chance.numerator * GRID, chance.denominator)
                record['pooled'][coupling]['with_xor_contrast']['event_union'] = {
                    'comparison_law': 'independent Bernoulli at the pooled group caps',
                    'paths': count, 'lower': grid_text(lo), 'upper': grid_text(lo + bool(rem)),
                }
        output['records'].append(record)
        print(f'{name}: five heldout blocks and two pooled contrasts', flush=True)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=HERE / 'inputs')
    parser.add_argument('--v8-code', type=Path, default=HERE,
                        help='directory containing the V8 run_willow.py and willow_paths.py')
    parser.add_argument('--pinned-manifest', type=Path, help='defaults to the V8 pinned manifest')
    destinations = parser.add_mutually_exclusive_group()
    destinations.add_argument('--out', type=Path, default=HERE / 'results' / 'willow_weighted_records.json')
    destinations.add_argument('--verify', type=Path, help='recompute and compare an existing JSON result')
    options = parser.parse_args()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(options.v8_code.resolve()))
    pinned = options.pinned_manifest or options.v8_code / 'willow_source_manifest.json'
    result = experiment(options.inputs, pinned)
    if options.verify:
        expected = json.loads(options.verify.read_text(encoding='utf-8'))
        if expected != result:
            raise SystemExit(f'Verification failed: {options.verify}')
        print(f'Verified {options.verify}')
    else:
        options.out.parent.mkdir(exist_ok=True, parents=True)
        options.out.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
