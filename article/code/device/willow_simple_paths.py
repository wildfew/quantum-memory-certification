"""Count simple logical-odd boundary paths by edge-type multiset."""

import argparse
from collections import Counter, deque
from fractions import Fraction
import gzip
import hashlib
import json
import math
from operator import index
from pathlib import Path


def grouped_probabilities(group_members, probabilities, scale=1):
    """Compute exact XOR probabilities for disjoint groups of independent bits."""
    scale = Fraction(scale)
    scaled = [scale * Fraction(probability) for probability in probabilities]
    if not all(0 <= probability <= Fraction(1, 2) for probability in scaled):
        raise ValueError('Linear scaling leaves the assumed low-fault branch')
    contrasts = [1 - 2 * probability for probability in scaled]
    return [Fraction(1, 2) * (1 - math.prod(contrasts[member] for member in group))
            for group in group_members]


def _distance_to_right(adjacency, right):
    # One edge is needed to exit from a right-boundary vertex.
    unreachable = len(adjacency) + 1
    distance = [unreachable] * len(adjacency)
    queue = deque(right)
    for vertex in queue:
        distance[vertex] = 1
    while queue:
        vertex = queue.popleft()
        for target, _ in adjacency[vertex]:
            if distance[target] == unreachable:
                distance[target] = distance[vertex] + 1
                queue.append(target)
    return distance, unreachable


def _interior_adjacency(graph, edge_codes):
    size = max((vertex for endpoints, _ in graph.signatures for vertex in endpoints),
               default=-1) + 1
    adjacency = [[] for _ in range(size)]
    for vertex, target, edge in zip(graph.starts.tolist(), graph.ends.tolist(),
                                    graph.edge_of_arc.tolist()):
        if edge_codes[edge] is not None:
            adjacency[vertex].append((target, edge_codes[edge]))
    return adjacency


def boundary_distance(graph):
    """Return the smallest unweighted logical-odd path length."""
    if graph.direct:
        return 1
    adjacency = _interior_adjacency(graph, [0] * len(graph.signatures))
    distance, unreachable = _distance_to_right(adjacency, {vertex for vertex, _ in graph.right})
    best = min((distance[vertex] for vertex, _ in graph.left), default=unreachable)
    return None if best == unreachable else best + 1


def nonbacktracking_path_counts(graph, cutoff):
    """Count unweighted nonbacktracking boundary walks using exact integers."""
    if cutoff < 0:
        raise ValueError('The cutoff must be nonnegative')
    if not cutoff:
        return {}
    counts = {1: len(graph.direct)}
    if cutoff == 1:
        return counts

    left = Counter(vertex for vertex, _ in graph.left)
    right = Counter(vertex for vertex, _ in graph.right)
    counts[2] = sum(count * right[vertex] for vertex, count in left.items())
    starts = [(arc, left[vertex]) for arc, vertex in enumerate(graph.starts.tolist())
              if vertex in left]
    suffix = [right[vertex] for vertex in graph.ends.tolist()]
    indices = graph.transition_indexes.tolist()
    pointers = graph.transition_indptr.tolist()
    successors = [indices[a:b] for a, b in zip(pointers, pointers[1:])]
    for length in range(3, cutoff + 1):
        counts[length] = sum(count * suffix[arc] for arc, count in starts)
        if length < cutoff:
            suffix = [sum(suffix[arc] for arc in row) for row in successors]
    return counts


def path_histograms(graph, edge_types, cutoff):
    """Return {length: Counter({sorted edge-type tuple: path count})}.

    ``edge_types`` assigns one nonnegative integer to each grouped edge. Use
    ``None`` to exclude an edge with probability zero. The graph's interior
    gauge places each simple odd cycle in exactly one left-to-right orientation.
    """
    if len(edge_types) != len(graph.signatures):
        raise ValueError('Expected one edge type per signature')
    if cutoff < 0:
        raise ValueError('The cutoff must be nonnegative')
    if not cutoff:
        return {}

    # Each type gets a fixed-width counter in one integer. At most cutoff
    # edges can share a type, so adding a code cannot carry to the next counter.
    width = cutoff.bit_length()
    mask = (1 << width) - 1
    edge_codes = [None if edge_type is None else 1 << (width * index(edge_type))
                  for edge_type in edge_types]
    adjacency = _interior_adjacency(graph, edge_codes)
    right = [[] for _ in adjacency]
    for vertex, edge in graph.right:
        if edge_codes[edge] is not None:
            right[vertex].append(edge_codes[edge])
    distance, unreachable = _distance_to_right(
        adjacency, [vertex for vertex, codes in enumerate(right) if codes])
    # Sorting by distance lets us stop scanning neighbors as soon as the
    # remaining edge budget is insufficient to reach any right exit.
    adjacency = [sorted((distance[target], target, code) for target, code in row
                        if distance[target] != unreachable) for row in adjacency]
    visited = [False] * len(adjacency)
    packed_counts = [Counter() for _ in range(cutoff + 1)]
    for edge in graph.direct:
        if edge_codes[edge] is not None:
            packed_counts[1][edge_codes[edge]] += 1

    def visit(vertex, remaining, code):
        if right[vertex]:
            counts = packed_counts[cutoff - remaining + 1]
            for exit_code in right[vertex]:
                counts[code + exit_code] += 1
        for target_distance, target, edge_code in adjacency[vertex]:
            if target_distance >= remaining:
                break
            if not visited[target]:
                visited[target] = True
                visit(target, remaining - 1, code + edge_code)
                visited[target] = False

    for vertex, edge in graph.left:
        if (edge_codes[edge] is not None and distance[vertex] != unreachable
                and distance[vertex] < cutoff):
            visited[vertex] = True
            visit(vertex, cutoff - 1, edge_codes[edge])
            visited[vertex] = False

    histograms = {}
    for length, counts in enumerate(packed_counts):
        if not counts:
            continue
        histogram = Counter()
        for packed, count in counts.items():
            types = []
            while packed:
                lowest = (packed & -packed).bit_length() - 1
                edge_type = lowest // width
                shift = edge_type * width
                multiplicity = (packed >> shift) & mask
                types.extend([edge_type] * multiplicity)
                packed ^= multiplicity << shift
            histogram[tuple(types)] = count
        histograms[length] = histogram
        counts.clear()
    return histograms


def nominal_histograms(graph, group_members, probabilities, cutoff):
    """Group exact nominal paths using a common, deterministic odds dictionary."""
    probabilities = grouped_probabilities(group_members, probabilities)
    types = sorted({probability for probability in probabilities if probability})
    type_for_probability = {probability: index for index, probability in enumerate(types)}
    edge_types = [type_for_probability.get(probability) for probability in probabilities]
    return [(1 - probability) / probability for probability in types], path_histograms(
        graph, edge_types, cutoff)


def _write_histogram(path, config, distance, cutoff, odds, histograms, walks):
    rows = {length: sorted(histogram.items()) for length, histogram in histograms.items()}
    result = {
        'config': config,
        'distance': distance,
        'cutoff': cutoff,
        'odds': [(ratio.numerator, ratio.denominator) for ratio in odds],
        'histograms': rows,
        'nonbacktracking_counts': walks,
    }
    # Stream the canonical JSON records, keeping the archive reproducible.
    digest = hashlib.sha256()
    temporary = path.with_suffix('.tmp')
    buffer = bytearray()
    try:
        with temporary.open('wb') as raw:
            with gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as output:
                for fragment in json.JSONEncoder(separators=(',', ':')).iterencode(result):
                    buffer.extend(fragment.encode('ascii'))
                    if len(buffer) >= 64 * 1024:
                        output.write(buffer)
                        digest.update(buffer)
                        buffer.clear()
                output.write(buffer)
                digest.update(buffer)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return digest.hexdigest()


def main():
    from run_willow import config_rows
    from willow_paths import verify_inputs

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--pinned-manifest', type=Path)
    parser.add_argument('--config', action='append', help='Repeat to select several configurations')
    args = parser.parse_args()
    configs = verify_inputs(args.inputs, args.pinned_manifest)
    if args.config:
        if missing := set(args.config) - set(configs):
            parser.error(f'Unknown configurations: {sorted(missing)}')
        configs = args.config

    args.out.mkdir(parents=True, exist_ok=True)
    for row in config_rows(args.inputs, configs):
        graph = row['graph']
        distance = boundary_distance(graph)
        if distance is None:
            raise ValueError(f'No logical-odd path in {row["path"]}')
        walks = nonbacktracking_path_counts(graph, distance + 4)
        cutoff = 0
        total = 0
        for length, count in walks.items():
            total += count
            if total > 40_000_000:
                break
            cutoff = length
        if cutoff < distance:
            raise ValueError(f'Shortest paths exceed the resource limit in {row["path"]}')
        odds, histograms = nominal_histograms(graph, row['group_members'], row['probabilities'], cutoff)
        basis = row['metadata']['basis']
        path = args.out / f'd{distance}{basis}.json.gz'
        counts = {length: sum(histogram.values()) for length, histogram in histograms.items()}
        if any(count > walks[length] for length, count in counts.items()):
            raise ValueError(f'Simple path count exceeded the walk count in {row["path"]}')
        digest = _write_histogram(path, row['path'], distance, cutoff, odds, histograms, walks)
        signatures = {length: len(histogram) for length, histogram in histograms.items()}
        print(f'{row["path"]}: L={cutoff}; paths={counts}; multisets={signatures}; sha256={digest}',
              flush=True)


if __name__ == '__main__':
    main()
