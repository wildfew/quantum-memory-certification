"""Exact finite-size certificates for ideal-syndrome rotated surface codes.

Usage: python finite_surface.py --output finite_surface.json
       python finite_surface.py --verify finite_surface.json

Only the Python standard library is required. Probabilities are Fractions.
"""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
import json
import random


@dataclass(frozen=True)
class Graph:
    levels: tuple
    edges: tuple
    adjacency: tuple

    @property
    def end(self):
        return len(self.levels) - 1


def graph(d, axis):
    """Syndrome graph of the component axis, with boundary vertices 0 and end."""
    checks = []
    bit = 1 if axis == 'X' else 0
    for r in range(d - 1):
        for c in range(d - 1):
            if (r + c) % 2 == bit:
                sites = (r*d+c, r*d+c+1, (r+1)*d+c, (r+1)*d+c+1)
                checks.append(((r if axis == 'X' else c) + 1, sites))
    if axis == 'X':
        for r in range(d - 1):
            c = 0 if r % 2 == 0 else d - 1
            checks.append((r + 1, (r*d+c, (r+1)*d+c)))
    else:
        for c in range(d - 1):
            r = d - 1 if c % 2 == 0 else 0
            checks.append((c + 1, (r*d+c, r*d+c+1)))

    levels = (0,) + tuple(level for level, _ in checks) + (d,)
    incidence = [[] for _ in range(d*d)]
    for v, (_, sites) in enumerate(checks, 1):
        for i in sites:
            incidence[i].append(v)
    adjacency = [[] for _ in levels]
    edges = []
    for i, sites in enumerate(incidence):
        r, c = divmod(i, d)
        layer = r if axis == 'X' else c
        if layer == 0:
            sites.append(0)
        if layer == d - 1:
            sites.append(len(levels) - 1)
        u, v = sorted(sites, key=levels.__getitem__)
        assert (levels[u], levels[v]) == (layer, layer + 1)
        edges.append((u, v))
        adjacency[u].append((v, i))
        adjacency[v].append((u, i))
    return Graph(levels, tuple(edges), tuple(map(tuple, adjacency)))


def shortest_paths(g):
    def visit(v, path):
        if v == g.end:
            yield path
        else:
            for w, i in g.adjacency[v]:
                if g.levels[w] > g.levels[v]:
                    yield from visit(w, path + (i,))

    return list(visit(0, ()))


def is_shortest_path(g, path):
    if len(path) != g.levels[-1]:
        return False
    v = 0
    for i in path:
        if not 0 <= i < len(g.edges):
            return False
        u, w = g.edges[i]
        if u != v:
            return False
        v = w
    return v == g.end


def sampled_paths(g, count, seed):
    """Sample uniformly from the layered path DAG without listing its paths."""
    continuations = [0] * len(g.levels)
    continuations[g.end] = 1
    for v in sorted(range(g.end), key=g.levels.__getitem__, reverse=True):
        continuations[v] = sum(continuations[w] for w, _ in g.adjacency[v]
                               if g.levels[w] > g.levels[v])

    rng = random.Random(seed)
    paths = {}
    for _ in range(count):
        v = 0
        path = []
        while v != g.end:
            draw = rng.randrange(continuations[v])
            for w, i in g.adjacency[v]:
                if g.levels[w] <= g.levels[v]:
                    continue
                if draw < continuations[w]:
                    path.append(i)
                    v = w
                    break
                draw -= continuations[w]
        paths[tuple(path)] = None
    return list(paths)


def crossing_walks(g):
    """Count nonbacktracking walks with boundary vertices only at their ends."""
    frontier = Counter((w, i) for w, i in g.adjacency[0])
    totals = {}
    for length in range(1, g.end + 1):
        finish = 0
        following = Counter()
        for (v, incoming), count in frontier.items():
            if v == g.end:
                finish += count
                continue
            for w, i in g.adjacency[v]:
                if i != incoming and w != 0:
                    following[w, i] += count
        if finish:
            totals[length] = finish
        frontier = following
    return totals


def subset_mask(sites):
    return sum(1 << i for i in sites)


def local_span(length, k):
    faults = (length + 1) // 2
    blocks, remainder = divmod(faults - 1, k - 1)
    return 1 + (length - 1 - remainder) // blocks


def local_span_limit(g, k):
    d = g.levels[-1]
    return max(local_span(length, k) for length in range(d, g.end + 1, 2))


def local_patterns(g, k, max_span):
    """Count distinct k-edge sets between the first and last edges of a segment."""
    masks = set()

    def visit(v, seen, path_bits):
        if len(path_bits) >= k and path_bits[0] < path_bits[-1]:
            endpoints = path_bits[0] | path_bits[-1]
            for middle in combinations(path_bits[1:-1], k - 2):
                masks.add(endpoints | sum(middle))
        if len(path_bits) == max_span or v in (0, g.end):
            return
        for w, i in g.adjacency[v]:
            if not seen & (1 << w):
                visit(w, seen | (1 << w), path_bits + (1 << i,))

    for i, (u, v) in enumerate(g.edges):
        seen = (1 << u) | (1 << v)
        visit(u, seen, (1 << i,))
        visit(v, seen, (1 << i,))
    return len(masks)


def binomial_tail(n, p, first):
    return sum(comb(n, w) * p**w * (1-p)**(n-w) for w in range(first, n+1))


def iid_genie(d, q):
    """Genie lower bound from independent X-column translation orbits."""
    identity = 1 - 3*q
    risk = Fraction()
    for m in range(d + 1):
        unmarked = d - m
        mass = comb(d, m) * (2*q)**m
        for x in range((unmarked + 1)//2, unmarked + 1):
            factor = Fraction(1, 2) if 2*x == unmarked else 1
            risk += factor * mass * comb(unmarked, x) * q**x * identity**(unmarked-x)
    return (1 - (1 - 2*risk)**d) / 2


def edge_syndromes(g):
    return [sum(1 << v for v in ends if v not in (0, g.end)) for ends in g.edges]


def class_signature(d, graphs, word):
    """Syndrome and logical bits using the top row and left column."""
    syndrome_x, syndrome_z = 0, 0
    logical_x, logical_z = 0, 0
    for i, letter in word:
        if letter & 1:
            syndrome_x ^= graphs['X'][i]
            logical_x ^= i < d
        if letter & 2:
            syndrome_z ^= graphs['Z'][i]
            logical_z ^= i % d == 0
    return (syndrome_x, syndrome_z), (logical_x, logical_z)


def sparse_word(d, combined):
    n = d*d
    x = combined & ((1 << n)-1)
    z = combined >> n
    active = x | z
    word = []
    while active:
        bit = active & -active
        word.append((bit.bit_length()-1, int(bool(x & bit)) + 2*int(bool(z & bit))))
        active ^= bit
    return word


def minimum_ambiguities(d, graphs, paths):
    """Count the iid leading failures by generating low-weight logical differences."""
    half = d//2
    n = d*d
    syndromes = {axis: edge_syndromes(g) for axis, g in graphs.items()}
    residuals = set()
    for axis, pauli in (('X', 1), ('Z', 2)):
        opposite = 'Z' if axis == 'X' else 'X'
        locations = defaultdict(list)
        for site, syndrome in enumerate(syndromes[opposite]):
            locations[syndrome].append(site)
        for path in paths[axis]:
            support = subset_mask(path)
            partial = [(0, 0)]
            for site in path:
                partial += [(mask | (1 << site), s ^ syndromes[opposite][site])
                            for mask, s in partial]
            for mask, s in partial:
                outside = [1 << i for i in locations[s] if not support & (1 << i)]
                if s == 0:
                    outside.append(0)
                for bit in outside:
                    other = mask | bit
                    residuals.add(support | (other << n) if pauli == 1 else other | (support << n))

    words = set()
    for residual in residuals:
        letters = sparse_word(d, residual)
        encoded = [(1 << i if p & 1 else 0) | (1 << (i+n) if p & 2 else 0)
                   for i, p in letters]
        if len(letters) == d:
            for smaller in combinations(encoded, half):
                word = sum(smaller)
                words.update((word, word ^ residual))
            for index, (i, p) in enumerate(letters):
                alternate = 1 if p != 1 else 2
                bit = 1 << (i if alternate == 1 else i+n)
                others = encoded[:index] + encoded[index+1:]
                for left in combinations(others, half):
                    word = bit | sum(left)
                    words.update((word, word ^ residual))
        else:
            for left in combinations(encoded, half+1):
                words.add(sum(left))

    low = defaultdict(Counter)
    high = {}
    for encoded in words:
        word = sparse_word(d, encoded)
        s, logical = class_signature(d, syndromes, word)
        if len(word) == half:
            low[s][logical] += 1
        else:
            high[encoded] = s, logical

    coefficient, maximum_competitor = residual_count(d, low, high)
    summary = {'malignant_coefficient': coefficient, 'logical_differences': len(residuals),
               'ambiguous_words': len(words), 'maximum_competitor': maximum_competitor}
    return summary, low, high


def residual_count(d, low, high, pack=None):
    n = d*d
    by_class = defaultdict(Counter)
    for encoded, (s, logical) in high.items():
        if pack is None or not pack.occupied(encoded & ((1 << n)-1), encoded >> n):
            by_class[s][logical] += 1

    coefficient = 0
    maximum_competitor = 0
    for s, counts in by_class.items():
        if s in low:
            assert len(low[s]) == 1
            dominant = next(iter(low[s]))
            competitors = [count for label, count in counts.items() if label != dominant]
            coefficient += sum(competitors)
            maximum_competitor = max([maximum_competitor, *competitors])
        else:
            coefficient += sum(counts.values()) - max(counts.values())
    return coefficient, maximum_competitor


def word_pair(path, axis, marks, plus, choose):
    """Return two sparse words with difference equal to the path logical."""
    target = 1 if axis == 'X' else 2
    other = target ^ 3
    a, b = [], []
    for position, i in enumerate(path):
        bit = 1 << position
        if marks & bit:
            first = 3 if plus & bit else other
            a.append((i, first))
            b.append((i, first ^ target))
        elif choose & bit:
            a.append((i, target))
        else:
            b.append((i, target))
    return a, b


class Packing:
    def __init__(self, k):
        self.k = k
        self.full = {'X': set(), 'Z': set()}
        self.concrete = set()

    def add_full(self, axis, path):
        patterns = []
        for sites in combinations(path, self.k):
            mask = subset_mask(sites)
            if mask in self.full['X'] or mask in self.full['Z']:
                return False
            patterns.append(mask)
        self.full[axis].update(patterns)
        return True

    def occupied(self, x, z):
        return ((x, z) in self.concrete
                or (x & z == x and z in self.full['X'])
                or (x & z == z and x in self.full['Z']))

    def add_pair(self, a, b, preserve=None):
        if min(len(a), len(b)) < self.k:
            return False
        patterns = set()
        for word in (a, b):
            letters = [(1 << i if p & 1 else 0, 1 << i if p & 2 else 0)
                       for i, p in word]
            for items in combinations(letters, self.k):
                x = sum(u for u, _ in items)
                z = sum(v for _, v in items)
                key = (x, z)
                if key in patterns or self.occupied(x, z):
                    return False
                patterns.add(key)
        if preserve is not None and not preserve(patterns):
            return False
        self.concrete.update(patterns)
        return True


def packing_witness(d, k, paths, trials=18000, ambiguity=None):
    pack = Packing(k)
    rng = random.Random(10000*d + k)
    witness = {'full': [], 'pairs': []}
    for axis in ('X', 'Z'):
        order = list(paths[axis])
        rng.shuffle(order)
        for path in order:
            if pack.add_full(axis, path):
                witness['full'].append((axis, path))

    preserve = None if ambiguity is None else preserve_ambiguity(d, *ambiguity, pack)
    for _ in range(trials):
        for axis in ('X', 'Z'):
            path = rng.choice(paths[axis])
            min_marks = max(0, 2*k - d)
            offsets = (0, 0, 0, 1, 2) if preserve is None else (1, 1, 2, 2, 3, 4)
            nmarks = min_marks + rng.choice(offsets)
            positions = rng.sample(range(d), d)
            marks = subset_mask(positions[:nmarks])
            plus = subset_mask(i for i in positions[:nmarks] if rng.randrange(2))
            choose = subset_mask(positions[nmarks:nmarks + (d-nmarks)//2])
            if pack.add_pair(*word_pair(path, axis, marks, plus, choose), preserve):
                witness['pairs'].append((axis, path, marks, plus, choose))
    return witness


def preserve_ambiguity(d, low, high, pack):
    """Return a search predicate that keeps the unused-word risk coefficient."""
    n = d*d
    counts = defaultdict(Counter)
    for encoded, (s, label) in high.items():
        if not pack.occupied(encoded & ((1 << n)-1), encoded >> n):
            counts[s][label] += 1

    def preserve(patterns):
        changes = defaultdict(Counter)
        for x, z in patterns:
            signature = high.get(x | (z << n))
            if signature is None:
                continue
            s, label = signature
            if s in low and label not in low[s]:
                return False
            changes[s][label] += 1
        for s, removed in changes.items():
            if s not in low:
                after = max(count - removed[label] for label, count in counts[s].items())
                if sum(removed.values()) != max(counts[s].values()) - after:
                    return False
        for s, removed in changes.items():
            counts[s].subtract(removed)
        return True

    return preserve


def verify_witness(d, k, graphs, witness):
    pack = Packing(k)
    for axis, path in witness['full']:
        if not is_shortest_path(graphs[axis], path):
            raise ValueError('invalid full-allocation path')
        if not pack.add_full(axis, path):
            raise ValueError('overlapping full-allocation budgets')
    for axis, path, marks, plus, choose in witness['pairs']:
        if not is_shortest_path(graphs[axis], path):
            raise ValueError('invalid concrete-pair path')
        if not all(0 <= bits < 1 << d for bits in (marks, plus, choose)):
            raise ValueError('concrete-pair mask extends beyond the path')
        if plus & ~marks or choose & marks:
            raise ValueError('concrete-pair mask is incompatible with its site types')
        if not pack.add_pair(*word_pair(path, axis, marks, plus, choose)):
            raise ValueError('concrete-pair branch is too light or overlaps a used budget')
    return pack


def witness_coefficient(k, witness):
    return (1 << (k-1)) * len(witness['full']) + len(witness['pairs'])


def range_metrics(d, k, walks, raw_geometry, coefficient, p, leading=None, augmented=None):
    n = d*d
    q = p/3
    majority = (d + 1)//2
    distance_upper = Fraction(comb(n, k), comb(majority, k)) * p**k
    geometry_upper = raw_geometry * (2*q)**k
    upper = min(Fraction(3, 4), distance_upper, geometry_upper)
    p0 = min(p, Fraction(1, n))
    packing_lower = coefficient * (p0/3)**k
    if augmented is not None:
        safe_rate = Fraction(3, 3*(n-k+1) + augmented['maximum_competitor'])
        at_rate = min(p0, safe_rate)
        packing_lower = max(packing_lower, augmented['coefficient'] * (at_rate/3)**k)
    # One translation orbit on each independent column. Complete the column law
    # on d sites, then reveal every word except the hidden fair logical flips.
    local_p = min(p, Fraction(1, d))
    local_lower = (1 - (1 - (2*local_p/3)**k)**d) / 2

    iid_upper = min(
        upper,
        binomial_tail(n, p, majority),
        sum(count * binomial_tail(length, 2*q, (length+1)//2)
            for axis_walks in walks.values() for length, count in axis_walks.items()),
    )
    iid_lower = iid_genie(d, q)
    if leading is not None and leading['maximum_competitor'] * q <= 1-p:
        truncated = leading['malignant_coefficient'] * q**majority * (1-p)**(n-majority)
        iid_lower = max(iid_lower, truncated)
        iid_upper = min(iid_upper, truncated + binomial_tail(n, p, majority+1))
    lower = max(iid_lower, local_lower, packing_lower)
    assert 0 < iid_lower <= iid_upper <= upper
    assert lower <= upper
    return {
        'p': str(p),
        'worst_lower': str(lower),
        'worst_upper': str(upper),
        'iid_lower': str(iid_lower),
        'iid_upper': str(iid_upper),
        'amplification_lower': str(max(Fraction(1), lower/iid_upper)),
        'amplification_upper': str(upper/iid_lower),
    }


def certificates(distances, rates, previous=None):
    output = {'distances': {}, 'rates': [str(p) for p in rates]}
    for d in distances:
        assert d >= 7 and d % 2
        graphs = {axis: graph(d, axis) for axis in ('X', 'Z')}
        walks = {axis: crossing_walks(g) for axis, g in graphs.items()}
        if d == 7 or (previous is None and d <= 13):
            paths = {axis: shortest_paths(g) for axis, g in graphs.items()}
            assert all(walks[axis][d] == len(paths[axis]) for axis in paths)
        elif previous is None:
            paths = {axis: sampled_paths(g, 20*d*d, d + offset)
                     for offset, (axis, g) in enumerate(graphs.items())}
        data = {'shortest_paths': {axis: counts[d] for axis, counts in walks.items()},
                'orders': {}}
        leading, low, high = minimum_ambiguities(d, graphs, paths) if d == 7 else (None, None, None)
        if leading is not None:
            data['iid_weight_truncation'] = leading
        for k in (2, 3, 4):
            old = None if previous is None else previous['distances'][str(d)]['orders'][str(k)]
            witness = packing_witness(d, k, paths) if old is None else old['witness']
            verified = verify_witness(d, k, graphs, witness)
            coefficient = witness_coefficient(k, witness)
            augmented = None
            if d == 7 and k == 4:
                full_witness = {'full': witness['full'], 'pairs': []}
                full_pack = verify_witness(d, k, graphs, full_witness)
                preferred = (packing_witness(d, k, paths, 60000, (low, high)) if old is None
                             else old['preferred_witness'])
                preferred_pack = verify_witness(d, k, graphs, preferred)
                alternatives = []
                for name, selected, pack in (('full', full_witness, full_pack),
                                             ('all', witness, verified),
                                             ('preferred', preferred, preferred_pack)):
                    extra, competitors = residual_count(d, low, high, pack)
                    alternatives.append({'coefficient': extra + witness_coefficient(k, selected),
                                         'residual': extra, 'maximum_competitor': competitors,
                                         'packing': name})
                augmented = max(alternatives, key=lambda value: value['coefficient'])
            span = max(local_span_limit(g, k) for g in graphs.values())
            patterns = {axis: local_patterns(g, k, span) for axis, g in graphs.items()}
            data['orders'][str(k)] = {
                'witness': witness, 'packing_coefficient': coefficient,
                'local_span': span, 'local_patterns': patterns,
                'rates': [range_metrics(d, k, walks, sum(patterns.values()), coefficient, p,
                                        leading, augmented)
                          for p in rates],
            }
            if augmented is not None:
                data['orders'][str(k)]['augmented_packing'] = augmented
                data['orders'][str(k)]['preferred_witness'] = preferred
        output['distances'][str(d)] = data
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--verify', type=Path)
    parser.add_argument('--distances', default='7,9,11,13')
    parser.add_argument('--rates', default='1/100000,1/10000,1/1000,1/100')
    args = parser.parse_args()
    previous = json.loads(args.verify.read_text(encoding='utf8')) if args.verify else None
    distances = list(map(int, previous['distances'] if previous else args.distances.split(',')))
    rates = list(map(Fraction, previous['rates'] if previous else args.rates.split(',')))
    assert all(0 < p <= Fraction(3, 4) for p in rates)
    output = certificates(distances, rates, previous)
    if previous is not None and output != previous:
        raise ValueError('recorded numerical certificate does not match the replay')
    if args.output:
        args.output.write_text(json.dumps(output, separators=(',', ':')) + '\n', encoding='utf8')
    for d, data in output['distances'].items():
        for k, order in data['orders'].items():
            lo = [float(Fraction(row['amplification_lower'])) for row in order['rates']]
            hi = [float(Fraction(row['amplification_upper'])) for row in order['rates']]
            print(f'd={d:>2} k={k}: packing {order["packing_coefficient"]:>5}, '
                  f'geometry {sum(order["local_patterns"].values()):>8}, '
                  + ' '.join(f'[{a:.5g},{b:.5g}]' for a, b in zip(lo, hi)))


if __name__ == '__main__':
    main()
