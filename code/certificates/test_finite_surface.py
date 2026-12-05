from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import unittest

from finite_surface import (Packing, crossing_walks, edge_syndromes, graph, iid_genie,
                            local_patterns, local_span, minimum_ambiguities,
                            sampled_paths, shortest_paths, is_shortest_path,
                            verify_witness, word_pair)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            bit = row.bit_length()
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    return len(pivots)


class GeometryTests(unittest.TestCase):
    def test_css_checks_and_rank(self):
        for d in (3, 5, 7, 9, 11, 13):
            masks = {}
            for axis in ('X', 'Z'):
                g = graph(d, axis)
                syndromes = edge_syndromes(g)
                checks = [sum(1 << i for i, s in enumerate(syndromes) if s & (1 << v))
                          for v in range(1, g.end)]
                self.assertTrue(all(check.bit_count() in (2, 4) for check in checks))
                self.assertEqual(rank(checks), len(checks))
                masks[axis] = checks
            self.assertEqual(sum(map(len, masks.values())), d*d-1)
            self.assertTrue(all((x & z).bit_count() % 2 == 0
                                for x in masks['X'] for z in masks['Z']))

    def test_walk_bound_and_segment_enumeration(self):
        g = graph(3, 'X')
        crosses = Counter()
        pairs = set()

        def visit(v, seen, sites, start):
            if start == 0 and v == g.end:
                crosses[len(sites)] += 1
            if 2 <= len(sites) <= 3:
                pairs.update(frozenset(pair) for pair in combinations(sites, 2))
            if sites and v in (0, g.end):
                return
            for w, i in g.adjacency[v]:
                if w not in seen:
                    visit(w, seen | {w}, sites + [i], start)

        for vertex in range(g.end+1):
            visit(vertex, {vertex}, [], vertex)
        walks = crossing_walks(g)
        self.assertTrue(all(walks[length] >= count for length, count in crosses.items()))
        self.assertEqual(walks[3], len(shortest_paths(g)))
        self.assertEqual(local_patterns(g, 2, 3), len(pairs))

    def test_shortest_path_sampling(self):
        g = graph(15, 'X')
        paths = sampled_paths(g, 120, 0)
        self.assertGreater(len(paths), 110)
        self.assertTrue(all(is_shortest_path(g, path) for path in paths))

    def test_short_span_by_exhaustion(self):
        for length in range(7, 16, 2):
            faults = (length+1)//2
            for k in (2, 3, 4):
                worst = max(min(positions[i+k-1] - positions[i] + 1
                                for i in range(faults-k+1))
                            for positions in combinations(range(length), faults))
                self.assertLessEqual(worst, local_span(length, k))


class ProbabilityTests(unittest.TestCase):
    def test_iid_orbit_bias(self):
        d = 3
        q = Fraction(1, 30)
        masses = (1 - 3*q, q, q, q)
        orbits = set(product(range(4), repeat=d))
        risk = Fraction()
        while orbits:
            a = orbits.pop()
            b = tuple(p ^ 1 for p in a)
            orbits.remove(b)
            branch_a = masses[a[0]] * masses[a[1]] * masses[a[2]]
            branch_b = masses[b[0]] * masses[b[1]] * masses[b[2]]
            risk += min(branch_a, branch_b)
        self.assertEqual(iid_genie(d, q), (1 - (1 - 2*risk)**d) / 2)

    def test_malignant_counts_against_smaller_codes(self):
        for d, count in ((3, 120), (5, 2464), (7, 45436)):
            graphs = {axis: graph(d, axis) for axis in ('X', 'Z')}
            paths = {axis: shortest_paths(g) for axis, g in graphs.items()}
            summary, _, _ = minimum_ambiguities(d, graphs, paths)
            self.assertEqual(summary['malignant_coefficient'], count)

    def test_packing_uses_alphabet_specific_budgets(self):
        pack = Packing(2)
        self.assertTrue(pack.add_full('X', (0, 1, 2, 3, 4)))
        self.assertFalse(pack.add_full('Z', (1, 2, 6, 7, 8)))
        self.assertTrue(pack.add_pair(*word_pair((0, 1, 2, 3, 4), 'X', 0, 0, 0b00011)))
        self.assertFalse(pack.add_pair(*word_pair((0, 1, 2, 3, 4), 'X', 0, 0, 0b00011)))

    def test_witness_rejects_repeated_edges_and_duplicate_budgets(self):
        graphs = {axis: graph(7, axis) for axis in ('X', 'Z')}
        path = shortest_paths(graphs['X'])[0]
        repeated_edge = path[:1] + path[:-1]
        pure_pair = ('X', path, 0, 0, 0b0000111)
        with self.assertRaisesRegex(ValueError, 'invalid full-allocation path'):
            verify_witness(7, 2, graphs, {'full': [('X', repeated_edge)], 'pairs': []})
        with self.assertRaisesRegex(ValueError, 'overlapping full-allocation budgets'):
            verify_witness(7, 2, graphs, {'full': [('X', path)]*2, 'pairs': []})
        with self.assertRaisesRegex(ValueError, 'overlaps a used budget'):
            verify_witness(7, 2, graphs, {'full': [('X', path)], 'pairs': [pure_pair]*2})


if __name__ == '__main__':
    unittest.main()
