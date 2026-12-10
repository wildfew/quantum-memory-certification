"""Exact finite checks of the signed two-check construction for one probe."""

from fractions import Fraction
from itertools import combinations, product
from math import prod
from random import Random
from unittest import TestCase, main


def pauli(kind, indices):
    mask = sum(1 << i for i in indices)
    return (mask, 0) if kind == "X" else (0, mask)


def plus(*words):
    x, z = 0, 0
    for u, v in words:
        x, z = x ^ u, z ^ v
    return x, z


def sign(first, second):
    x, z = first
    u, v = second
    return (-1) ** (((x & v).bit_count() + (z & u).bit_count()) % 2)


def support(word):
    return word[0] | word[1]


def signed_stabilizer_character(witness, first, second):
    a, b = sign(witness, first), sign(witness, second)
    return Fraction(1 + a + b - a * b, 2)


def span(generators):
    out = [(0, 0)]
    for g in generators:
        out += [plus(w, g) for w in out]
    return out


class Patch:
    def __init__(self, width):
        self.width = width
        self.n = width ** 2
        self.families = {"X": [], "Z": []}

        def add(kind, sites):
            self.families[kind].append(pauli(kind, (self.index(x, y) for x, y in sites)))

        for y in range(width - 1):
            for x in range(width - 1):
                add("X" if (x + y) % 2 == 0 else "Z",
                    ((x, y), (x + 1, y), (x, y + 1), (x + 1, y + 1)))
        for i in range(width - 1):
            if i % 2:
                add("X", ((i, 0), (i + 1, 0)))
                add("Z", ((width - 1, i), (width - 1, i + 1)))
            else:
                add("X", ((i, width - 1), (i + 1, width - 1)))
                add("Z", ((0, i), (0, i + 1)))
        self.checks = self.families["X"] + self.families["Z"]

    def index(self, x, y):
        return x + self.width * y

    def line(self, kind, lane):
        if kind == "X":
            return tuple(self.index(lane, y) for y in range(self.width))
        return tuple(self.index(x, lane) for x in range(self.width))

    def layers(self, kind):
        result = {}
        for lane in range(1, self.width - 1):
            for site in self.line(kind, lane):
                incident = tuple(w for w in self.families[kind] if support(w) & (1 << site))
                assert len(incident) == 2
                first, second = incident
                assert support(first) & support(second) == (1 << site)
                result[site] = incident
        return result


def correction_factor(patch, witness, kind, selection_probability):
    layers = patch.layers(kind)
    eta = selection_probability / (patch.width - 2)
    factors = {
        site: (1 - eta * signed_stabilizer_character(witness, *pair)) / (1 - eta)
        for site, pair in layers.items()
    }
    value = (1 - selection_probability) * prod(factors.values())
    for lane in range(1, patch.width - 1):
        selected = patch.line(kind, lane)
        value += eta * sign(witness, pauli(kind, selected)) * prod(
            factor for site, factor in factors.items() if site not in selected
        )
    return value


class OneProbe(TestCase):
    def test_private_layer_domination(self):
        # Include the extremal support sizes (4, 4) meeting at just one site,
        # and the geometry with one boundary weight-two check.
        cases = ((Fraction(1, 64), Fraction(1, 2)), (Fraction(127, 128), None))
        for theta, eta in cases:
            r_identity, r_pauli = (1 + 3 * theta) / 4, (1 - theta) / 4
            ratio = r_identity / r_pauli
            if eta is None:
                eta = 1 / (1 + 2 * ratio ** 4)
            shifts = (1 / ratio, ratio, Fraction(1))
            for weight_a, weight_b in ((4, 4), (4, 2)):
                for state in product(range(3), repeat=weight_a + weight_b - 1):
                    on_a = prod(shifts[s] for s in state[:weight_a])
                    on_b = shifts[state[0]] * prod(shifts[s] for s in state[weight_a:])
                    on_both = prod(shifts[s] for s in state[1:])
                    signed_ratio = (1 + on_a + on_b - on_both) / 2
                    self.assertGreaterEqual((1 - eta * signed_ratio) / (1 - eta), 0)

    def test_geometry_and_observation_law(self):
        rng = Random(1894)
        for width in (3, 5):
            patch = Patch(width)
            self.assertEqual(len(patch.checks), patch.n - 1)
            for first, second in product(patch.checks, repeat=2):
                self.assertEqual(sign(first, second), 1)
            counts = [0] * patch.n
            for kind in ("X", "Z"):
                for first, second in patch.layers(kind).values():
                    touched = support(first) | support(second)
                    for site in range(patch.n):
                        counts[site] += bool(touched & (1 << site))
                for lane in range(width):
                    logical = pauli(kind, patch.line(kind, lane))
                    self.assertTrue(all(sign(logical, check) == 1 for check in patch.checks))
            self.assertLessEqual(max(counts), 16)

            if width == 3:
                syndrome_witnesses = span(patch.checks)
                self.assertEqual(len(set(syndrome_witnesses)), 1 << len(patch.checks))
            else:
                syndrome_witnesses = [
                    plus(*(check for check in patch.checks if rng.getrandbits(1))) for _ in range(16)
                ]
            # Condition on syndrome and add one arbitrary faithful Pauli
            # letter character. The exact ratio of Fourier transforms is one.
            for syndrome, site, probe in product(syndrome_witnesses, range(patch.n), ("X", "Z", "Y")):
                at_site = pauli(probe, (site,)) if probe != "Y" else (1 << site, 1 << site)
                witness = plus(syndrome, at_site)
                for kind in ("X", "Z"):
                    self.assertEqual(correction_factor(patch, witness, kind, Fraction(1, 2)), 1)

            logical_x = pauli("X", patch.line("X", 1))
            logical_z = pauli("Z", patch.line("Z", 1))
            for syndrome, logical in product(syndrome_witnesses, span((logical_x, logical_z))):
                witness = plus(syndrome, logical)
                corrections = prod(correction_factor(patch, witness, kind, Fraction(1, 2)) for kind in ("X", "Z"))
                self.assertEqual(corrections, int(logical == (0, 0)))

    def test_bulk_fault_requires_four_edges_without_nearby_syndrome(self):
        patch = Patch(7)
        for kind in ("X", "Z"):
            other = "Z" if kind == "X" else "X"
            checks = patch.families[other]
            incidence = tuple(
                {i for i, check in enumerate(checks) if support(check) & (1 << site)}
                for site in range(patch.n)
            )
            simple_edges = [tuple(sorted(nodes)) for nodes in incidence if len(nodes) == 2]
            self.assertEqual(len(simple_edges), len(set(simple_edges)))
            adjacent = [set() for _ in checks]
            for first, second in simple_edges:
                adjacent[first].add(second)
                adjacent[second].add(first)
            color = {}
            for root in range(len(checks)):
                if root in color:
                    continue
                color[root] = 0
                pending = [root]
                while pending:
                    current = pending.pop()
                    for neighbor in adjacent[current]:
                        if neighbor in color:
                            self.assertNotEqual(color[current], color[neighbor])
                        else:
                            color[neighbor] = 1 - color[current]
                            pending.append(neighbor)
            near = {}
            for site in patch.line(other, patch.width // 2):
                nodes = set(incidence[site])
                for _ in range(2):
                    nodes = nodes | set().union(*(inc for inc in incidence if nodes & inc))
                near[site] = nodes
            for size in range(1, 4):
                for faults in combinations(range(patch.n), size):
                    syndrome = set()
                    for site in faults:
                        syndrome.symmetric_difference_update(incidence[site])
                    for site in faults:
                        if site in near:
                            self.assertTrue(syndrome & near[site])


if __name__ == "__main__":
    main(verbosity=2)

