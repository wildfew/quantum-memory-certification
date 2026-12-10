"""Finite exact-arithmetic checks of the slot moment construction."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod
from unittest import TestCase, main


def supports(n, max_size=None):
    if max_size is None:
        max_size = n
    for size in range(max_size + 1):
        yield from combinations(range(n), size)


def independent_law(n, rate):
    return {
        word: prod(rate if bit else 1 - rate for bit in word)
        for word in product((0, 1), repeat=n)
    }


def density_law(n, rate, coefficients):
    law = independent_law(n, rate)
    for word in law:
        density = 1 + sum(
            value * prod((word[i] - rate) / (1 - rate) for i in support)
            for support, value in coefficients.items()
        )
        assert density >= 0
        law[word] *= density
    assert sum(law.values()) == 1
    return law


def centered_mass(law, rate, retained, support):
    mass = defaultdict(Fraction)
    for word, probability in law.items():
        key = tuple(word[i] for i in retained)
        mass[key] += probability * prod((word[i] - rate) / rate for i in support)
    return dict(mass)


def norm(mass):
    return sum(map(abs, mass.values()))


def moment(law, rate, support):
    return centered_mass(law, rate, (), support)[()]


def budget(law, rate, retained, scale):
    count = len(next(iter(law)))
    free = tuple(i for i in range(count) if i not in retained)
    return sum(
        scale ** len(s) * norm(centered_mass(law, rate, retained, tuple(free[i] for i in s)))
        for s in supports(len(free))
    )


def tile_assignments(tile_laws):
    for draw in product(*(law.items() for law in tile_laws)):
        words, weights = zip(*draw)
        yield words, prod(weights)


def augmented_marginal(or_bits, rho):
    unset = tuple(i for i, bit in enumerate(or_bits) if not bit)
    for coins, probability in independent_law(len(unset), rho).items():
        word = list(or_bits)
        for i, bit in zip(unset, coins):
            word[i] = bit
        yield tuple(word), probability


class PinnedMoments(TestCase):
    def setUp(self):
        self.a = Fraction(1, 11)
        self.b = Fraction(2, 7)
        self.rho = 1 - (1 - self.b) / (1 - self.a) ** 2
        self.domains = ((0, 1, 2, 3), (2, 3, 4, 5), (0, 1), (4, 5))
        self.incidence = tuple(
            tuple((tile, domain.index(slot)) for tile, domain in enumerate(self.domains) if slot in domain)
            for slot in range(6)
        )
        # Tiles 0 and 1 share both slots of one vertex. The two other tiles
        # represent independent fillers and have product law.
        common_bit = {(0,) * 4: 1 - self.a, (1,) * 4: self.a}
        paired_bits = {
            (first, first, second, second): probability
            for (first, second), probability in independent_law(2, self.a).items()
        }
        filler = independent_law(2, self.a)
        self.tile_laws = (common_bit, paired_bits, filler, filler)
        self.raw = tuple(tile_assignments(self.tile_laws))
        self.glued = self.build_glued_law()

    def build_glued_law(self):
        law = defaultdict(Fraction)
        for raw, probability in self.raw:
            before_augmentation = tuple(int(any(raw[t][j] for t, j in inc)) for inc in self.incidence)
            for output, augmentation in augmented_marginal(before_augmentation, self.rho):
                law[output] += probability * augmentation
        return dict(law)

    def test_pointwise_telescope(self):
        a, b = Fraction(1, 11), Fraction(1, 2)
        for count in range(1, 6):
            rho = 1 - (1 - b) / (1 - a) ** count
            for raw in product((0, 1), repeat=count):
                lhs = (1 - rho) / b * ((1 - a) ** count - prod(1 - bit for bit in raw))
                rhs = (1 - rho) * a / b * sum(
                    (1 - a) ** (count - index - 1) * (bit - a) / a
                    * prod(1 - earlier for earlier in raw[:index])
                    for index, bit in enumerate(raw)
                )
                self.assertEqual(lhs, rhs)

    def test_retained_mass_and_factorization(self):
        for retained, support in (
            ((), (0, 2, 3)),
            ((0, 4), (1, 2, 3, 5)),
            ((2, 3), (0, 4, 5)),
            ((0, 1, 4, 5), (2, 3)),
            ((0, 2, 5), ()),
        ):
            with self.subTest(retained=retained, support=support):
                reconstructed = defaultdict(Fraction)
                for charge in product(*(range(len(self.incidence[slot])) for slot in support)):
                    summed = defaultdict(Fraction)
                    tile_pins = [set() for _ in self.domains]
                    tile_centers = [set() for _ in self.domains]
                    for slot in retained:
                        for tile, local_slot in self.incidence[slot]:
                            tile_pins[tile].add(local_slot)
                    for slot, index in zip(support, charge):
                        tile, local_slot = self.incidence[slot][index]
                        tile_centers[tile].add(local_slot)
                        for earlier_tile, earlier_slot in self.incidence[slot][:index]:
                            tile_pins[earlier_tile].add(earlier_slot)
                    for raw, probability in self.raw:
                        signed = probability
                        for slot, index in zip(support, charge):
                            inc = self.incidence[slot]
                            tile, local_slot = inc[index]
                            signed *= (
                                (1 - self.rho) / self.b * (1 - self.a) ** (len(inc) - index - 1)
                                * (raw[tile][local_slot] - self.a)
                                * prod(1 - raw[t][j] for t, j in inc[:index])
                            )
                        raw_pins = tuple(
                            int(any(raw[t][j] for t, j in self.incidence[slot])) for slot in retained
                        )
                        for output, augmentation in augmented_marginal(raw_pins, self.rho):
                            summed[output] += signed * augmentation
                    factor_bound = prod(
                        norm(centered_mass(law, self.a, sorted(pins), sorted(centered)))
                        for law, pins, centered in zip(self.tile_laws, tile_pins, tile_centers)
                    )
                    self.assertLessEqual(norm(summed), factor_bound)
                    for output, value in summed.items():
                        reconstructed[output] += value
                self.assertEqual(reconstructed, centered_mass(self.glued, self.b, retained, support))

    def test_actual_slot_compensation(self):
        n = 6
        v = Fraction(1, 32)
        x = Fraction(1, 8)
        moment_map = {s: moment(self.glued, self.b, s) for s in supports(n, 3) if s}
        self.assertTrue(all(value == 0 for s, value in moment_map.items() if len(s) == 1))
        same_vertex_pair = (2, 3)
        self.assertNotEqual(moment_map[same_vertex_pair], 0)
        # Two disjoint windows are selected together when the first of two
        # colors is drawn. Coefficients are scaled for the omitted color.
        m = 101
        coefficients = {s: -2 * value / (m - 1) for s, value in moment_map.items() if value}
        self.assertLessEqual(sum(map(abs, coefficients.values())), 1)
        window = density_law(n, self.b, coefficients)
        for local_support, target in moment_map.items():
            self.assertEqual(moment(window, self.b, local_support), -2 * target / (m - 1))
        for retained in ((), (2,), (2, 3), (0, 2, 4), tuple(range(n))):
            self.assertLessEqual(budget(window, self.b, retained, v * x), 1 + x)

        def two_window_moment(global_support):
            parts = tuple(tuple(i - n * group for i in global_support if i // n == group) for group in (0, 1))
            good = prod(Fraction(1) if not s else moment_map[s] for s in parts)
            repair = prod(Fraction(1) if not s else coefficients.get(s, Fraction(0)) for s in parts) / 2
            return Fraction(good, m) + Fraction(m - 1, m) * repair

        for global_support in supports(2 * n, 3):
            if global_support:
                self.assertEqual(two_window_moment(global_support), 0)
        self.assertNotEqual(two_window_moment((2, 3, n + 2, n + 3)), 0)


if __name__ == "__main__":
    main(verbosity=2)

