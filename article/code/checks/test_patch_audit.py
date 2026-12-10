"""Exact sampling and binomial checks for the finite-distance patch audit."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, log, prod
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pairs.pair_stabilizers import rotated_checks, xor_checks
from patch_audit import column_lower_bound, column_miss_lower_bound, example, row_alarm, upper_limit


class PrescribedPositions:
    def __init__(self, positions):
        self.positions = iter(positions)

    def randrange(self, distance):
        position = next(self.positions)
        assert 0 <= position < distance
        return position


class PatchAuditTests(unittest.TestCase):
    def test_binomial_coverage_and_reference_quantile(self):
        grid = [Fraction(0), Fraction(1, 512), Fraction(1, 40), Fraction(1, 15),
                Fraction(1, 3), Fraction(1)]
        for runs, theta in product((1, 7, 31, 128, 256), grid):
            masses = [comb(runs, h) * theta**h * (1 - theta)**(runs - h)
                      for h in range(runs + 1)]
            for distance, order, alpha in product((3, 13), (1, 2),
                                                  (Fraction(1, 4), Fraction(1, 20), Fraction(1, 100))):
                with self.subTest(distance=distance, order=order, runs=runs, theta=theta, alpha=alpha):
                    amplification = 2 * distance**order
                    risk = min(Fraction(3, 4), amplification * theta)
                    reference_bound = min(3 / 4, 2 * amplification * (theta - 2 * log(alpha) / runs))
                    limits = [upper_limit(distance, order, runs, h, alpha) for h in range(runs + 1)]
                    uncovered = sum(mass for mass, limit in zip(masses, limits) if limit < risk)
                    above_reference_bound = sum(mass for mass, limit in zip(masses, limits)
                                                if limit > reference_bound)
                    self.assertLessEqual(uncovered, alpha)
                    self.assertLessEqual(above_reference_bound, alpha)

    def test_distance_three_geometry_and_exact_row_probabilities(self):
        distance = 3
        sites = tuple(product(range(distance), repeat=2))
        site_bit = {site: 1 << i for i, site in enumerate(sites)}
        words = range(1 << len(sites))
        checks = rotated_checks(distance)
        for sector, opposite in (("X", "Z"), ("Z", "X")):
            axis = 0 if sector == "X" else 1
            rows = [sum(bit for site, bit in site_bit.items() if site[axis] == row)
                    for row in range(distance)]
            possible_syndromes = [tuple((word & check).bit_count() % 2 for check in checks[opposite])
                                  for word in words]
            corrections = {}
            for word in sorted(words, key=lambda word: (word.bit_count(), word)):
                corrections.setdefault(possible_syndromes[word], word)
            stabilizers = {xor_checks(checks[sector], i) for i in range(1 << len(checks[sector]))}

            for word in words:
                correction = corrections[possible_syndromes[word]]
                residual = word ^ correction
                row_weights = [(residual & row).bit_count() for row in rows]
                failure = residual not in stabilizers
                self.assertEqual([n % 2 for n in row_weights], [int(failure)] * distance)
                support = {site for site, bit in site_bit.items() if bit & correction}

                def read_letter(row, col):
                    return sector if word & site_bit[row, col] else "I"

                for order in (1, 2):
                    for selected in combinations(range(distance), order):
                        count = sum(row_alarm(distance, order, sector, support, read_letter,
                                              PrescribedPositions(positions), rows=selected)
                                    for positions in product(range(distance), repeat=order))
                        self.assertEqual(count, prod(row_weights[row] for row in selected))
                        if failure:
                            self.assertGreaterEqual(count, 1)

        # A single-sector straight logical attains 1/(2 * 3^j) on a uniformly chosen sector.
        for order in (1, 2):
            outcomes = [row_alarm(distance, order, sector, set(),
                                  lambda row, col: "X" if col == 1 else "I",
                                  PrescribedPositions(positions))
                        for sector in ("X", "Z")
                        for positions in product(range(distance), repeat=order)]
            self.assertEqual(Fraction(sum(outcomes), len(outcomes)), Fraction(1, 2 * distance**order))

    def test_sector_bits_correction_and_early_stop(self):
        reads = []

        def read_letter(row, col):
            reads.append((row, col))
            return "Y"

        self.assertTrue(row_alarm(3, 2, "X", set(), read_letter,
                                  PrescribedPositions((2, 1)), rows=(0, 2)))
        self.assertEqual(reads, [(0, 2), (2, 1)])
        reads.clear()
        self.assertFalse(row_alarm(3, 2, "Z", {(2, 0)}, read_letter,
                                   PrescribedPositions((2,)), rows=(0, 2)))
        self.assertEqual(reads, [(2, 0)])

    def test_worked_example_and_column_coupling(self):
        worked = example()
        self.assertEqual(worked["row_amplification"], 338)
        self.assertAlmostEqual(worked["infidelity_upper_limit"], 676 * log(20) / 1_000_000)
        self.assertLessEqual(worked["row_zero_alarm_probability_upper_at_risk_limit"], 0.05**2)
        self.assertAlmostEqual(worked["reference_quantile_column_lower_bound"],
                               13 * log(20) / 8_000_000)
        for distance, order, runs, alpha in product((3, 13), (1, 2), (1, 10, 1_000_000),
                                                    (0.25, 0.05, 0.005)):
            eta = column_lower_bound(distance, order, runs, alpha)
            miss = column_miss_lower_bound(distance, order, runs, eta)
            self.assertGreaterEqual(miss, alpha**0.5)
            self.assertGreater(miss * (1 - alpha), alpha)
        self.assertAlmostEqual(column_miss_lower_bound(3, 2, 3, 0.25), float(Fraction(5, 6)**3))

    def test_bad_inputs(self):
        for inputs in ((4, 2, 100, 0), (3, 0, 100, 0), (3, 2, 0, 0), (3, 2, 100, 101)):
            with self.assertRaises(ValueError):
                upper_limit(*inputs)
        with self.assertRaises(ValueError):
            column_lower_bound(3, 2, 1, 0.5)
        with self.assertRaises(ValueError):
            row_alarm(3, 2, "X", set(), lambda row, col: "I", PrescribedPositions(()), rows=(0, 0))


if __name__ == "__main__":
    unittest.main()
