"""Exact mask and scalar-audit checks on finite examples."""

from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import reduce
from io import StringIO
from itertools import combinations, product
from operator import xor
import unittest

from pair_audit import RESULT_COLUMNS, block_size, count_faults, draw, read_rows, scalar_mean, upper_bound


def pauli(text):
    return sum("IXZY".index(letter) << (2 * i) for i, letter in enumerate(text))


def anticommutes(a, b):
    return ((a & (b >> 1) & 0b0101010101).bit_count() +
            ((a >> 1) & b & 0b0101010101).bit_count()) % 2


def project(law, stabilizers, sites, logicals=()):
    masses = defaultdict(Fraction)
    for word, mass in enumerate(law):
        syndrome = tuple(anticommutes(word, g) for g in stabilizers)
        letters = tuple((word >> (2 * i)) & 3 for i in sites)
        label = tuple(anticommutes(word, logical) for logical in logicals)
        masses[syndrome, letters, label] += mass
    return masses


class PairAuditTest(unittest.TestCase):
    def test_six_state_effect_including_coherences(self):
        # Sum of the six transposed-input x wrong-sign projectors equals
        # 2(I - |Phi><Phi|). All entries in this unscaled check are dyadic.
        axes = (((0, 1), (1, 0)), ((0, -1j), (1j, 0)), ((1, 0), (0, -1)))
        for i, j, k, l in product(range(2), repeat=4):
            entry = sum(((i == k) + s*a[k][i]) * ((j == l) - s*a[j][l]) / 4
                        for a in axes for s in (-1, 1))
            self.assertEqual(entry, 2 * (i == k and j == l) - (i == j and k == l))

    def test_product_score_and_range(self):
        for p in (Fraction(0), Fraction(1, 100), Fraction(1, 3), Fraction(499, 1000)):
            scores = [scalar_mean(tuple(int(i == j) for i in range(4)), p) for j in range(4)]
            self.assertEqual(max(scores)-min(scores), Fraction(3, 2)*(Fraction(3, 2)-p))
            for x, y in product((0, 1), repeat=2):
                mean = sum(scores[(a < 2*x) + (b < 2*y)] for a, b in product(range(3), repeat=2)) / 9
                self.assertEqual(mean, (x-p)*(y-p))
            self.assertEqual((scores[0]+2*scores[3])/3, (1-p)**2)
        self.assertGreater(upper_bound((10**7, 0, 0, 0), 0, 1, Fraction(1, 20)),
                           upper_bound((10**7, 0, 0), 0, 1, Fraction(1, 20)))

    def test_product_plan_and_cli(self):
        import subprocess
        import sys
        from pathlib import Path
        import json
        from tempfile import TemporaryDirectory
        script = str(Path(__file__).resolve().parents[1] / "pair_audit.py")
        args = ["--readout", "mismatch", "--qubits", "10", "--pairs", "18"]
        records = [(0, 0, 0, 1, 1, 1, 1), (1, 0, 1, -3, 2, 1, 1)]
        self.assertEqual(count_faults(10, 18, records, mismatch=True), (0, 0, 1, 1))
        with self.assertRaises(ValueError):
            count_faults(10, 18, [(0, 0, 0, 1, -1, 1, 1)], mismatch=True)
        with self.assertRaises(ValueError):
            count_faults(10, 18, records, [(0, 0, 0, -1, -1)], mismatch=True)
        with TemporaryDirectory() as tmp:
            plan = Path(tmp) / "plan.csv"
            cmd = [sys.executable, "-S", "-B", script]
            data = subprocess.check_output(cmd+["draw", *args, "--shots", "500", "--seed", "42"], text=True)
            plan.write_text(data, encoding="utf8")
            observed = "\n".join(line + (",x_i,x_j" if i == 0 else ",0,0")
                                 for i, line in enumerate(data.splitlines()))
            out = subprocess.check_output(cmd+["score", *args, "--plan", str(plan), "--p", "1/100",
                                                "--delta", "1/2", "-"], text=True, input=observed)
            self.assertEqual(json.loads(out)["mean"], "1/10000")
            self.assertEqual(json.loads(out)["mismatch_counts"], [500, 0, 0, 0])

    def test_five_qubit_mask_joint_constraints(self):
        generators = tuple(map(pauli, ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ")))
        logicals = tuple(map(pauli, ("XXXXX", "ZZZZZ")))
        stab = tuple(reduce(xor, (g for g, bit in zip(generators, bits) if bit), 0)
                     for bits in product((0, 1), repeat=4))
        logical_group = (0, *logicals, xor(*logicals))
        self.assertEqual(len(set(stab)), 16)
        self.assertTrue(all(not anticommutes(g, l) for g in generators for l in (*generators, *logicals)))
        self.assertEqual(anticommutes(*logicals), 1)
        weight = lambda word: sum(bool(word & (3 << (2 * i))) for i in range(5))
        self.assertEqual(min(weight(s ^ l) for s in stab for l in logical_group[1:]), 3)

        a = Fraction(1, 2**16)
        reference = tuple(Fraction(9**(5 - weight(word)), 12**5) for word in range(4**5))
        background = reference
        for g in generators:
            background = tuple(((1 - a / 2) * mass - a / 2 * background[word ^ g]) / (1 - a)
                               for word, mass in enumerate(background))
        self.assertGreater(min(background), 0)
        unshifted = background
        for g in generators:
            unshifted = tuple((1 - a / 2) * mass + a / 2 * unshifted[word ^ g]
                              for word, mass in enumerate(unshifted))
        self.assertEqual(unshifted, reference)

        all_active = tuple(sum(background[word ^ s] for s in stab) / len(stab) for word in range(4**5))
        depolarized = tuple(sum(all_active[word ^ l] for l in logical_group) / len(logical_group)
                            for word in range(4**5))
        altered = tuple(q + a**4 * (shifted - active) for q, shifted, active in
                        zip(reference, depolarized, all_active))
        self.assertEqual(sum(altered), 1)
        self.assertGreater(min(altered), 0)

        for size in (0, 1, 2):
            for sites in combinations(range(5), size):
                base = project(reference, generators, sites)
                self.assertEqual(project(altered, generators, sites), base)
                active = project(all_active, generators, sites)
                self.assertEqual(project(depolarized, generators, sites), active)
                full = project(depolarized, generators, sites, logicals)
                touching = sum(any(g & (3 << (2 * i)) for i in sites) for g in generators)
                for (syndrome, letters, _), mass in active.items():
                    self.assertLessEqual(a**touching * mass, base[syndrome, letters, ()])
                    for label in product((0, 1), repeat=2):
                        self.assertEqual(full[syndrome, letters, label], mass / 4)

    def test_exact_scalar_mean_on_uneven_blocks(self):
        n, p, blocks = 5, Fraction(1, 8), (range(3), range(3, 5))
        self.assertEqual(block_size(n, 5), 3)
        iid_mean = Fraction(0)
        for bits in product((0, 1), repeat=n):
            faults = sum(bits)
            direct = sum((bits[i] - p) * (bits[j] - p) / (n * len(block))
                         for block in blocks for i in block for j in block)
            grouped = sum(Fraction(len(block), n) * (Fraction(sum(bits[i] for i in block), len(block)) - p)**2
                          for block in blocks)
            self.assertEqual(direct, grouped)
            self.assertGreaterEqual(grouped, (Fraction(faults, n) - p)**2)
            iid_mean += direct * p**faults * (1 - p)**(n - faults)
        self.assertEqual(iid_mean, p * (1 - p) * Fraction(len(blocks), n))

    def test_stream_and_pair_plan(self):
        plan = list(draw(5, 5, 100, seed=7))
        self.assertEqual(plan, list(draw(5, 5, 100, seed=7)))
        self.assertTrue(any(i == j for _, i, j in plan))
        self.assertTrue(any(i != j for _, i, j in plan))
        text = "\ufeffshot,i,j,x_i,x_j\n0,0,2,0,1\n1,3,3,1,1\n2,4,3,0,0\n"
        records = list(read_rows(StringIO(text), RESULT_COLUMNS))
        self.assertEqual(count_faults(5, 5, iter(records), (row[:3] for row in records)), (1, 1, 1))
        with self.assertRaises(ValueError):
            count_faults(5, 5, records[:-1], (row[:3] for row in records))
        with self.assertRaises(ValueError):
            count_faults(5, 5, ((0, 3, 3, 0, 1),))
        with self.assertRaises(ValueError):
            count_faults(5, 5, ((0, 2, 3, 0, 0),))
        with self.assertRaises(ValueError):
            count_faults(5, 5, records, ((0, 0, 1),))
        for n in range(1, 12):
            for budget in range(n * (n - 1) // 2 + 1):
                s = block_size(n, budget)
                sizes = [min(s, n - start) for start in range(0, n, s)]
                self.assertLessEqual(sum(length * (length - 1) // 2 for length in sizes), budget)

    def test_conservative_upper_bound(self):
        counts = (999999999, 1, 0)
        p, delta, alpha = Fraction(1, 100), Fraction(1, 5), Fraction(1, 20)
        mean = scalar_mean(counts, p)
        self.assertEqual(mean, Fraction(9999999, 10**11))
        with localcontext() as ctx:
            ctx.prec = 100
            decimal = lambda number: Decimal(number.numerator) / Decimal(number.denominator)
            exact = (decimal(mean) + (decimal(1 / alpha).ln() / (2 * sum(counts))).sqrt()) / decimal((delta / 2 - p)**2)
            bound = decimal(upper_bound(counts, p, delta, alpha))
            self.assertLessEqual(exact, bound)
            self.assertLess(bound - exact, Decimal("1e-48"))
        self.assertEqual(upper_bound((0, 10**9, 0), p, delta, alpha), 0)
        self.assertEqual(upper_bound((0, 0, 1), p, delta, alpha), 1)
        close_to_one = Fraction(10**120 - 1, 10**120)
        self.assertTrue(0 < upper_bound((1, 0, 0), 0, 1, close_to_one) < Fraction(1, 10**58))
        with self.assertRaises(ValueError):
            upper_bound((1, 1, 1), delta / 2, delta, alpha)


if __name__ == "__main__":
    unittest.main()
