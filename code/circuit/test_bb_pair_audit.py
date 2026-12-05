from fractions import Fraction
from itertools import product
import math
import random
import unittest

from scipy.stats import binom

from bb_pair_audit import (
    BBCode,
    GROSS,
    HookPairSampler,
    PooledHookSampler,
    TWO_GROSS,
    circuit,
    binomial_cdf_bound,
    complete_pair_counts,
    cp_upper,
    hook_character_weights,
    hook_pair_design,
    hook_witness,
    pair_counts,
    pair_witness,
    propagated_slots,
    support,
    verify_ideal_schedule,
    verify_propagation,
)


def forward_injection(code, ops, sector, injection, outcome):
    """Independent chronological propagation of a single-component fault."""
    measured = {"X": "Z", "Z": "X"}[sector]
    frame = [0] * (4 * code.half)
    record = 0
    old = [0] * code.half
    for i, op in enumerate(ops):
        wire = op.q[0]
        if op.kind == "reset":
            frame[wire] = 0
        elif op.kind == "cnot":
            control, target = op.q
            if sector == "X":
                frame[target] ^= frame[control]
            else:
                frame[control] ^= frame[target]
        elif op.kind == "measure" and op.sector == measured:
            check = op.index % code.half
            reading = frame[wire] ^ int(i == injection)
            record |= (reading ^ old[check]) << op.index
            old[check] = reading
        if i == injection and op.kind != "measure":
            for bit in support(outcome):
                frame[op.q[bit]] ^= 1
    data = sum(bit << k for k, bit in enumerate(frame[:2 * code.half]))
    return (record, data)


class AuditTests(unittest.TestCase):
    def test_binomial_inversion(self):
        for n in [25, 1000, 10**9]:
            for k in [0, 1, 6, 20]:
                p = cp_upper(k, n, 0.025)
                self.assertLessEqual(Fraction(binomial_cdf_bound(k, n, p, upper=True)), Fraction(1, 40))
                self.assertAlmostEqual(float(binom.cdf(k, n, p)), 0.025, places=8)
            self.assertEqual(cp_upper(n, n, 0.025), 1)

    def test_audit_thresholds(self):
        self.assertEqual([pair_witness(d, "all") for d in [4, 6, 10, 16]], [1, 3, 10, 28])
        self.assertEqual([pair_witness(d, "4") for d in [4, 6, 10, 16]], [1, 2, 3, 4])
        self.assertEqual([hook_witness(d) for d in [12, 18]], [9, 27])
        for weights in product(range(4), repeat=4):
            pair_weight = sum(a * b for i, a in enumerate(weights) for b in weights[i + 1:])
            for distance in (12, 18):
                if sum(weights) >= distance // 2:
                    self.assertGreaterEqual(pair_weight, hook_witness(distance))

    def test_characters(self):
        for weights in product(range(4), repeat=3):
            if max(weights) * 2 > sum(weights):
                with self.assertRaises(ValueError):
                    hook_character_weights(weights)
                continue
            chars = hook_character_weights(weights)
            for outcome, weight in enumerate(weights, 1):
                self.assertEqual(sum(q for u, q in enumerate(chars, 1) if (u & outcome).bit_count() % 2), weight)

    def test_reverse_propagation_against_forward_injection(self):
        rng = random.Random(42)
        for code in (GROSS, TWO_GROSS):
            self.assertTrue(verify_ideal_schedule(code))
            ops = circuit(code, 2)
            for sector in ("X", "Z"):
                measured = {"X": "Z", "Z": "X"}[sector]
                eligible = [
                    i for i, op in enumerate(ops)
                    if op.noisy and (op.kind in ("idle", "cnot") or op.sector == measured)
                ]
                slots = propagated_slots(code, 2, sector)
                self.assertEqual(len(slots), 2 * 9 * 2 * code.half)
                picks = set(rng.sample(range(len(slots)), 24))
                picks |= {0, len(slots) - 1, len(slots) - code.half}
                for j in picks:
                    slot = slots[j]
                    expected = tuple(zip(slot.outcome_detectors, slot.data))
                    computed = tuple(
                        forward_injection(code, ops, sector, eligible[j], outcome)
                        for outcome in range(1, 1 << len(ops[eligible[j]].q))
                    )
                    self.assertEqual(expected, computed)
                checks = verify_propagation(code, slots, sector)
                self.assertEqual(checks["logical_qubits"], 12)
                self.assertEqual(checks["verified_distance_lower_bound"], math.ceil(code.data_distance / 3))
                hook_design = hook_pair_design(code, slots, sector)
                self.assertTrue(Fraction(hook_design["iid_weight_product_coefficient"]) > 0)
                sampler = HookPairSampler(code, slots, sector)
                self.assertEqual(Fraction(sampler.first_prefix[-1], 8), Fraction(hook_design["total_pair_sampling_weight"]))
                for _ in range(20):
                    (i, u), (j, v) = sampler.sample(rng)
                    self.assertLess(i, j)
                    self.assertIn(u, range(1, 1 << len(ops[i].q)))
                    self.assertIn(v, range(1, 1 << len(ops[j].q)))

    def test_orbit_pair_count(self):
        code = BBCode(6, 6, (3, 1, 2), (3, 1, 2), 6, 1, 6)
        slots = propagated_slots(code, 1, "Z")
        visible = [slot for slot in slots if slot.detectors]
        directed = [set() for _ in visible]
        for j, a in enumerate(visible):
            for i, b in enumerate(visible[:j]):
                if a.detectors & b.detectors:
                    directed[i].add(j)
                    directed[j].add(i)
        brute_pairs = sum(len(d) for d in directed) // 2
        orbit_counts = pair_counts(slots, code.half, (1, 2, 3, 4))
        self.assertEqual(brute_pairs, orbit_counts["1"]["pairs"])
        self.assertLessEqual(orbit_counts["3"]["pairs"], orbit_counts["4"]["pairs"])
        self.assertLessEqual(orbit_counts["4"]["pairs"], complete_pair_counts(slots)["pairs"])

    def test_pooled_sampling(self):
        sampler = PooledHookSampler(GROSS, 2)
        self.assertEqual(sampler.sector_prefix, [0, 8 * 5015376, 16 * 5015376])
        rng = random.Random(95)
        shots = [sampler.sample(rng) for _ in range(12)]
        self.assertEqual({sector for sector, _ in shots}, {"X", "Z"})
        for _, ((i, _), (j, _)) in shots:
            self.assertLess(i, j)


if __name__ == "__main__":
    unittest.main()
