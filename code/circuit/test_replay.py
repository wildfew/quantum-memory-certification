import json
import random
import unittest
from pathlib import Path
from unittest.mock import Mock, call, patch

from scipy.stats import binom

import bb_pair_audit as bb
from replay import Decoder


OPPOSITE = {"X": "Z", "Z": "X"}


def forward_replay(code, operations, sector, projections):
    """Track all injected faults chronologically, with explicit check readings."""
    flips = set()
    readings = [0] * code.half
    detectors = 0
    for index, op in enumerate(operations):
        port_mask = projections.get(index, 0)
        if op.kind == "reset":
            flips.discard(op.q[0])
        elif op.kind == "cnot":
            source, destination = op.q if sector == "X" else op.q[::-1]
            if source in flips:
                flips.symmetric_difference_update((destination,))
        elif op.kind == "measure":
            if op.sector == OPPOSITE[sector]:
                check = op.index % code.half
                current = int(op.q[0] in flips) ^ port_mask
                detectors |= (readings[check] ^ current) << op.index
                readings[check] = current
            continue
        flips.symmetric_difference_update(wire for bit, wire in enumerate(op.q) if port_mask & (1 << bit))
    data = sum(1 << wire for wire in flips if wire < 2 * code.half)
    final_reading = sum(bit << i for i, bit in enumerate(readings))
    return detectors, data, final_reading


def syndrome(word, checks):
    return sum(((word & row).bit_count() % 2) << i for i, row in enumerate(checks))


def kernel_basis(checks, width):
    """Gauss–Jordan elimination on parity equations, with low pivots first."""
    rows = list(checks)
    pivots = []
    for column in range(width):
        bit = 1 << column
        rank = len(pivots)
        pivot_row = next((i for i in range(rank, len(rows)) if rows[i] & bit), None)
        if pivot_row is None:
            continue
        rows[rank], rows[pivot_row] = rows[pivot_row], rows[rank]
        for i, row in enumerate(rows):
            if i != rank and row & bit:
                rows[i] ^= rows[rank]
        pivots.append(column)
    for column in set(range(width)).difference(pivots):
        yield (1 << column) | sum(1 << pivot for i, pivot in enumerate(pivots) if rows[i] & (1 << column))


class ReplayTests(unittest.TestCase):
    def test_geometric_skip_sampler_replays_selected_ports(self):
        code, sector, p = bb.GROSS, "X", 0.001
        operations = bb.circuit(code, 1)
        ports_by_kind = {}
        for index, op in enumerate(operations):
            if op.noisy and (op.kind in ("cnot", "idle") or op.sector == OPPOSITE[sector]):
                ports_by_kind.setdefault(op.kind, []).append(index)

        rates = {"cnot": 4 / 5, "idle": 2 / 3, "measure": 1, "reset": 1}
        uniform_draws = []
        projections = {}
        for kind, indices in ports_by_kind.items():
            rate = p * rates[kind]
            # Skip zero fault-free ports, then one, then the rest of the group.
            uniform_draws.extend(1 - (1 - rate) ** (count + 0.5) for count in (0, 1, len(indices)))
            for index in (indices[0], indices[2]):
                projections[index] = (1 << len(operations[index].q)) - 1

        rng = Mock()
        rng.random.side_effect = uniform_draws
        rng.choice.side_effect = lambda sequence: sequence[-1]
        expected_record, expected_data, _ = forward_replay(code, operations, sector, projections)
        self.assertEqual(Decoder(code, 1, sector).draw(p, rng), (expected_record, expected_data))
        self.assertEqual(rng.random.call_count, len(uniform_draws))
        self.assertEqual(rng.choice.call_count, len(projections))

    def test_sampler_probability_endpoints(self):
        code, sector = bb.GROSS, "Z"
        decoder = Decoder(code, 1, sector)
        rng = Mock()
        self.assertEqual(decoder.draw(0, rng), (0, 0))
        self.assertFalse(rng.mock_calls)
        for p in (-0.01, 1.01, float("nan")):
            with self.assertRaises(ValueError):
                decoder.draw(p, rng)

        # At p=1 reset/readout masks are certain. Zero uniforms also force each
        # available CNOT and idle to be selected, exercising every port.
        rng.random.return_value = 0
        rng.choice.side_effect = lambda sequence: sequence[0]
        operations = bb.circuit(code, 1)
        projections = {
            index: 1
            for index, op in enumerate(operations)
            if op.noisy and (op.kind in ("cnot", "idle") or op.sector == OPPOSITE[sector])
        }
        expected_record, expected_data, _ = forward_replay(code, operations, sector, projections)
        self.assertEqual(decoder.draw(1, rng), (expected_record, expected_data))
        self.assertEqual(rng.choice.call_count, len(projections))

    def test_sparse_observation_against_forward_replay(self):
        rng = random.Random(2941)
        for code in (bb.GROSS, bb.TWO_GROSS):
            operations = bb.circuit(code, 2)
            for sector in "XZ":
                with self.subTest(qubits=2 * code.half, sector=sector):
                    decoder = Decoder(code, 2, sector)
                    eligible = [
                        i for i, op in enumerate(operations)
                        if op.noisy and (op.kind in ("cnot", "idle") or op.sector == OPPOSITE[sector])
                    ]
                    self.assertEqual(set(decoder.lookup), set(eligible))
                    selected = [
                        next(j for j in eligible if operations[j].kind == kind)
                        for kind in ("reset", "measure", "idle", "cnot")
                    ]
                    selected += [eligible[-1], *rng.sample(eligible, 12)]
                    cases = [{}]
                    for index in selected:
                        cases.extend({index: mask} for mask in range(1, 1 << len(operations[index].q)))
                    for size in (2, 5, 21):
                        cases.append({
                            index: rng.randrange(1, 1 << len(operations[index].q))
                            for index in rng.sample(eligible, size)
                        })
                    for projections in cases:
                        record, data, _ = forward_replay(code, operations, sector, projections)
                        # observe must assemble both arguments before scoring the pair.
                        with patch.object(decoder, "failed", return_value=True) as failed:
                            self.assertTrue(decoder.observe(projections))
                            failed.assert_called_once_with(record, data)
                    idle = next(j for j in eligible if operations[j].kind == "idle")
                    for mask in (0, 2):
                        with self.assertRaises(ValueError):
                            decoder.observe({idle: mask})

    def test_record_based_corrections_match_the_final_syndrome(self):
        rng = random.Random(2854)
        for code in (bb.GROSS, bb.TWO_GROSS):
            operations = bb.circuit(code, 2)
            for sector in "XZ":
                checks = bb.check_rows(code, OPPOSITE[sector])
                full = Decoder(code, 2, sector)
                terminal = Decoder(code, 2, sector, terminal=True)
                for fault_count in (0, 1, 3, 7, 20, 65):
                    with self.subTest(qubits=2 * code.half, sector=sector, faults=fault_count):
                        projections = {
                            index: rng.randrange(1, 1 << len(operations[index].q))
                            for index in rng.sample(list(full.lookup), fault_count)
                        }
                        record, data, final_reading = forward_replay(code, operations, sector, projections)
                        self.assertEqual(syndrome(data, checks), final_reading)
                        for decoder, supplied_record in ((full, record), (terminal, final_reading)):
                            correction = decoder.decode(supplied_record)
                            self.assertEqual(syndrome(correction, checks), final_reading)
                            with patch.object(decoder, "decode", return_value=correction) as decode:
                                decoder.failed(record, data)
                                decode.assert_called_once_with(supplied_record)

    def test_invisible_logical_and_stabilizer_are_scored_differently(self):
        code = bb.GROSS
        operations = bb.circuit(code, 2)
        n = 2 * code.half
        checks = {sector: bb.check_rows(code, sector) for sector in "XZ"}
        kernels = {sector: list(kernel_basis(checks[OPPOSITE[sector]], n)) for sector in "XZ"}
        # An anticommuting partner proves that each representative is outside its stabilizer group.
        x, z = next((x, z) for x in kernels["X"] for z in kernels["Z"] if (x & z).bit_count() % 2)
        last_idle = {op.q[0]: i for i, op in enumerate(operations) if op.kind == "idle" and op.noisy}
        for sector, logical in (("X", x), ("Z", z)):
            stabilizer = checks[sector][0]
            opposite_checks = checks[OPPOSITE[sector]]
            self.assertEqual(syndrome(logical, opposite_checks), 0)
            # All final data idles take place after the final noisy cycle's CNOTs.
            def projections(word):
                return {last_idle[wire]: 1 for wire in range(n) if word & (1 << wire)}

            logical_faults = projections(logical)
            stabilizer_faults = projections(stabilizer)
            self.assertEqual(forward_replay(code, operations, sector, logical_faults), (0, logical, 0))
            self.assertEqual(forward_replay(code, operations, sector, stabilizer_faults), (0, stabilizer, 0))
            for terminal in (False, True):
                with self.subTest(sector=sector, terminal=terminal):
                    decoder = Decoder(code, 2, sector, terminal=terminal)
                    with patch.object(decoder, "decode", wraps=decoder.decode) as decode:
                        self.assertFalse(decoder.observe({}))
                        self.assertFalse(decoder.observe(stabilizer_faults))
                        self.assertTrue(decoder.observe(logical_faults))
                        self.assertEqual(decode.call_args_list, [call(0), call(0), call(0)])

    def test_released_counts_and_exact_confidence_endpoints(self):
        rows = json.loads(Path(__file__).with_name("replay_results.json").read_text(encoding="utf8"))
        self.assertCountEqual([(row["n"], row["cycles"]) for row in rows],
                              [(144, 1), (144, 2), (144, 12), (288, 1), (288, 2), (288, 18)])
        for row in rows:
            with self.subTest(qubits=row["n"], cycles=row["cycles"]):
                trials = row["shots"]
                self.assertGreater(trials, 0)
                self.assertIn(row["X_shots"], range(trials + 1))
                neither, full_only, terminal_only, both = row["neither_fullOnly_terminalOnly_both"]
                self.assertGreaterEqual(min(neither, full_only, terminal_only, both), 0)
                self.assertEqual(neither + full_only + terminal_only + both, trials)
                for method, count in (("full", full_only + both), ("terminal", terminal_only + both)):
                    result = row[method]
                    self.assertEqual(result["misses"], count)
                    for key, alpha in (("upper95", 0.05), ("upper_joint", 0.05 / 12)):
                        endpoint = result[key]
                        self.assertGreater(endpoint, 0)
                        self.assertLessEqual(endpoint, 1)
                        probability = binom.cdf(count, trials, endpoint / 2)
                        if endpoint == 1:
                            self.assertGreaterEqual(probability, alpha)
                        else:
                            self.assertLessEqual(probability, alpha + 1e-10)
                            self.assertAlmostEqual(probability, alpha, places=7)


if __name__ == "__main__":
    unittest.main()
