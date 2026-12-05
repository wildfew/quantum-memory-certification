"""Compute the exact key cost for the universal BB port model of Sec. VI C.

All Pauli directions on each noisy quantum occurrence are allowed. Preparation
and measurement are trusted operations separated from the adjacent one-wire
noise ports. Perfect closing cycles have no additional noise ports.
"""
from bb_pair_audit import (
    GROSS, TWO_GROSS, circuit, check_rows, propagated_slots,
    verify_ideal_schedule
)
import json
from pathlib import Path
import argparse


def rank(columns):
    """Sparse integer elimination, using each highest set bit as a pivot."""
    pivots = {}
    for col in columns:
        while col:
            j = col.bit_length() - 1
            if j not in pivots:
                pivots[j] = col
                break
            col ^= pivots[j]
    return len(pivots)


def ranks(code, cycles):
    if cycles < 1:
        raise ValueError("A noisy cycle is required")
    verify_ideal_schedule(code)
    n = 2*code.half
    ops = circuit(code,cycles)
    b = sum(len(op.q) for op in ops if op.noisy)
    assert b == 16*n*cycles
    record_rank = joint_rank = 0
    ell = n
    for sector in ("X","Z"):
        rows = check_rows(code,sector)
        m = rank(rows)
        ell -= m
        slots = propagated_slots(code, cycles, sector)
        # Binary sector columns for each one-wire projection. A two-wire
        # slot contributes two columns. Its third nonzero outcome is their sum.
        columns = [(det << n) ^ word
                   for slot in slots
                   for det,word in zip(slot.outcome_detectors[:2],slot.data[:2])]
        record_rank += rank(col >> n for col in columns)
        # Append the terminal stabilizers, then quotient out their span.
        # The terminal syndrome is already present in the detector record.
        joint_rank += rank([*rows,*columns]) - m
    assert ell==12
    assert record_rank == n * cycles + n//2 + n - ell
    assert joint_rank == record_rank + 2 * ell
    return dict(data_qubits=n, noisy_cycles=cycles, wire_occurrences=b,
                full_twirl_bits=2*b, record_rank=record_rank, joint_rank=joint_rank,
                minimum_bits=2*b-joint_rank)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    result=[ranks(c,t) for c in [GROSS,TWO_GROSS] for t in [2,c.noisy_cycles]]
    if args.verify:
        assert result == json.loads(Path(__file__).with_name("rank_cost.json").read_text())
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
