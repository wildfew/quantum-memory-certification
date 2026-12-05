"""Plan or score the pooled two-port audit in Sec. VII of the manuscript.

Use trusted operations at each probe. A CSV row identifies the two original
operation indices, the ordered wires of those operations, and binary masks.
Mask bit 0 addresses the first wire, and bit 1 the second. Mask 3 requests
their parity. 'X' sector measures Z, 'Z' sector measures X. Supply independently
randomized input signs in the chosen bases and fresh mixed omitted inputs.
"""
from argparse import ArgumentParser
import csv
from fractions import Fraction as F
import json
from random import SystemRandom
import sys

from bb_pair_audit import (
    GROSS, TWO_GROSS, PooledHookSampler, circuit, cp_upper, hook_witness,
    upper_float, verify_ideal_schedule
)


def block_bound(code, cycles, shots, mismatches, alpha=0.05):
    if cycles < 1 or type(shots) is not int or type(mismatches) is not int:
        raise ValueError("Expected a positive duration and integer counts")
    if shots <= 0 or not 0 <= mismatches <= shots or not 0 < alpha < 1:
        raise ValueError("Invalid observations or confidence level")
    sampler = PooledHookSampler(code, cycles)
    # The first-draw normalizer uses ordered pairs of doubled mask weights.
    multiplier = F(sampler.sector_prefix[-1], 8 * hook_witness(code.data_distance))
    # If even the empirical proportion makes the bound vacuous, avoid
    # evaluating the rare-count tail at an unnecessarily large count.
    if multiplier * F(mismatches, shots) >= 1 and alpha <= .5:
        return 1.0
    endpoint = cp_upper(mismatches, shots, alpha)
    return min(1.0, upper_float(multiplier * F.from_float(endpoint)))


def plan(code, cycles, shots, rng):
    if cycles < 1 or shots < 1:
        raise ValueError("Cycles and shots must be positive")
    verify_ideal_schedule(code)
    ops = circuit(code, cycles)
    sampler = PooledHookSampler(code, cycles)
    for shot in range(shots):
        sector, pairs = sampler.sample(rng)
        row = [shot, sector]
        for i, mask in pairs:
            op = ops[i]
            row += [i,op.kind," ".join(str(q) for q in op.q),mask]
        yield row


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("plan","score"))
    ap.add_argument("--qubits", type=int, choices=(144, 288), required=True)
    ap.add_argument("--cycles", type=int, required=True)
    ap.add_argument("--shots", type=int, required=True)
    ap.add_argument("--double-clicks", type=int)
    ap.add_argument("--alpha", type=float, default=0.05)
    a = ap.parse_args()
    code = GROSS if a.qubits == 144 else TWO_GROSS
    if a.shots < 1 or a.cycles < 1:
        ap.error("Shots and cycles must be positive")
    if a.action == "plan":
        if a.double_clicks is not None:
            ap.error("Supply counts only when scoring a plan")
        out = csv.writer(sys.stdout,lineterminator="\n")
        out.writerow(["shot","sector","i","gate_i","wires_i","mask_i",
                      "j","gate_j","wires_j","mask_j"])
        out.writerows(plan(code, a.cycles, a.shots, SystemRandom()))
    else:
        if a.double_clicks is None or not 0 <= a.double_clicks <= a.shots:
            ap.error("Provide the number of double clicks between 0 and --shots")
        if not 0 < a.alpha <= .5:
            ap.error("Use 0 < alpha <= 0.5")
        bound = block_bound(code, a.cycles, a.shots, a.double_clicks, a.alpha)
        print(json.dumps(dict(n=a.qubits, noisy_cycles=a.cycles, shots=a.shots,
                              double_clicks=a.double_clicks, alpha=a.alpha,
                              block_infidelity_upper=bound),indent=2))


if __name__ == "__main__":
    main()
