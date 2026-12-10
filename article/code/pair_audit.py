"""Sample within-block site pairs and certify the scalar Pauli-fault audit.

Draw a CSV plan with zero-based columns shot,i,j, then append x_i,x_j (0 for I,
1 for any other Pauli) to each row. For i=j, report the same observation twice.
Coverage is over the randomized plan and independent executions from one
fault law. The pair draws must be independent of the faults. The distance
certificate is d >= delta * n for the chosen code.

For product-state experiments, pass --readout mismatch to both commands.
The plan adds prep_i,prep_j in {+/-1,+/-2,+/-3} for signed X,Y,Z eigenstates.
Average the other inputs to the independent maximally mixed state. Read in
the input axes and set x_i,x_j to 1 for a sign change, 0 otherwise.

    python -B pair_audit.py draw --qubits 100 --pairs 600 --shots 250000 > plan.csv
    python -B pair_audit.py score --qubits 100 --pairs 600 --p 1/100 --delta 1/5 --alpha 0.05 --plan plan.csv measurements.csv
    python -B -m unittest discover -s checks -p test_pair_audit.py

Use '-' as the measurements path to read standard input. The default sampler
uses system randomness. Supply --seed to replay draws in tests. The JSON bound is
an upward-rounded decimal string and the reported mean is an exact fraction.
"""

import argparse
from contextlib import ExitStack
import csv
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
import json
from pathlib import Path
from random import Random, SystemRandom
import sys


PLAN_COLUMNS = ("shot", "i", "j")
RESULT_COLUMNS = (*PLAN_COLUMNS, "x_i", "x_j")
PROBE_COLUMNS = (*PLAN_COLUMNS, "prep_i", "prep_j")
PROBE_RESULTS = (*PROBE_COLUMNS, "x_i", "x_j")


def block_size(qubits, pairs):
    if qubits < 1 or not 0 <= pairs <= qubits * (qubits - 1) // 2:
        raise ValueError("require qubits >= 1 and 0 <= pairs <= qubits*(qubits-1)/2")
    return 2 * pairs // qubits + 1


def draw(qubits, pairs, shots, seed=None, mismatch=False):
    """Yield a uniform first site and a uniform second site in its block."""
    size = block_size(qubits, pairs)
    if shots < 1:
        raise ValueError("shots must be positive")
    rng = SystemRandom() if seed is None else Random(seed)
    for shot in range(shots):
        i = rng.randrange(qubits)
        start = i // size * size
        j = rng.randrange(start, min(start + size, qubits))
        if mismatch:
            signs = (-3, -2, -1, 1, 2, 3)
            a = rng.choice(signs)
            yield shot, i, j, a, (a if i == j else rng.choice(signs))
        else:
            yield shot, i, j


def read_rows(stream, columns):
    reader = csv.DictReader(stream, strict=True)
    if reader.fieldnames:
        reader.fieldnames[0] = reader.fieldnames[0].lstrip("\ufeff")
    if reader.fieldnames is None or not set(columns).issubset(reader.fieldnames):
        raise ValueError(f"CSV must contain {', '.join(columns)}")
    if len(set(reader.fieldnames)) != len(reader.fieldnames):
        raise ValueError("CSV column names must be unique")
    for row in reader:
        try:
            if None in row or any(value is None for value in row.values()):
                raise ValueError
            yield tuple(int(row[column]) for column in columns)
        except (TypeError, ValueError) as error:
            raise ValueError(f"CSV line {reader.line_num} has missing or invalid fields") from error


def count_faults(qubits, pairs, records, plan=None, mismatch=False):
    """Group 0/1/2 positive bits. In probe mode separate a repeated-site flip."""
    size = block_size(qubits, pairs)
    plan = iter(plan) if plan is not None else None
    counts = [0] * (4 if mismatch else 3)
    for expected, observed in enumerate(records):
        if mismatch:
            shot, i, j, a, b, x_i, x_j = observed
            if abs(a) not in (1, 2, 3) or abs(b) not in (1, 2, 3) or (i == j and a != b):
                raise ValueError(f"invalid probe setting for shot {expected}")
        else:
            shot, i, j, x_i, x_j = observed
        if (shot != expected or not (0 <= i < qubits and 0 <= j < qubits)
                or i // size != j // size or x_i not in (0, 1) or x_j not in (0, 1)
                or (i == j and x_i != x_j)):
            raise ValueError(f"invalid observation for shot {expected}")
        if plan is not None and next(plan, None) != tuple(observed[:-2]):
            raise ValueError(f"observation disagrees with the plan for shot {expected}")
        counts[3 if mismatch and i == j and x_i else x_i + x_j] += 1
    if plan is not None and next(plan, None) is not None:
        raise ValueError("measurement CSV ends before the plan")
    if sum(counts) == 0:
        raise ValueError("at least one measurement is required")
    return tuple(counts)


def scalar_mean(counts, p):
    """Exact mean for Pauli letters (three bins) or sign mismatches (four bins)."""
    p = Fraction(p)
    if len(counts) not in (3, 4) or min(counts) < 0 or sum(counts) < 1 or not 0 <= p <= 1:
        raise ValueError("invalid counts or probability")
    if len(counts) == 4:
        clean, mixed, both, repeat = counts
        a = Fraction(3, 2)
        return (clean*p*p - mixed*p*(a-p) + both*(a-p)**2
                + repeat*(p*p + a*(1-2*p))) / sum(counts)
    clean, mixed, faulty = counts
    return (clean * p**2 - mixed * p * (1 - p) + faulty * (1 - p)**2) / sum(counts)


def upper_bound(counts, p, delta, alpha):
    """Return an exact rational conservative evaluation of the Hoeffding bound."""
    p, delta, alpha = map(Fraction, (p, delta, alpha))
    if not 0 < delta <= 1 or not 0 <= p < delta / 2 or not 0 < alpha < 1:
        raise ValueError("require 0 < delta <= 1, 0 <= p < delta/2 and 0 < alpha < 1")
    mean = scalar_mean(counts, p)
    with localcontext() as ctx:
        ctx.prec = 50
        ctx.rounding = ROUND_CEILING
        inverse_alpha = Decimal(alpha.denominator) / Decimal(alpha.numerator)
        # Decimal ln and sqrt use correct rounding. Step upward to enclose them.
        log_upper = inverse_alpha.ln().next_plus()
        # log(1+x) <= x also works when alpha is too close to 1 to resolve 1/alpha.
        excess = Decimal(alpha.denominator - alpha.numerator) / Decimal(alpha.numerator)
        log_upper = min(log_upper, excess)
        radius_upper = (log_upper / (2 * sum(counts))).sqrt().next_plus()
    width = Fraction(3, 2) * (Fraction(3, 2) - p) if len(counts) == 4 else 1
    bound = (mean + width * Fraction(radius_upper)) / (delta / 2 - p)**2
    return min(Fraction(1), max(Fraction(0), bound))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    sampler = commands.add_parser("draw", help="write a randomized pair plan to standard output")
    scorer = commands.add_parser("score", help="stream a measurements CSV and report a confidence bound")
    for command in (sampler, scorer):
        command.add_argument("--qubits", type=int, required=True)
        command.add_argument("--pairs", type=int, required=True)
        command.add_argument("--readout", choices=("letters", "mismatch"), default="letters")
    sampler.add_argument("--shots", type=int, required=True)
    sampler.add_argument("--seed", type=int)
    scorer.add_argument("measurements", help="measurement CSV path or '-' for standard input")
    scorer.add_argument("--plan", type=Path, help="validate the measured sites against an earlier draw")
    scorer.add_argument("--p", type=Fraction, required=True)
    scorer.add_argument("--delta", type=Fraction, required=True)
    scorer.add_argument("--alpha", type=Fraction, default=Fraction(1, 20))
    args = parser.parse_args()

    try:
        size = block_size(args.qubits, args.pairs)
        mismatch = args.readout == "mismatch"
        plan_cols = PROBE_COLUMNS if mismatch else PLAN_COLUMNS
        result_cols = PROBE_RESULTS if mismatch else RESULT_COLUMNS
        if args.command == "draw":
            if args.shots < 1:
                raise ValueError("shots must be positive")
            writer = csv.writer(sys.stdout, lineterminator="\n")
            writer.writerow(plan_cols)
            writer.writerows(draw(args.qubits, args.pairs, args.shots, args.seed, mismatch))
            return
        with ExitStack() as stack:
            stream = sys.stdin if args.measurements == "-" else stack.enter_context(
                Path(args.measurements).open(encoding="utf-8-sig", newline=""))
            plan = None if args.plan is None else read_rows(stack.enter_context(
                args.plan.open(encoding="utf-8-sig", newline="")), plan_cols)
            counts = count_faults(args.qubits, args.pairs, read_rows(stream, result_cols), plan, mismatch)
        bound = upper_bound(counts, args.p, args.delta, args.alpha)
        with localcontext() as ctx:
            ctx.prec = 16
            ctx.rounding = ROUND_CEILING
            display_bound = str(Decimal(bound.numerator) / Decimal(bound.denominator))
        key = "mismatch_counts" if mismatch else "fault_counts"
        print(json.dumps({"shots": sum(counts), "block_size": size, key: counts,
                          "mean": str(scalar_mean(counts, args.p)), "upper_bound": display_bound,
                          "alpha": str(args.alpha)}, indent=2))
    except (ValueError, csv.Error, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
