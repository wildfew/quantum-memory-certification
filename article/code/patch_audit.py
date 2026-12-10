"""Finite-distance transverse-row audit for the single-interval rotated patch.

Run `python patch_audit.py example` for a hypothetical zero-alarm example, or
`python patch_audit.py counts --distance 13 --order 2 --runs 1000000 --alarms 0`.
"""

from argparse import ArgumentParser
from collections.abc import Callable, Sequence, Set
from math import exp, log, log1p
from random import Random
import json


Site = tuple[int, int]
RISK_CEILING = 3 / 4


def _check_patch(distance: int, order: int) -> None:
    if type(distance) is not int or distance < 3 or distance % 2 == 0:
        raise ValueError("distance must be an odd integer of at least 3")
    if type(order) is not int or order not in (1, 2):
        raise ValueError("order must be 1 or 2")


def _check_runs(runs: int) -> None:
    if type(runs) is not int or runs < 1:
        raise ValueError("runs must be a positive integer")


def row_alarm(
    distance: int,
    order: int,
    sector: str,
    correction: Set[Site],
    read_letter: Callable[[int, int], str],
    rng: Random,
    *,
    rows: Sequence[int] | None = None,
) -> bool:
    """Sample one site per transverse row and test the sector residual bits.

    The caller draws `sector` uniformly from X and Z on each run, before any
    letters are read. `correction` is the support of a fixed syndrome-consistent
    correction in that sector. Both the correction and any custom `rows` must
    be fixed functions of the observed syndrome and sector. The default uses
    the first `order` transverse rows. Row indices are zero-based physical rows
    for X-error correction and zero-based physical columns for Z-error correction.

    `read_letter(row, col)` measures the physical Pauli letter at that site on
    this same run and returns I, X, Y, or Z. `rng` supplies independent uniform
    site choices and is independent of the noise. The test stops on the first
    agreeing bit, reading at most `order` letters. It needs no logical label.
    """
    _check_patch(distance, order)
    if sector not in ("X", "Z"):
        raise ValueError("sector must be X or Z")
    if not isinstance(correction, Set) or any(
        not isinstance(site, tuple) or len(site) != 2
        or any(type(coordinate) is not int or not 0 <= coordinate < distance
               for coordinate in site)
        for site in correction
    ):
        raise ValueError("correction must be a set of zero-based (row, col) sites")
    selected = tuple(range(order) if rows is None else rows)
    if (len(selected) != order
        or any(type(row) is not int or not 0 <= row < distance for row in selected)
        or len(set(selected)) != order):
        raise ValueError("select exactly order distinct transverse rows in the patch")

    for transverse_row in selected:
        position = rng.randrange(distance)
        if sector == "X":
            site = (transverse_row, position)
        else:
            site = (position, transverse_row)
        letter = read_letter(*site)
        if letter not in ("I", "X", "Y", "Z"):
            raise ValueError("read_letter must return I, X, Y, or Z")
        if (letter in (sector, "Y")) == (site in correction):
            return False
    return True


def upper_limit(distance: int, order: int, runs: int, alarms: int, alpha: float = 0.05) -> float:
    """Return the paper's one-sided upper limit for optimal block infidelity.

    The inputs count independent repetitions of the same randomized row test
    on i.i.d. Pauli words from any fixed law. Each run uses a uniform sector.
    """
    _check_patch(distance, order)
    _check_runs(runs)
    if type(alarms) is not int or not 0 <= alarms <= runs:
        raise ValueError("alarms must be an integer between 0 and runs")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be strictly between 0 and 1")
    # Since e_*(P) <= A_j * theta_P, apply the binomial alarm bound with A_j=2d^j.
    alarm_upper = 2 * (alarms * log(2) - log(alpha)) / runs
    return min(RISK_CEILING, 2 * distance**order * alarm_upper)


def column_lower_bound(distance: int, order: int, runs: int, alpha: float = 0.05) -> float:
    """Return the hidden-column lower bound on the reference quantile R_j.

    This is the sampling lower bound. It applies even when probe locations are
    adaptive and may be strengthened by the population ambiguity term J_j.
    """
    _check_patch(distance, order)
    _check_runs(runs)
    if not 0 < alpha <= 1 / 4:
        raise ValueError("the column lower bound requires 0 < alpha <= 1/4")
    return min(1 / 2, -distance * log(alpha) / (4 * order * runs))


def column_miss_lower_bound(distance: int, order: int, runs: int, eta: float) -> float:
    """Bound below the probability that all added columns miss the queries.

    A run gets an independent uniform logical column with probability `eta`.
    The event counts a run with no added column as a miss. It uses the reference
    query locations, conditional on the reference words and the auditor's coins.
    """
    _check_patch(distance, order)
    _check_runs(runs)
    if not 0 <= eta <= 1 / 2:
        raise ValueError("eta must be between 0 and 1/2")
    return exp(runs * log1p(-eta * order / distance))


def example() -> dict[str, int | float | str]:
    """Work the hypothetical d=13, j=2, million-run, zero-alarm example."""
    distance, order, runs, alarms, alpha = 13, 2, 1_000_000, 0, 0.05
    limit = upper_limit(distance, order, runs, alarms, alpha)
    eta = column_lower_bound(distance, order, runs, alpha)
    amplification = 2 * distance**order
    return {
        "scenario": "hypothetical zero alarms",
        "distance": distance,
        "order": order,
        "runs": runs,
        "alarms": alarms,
        "alpha": alpha,
        "row_amplification": amplification,
        "infidelity_upper_limit": limit,
        "row_zero_alarm_probability_upper_at_risk_limit": exp(
            runs * log1p(-limit / amplification)
        ),
        "reference_quantile_column_lower_bound": eta,
        "column_miss_probability_lower_bound": column_miss_lower_bound(distance, order, runs, eta),
    }


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    counts = subparsers.add_parser("counts", help="evaluate observed alarm counts")
    counts.add_argument("--distance", type=int, required=True)
    counts.add_argument("--order", type=int, choices=(1, 2), required=True)
    counts.add_argument("--runs", type=int, required=True)
    counts.add_argument("--alarms", type=int, required=True)
    counts.add_argument("--alpha", type=float, default=0.05)
    subparsers.add_parser("example", help="work the hypothetical zero-alarm example")
    args = parser.parse_args()
    if args.command == "example":
        result = example()
    else:
        try:
            limit = upper_limit(args.distance, args.order, args.runs, args.alarms, args.alpha)
        except ValueError as error:
            counts.error(str(error))
        result = {
            "distance": args.distance,
            "order": args.order,
            "runs": args.runs,
            "alarms": args.alarms,
            "alpha": args.alpha,
            "infidelity_upper_limit": limit,
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
