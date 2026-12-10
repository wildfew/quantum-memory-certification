"""Score all paired outcomes, check independent replays, and select the prespecified tradeoff."""

import argparse
import hashlib
import json
import math
import platform
import statistics
from pathlib import Path

import numpy as np
import pymatching
import scipy
import stim
from data import inputs, observations
from partial import BASES, CASES, COUNTS, FAMILIES, configuration, subsets
from scipy.optimize import brentq
from scipy.special import rel_entr

FULL_SHA = {
    "X": "01836e831712357d83ab7b6c900c3d34bbc8b1081dea256245ee6a37e60370fd",
    "Z": "570809ce67c7682d785dc22908ac090876176eba106154c8061fe9da83edf797",
}


def output(path, n):
    bits = np.fromfile(path, np.uint8).reshape(n, 3)
    probable, vote, count = bits.T
    if probable.max() > 1 or count.max() > 51 or not np.array_equal(vote, count >= 26):
        raise ValueError(f"Invalid output or vote count in {path}")
    if np.any(((count == 51) & (probable != 1)) | ((count == 0) & (probable != 0))):
        raise ValueError(f"Unanimous vote disagrees with likelihood output in {path}")
    return bits


def duration(file):
    ns = list(map(int, file.read_text().split()))
    if len(ns) != 53 or min(ns) <= 0:
        raise ValueError(f"Incomplete timing for {file}")
    return sum(ns) * 1e-9


def upper_bound(k, n, alpha):
    phat = k / n
    target = -math.log(alpha) / n

    def equation(u):
        return rel_entr(phat, u) + rel_entr(1 - phat, 1 - u) - target

    if k == n:
        return 1.0
    return brentq(equation, phat, math.nextafter(1.0, 0.0), xtol=2e-14)


def lookup(result, case, metric):
    return [result["bases"][b]["cases"][case][metric] for b in BASES]


def choose(result):
    candidates = {}
    for c in CASES:
        accuracy = lookup(result, c, "error_percent")
        upper = lookup(result, c, "simultaneous_upper_percent")
        speeds = lookup(result, c, "median_time_saved_percent")
        candidates[c] = {
            "worse_error_percent": max(accuracy),
            "worse_upper_percent": max(upper),
            "common_time_saved_percent": min(speeds),
            "mean_time_saved_percent": sum(speeds) / 2,
        }

    def best(group, limit, conf=False):
        eligible = [
            c
            for c in group
            if candidates[c]["worse_upper_percent" if conf else "worse_error_percent"]
            <= limit
        ]
        if not eligible:
            return None
        return max(
            eligible,
            key=lambda c: (candidates[c]["common_time_saved_percent"], -CASES.index(c)),
        )

    winner = best(CASES, 6.5)
    by_rate = {}
    for rate in COUNTS:
        group = [f"{name}{rate}" for name in FAMILIES]
        qualified = best(group, 6.5)
        lowest = min(
            group,
            key=lambda c: (
                candidates[c]["worse_error_percent"],
                -candidates[c]["common_time_saved_percent"],
            ),
        )
        by_rate[str(rate)] = {
            "fastest_meeting_near_six": qualified,
            "lowest_worse_error": lowest,
        }
    target = winner
    if target in (None, "full"):
        target = min(
            CASES[1:],
            key=lambda c: (
                candidates[c]["worse_error_percent"],
                -candidates[c]["common_time_saved_percent"],
            ),
        )
    by_basis = {}
    for b in BASES:
        cases = result["bases"][b]["cases"]
        eligible = [c for c in CASES if cases[c]["error_percent"] <= 6.5]
        by_basis[b] = (
            max(eligible, key=lambda c: cases[c]["median_time_saved_percent"])
            if eligible
            else None
        )
    return {
        "candidates": candidates,
        "at_most_6_5": winner,
        "at_most_6_0": best(CASES, 6.0),
        "best_single_basis_at_most_6_5": by_basis,
        "sensitivity": {str(t): best(CASES, t) for t in (6.0, 6.25, 6.5, 6.75, 7.0)},
        "at_most_6_5_using_simultaneous_upper": best(CASES, 6.5, True),
        "by_rate": by_rate,
        "confirmation_arm": target,
    }


def score(results, accuracy_only=False, require_confirmation=False):
    data = inputs()
    result = {
        "protocol": "design.json",
        "observations_per_basis": 25000,
        "source_doi": "10.5281/zenodo.13273331",
        "independent_upper_assumption": "Independent records with the tested five preparations equally weighted; simultaneous one-sided 95% Chernoff bounds over 26 decoder/basis error means.",
        "packages": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "stim": stim.__version__,
            "pymatching": pymatching.__version__,
        },
        "bases": {},
    }
    for b in BASES:
        cfg = configuration(b)
        truth = observations(data, cfg, "truth")
        google = observations(data, cfg, "harmony")
        folder = results / "accuracy" / b
        assert (
            hashlib.sha256((folder / "full.b8").read_bytes()).hexdigest() == FULL_SHA[b]
        )
        full = output(folder / "full.b8", len(truth))
        reference_wrong = full[:, 0] != truth
        masks = json.loads((results / "masks" / (b + ".json")).read_text())["cases"]
        row = {
            "archive_google_errors": int(np.count_nonzero(google != truth)),
            "cases": {},
        }
        subs = subsets(b)
        for c in CASES:
            estimates = output(folder / (c + ".b8"), len(truth))
            wrong = estimates[:, 0] != truth
            k = int(wrong.sum())
            worse = int(np.count_nonzero(wrong & ~reference_wrong))
            better = int(np.count_nonzero(reference_wrong & ~wrong))
            assert worse - better == k - int(reference_wrong.sum())
            r = {
                "N": len(truth),
                "errors": k,
                "error_percent": 100 * k / len(truth),
                "simultaneous_upper_percent": 100
                * upper_bound(k, len(truth), 0.05 / (2 * len(CASES))),
                "errors_per_preparation": wrong.reshape(5, 5000).sum(1).tolist(),
                "new_errors_vs_full": worse,
                "corrected_errors_vs_full": better,
                "different_decisions_vs_full": worse + better,
                "majority_vote_errors": int((estimates[:, 1] != truth).sum()),
                "visible_detectors": masks[c]["visible"],
                "removed_detectors": len(masks[c]["removed"]),
                "output_sha256": hashlib.sha256(estimates.tobytes()).hexdigest(),
            }
            path = results / "independent" / (b + "-" + c + ".json")
            if path.exists():
                ind = json.loads(path.read_text())
                ids = np.asarray(ind["rows_one_based"]) - 25001
                if np.any((ids < 0) | (ids >= 25000)):
                    raise ValueError("Unexpected reference row")
                np.testing.assert_array_equal(
                    estimates[ids], ind["likelihood_vote_count"]
                )
                r["independent_python_spot_checks"] = len(ids)
            if not accuracy_only:
                timed = []
                for i in range(3):
                    period = f"pass{i}"
                    dest = results / "timing" / period / b
                    same = output(dest / (c + ".b8"), 1000)
                    np.testing.assert_array_equal(same, estimates[subs[period]])
                    base = duration(dest / "full.ns")
                    alt = duration(dest / (c + ".ns"))
                    timed.append(
                        {
                            "pass": period,
                            "full_seconds": base,
                            "case_seconds": alt,
                            "time_saved_percent": 100 * (1 - alt / base),
                        }
                    )
                r["timing_on_1000_shots"] = timed
                r["median_time_saved_percent"] = statistics.median(
                    t["time_saved_percent"] for t in timed
                )
                r["timing_range_percent"] = [
                    min(t["time_saved_percent"] for t in timed),
                    max(t["time_saved_percent"] for t in timed),
                ]
            row["cases"][c] = r
        result["bases"][b] = row
    if accuracy_only:
        return result
    result["selection"] = choose(result)
    candidate = result["selection"]["confirmation_arm"]
    if require_confirmation:
        result["confirmation"] = {}
        for b in BASES:
            folder = results / "timing" / "confirm" / b
            secs = {}
            for case in ["full", candidate]:
                vals = output(folder / (case + ".b8"), 5000)
                all_bits = output(results / "accuracy" / b / (case + ".b8"), 25000)
                np.testing.assert_array_equal(vals, all_bits[subsets(b)["confirm"]])
                secs[case] = duration(folder / (case + ".ns"))
            result["confirmation"][b] = {
                "candidate": candidate,
                "full_seconds": secs["full"],
                "case_seconds": secs[candidate],
                "time_saved_percent": 100 * (1 - secs[candidate] / secs["full"]),
                "throughput_ratio": secs["full"] / secs[candidate],
            }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--accuracy-only", action="store_true")
    parser.add_argument("--require-confirmation", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    r = score(args.results, args.accuracy_only, args.require_confirmation)
    if args.out:
        args.out.write_text(json.dumps(r, indent=2) + "\n")
    if not args.accuracy_only:
        print(
            json.dumps(
                {k: v for k, v in r["selection"].items() if k != "candidates"}, indent=2
            )
        )
    else:
        print(
            {
                b: {c: v["error_percent"] for c, v in x["cases"].items()}
                for b, x in r["bases"].items()
            }
        )
