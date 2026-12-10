"""Evaluate the previously unused half-files with frozen masks selected on the original half."""

import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from data import HARMONY, inputs
from partial import BASES, CASES, configuration, subsets
from run import compute_slot, panel
from score import duration, output, score


def planned(summary):
    s = summary["selection"]
    eligible = [
        c for c in CASES[1:] if s["candidates"][c]["worse_error_percent"] <= 6.5
    ]
    return ["full", *(eligible or [s["confirmation_arm"]])]


def planned_by_basis(summary):
    common = planned(summary)
    return {
        b: [
            c
            for c in CASES
            if c in common or summary["bases"][b]["cases"][c]["error_percent"] <= 6.5
        ]
        for b in BASES
    }


def replication_score(results, summary):
    data = inputs()
    cases = planned(summary)
    basis_cases = planned_by_basis(summary)
    d = {"protocol": "replication_design.txt", "bases": {}}
    for b in BASES:
        cfg = configuration(b)
        truth = np.frombuffer(data[cfg + "/obs_flips_actual.b8"], np.uint8)[:25000]
        archived = np.frombuffer(
            data[cfg + "/decoding_results/" + HARMONY + "/obs_flips_predicted.b8"],
            np.uint8,
        )[:25000]
        root = results / "replication" / b
        full = output(root / "full.b8", 25000)[:, 0] != truth
        reg = {
            "google_archived_errors_first_25000": int(
                np.count_nonzero(archived != truth)
            ),
            "cases": {},
        }
        for c in basis_cases[b]:
            a = output(root / (c + ".b8"), 25000)
            spot = results / "independent" / (b + "-" + c + "-early.json")
            if spot.is_file():
                checked = json.loads(spot.read_text())
                ids = np.array(checked["rows_one_based"]) - 1
                np.testing.assert_array_equal(a[ids], checked["likelihood_vote_count"])
            errors = a[:, 0] != truth
            k = int(errors.sum())
            before = summary["bases"][b]["cases"][c]["errors"]
            reg["cases"][c] = {
                "first_25000_errors": k,
                "first_25000_error_percent": 100 * k / 25000,
                "last_25000_errors": before,
                "last_25000_error_percent": 100 * before / 25000,
                "all_50000_errors": k + before,
                "all_50000_error_percent": 100 * (k + before) / 50000,
                "first_five_preparations": errors.reshape(5, 5000).sum(axis=1).tolist(),
                "new_errors_vs_full_first_half": int(np.count_nonzero(errors & ~full)),
                "corrected_errors_vs_full_first_half": int(
                    np.count_nonzero(full & ~errors)
                ),
                "output_sha256": hashlib.sha256(a.tobytes()).hexdigest(),
            }
        d["bases"][b] = reg
    stable = [
        c
        for c in cases
        if all(
            max(
                d["bases"][b]["cases"][c][k]
                for k in ("first_25000_error_percent", "last_25000_error_percent")
            )
            <= 6.5
            for b in BASES
        )
    ]
    cand = summary["selection"]["candidates"]
    d["met_ceiling_in_each_half_and_basis"] = stable
    d["fastest_replicating"] = (
        max(stable, key=lambda c: cand[c]["common_time_saved_percent"])
        if stable
        else None
    )
    d["by_basis"] = {}
    for b in BASES:
        included = [
            c
            for c, r in d["bases"][b]["cases"].items()
            if max(r["first_25000_error_percent"], r["last_25000_error_percent"]) <= 6.5
        ]
        best = (
            max(
                included,
                key=lambda c: summary["bases"][b]["cases"][c][
                    "median_time_saved_percent"
                ],
            )
            if included
            else None
        )
        d["by_basis"][b] = {"passed_both_halves": included, "fastest_replicating": best}
    return d


def predict_early(binary, work, results, cases, workers):
    data = inputs()

    def cached_or_run(b, c):
        root = work / b
        dest = results / "replication" / b
        files = [
            binary,
            root / (c + ".graph"),
            root / (c + ".columns"),
            root / "early.b8",
        ]
        key = [hashlib.sha256(f.read_bytes()).hexdigest() for f in files]
        tag = root / ("early-" + c + "-cache.json")
        out = dest / (c + ".b8")
        if tag.is_file() and out.is_file():
            old = json.loads(tag.read_text())
            if old == {
                "inputs": key,
                "prediction": hashlib.sha256(out.read_bytes()).hexdigest(),
            }:
                return
        panel(binary, work, dest, b, [c], "early")
        output(out, 25000)
        tag.write_text(
            json.dumps(
                {
                    "inputs": key,
                    "prediction": hashlib.sha256(out.read_bytes()).hexdigest(),
                }
            )
        )
        print("additional records decoded", b, c, flush=True)

    with compute_slot(work, timing=False):
        for b in BASES:
            name = configuration(b) + "/detection_events.b8"
            early = np.frombuffer(data[name], np.uint8).reshape(50000, 180)[:25000]
            input_file = work / b / "early.b8"
            if not input_file.is_file() or input_file.read_bytes() != early.tobytes():
                from tempfile import NamedTemporaryFile

                with NamedTemporaryFile(dir=input_file.parent, delete=False) as f:
                    f.write(early.tobytes())
                    temporary = Path(f.name)
                temporary.replace(input_file)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            by_basis = cases if isinstance(cases, dict) else {b: cases for b in BASES}
            jobs = [
                pool.submit(cached_or_run, b, c) for b in BASES for c in by_basis[b]
            ]
            for j in jobs:
                j.result()


def run(binary, work, results, workers):
    summary = score(results, require_confirmation=True)
    predict_early(binary, work, results, planned_by_basis(summary), workers)
    from crosscheck import independent

    requested = planned_by_basis(summary)
    with compute_slot(work, timing=False):
        for is_early in (False, True):
            suffix = "-early.json" if is_early else ".json"
            missing = sorted(
                {
                    c
                    for b in BASES
                    for c in requested[b]
                    if not (results / "independent" / (b + "-" + c + suffix)).exists()
                }
            )
            if missing:
                independent(work, results, missing, early=is_early)
    for b in BASES:
        for c in requested[b]:
            sample = json.loads(
                (results / "independent" / (b + "-" + c + ".json")).read_text()
            )
            idx = np.asarray(sample["rows_one_based"]) - 25001
            np.testing.assert_array_equal(
                output(results / "accuracy" / b / (c + ".b8"), 25000)[idx],
                sample["likelihood_vote_count"],
            )
    report = replication_score(results, summary)
    for bi, b in enumerate(BASES):
        common = report["fastest_replicating"]
        local = report["by_basis"][b]["fastest_replicating"]
        measured = {
            summary["selection"]["confirmation_arm"]: summary["confirmation"][b]
        }
        for candidate in dict.fromkeys([common, local]):
            if candidate in measured or candidate in (None, "full"):
                continue
            directory = results / "timing" / ("confirm_" + candidate) / b
            with compute_slot(work, timing=True):
                panel(
                    binary,
                    work,
                    directory,
                    b,
                    ["full", candidate],
                    "confirm",
                    rotation=bi,
                    direction=bi,
                )
            for c in ("full", candidate):
                expected = output(results / "accuracy" / b / (c + ".b8"), 25000)[
                    subsets(b)["confirm"]
                ]
                np.testing.assert_array_equal(
                    expected, output(directory / (c + ".b8"), 5000)
                )
            full = duration(directory / "full.ns")
            subset = duration(directory / (candidate + ".ns"))
            measured[candidate] = {
                "candidate": candidate,
                "full_seconds": full,
                "case_seconds": subset,
                "time_saved_percent": 100 * (1 - subset / full),
                "throughput_ratio": full / subset,
            }
        report["by_basis"][b]["confirmations"] = measured
    if all(report["by_basis"][b]["fastest_replicating"] is not None for b in BASES):
        reference_seconds = 0.0
        selected_seconds = 0.0
        savings = []
        for b in BASES:
            opt = report["by_basis"][b]["fastest_replicating"]
            if opt == "full":
                baseline = summary["confirmation"][b]["full_seconds"]
                after = baseline
            else:
                paired = report["by_basis"][b]["confirmations"][opt]
                baseline = paired["full_seconds"]
                after = paired["case_seconds"]
            reference_seconds += baseline
            selected_seconds += after
            savings.append(100 * (1 - after / baseline))
        report["balanced_mix_timing"] = {
            "shots_per_basis": 5000,
            "full_seconds_sum": reference_seconds,
            "selected_seconds_sum": selected_seconds,
            "time_saved_percent": 100 * (1 - selected_seconds / reference_seconds),
            "throughput_ratio": reference_seconds / selected_seconds,
            "minimum_saving_across_bases_percent": min(savings),
        }
    # Include any newly verified shot counts in an existing primary summary.
    if (results / "summary.json").is_file():
        updated = score(results, require_confirmation=True)
        assert updated["selection"] == summary["selection"]
        tmp = results / "summary.tmp"
        tmp.write_text(json.dumps(updated, indent=2) + "\n")
        tmp.replace(results / "summary.json")
    (results / "replication.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("results", type=Path)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument(
        "--precompute",
        nargs="+",
        choices=CASES,
        help="Predict without scoring these fixed arms",
    )
    a = p.parse_args()
    if a.precompute:
        predict_early(
            a.binary.resolve(),
            a.work.resolve(),
            a.results.resolve(),
            a.precompute,
            a.workers,
        )
    else:
        run(a.binary.resolve(), a.work.resolve(), a.results.resolve(), a.workers)
