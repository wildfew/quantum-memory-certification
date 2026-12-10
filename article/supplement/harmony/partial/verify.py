"""Independently rescore the two halves from public labels and recompute the timing-based decision."""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import numpy as np


def verify(results, source):
    report = json.loads((results / "summary.json").read_text())
    early = json.loads((results / "replication.json").read_text())
    paths = [f.stem for f in (results / "accuracy/X").glob("*.b8")]
    if len(paths) != 13:
        raise ValueError("Expected 13 arms per basis")
    worst = {c: 0.0 for c in paths}
    common = {c: float("inf") for c in paths}
    shared = set(early["bases"]["X"]["cases"]) & set(early["bases"]["Z"]["cases"])
    worst_replicate = {c: 0.0 for c in shared}
    checked = 0

    def seconds(path):
        return sum(int(s) for s in path.read_text().split()) / 1_000_000_000

    with ZipFile(source) as z:
        for b in ("X", "Z"):
            prefix = f"inputs/d7_at_q6_7/{b}/r30/"
            truth = np.unpackbits(
                np.frombuffer(
                    z.read(prefix + "obs_flips_actual.b8"), dtype=np.uint8
                ).reshape(-1, 1),
                bitorder="little",
                axis=1,
            )[:, 0]
            assert len(truth) == 50000
            google = np.frombuffer(
                z.read(
                    prefix
                    + "decoding_results/harmony_decoder_with_si1000_prior/obs_flips_predicted.b8"
                ),
                np.uint8,
            )
            assert (
                int(np.sum(google[25000:] ^ truth[25000:]))
                == report["bases"][b]["archive_google_errors"]
            )
            assert (
                int(np.sum(google[:25000] ^ truth[:25000]))
                == early["bases"][b]["google_archived_errors_first_25000"]
            )
            base = (results / "accuracy" / b / "full.b8").read_bytes()
            ferr = np.frombuffer(base, np.uint8)[::3] ^ truth[25000:]
            records = report["bases"][b]["cases"]
            for c in paths:
                raw = (results / "accuracy" / b / (c + ".b8")).read_bytes()
                assert (
                    len(raw) == 75000
                    and sha256(raw).hexdigest() == records[c]["output_sha256"]
                )
                errors = np.frombuffer(raw, np.uint8)[::3] ^ truth[25000:]
                wrong = int(errors.sum())
                assert wrong == records[c]["errors"]
                assert (
                    list(errors.reshape(5, 5000).sum(1))
                    == records[c]["errors_per_preparation"]
                )
                switch = np.bincount(errors * 2 + ferr, minlength=4)
                assert (
                    switch[2] == records[c]["new_errors_vs_full"]
                    and switch[1] == records[c]["corrected_errors_vs_full"]
                )
                obs = wrong / 250
                worst[c] = max(worst[c], obs)
                ratios = []
                for j in range(3):
                    root = results / "timing" / f"pass{j}" / b
                    ratios.append(
                        seconds(root / (c + ".ns")) / seconds(root / "full.ns")
                    )
                saved = 100 * (1 - median(ratios))
                assert math.isclose(
                    saved, records[c]["median_time_saved_percent"], abs_tol=1e-10
                )
                common[c] = min(common[c], saved)
                checked += len(errors)
            individual = []
            for c, rr in early["bases"][b]["cases"].items():
                buf = (results / "replication" / b / (c + ".b8")).read_bytes()
                assert len(buf) == 75000
                assert sha256(buf).hexdigest() == rr["output_sha256"]
                k = int(np.sum(np.frombuffer(buf, np.uint8)[::3] ^ truth[:25000]))
                assert (
                    k == rr["first_25000_errors"]
                    and k + records[c]["errors"] == rr["all_50000_errors"]
                )
                max_rate = max(k / 250, records[c]["error_percent"])
                if c in shared:
                    worst_replicate[c] = max(worst_replicate[c], max_rate)
                if max_rate <= 6.5:
                    individual.append(c)
                checked += 25000
            chosen = (
                max(individual, key=lambda c: records[c]["median_time_saved_percent"])
                if individual
                else None
            )
            assert chosen == early["by_basis"][b]["fastest_replicating"]
            if chosen not in (None, "full", report["confirmation"][b]["candidate"]):
                t = early["by_basis"][b]["confirmations"][chosen]
                folder = results / "timing" / ("confirm_" + chosen) / b
                assert math.isclose(
                    seconds(folder / "full.ns"), t["full_seconds"], abs_tol=1e-10
                )
                assert math.isclose(
                    seconds(folder / (chosen + ".ns")), t["case_seconds"], abs_tol=1e-10
                )
            t = report["confirmation"][b]
            folder = results / "timing" / "confirm" / b
            observed = 100 * (
                1
                - seconds(folder / (t["candidate"] + ".ns"))
                / seconds(folder / "full.ns")
            )
            assert math.isclose(observed, t["time_saved_percent"], abs_tol=1e-10)
    if "balanced_mix_timing" in early:
        baseline = 0.0
        selected = 0.0
        for b in ("X", "Z"):
            chosen = early["by_basis"][b]["fastest_replicating"]
            if chosen == "full":
                both = seconds(results / "timing" / "confirm" / b / "full.ns")
                baseline += both
                selected += both
            else:
                folder = (
                    results
                    / "timing"
                    / (
                        "confirm"
                        if chosen == report["confirmation"][b]["candidate"]
                        else "confirm_" + chosen
                    )
                    / b
                )
                baseline += seconds(folder / "full.ns")
                selected += seconds(folder / (chosen + ".ns"))
        mix = early["balanced_mix_timing"]
        assert math.isclose(baseline, mix["full_seconds_sum"], abs_tol=1e-8)
        assert math.isclose(selected, mix["selected_seconds_sum"], abs_tol=1e-8)
        assert math.isclose(
            100 * (1 - selected / baseline), mix["time_saved_percent"], abs_tol=1e-8
        )
    for limit, key in [(6.0, "at_most_6_0"), (6.5, "at_most_6_5")]:
        eligible = [c for c in paths if worst[c] <= limit]
        choice = max(eligible, key=common.get) if eligible else None
        assert choice == report["selection"][key]
    stable = [c for c, rate in worst_replicate.items() if rate <= 6.5]
    assert set(stable) == set(early["met_ceiling_in_each_half_and_basis"])
    assert (max(stable, key=common.get) if stable else None) == early[
        "fastest_replicating"
    ]
    return {
        "decoder_shot_rows_rescored": checked,
        "arms_per_basis": len(paths),
        "paired_timing_summaries_recomputed": 26,
        "selection_and_two_half_replication_checked": True,
        "primary_choice": report["selection"]["at_most_6_5"],
        "fastest_meeting_criterion_in_both_halves": early["fastest_replicating"],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("source_zip", type=Path)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    summary = json.dumps(verify(a.results, a.source_zip), indent=2)
    print(summary)
    if a.save:
        a.save.write_text(summary + "\n")
