"""Replay the 51-member Harmony-style decoder at fixed partial detector budgets."""

import argparse
import fcntl
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from data import inputs
from partial import BASES, CASES, prepare, subsets


@contextmanager
def compute_slot(work, *, timing):
    """Permit parallel accuracy jobs while reserving the machine for serial timing."""
    with (work / "timing.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX if timing else fcntl.LOCK_SH)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def prepare_all(work):
    data = inputs()
    for basis in BASES:
        root = work / basis
        raw = prepare(data, basis, root)
        for name, indices in subsets(basis).items():
            raw[indices].tofile(root / (name + ".b8"))
        print(
            f"{basis}: frozen 12 masks, verified 0% and 100% auxiliary endpoints",
            flush=True,
        )


def panel(binary, work, out, basis, cases, sample, rotation=0, direction=0, members=51):
    root = work / basis
    out.mkdir(parents=True, exist_ok=True)
    # Publish the panel atomically after the native worker finishes.
    with TemporaryDirectory(dir=out) as t:
        tmp = Path(t)
        manifest = tmp / "panel.txt"
        manifest.write_text(
            "".join(f"{root}/{c}.graph\n{root}/{c}.columns\n{tmp}/{c}\n" for c in cases)
        )
        subprocess.run(
            [
                str(binary),
                str(root / (sample + ".b8")),
                "1440",
                str(manifest),
                str(members),
                str(rotation),
                str(direction),
            ],
            check=True,
        )
        for c in cases:
            (tmp / (c + ".b8")).replace(out / (c + ".b8"))
            (tmp / (c + ".ns")).replace(out / (c + ".ns"))


def accuracy(binary, work, out, workers):
    start = monotonic()
    for b in BASES:
        dest = out / "masks"
        dest.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(work / b / "masks.json", dest / (b + ".json"))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = {
            pool.submit(panel, binary, work, out / "accuracy" / b, b, [c], "all"): (
                b,
                c,
            )
            for c in CASES
            for b in BASES
        }
        for job in as_completed(jobs):
            job.result()
            b, c = jobs[job]
            print(f"completed {b} {c}, {monotonic() - start:.0f} s elapsed", flush=True)
    # Accuracy work runs concurrently. Its elapsed times are intentionally not reported as benchmarks.


def timed(binary, work, out, confirmation=None):
    if confirmation is None:
        for session in range(3):
            bs = BASES if session % 2 == 0 else BASES[::-1]
            for bi, b in enumerate(bs):
                period = f"pass{session}"
                panel(
                    binary,
                    work,
                    out / "timing" / period / b,
                    b,
                    CASES,
                    period,
                    rotation=(4 * session + 2 * bi) % len(CASES),
                    direction=(session + bi) % 2,
                )
                print(f"completed timed {b} {period}", flush=True)
    else:
        if confirmation == "full" or confirmation not in CASES:
            raise ValueError("Select a nonzero confirmation arm")
        for i, b in enumerate(BASES):
            panel(
                binary,
                work,
                out / "timing" / "confirm" / b,
                b,
                ["full", confirmation],
                "confirm",
                rotation=i,
                direction=i,
            )
            print(f"completed confirm {b} {confirmation}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "phase", choices=["prepare", "accuracy", "timing", "confirm", "pilot"]
    )
    parser.add_argument("binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=7)
    parser.add_argument("--candidate")
    args = parser.parse_args()
    binary, work, out = (p.resolve() for p in (args.binary, args.work, args.out))
    if args.phase == "prepare":
        prepare_all(work)
    elif args.phase == "accuracy":
        with compute_slot(work, timing=False):
            accuracy(binary, work, out, args.workers)
    elif args.phase == "pilot":
        # Quick sanity check on every configuration without inspecting any labels.
        for b in BASES:
            sample = work / b / "pilot.b8"
            with (work / b / "all.b8").open("rb") as f:
                sample.write_bytes(f.read(180 * 8))
            panel(binary, work, out / "pilot" / b, b, CASES, "pilot", members=3)
            print(f"completed all {b} pilot arms", flush=True)
    else:
        if args.phase == "confirm" and args.candidate in (None, "auto"):
            from score import score

            args.candidate = score(out)["selection"]["confirmation_arm"]
        with compute_slot(work, timing=True):
            timed(
                binary, work, out, args.candidate if args.phase == "confirm" else None
            )


if __name__ == "__main__":
    main()
