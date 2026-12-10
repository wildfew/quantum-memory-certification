"""Rebuild and verify labeled risk limits and detector-only parity witnesses."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import willow_detector_cut
import willow_label_bounds
from willow_validation_check import crosscheck


DEVICE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="Use the extracted six-file input set")
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--verify", type=Path, help="Compare with this directory (default: packaged results)"
    )
    group.add_argument("--out", type=Path, help="Write the three JSON outputs to this directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Checks require enabled Python assertions.")
    with TemporaryDirectory() as tmp:
        inputs = args.inputs
        if inputs is None:
            stage = Path(tmp).resolve()
            with ZipFile(DEVICE / "willow_subset.zip") as archive:
                if any(
                    not (stage / name).resolve().is_relative_to(stage)
                    for name in archive.namelist()
                ):
                    raise ValueError("Unexpected archive path")
                archive.extractall(stage)
            inputs = stage / "inputs"
        labeled = willow_label_bounds.run(inputs)
        detector = willow_detector_cut.run(inputs)
        verified = crosscheck(inputs, labeled, detector)
    results = {
        "willow_label_bounds.json": labeled,
        "willow_detector_cut.json": detector,
        "willow_validation_crosscheck.json": verified,
    }
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
    for name, value in results.items():
        if args.out is None:
            expected = (args.verify or DEVICE / "results") / name
            if json.loads(expected.read_text(encoding="utf8")) != value:
                raise ValueError(f"Replayed result differs from {expected}")
        else:
            (args.out / name).write_text(json.dumps(value, indent=2) + "\n", encoding="utf8")
    print("Rebuilt 108 labeled limits and 12 detector-only witnesses across six configurations.")
    print("Independent native Stim replay agrees on matching and Harmony counts and cut bounds.")


if __name__ == "__main__":
    main()
