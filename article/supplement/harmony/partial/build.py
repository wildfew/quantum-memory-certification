"""Build the independent ensemble driver against pinned open-source sparse blossom."""

import argparse
import os
import platform
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCES = {
    "PyMatching": (
        "https://github.com/oscarhiggott/PyMatching.git",
        "v2.3.1",
        "e27b8c6a5f5ba10fb74d4ebb29822f2df5e12bcd",
    ),
    "Stim": (
        "https://github.com/quantumlib/Stim.git",
        "v1.15.0",
        "42e0b9e099180e8570407c33f87b4683cac00d81",
    ),
}


def build(builddir):
    builddir.mkdir(exist_ok=True, parents=True)
    for name, (url, tag, commit) in SOURCES.items():
        dest = builddir / name
        if not dest.exists():
            subprocess.run(
                ["git", "clone", "-q", "--depth=1", "--branch", tag, url, str(dest)],
                check=True,
            )
        rev = subprocess.check_output(
            ["git", "-C", str(dest), "rev-parse", "HEAD"], text=True
        ).strip()
        if (
            rev != commit
            or subprocess.run(
                ["git", "-C", str(dest), "diff", "--quiet", "HEAD"], check=False
            ).returncode
        ):
            raise ValueError(f"Expected clean {name} at {commit}")
    pym = builddir / "PyMatching/src"
    sb = pym / "pymatching/sparse_blossom"
    source = [
        p
        for dirname in (
            "driver",
            "flooder",
            "flooder_matcher_interop",
            "matcher",
            "search",
            "tracker",
        )
        for p in sorted((sb / dirname).glob("*.cc"))
        if p.name.count(".") == 1 and p.stem != "namespaced_main"
    ]
    source += [pym / "pymatching/rand/rand_gen.cc", HERE / "ensemble.cc"]
    flags = [
        os.environ.get("CXX", "c++"),
        "-O3",
        "-std=c++20",
        "-fno-strict-aliasing",
        "-ffunction-sections",
        "-fdata-sections",
        "-I" + str(pym),
        "-I" + str(builddir / "Stim/src"),
    ]

    def compile_one(p):
        out = builddir / (p.stem + ".o")
        if not out.exists() or out.stat().st_mtime < p.stat().st_mtime:
            subprocess.run([*flags, "-c", str(p), "-o", str(out)], check=True)
        return out

    with ThreadPoolExecutor(max_workers=3) as pool:
        objects = list(pool.map(compile_one, source))
    strip = "-Wl,-dead_strip" if platform.system() == "Darwin" else "-Wl,--gc-sections"
    subprocess.run(
        [flags[0], strip, *map(str, objects), "-o", str(builddir / "ensemble")],
        check=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_dir", type=Path)
    build(parser.parse_args().build_dir.resolve())
