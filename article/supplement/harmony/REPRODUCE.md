# Reproducing the Harmony supplement

Start in the directory containing this file. The reference runs used CPython 3.10.9, the pinned numerical libraries, and a single-threaded C++20 decoder on macOS. The two studies share the public input archive in `inputs/willow_subset.zip`. Its SHA-256 is `33e2d69b9db48be624d2a4751ba2a2b9a16951561fb49852c3005e2383ea2a4c`. Full-input Google reference predictions and logical-flip labels come from that archive. The six additional single-matcher prediction files used by the baseline comparison are in `half/google_single_predictions.zip`. [Public data and license](https://zenodo.org/records/13273331) · [Source member checksums](half/provenance.json)

## Check the saved results

With the dependencies installed, both scoring commands work offline. They read the saved predictions, logical labels and timed runs. A merged manuscript also runs these checks in `python -B code/reproduce.py --manifest --full --jobs 3`.

```sh
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r partial/requirements.txt
(cd half && python -B check.py --results measured --repeat repeat)
(cd partial && python -B verify.py results ../inputs/willow_subset.zip)
```

The first check recomputes errors, paired changes and batch times on 25,000 X and 25,000 Z shots. It also matches the archived 500-shot repeat against the corresponding predictions, majority votes and vote counts. The second rescores 800,000 decoder–shot pairs from the two underlying files, compares the per-preparation counts, and reconstructs both the shared-mask choice and the equal-mix timing. Multiple masks reuse each shot. [Removal of the entire auxiliary group](half/verification.json) · [Partial removal](partial/results/verification.json)

## Rerun the decoder

Run each block from the directory containing this guide with the virtual environment active. Use fresh output directories. Git, internet access for the two pinned source checkouts, and a C++20 compiler are required for the first build. The partial-deletion runner uses POSIX file locks. Each study has its own C++ driver. The frozen output directories `half/measured`, `half/repeat`, and `partial/results` supply the comparisons used in the supplement.

```sh
(
  cd half
  python -B build.py build
  python -B baseline.py fresh_baseline.json
  python -B run.py build/ensemble fresh
  python -B run.py build/ensemble fresh_repeat --shots 500
  python -B check.py build/ensemble --results fresh --repeat fresh_repeat
  python -B check_real.py fresh
)
```

```sh
(
  cd partial
  python -B build.py build
  python -B run.py prepare build/ensemble prepared fresh
  python -B run.py accuracy build/ensemble prepared fresh --workers 4
  python -B crosscheck.py prepared fresh
  python -B run.py timing build/ensemble prepared fresh
  python -B run.py confirm build/ensemble prepared fresh --candidate auto
  python -B score.py fresh --require-confirmation --out fresh/summary.json
  python -B replicate.py build/ensemble prepared fresh
  python -B verify.py fresh ../inputs/willow_subset.zip
  python -B plot.py fresh/summary.json fresh/tradeoff.png
)
```

The model checks compare an independent parser and Python matching implementation against the archived decoder. Measured runtimes and the resulting ranking depend on the machine. The experimental designs specify the row selections, thresholds, candidate order and timing protocol. [Masks and budgets](partial/design.json) · [Two-half protocol](partial/replication_design.txt) · [Known-basis protocol](partial/basis_design.txt)
