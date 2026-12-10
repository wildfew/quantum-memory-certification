# Quantum memory certification with one and two local probes

**Research package 2026.12.10** · [Manuscript](PAPER_A.md) · [Proof and computation index](PAPER_A.md#tab-index) · [Willow data](code/device/README.md) · [Harmony replication](supplement/harmony/REPRODUCE.md)

Extract the complete archive before reading the Markdown article. Keep the directories beside it for relative links to figures and results. The text uses dollar-delimited mathematics and explicit HTML anchors.

## Main results

On the rotated surface code, joint calibration of the full syndrome with one or two physical letters gives $J_j=\Theta(\min\{1,dp^{4j}\})$ for $j=1,2$, large odd $d$ and sufficiently small depolarizing rate $p$. Corollary 1 adds the finite-sample term $d\log(1/\alpha)/N$ inside the minimum. It concerns an upper confidence limit evaluated at the reference, with coverage for every input-independent Pauli law on independent repetitions. The test reads no logical labels.

For bounded-degree quantum LDPC codes with $d\ge\delta n$, Theorem 3 gives $J_k=\Theta(n^{-r})$ for fixed $k$, $r=\lfloor k/2\rfloor$, at fixed $0<p<\delta/2+\epsilon$. The uniform statement for $1\le k<d$ is $e^{-Ck}(k/n)^r\le J_k\le\min\{1,e^{Ck}(k/n)^r\}$. Here $C$ depends on the reference rate and the code-family bounds.

The six Willow records supply detector and label data for one logical basis at a time. At the pooled low-fault interaction bound $\Lambda_{\rm st}=0.1$, endpoint XORs tighten 10,508 of 10,546 interior edge caps. All 114 detector-derived cycle bounds reach 50%. On the final 25,000 labeled distance-seven Z runs, simultaneous one-sided upper limits are 12.78% for projected matching and 6.42% for archived Harmony under shot independence. The separate local ensemble experiment uses the same input masks as ordinary matching and shows that the cost of dropping auxiliary detectors depends on the decoder.

## Patch sampling

Run these commands from the extracted directory. The first two describe the same hypothetical experiment, with no claim of physical measurements.

~~~sh
python -S -B code/patch_audit.py example
python -S -B code/patch_audit.py counts --distance 13 --order 2 --runs 1000000 --alarms 0 --alpha 0.05
python -S -B code/checks/test_patch_audit.py -v
python -S -B code/checks/test_local_patch.py -v
python -S -B code/checks/test_pair_signs.py -v
~~~

The finite-distance sampler in `code/patch_audit.py` takes a syndrome-consistent correction and a Pauli readout callback. Choose the sector uniformly before reading the letters. The amplification factor is $2d^j$. The proof construction in `code/local_patch.py` uses the large constants of Appendix B.12 and its own confidence limit. Never apply the local limit to row-test counts. The tests enumerate all binary sector words at distance three, check binomial coverage, compare local incidence to stabilizer supports and verify the sign and weight of an explicit three-check term. The sign convention of `pair_stabilizers.py` stores $-2F_u$ in units of $1/8$.

## Quick Verification

Run from the repository root with Python 3.10+ and assertions enabled (standard library only, completely offline):

```sh
python -S -B code/reproduce.py --manifest
```

This checks all SHA-256 hashes in `SHA256SUMS`, verifies the manuscript's numbering, its internal links, 25 main-text equations, monotonic Appendices A–I, 9 tables, and 55 ordered references, and validates finite-patch certificates, pair/order identities, geometric constructions, and archived Willow counts.

---

## Numerical Replay

Use 64-bit CPython 3.10.9 and the six versions in `code/requirements.txt`. These pins were used for numerical checks on Windows x64. For a UTF-8 terminal on Windows set `$env:PYTHONUTF8="1"` in PowerShell before running the commands. The source batch timings are Apple M4 measurements. The full replay checks their archived arithmetic. Building and timing the C++ decoder again is a separate POSIX workflow described in the [Harmony guide](supplement/harmony/REPRODUCE.md).

```sh
python -m pip install -r code/requirements.txt
```

| Command | Scope |
| --- | --- |
| `python -B code/reproduce.py --scheme1` | Replays all six nominal Willow short-cycle path sums and certified tails, the 114 detector-based settings, both distance-three event unions, 108 labeled decoder limits, 12 detector-only cut witnesses, the six full-versus-projected matching comparisons in Table 4 and all 50 D56 preparation blocks. Regenerates Figure 5 in a temporary directory. |
| `python -B code/reproduce.py --full` | Includes the preceding replay, both archived Harmony checks, standard-library checks, finite-patch bounds, exact distance-three LPs, hypergraph-product conjugation and the full Willow model analysis. |

In Willow replay output, `J` denotes the manuscript's dimensionless spacetime interaction cap $\Lambda_{\rm st}$; the archived `code/device/results/contrast.json` retains the field `J`. Add `--jobs 2` if memory permits.

Regenerate all seven figures in a scratch copy. Re-rendering may change PNG hashes across font and graphics-library builds.

```sh
python -B code/figures/overview.py
python -B code/figures/figures.py
python -B code/finite_bounds.py --plot
python -B code/figures/crossing.py
python -B code/device/plot_willow.py code/device/results/willow_v8_results.json figures/willow_paths.png
```

---

## Figures

| Figure | File | Generator command | Manuscript correspondence |
| --- | --- | --- | --- |
| Fig. 1 | `figures/overview.png` | `python -B code/figures/overview.py` | Physical probes, weight tail, hidden crossing, noise regimes and finite-sample cost |
| Fig. 2 | `figures/geometry.png` | `python -B code/figures/figures.py` | Band paths, separating surfaces, and local stabilizer cleaning |
| Fig. 3 | `figures/finite.png` | `python -B code/finite_bounds.py --plot` | Finite patch bounds with and without interaction assumptions |
| Fig. 4 | `figures/orders.png` | `python -B code/figures/figures.py` | Higher-order moment bounds and direct-sum block regimes |
| Fig. 5 | `figures/willow_paths.png` | `python -B code/device/plot_willow.py code/device/results/willow_v8_results.json figures/willow_paths.png` | Prior walk bounds, fixed-decoder error rates and upper confidence limits, and D56 preparation counts |
| Fig. B1 | `figures/joint.png` | `python -B code/figures/figures.py` | Syndrome-selected window screening separation (`Appendix B.3`) |
| Fig. B2 | `figures/crossing.png` | `python -B code/figures/crossing.py` | Rotated-patch crossing tiles and signed correction (`Appendix B.10`) |

---

## Data and Provenance

The preprint was first deposited on [Zenodo](https://doi.org/10.5281/zenodo.24866628) as v1.0.0. The original source and its first revision are preserved in the GitHub tags [v1.0.0](https://github.com/wildfew/quantum-memory-certification/tree/v1.0.0) and [v1.0.1](https://github.com/wildfew/quantum-memory-certification/tree/v1.0.1). This edition is identified by the package version and SHA-256 manifest above.

The [bundled Willow subset](code/device/willow_subset.zip) contains $X$ and $Z$ memory records at distances 3, 5, and 7: six configurations, each with 30 rounds and 50,000 shots. The unmodified inputs and upstream README come from Google Quantum AI's [Data for *Quantum error correction below the surface code threshold*, v1.0.0](https://doi.org/10.5281/zenodo.13273331), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [source manifest](code/device/willow_source_manifest.json) records the upstream ZIP MD5 and each member's CRC32, byte count, and SHA-256. The [D56 supplement](code/device/willow_d56_subset.zip) adds 18 credited source members covering the six 30-round preparation files and the four additional distance-seven Z durations. It has a [separate manifest](code/device/willow_d56_manifest.json). The [nominal comparison shots](code/device/willow_nominal_shots.zip) are simulated draws. Table 3 and Figure 5 use the [matched-decoder results](code/device/results/willow_comparison.json), [labeled risk limits](code/device/results/willow_label_bounds.json) and [D56 block counts](code/device/results/willow_d56_blocks.csv). The detector-only alternative has its own [cut witnesses](code/device/results/willow_detector_cut.json).

No dataset download is needed for offline verification. The following optional commands retrieve the six primary records from Zenodo.

```sh
python -B code/device/fetch_willow.py --out willow-inputs d3_at_q6_7/X/r30 d3_at_q6_7/Z/r30 d5_at_q6_5/X/r30 d5_at_q6_5/Z/r30 d7_at_q6_7/X/r30 d7_at_q6_7/Z/r30
python -S -B code/device/verify_willow.py --inputs willow-inputs --summary code/device/results/willow_summary.json --reference-manifest code/device/willow_source_manifest.json
```

See the [Willow guide](code/device/README.md) and [projected-record analysis notes](code/device/PROJECTED.md) for individual replay commands.

The [Harmony supplement](supplement/harmony/SUPPLEMENT.md) compares full, partially reduced and projected detector inputs in a local 51-member decoder. Its [reproduction guide](supplement/harmony/REPRODUCE.md) describes the archived scores and timings.

For the offline ordinary-matching speed comparison in Table 4, the first command below checks every full and projected prediction stream against the recorded hashes and the arithmetic of the timing table. The second records new machine-specific timings. The paired runs include selecting and repacking the detector bits. See the [reference measurements](code/device/results/willow_projection_benchmark.json).

~~~sh
python -B code/device/benchmark_willow_projection.py
python -B code/device/benchmark_willow_projection.py --measure local_projection_benchmark.json
~~~
