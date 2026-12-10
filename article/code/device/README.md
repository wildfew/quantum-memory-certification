# Willow surface-code device audit

This analysis uses six configurations from Google Quantum AI’s 105-qubit Willow memory experiment. The three patches are `d3_at_q6_7`, `d5_at_q6_5`, and `d7_at_q6_7`. Each contributes X and Z memory at 30 cycles with all 50,000 archived shots per configuration. Table 3 and Figure 5 score the same projected greedy decoder on nominal and device shots. Projected matching and the archived Harmony decoder are evaluated on the same labeled device shots as greedy. The D56 supplement covers the distance-seven Z preparation records at 10, 13, 30, 50 and 70 rounds. [Experiment](https://doi.org/10.1038/s41586-024-08449-y), [public dataset](https://doi.org/10.5281/zenodo.13273331).

## Reproduce from the offline subset

Run from the directory containing these scripts.

```sh
python -m zipfile -e willow_subset.zip .
python verify_willow.py
python -m pip install -r ../requirements.txt
python analyze_willow.py
python verify_willow.py
```

The first verification uses only Python's standard library. It independently checks all archived member hashes, unpacks the b8 counts, redoes the detector and logical confidence calculations, and checks the detector and observable parities of the stored logical witnesses. The full analysis rebuilds the circuit certificate from the archived detector models with Stim and writes `results/willow_summary.json`, `results/willow_summary.csv`, and `results/willow_device.pdf` and `.png`. See [Proposition 5](../../PAPER_A.md#prop-st), [Theorem 4](../../PAPER_A.md#thm-parities), and [Appendix I](../../PAPER_A.md#sec-app-i) for the mathematical and empirical details.

For the matched decoder and preparation comparisons, extract the base subset as above and run from this directory.

~~~sh
python -B willow_observations.py --inputs inputs --verify results
python -B run_willow_validation.py --inputs inputs --verify results
python -B plot_willow.py results/willow_v8_results.json ../../figures/willow_paths.png
~~~

The observations command checks the original model hashes, both packed detector and logical streams for every nominal draw, and every preparation-supplement member. It rebuilds six paired count tables and all 50 preparation rows. To generate a new simulation locally, run the following commands with a fresh destination.

~~~sh
python -B willow_observations.py --inputs inputs --draw-nominal new_simulated.zip
python -B willow_observations.py --inputs inputs --simulated new_simulated.zip --out new_results
~~~

Stim's random stream can depend on platform, build and sampling calls. The supplied simulated bitstreams fix precisely the observations used in the manuscript. A fresh draw on another build may give different counts. The three hardware decoder comparisons use rows 25,001–50,000 inclusive in the source files.

## Reproduce from Zenodo

The following one-line command retrieves approximately 15 MB of selected members from the upstream ZIP using HTTP byte ranges. Use `--archive /path/to/google_105Q_surface_code_d3_d5_d7.zip` if the full upstream ZIP is already local. The local archive is checked against Zenodo’s advertised MD5, and the upstream ZIP CRC32 and pinned SHA-256 values verify the extracted members in either workflow.

```sh
python fetch_willow.py d3_at_q6_7/X/r30 d3_at_q6_7/Z/r30 d5_at_q6_5/X/r30 d5_at_q6_5/Z/r30 d7_at_q6_7/X/r30 d7_at_q6_7/Z/r30
python -m pip install -r ../requirements.txt
python analyze_willow.py
python verify_willow.py
```

`willow_source_manifest.json` pins the source version and lists the SHA-256 and upstream ZIP CRC32 for each unmodified member used. `willow_subset.zip` contains these members under `inputs/` and has SHA-256 `33e2d69b9db48be624d2a4751ba2a2b9a16951561fb49852c3005e2383ea2a4c`. The original files are credited to Google Quantum AI and distributed under CC BY 4.0. This archive is an extract of the source release. The input selection and replay outputs are described in this directory. [Original release, version 1.0.0](https://doi.org/10.5281/zenodo.13273331), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

To fetch the preparation supplement independently, use the following command. It also accepts the full archive through the same optional archive argument.

~~~sh
python -B fetch_willow.py --d56 downloaded_d56.zip
python -B willow_observations.py --inputs inputs --supplement downloaded_d56.zip --verify results
~~~

## Reading the results

The measured detector frequencies supply a simultaneous upper limit for the pooled detector marginals. The coupling sweep conditions on a Gibbs law for that pooled distribution and on the supplied mechanism vocabulary. The resulting counting bound reaches the universal single-basis ceiling. For each of three fixed rules the observed logical bit supplies a separate labeled error count. The 108 one-sided upper limits cover all six pools and their five preparation blocks per rule simultaneously at 95%, assuming independent shots. Each limit targets the mean of the specified shot probabilities. The nominal simulation limits and both detector-frequency families use separate confidence allocations.

The second 5,000-shot block of the distance-7 Z memory contains 4,123 firings of detector D56. Across all 48,000 detector and block combinations, its simultaneous one-sided 95% lower limit is 0.7952063. The parity inequality applied to the block gives the conditional coupling lower limit 0.6782993. The confidence calculations assume independent shots and allow variable shot means. The block selection is adjusted within the retrospective ten-block partition.

The 30-round D56 file has ten distinct preparation settings. Equality of sweep bits 28 and 35 identifies all four blocks with a firing fraction above one half. The rule was selected among 12 rules on the ten 30-round blocks. Applied unchanged to each other duration, it matches all ten preparation blocks. Archive offsets identify settings without supplying acquisition timestamps. For the pooled edge inference, the joint law after pooling must itself satisfy the indicated Gibbs and low-fault conditions.

The data in the preparation supplement come from the same Google Quantum AI release and license as the original subset. The nominal shot archive was generated for the independent-model comparison.

The validation command also works without an extracted inputs directory. It extracts the pinned archive to a temporary location by default. The program fits no decoder weights to logical labels. It checks projected matching using the native Stim model reader and a separate graph construction, and verifies all 12 detector-only parity covers. See the [labeled endpoints](results/willow_label_bounds.json), [detector-only witnesses](results/willow_detector_cut.json), [independent numerical checks](results/willow_validation_crosscheck.json) and [PyMatching release](https://pypi.org/project/PyMatching/2.3.1/).

## Full and projected ordinary matching

The [offline benchmark](results/willow_projection_benchmark.json) contains the six per-file comparisons in Table 4, every paired timing sample, the two prediction hashes, disagreements and miss counts. Both paths use PyMatching with correlations disabled on the same bit-packed source records. The full path uses the graphlike components supplied by the original SI1000 dictionary; the projected path uses the manuscript's retained detectors and nominal group rates. All decoding and column selection in this benchmark take place after the chip measurements. Hardware acquisition, graph construction, archive reads and label scoring are outside the timer. Each process warms both paths on 1,000 shots per file, then times eight paired passes. The second fresh process reverses file order and the starting decoder for each pair. For each path the reported batch time is the median across 16 passes. The JSON also records decoding alone and the time reduction calculated from the unrounded batch medians.

~~~sh
python -B benchmark_willow_projection.py
python -B benchmark_willow_projection.py --measure local_projection_benchmark.json
~~~

The default verification runs both decoders on the six archived evaluation sets and checks the saved prediction hashes, the numerical graph comparison, and the arithmetic of the original timing results. To use pre-extracted pinned files, add the option --inputs followed by their directory.
