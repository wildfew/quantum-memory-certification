# Detector selection in a Harmony-style decoder on Willow

The ordinary-matching projection in Table 4 gave the same logical decision on every evaluated shot. We tested whether a correlated decoder could discard the same detector inputs on the distance-seven Willow records. Removing all 696 auxiliary detector bits raised the observed error from about 6% to about 12%. A smaller deletion met our empirical error criterion on the Z readout. With equally many X and Z shots, the selected policies reduced measured offline decoding time by 2.67% on an Apple M4.

## Records and decoder

We used the two 30-round, distance-seven memory files with the SI1000 prior. Each readout basis has 50,000 shots. Each shot contains 1,440 binary detector outcomes and one logical-flip label. A mask removes the same detector columns on every shot, whether the corresponding detectors fired or stayed quiet. All hardware measurements had already been taken. [Willow data, release 1.0.0](https://zenodo.org/records/13273331)

Google supplies the detector error models and the full-input per-shot Harmony predictions for this prior. We used those predictions as an accuracy reference. For all changed-input predictions and timings, we ran a local implementation of 51 perturbed two-pass matching decoders. It ranks candidate corrections by their cost under the unperturbed prior. Members share the same seeds across input choices. We projected each fault onto the visible detector coordinates, retained correlations with two visible components, and combined independent mechanisms with the same signature using their odd-parity probability. Logical labels were read for scoring. [Published ensemble method](https://arxiv.org/abs/2401.12434v3) · [Model, software and data provenance](half/provenance.json)

## Removing the entire auxiliary group

On shots 25,001–50,000 in each file, we kept 744 primary detector bits and removed 696 auxiliary bits (48.33% of all inputs). Error counts use 25,000 shots per column, one logical decision per shot. Both modes were timed with the same local implementation.

| Measurement | X readout | Z readout |
| --- | ---: | ---: |
| Google archived, full input | 1,475 (5.900%) | 1,454 (5.816%) |
| Local ensemble, full input | 1,496 (5.984%) | 1,452 (5.808%) |
| Local ensemble, 744 bits retained | 2,964 (11.856%) | 2,985 (11.940%) |
| Offline time, full → 744 bits | 164.55 → 30.46 s | 171.77 → 32.80 s |
| Reduction in elapsed time | 81.49% | 80.90% |

In X, the projection introduced 2,007 wrong answers and corrected 539. In Z it introduced 2,037 and corrected 504. The correlated model contains faults that trigger detectors in both groups. Observing the auxiliary outcomes helps the decoder distinguish candidate faults. The ordinary decoder in Table 4 uses a graph in which the two groups are disconnected. [Paired decisions, preparation blocks and raw timing summaries](half/measured/ensemble_results.json)

## Removing part of the auxiliary group

We kept all 744 primary bits and removed 70, 139 or 209 of the 696 auxiliary bits. These budgets represent 10%, 20% and 30% of the auxiliary group after rounding, or 4.86%, 9.65% and 14.51% of all inputs. For each budget we tested the weakest model coupling first, the latest rounds first, and two seeded random orders. Eligibility required an observed error at or below 6.5% in each applicable basis and file half. All 12 masks were screened on the last 25,000 shots per basis. Eligible masks were then tested on the first 25,000 shots, which cover five other state preparations in the same file. The additional check and basis-specific selection were specified after the initial screening began. [Screening design](partial/design.json) · [Additional check](partial/replication_design.txt) · [Basis-specific selection](partial/basis_design.txt)

| Budget | Masks meeting 6.5% in both bases on screening | X error range, four masks | Z error range, four masks |
| --- | ---: | ---: | ---: |
| 10% of auxiliary bits | 1 of 4 | 6.396–6.620% | 6.348–6.516% |
| 20% of auxiliary bits | 0 of 4 | 7.036–7.256% | 6.928–7.248% |
| 30% of auxiliary bits | 0 of 4 | 7.532–7.844% | 7.576–7.828% |

The only shared deletion to pass screening removed the weakest-coupled sites first at the 10% budget. Its X error reached 6.756% in the other half. Full input was the only tested common choice to meet the cutoff in both bases and both halves. When the mask could depend on the known readout basis, the following candidates qualified for follow-up. Each cell gives errors per 25,000 shots. [All per-mask errors and timing passes](partial/results/summary.json) · [Follow-up scores and selection](partial/results/replication.json)

| Readout and policy | Screening, last half | Check, first half |
| --- | ---: | ---: |
| X, full input | 1,496 (5.984%) | 1,550 (6.200%) |
| X, weakest sites 10% | 1,623 (6.492%) | 1,689 (6.756%) |
| X, random order B 10% | 1,599 (6.396%) | 1,708 (6.832%) |
| Z, full input | 1,452 (5.808%) | 1,246 (4.984%) |
| Z, weakest sites 10% | 1,619 (6.476%) | 1,369 (5.476%) |
| Z, latest rounds 10% | 1,587 (6.348%) | 1,328 (5.312%) |

The fastest observed eligible choice kept all X inputs and removed 70 late auxiliary bits in Z. The 5,000-shot timing comparison for Z took 33.142 s at full input and 31.373 s after deletion, a 5.34% reduction. The X policy used full input in both arms (33.088 s). Summing the unrounded times for 5,000 X and 5,000 Z shots gives **66.230 s → 64.461 s**, a **2.67% reduction**. Both accuracy batches come from the same two files. The 6.5% threshold describes the observed error on those batches. Even assuming independent shots, the simultaneous one-sided 95% upper limits on the screening data fail to certify that threshold in both bases for any tested choice. These label-scored measurements leave the detector-only worst-case bound in the main text at 50% for the evaluated settings. [Per-basis results and equal-mix timing](partial/results/replication.json) · [Accuracy criteria and simultaneous limits](partial/results/summary.json)

## Timing and reproduction

The Apple M4 processed the recorded shots in memory on a single thread. Timing covered detector selection, matching, candidate scoring and pooling. Disk I/O, graph construction, warm-up and scoring against logical labels were outside the timed interval. For partial deletion, three paired batches of 1,000 shots provided the initial timing comparison. A disjoint 5,000-shot sample from the same screening half provided the confirmation timing. A new machine can yield different times and rankings. [Reproduction commands and file guide](REPRODUCE.md)

Google Quantum AI supplied the public Willow records. The shared archive contains unmodified source files distributed under CC BY 4.0. The masks, local predictions and processing times accompany this analysis. [Public records](https://zenodo.org/records/13273331) · [Data license](https://creativecommons.org/licenses/by/4.0/) · [Checksums and software versions](partial/provenance.json)
