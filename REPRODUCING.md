# Reproduction guide

Run the examples from the repository root. The Gross and Two-Gross results use prospective bounds and seeded simulations under the circuit and probe model described in the paper.

## Reproduce the results

Use Python 3.10 or later with assertions enabled. The standard-library replay verifies the release hashes, the exact finite-patch witnesses, the 80-row joint table, the segment calculations, the static and two-round key identities, the order scores and the geometric checks.

~~~sh
python -S -B code/reproduce.py --manifest
~~~

Allow several minutes for the numerical replay. The full replay also checks the hypergraph-product change of basis, exercises forward and backward circuit propagation and parity-mask sampling, recomputes all circuit tables and repeats the six decoder experiments. The article check compares Tables 4 and 5 with the numerical output, including the direction of rounding. Use a fresh CPython 3.10 environment for the pinned numerical and plotting dependencies. The verification environment used 64-bit CPython 3.10.9.

~~~sh
python -m pip install -r code/requirements.txt
python -B code/reproduce.py --manifest --full
python -B code/figures/figures.py
~~~

The last command regenerates all five PNGs in place. Run `python -S -B code/check_article.py` to check the roadmap, equation punctuation and numbering, internal links and citation order separately. Font files and library versions can affect the image hashes. Run hash verification on the original extraction. The mathematical theorems have analytic proofs. The finite tests check algorithms, identities and specific instances.

## Worked examples

### Order and pair coverage

~~~sh
python -S -B code/order_audit.py --n 1000 --d 200 --p 1/100 --order 4
python -S -B code/keys.py --example 2
~~~

The first command gives the exact fourth central moment and the rational upper bound `1685233/364500000000` under the stated minimum-distance promise. It assumes exact order-four calibration. The second prints a kernel basis and a four-bit family of physical frames for two ideal extraction rounds on the code with stabilizer `ZZ`. For a different circuit, supply `--map file.json` with integer `wires` and a list of integer parity masks `rows`. Stack every record and logical-action row. Bits 0, 1, 2, 3 and so on are the X and Z coordinates of successive wire occurrences. The routine assumes the user-provided map represents the full experiment in Sec. VI C. It does not infer a circuit from detectors or check the final-port visibility assumption.

For a static ancilla-free audit with a restricted menu of pairs, example commands are

~~~sh
python -S -B code/pair_audit.py draw --qubits 100 --pairs 600 --shots 1000 --readout mismatch > plan.csv
python -S -B code/pair_audit.py score --qubits 100 --pairs 600 --p 1/100 --delta 1/5 --alpha 0.05 --readout mismatch --plan plan.csv measurements.csv
~~~

Make `measurements.csv` by retaining the plan columns and appending `x_i,x_j` for the two measured mismatch bits. Signed settings `1,2,3` denote X, Y and Z eigenstates with the indicated sign. Average the other inputs to independent maximally mixed states. Read a repeated site once and copy the answer. For direct Pauli-letter access omit `--readout mismatch` from both commands and record indicators of nonidentity letters. The plan is random by default. A small demonstration sample can yield a trivial bound.

For the higher-order letter assay, `order_audit.py --shots measurements.csv` expects columns `x0` through `x{order-1}` of nonidentity indicators from independent uniform site draws with replacement on each execution. Repeated draws must reuse the same letter. Use `--packing` with a JSON map from generator weight to the number of selected disjoint generators to exploit Sec. III A. In this mode include the integer minimum syndrome correction weight in a `leader` column. The program trusts the distance, disjointness of the supplied checks, independence of executions and sampling design. Its shot estimate uses floating-point Hoeffding arithmetic. Population weights and binomial moments use rational arithmetic.

### Pooled circuit audit

~~~sh
python -B code/circuit/pooled.py plan --qubits 144 --cycles 2 --shots 10
python -B code/circuit/pooled.py score --qubits 144 --cycles 2 --shots 2000000000 --double-clicks 663
~~~

These illustrate two separate uses. The second command scores the **planning count** for the Gross two-cycle pair entry in Table 4 and returns about 0.393956. It cannot be inferred from the ten example draws in the first command. On actual data specify the total number of independently planned executions and the observed number with both selected masks mismatching. The count is sufficient for a single prespecified design. Choosing a design after looking at outcomes or dropping shots invalidates this interpretation.

The pooled sampler uses operation indices from `circuit(code, noisy_cycles)` in `code/circuit/bb_pair_audit.py`. Each slot's ordered wires and its chosen mask are included. Mask 1 selects the first wire, 2 the second, and 3 their parity. The X sector reads in Z and the Z sector reads in X. Choose fresh independent signs. Probe all omitted inputs as in Sec. VI E. A weight-two parity requires trusted compression before its one-wire readout. Preparation and measurement flips occupy separate noise ports. The operational circuit must implement the stated Pauli process or the trusted conjugations of Sec. VI C. Access to the same port interactions, ideal termination and valid data distances are assumptions. Ordinary detector streams cannot be entered as double-click records.

### Gibbs and sequential examples

~~~sh
python -S -B code/gibbs_example.py
python -S -B code/adaptive.py
~~~

The first calculation assumes the interaction-strength promise in Sec. V C. The sample count is per site. The second uses exact rational transitions on surviving prefix counts for a uniformly random permutation of sites, independent across executions. Below any count threshold stop that execution without an alarm. Surviving every stage is an alarm. The small upper bound applies only on zero alarms.

### All-port calibration and decoder comparison

See [the weight-audit specification](code/circuit/PARALLEL_AUDIT.md) for its CSV format, exact calculation and sampled histograms. Table 4 uses the exact additive tail. A compressed weight plan cannot supply the detector history for decoder replay.

~~~sh
python -B code/circuit/planning.py
python -B code/circuit/parity.py --verify
python -B code/circuit/replay.py --out simulation.json
python -B code/circuit/replay.py --qubits 144 --cycles 2 --score observations.jsonl
~~~

The first command computes Table 4 pair results. The second verifies linear reconstruction for every circuit and sector. The third repeats the six Table 5 simulations. Each row lists paired counts in the order neither fails, full only, terminal only, both. The last command scores an independently acquired file. Add `--terminal` to score the terminal variant. The CLI prints an individual 95% upper bound for one prespecified decoder. Use simultaneous bounds or fresh validation data for selection.

Supply one JSON object per independent execution. Choose `sector` by a fresh fair X/Z draw before each shot. Prepare independent random signed Z eigenstates for X and X eigenstates for Z at all isolated port inputs. Measure in the same basis. Retain **all shots**, including zero mismatches. The `masks` list holds pairs of zero-based circuit operation index and nonzero binary mismatch mask, with the first wire in the low bit. Include every nonzero outcome on the relevant ports returned by `propagated_slots` in `bb_pair_audit.py`. These are all noisy CNOTs and data idles plus noisy opposite-type preparations and measurements. Omit zero masks and other operations. Missing measurements cannot be treated as zeros. The program cannot check assignment fairness, acquisition integrity or the shared joint noise assumption.

Two example lines follow. Operation zero is an X-ancilla preparation, so it enters the Z-error sector.

~~~json
{"sector":"X","masks":[]}
{"sector":"Z","masks":[[0,1]]}
~~~

Only detector information enters the decoder. The evaluator uses the terminal data to check the residual modulo stabilizers. Closing operations are ideal. Physical transfer under coherent noise requires the key protocol in Secs. VI C and VI D and the implementation error terms in Appendix H.4. Raw intact-device check records alone cannot be used as this input.


### Files and provenance

| Files under `code/` | Purpose |
|---|---|
| `order_audit.py`, `pair_audit.py`, `checks/test_order.py`, `checks/test_pair_audit.py` | Exact moments, signed scores, local-list perturbations and sampling |
| `keys.py`, `checks/test_keys.py`, `theory/check_keys.py` | Binary key synthesis, coherent two-round simulation and static compensation |
| `theory/check_hgp_conjugation.py` | Square and rectangular product identities over GF(2) |
| `theory/check_walls.py`, `theory/check_rotated_screening.py`, `theory/check_toric.py` | Finite geometry and local cleaning checks |
| `certificates/`, `checks/joint.csv` | Integer and rational witnesses for Table 6 and supporting checks |
| `path_certificate.py`, `checks/path_bounds.csv` | Weighted segments on the patch with perfect or repeated syndrome extraction |
| `circuit/bb_pair_audit.py`, `circuit/bb_pair_audit_results.json` | BB schedule, exact propagated weights, shot planning and alternative diagnostics |
| `circuit/rank_cost.py`, `circuit/rank_cost.json` | Independent binary rank computation for all six code and cycle combinations, including preparation and measurement ports |
| `circuit/pooled.py`, `circuit/test_*.py` | Prospective sampling, aggregate count scoring and tests |
| `gibbs_example.py`, `adaptive.py`, `checks/test_gibbs.py`, `checks/test_adaptive.py` | Conditional threshold, local resampling identities and screening costs |
| `circuit/planning.*`, `circuit/parallel_audit*` | Pair bounds, exact finite generating functions, quartic comparison and sampled XOR weights |
| `circuit/replay*`, `circuit/parity*` | Detector-based decoder, paired simulations, sparse scoring and parity circuits |
| `figures/figures.py` | Sources for Figures 2–5 |
| [figures/overview.py](code/figures/overview.py) | Schematic comparison in Figure 1 |
| [check_article.py](code/check_article.py) | Manuscript consistency checks |

In the original pair enumeration JSON, use `pooled_hook_design_cases` for the main results, `hook_design_cases` for split confidence allocation and `X/Z → hook_pair_design` for the exact coefficients of Appendix I. Each main case uses the data distances 12 and 18. Integer checks verify all propagated outcomes and representative bounds. The probability inversion uses SciPy for an initial estimate and directed decimal arithmetic for the tail check. Stored floating-point summaries are numerical approximations. Table 4 rounds upward.

The exploratory `design_cases` entries use a different decoder and pairs selected by detector graph distance or all visible pairs. Their distance fields separate the elementary propagation lower bounds 4 and 6 from externally supplied circuit-distance hypotheses 10 and 16. They are excluded from Table 4 and the main claims. Use the external-distance variants only when the circuit, permitted fault alphabet and boundaries have been verified to match. The code does not independently solve a minimum circuit-distance problem.

The schedule and data-code parameters follow [Bravyi et al.](https://arxiv.org/abs/2308.07915) and their [original implementation](https://github.com/sbravyi/BivariateBicycleCodes/blob/fa77e3333d3ec44c79d8f914dd24c040d1da471b/decoder_setup.py). The separate single-cycle circuit-distance comparison follows [Cheng, Guo and Pan, Supplementary Section 9.2](https://arxiv.org/abs/2611.08247). All circuit enumerations in this release run offline.
