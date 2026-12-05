# Parallel BB port audit

`parallel_audit.py` uses the BB schedule and the conservative binomial routines in `bb_pair_audit.py`. Run it with Python 3.10 or newer, NumPy and SciPy.

## Reference planning

Run both commands from the directory containing the script. The first regenerates the exact short-window calculation. The second also samples one million XOR-weight observations per sector and case, including the long-window controls at rate 0.001.

```text
python parallel_audit.py reference --cycles 1 2 --rates 0.0001 0.001 --output parallel_audit_exact.json
python parallel_audit.py reference --simulations 1000000 --output parallel_audit_results.json
```

For each port, the program reduces the projected terminal action modulo the same-sector stabilizer span and selects a low-weight representative for each class. It measures one mask for quotient rank one and both single-wire masks for rank two. `readouts_X_Z` counts measurement bits, including each two-wire parity as one result. A two-wire mask uses a trusted parity-collection gate or two separate same-basis readouts.

The count of interest is the number of executions on which the Hamming weight of the XOR of the representatives reaches the distance threshold. The event is contained in the upper tail of the sum of individual weights. `exact_additive_tails_X_Z_rounded_up` gives that tail under the iid reference, with exact integer generating-function arithmetic. `best_additive_quartic_block_population_cap` compares the best bound from the computed family of integer-nonnegative quartic majorants of the additive tail. The optional simulation estimates the XOR-weight histogram for each sector. The simulation intervals cover all generated case-and-sector probabilities jointly via Bonferroni. Their only use is to refine prospective planning.

Use a fair sector choice per execution. Each reported planning count is the conservative 95th percentile of the binomial count under the reference probability upper bound. The value at that count is twice the one-sided confidence endpoint, capped at one. When the reference upper bound comes from the optional simulation, its joint confidence applies to the planning calculation in addition to the separate confidence statement for an observed audit.

## Calibration transcript

```text
python parallel_audit.py plan --qubits 144 --cycles 2 --shots 1000 --output plan.csv
python parallel_audit.py score --qubits 144 --cycles 2 --shots 1000 --input observations.csv
```

Each plan row identifies one active port and lists its input wires in mask-bit order. `input_minus` has a one at each input wire prepared in the minus eigenstate of `basis`. Average omitted inputs to the maximally mixed state, preserve the original environment, and isolate all port outputs throughout calibration. Add an `observed` column to the plan after the experiment, without changing row order. Bit `j` in `observed` indicates whether the measured output parity differs from the input parity for mask `j` in `masks`, with bits starting at zero. A one-mask port gives an integer in 0–1 and a two-mask port gives an integer in 0–3. `score` evaluates the XOR event and reports the confidence bound based on the observed event count.
