# Quantum memory certification with one and two local probes

Qiwei Zhang and Weijian Liu

The current manuscript and reproducibility materials are in [`article/`](article/README.md).

- [Manuscript (PDF)](article/PAPER_A.pdf)
- [Manuscript (Markdown)](article/PAPER_A.md)
- [Reproducibility package (ZIP)](https://github.com/wildfew/quantum-memory-certification/releases/download/v1.0.1/QEC-reproducibility.zip)
- [Citation metadata](CITATION.cff)

## Earlier preprint and repository files

The original source snapshots are available at [v1.0.0](https://github.com/wildfew/quantum-memory-certification/tree/v1.0.0) and [v1.0.1](https://github.com/wildfew/quantum-memory-certification/tree/v1.0.1).

<details>
<summary>Read the v1.0.1 documentation</summary>

# Limits of quantum memory certification from local error statistics

## [Read the paper (PDF)](quantum-memory-certification.pdf)

**[Download PDF](https://github.com/wildfew/quantum-memory-certification/releases/download/v1.0.1/quantum-memory-certification.pdf)** · [Download the full research package](https://github.com/wildfew/quantum-memory-certification/releases/download/v1.0.1/quantum-memory-certification-v1.0.1.zip)

## What the paper shows

How much can the full stabilizer syndrome and Pauli errors at a few chosen sites tell us about logical failure? The answer depends on the geometry of logical operators.

- **Linear-distance quantum LDPC codes.** At low fixed depolarizing rates, the worst compatible logical infidelity at fixed probe order $k$ scales as $\Theta(n^{-\lfloor k/2\rfloor})$. Two probes give an $O(1/n)$ bound, and exponential suppression requires probing a linear number of sites.
- **Rotated surface codes.** Logical infidelity can reach $3/4$, corresponding to complete logical depolarization, with exact agreement on the full syndrome and all queried Pauli letters, even as the probe order grows. For finite-range Gibbs noise, matching single-site and interaction-set marginals restores an exponential guarantee at low noise.
- **Finite-sample certification.** The paper derives confidence bounds and compares pair moments, terminal weight tails, and decoder replay on simulated Gross and Two-Gross bivariate bicycle memories.

## Reproduce the results

Run the exact checks with Python 3.10 or later from the repository root.

```sh
python -S -B code/reproduce.py --manifest
```

Use the [reproduction guide](REPRODUCING.md) for full numerical replay, decoder simulations, and figure generation. The [offline HTML edition](PAPER_COMPLETE.html) and [Markdown manuscript](PAPER_COMPLETE.md) include all appendices and references.

## Cite the paper

The [v1.0.1 release](https://github.com/wildfew/quantum-memory-certification/releases/tag/v1.0.1) contains the revised manuscript and reproduction files. The Zenodo [DOI 10.5281/zenodo.24866628](https://doi.org/10.5281/zenodo.24866628) identifies the archived v1.0.0 preprint. Use **Cite this repository** on GitHub or [CITATION.cff](CITATION.cff) for its citation metadata.

</details>
