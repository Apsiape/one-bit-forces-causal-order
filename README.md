# One bit of memory per laboratory forces a mixture of fixed causal orders

## Unlimited reuse when each laboratory chooses its visit order

Seth Douglas and Nidhal Mghirbi. Preprint, version 1.0.0, 23 December 2026. [Archive DOI](https://doi.org/10.5281/zenodo.25578881) (all versions); version 1.0.0: [10.5281/zenodo.25578882](https://doi.org/10.5281/zenodo.25578882). The archive holds exactly the files in `paper/`.

## Abstract

Which processes allow unlimited reuse? Suppose each laboratory independently chooses its visit order in advance and can retain one classical bit between visits. On fixed finite spaces, exactly the mixtures of fixed causal orders qualify. At each length, one joint process must work for all allowed schedules and give the prescribed marginal at each use under depolarizing discard. Uses may be correlated. At every length, one bit and independent cyclic rotations impose exactly the normalization conditions of arbitrary joint operations. We give sharp worst-case distance exponents for finite reuse on suitable fixed spaces. With no memory or a common visit order, every process can be repeated. If visits can move only a bounded number of places, some processes outside the mixture set remain reusable even with unlimited quantum memory. Now consider a single exchangeable sequence with distinct parties across trials. Causal separability at arbitrarily large lengths forces almost every draw from its representing law to be causally separable. For each fixed N ≥ 2, separability through N trials need not suffice.

## Archive contents

- `paper/` contains the manuscript PDF (`main.pdf`), the LaTeX sources (`main.tex` and the section files it includes), the plain-text abstract (`abstract.txt`), the arXiv build file (`00README.json`) and the full check output (`replay.txt`).
- `paper/anc/` contains five exact check programs (Python 3.11 or later, standard library only). Appendix G of the paper and `paper/README.md` list what each checks and the expected results.
- The root contains citation metadata, licensing information and `SHA256SUMS`, the SHA-256 digest of every distributed file except the checksum list itself. Verify it from the root with `sha256sum -c SHA256SUMS`.

## Build and checks

Run pdfLaTeX four times on `paper/main.tex` (the figures use TikZ; the bibliography is in the source):

```sh
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex   # four times
```

Checks, from `paper/`:

```sh
python -I -B anc/check_quantum.py   # and likewise anc/check_schedules.py, anc/switch.py, anc/qubits.py, anc/votes.py
```

## Note on AI assistance

The language models Claude Opus 5.5 and GPT-6.3 Astra assisted with this work; the authors take responsibility for every claim (see "How this work was done" in the paper).

## Citation and license

Douglas, Seth, and Nidhal Mghirbi (2026). *One bit of memory per laboratory forces a mixture of fixed causal orders: Unlimited reuse when each laboratory chooses its visit order*. Version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.25578882. [Citation metadata](CITATION.cff)

Paper and documentation are licensed under CC BY 4.0; the check programs under MIT. [Licensing details](RIGHTS.md)
