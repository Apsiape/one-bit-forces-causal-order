# One bit of memory per laboratory forces a mixture of fixed causal orders

*Unlimited reuse when each laboratory chooses its visit order*

Seth Douglas and Nidhal Mghirbi · 24 December 2026 · [doi:10.5281/zenodo.25578881](https://doi.org/10.5281/zenodo.25578881)

[Read the article](main.pdf). Figure 1 compares the access rules. [Rozhkov](https://doi.org/10.5281/zenodo.24935066) established the unlimited-extension criterion for joint access. One bit per laboratory and independently chosen cyclic rotations suffice to impose those normalization tests. Sections 4–5 prove the one-bit theorem, section 6 treats the marginal question of Jia and Sakharwade, and section 11 treats the exchangeability question of Costa, Barrett and Shrapnel. Section 10 gives sharp bounds for restricted schedules. The normalized operator for one use is the object classified by unlimited reuse. Appendix A concerns a uniformly sampled block.

## Build the PDF

This folder contains the LaTeX files, the build manifest and all five programs (in `anc/`). Run the following command four times in this folder with TeX Live 2025 or a compatible distribution. The figures and bibliography are in the sources.

```text
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

## Reproduce the checks

Run these commands in the directory containing `main.tex` with Python 3.11 or later. The programs use the standard library, take no data files and use no randomness.

```text
python -I -B anc/check_quantum.py
python -I -B anc/check_schedules.py
python -I -B anc/switch.py
python -I -B anc/qubits.py
python -I -B anc/votes.py
```

- `check_quantum.py` tests the sign register, noisy and erased links, channel spans, marginal witnesses, separate-party orders and product moments. The largest matrix dimension is 256.
- `check_schedules.py` tests visit orders, flags, majority scores, centered products, symmetric subspace dimensions, reversed subsequences and interval sums.
- `switch.py` tests link compressions, control eigenvalues and the three access rules on every pair of four-qubit Pauli strings.
- `qubits.py` checks the exact reduction, characteristic polynomial and endpoints. It evaluates the two-use entropy minima numerically.
- `votes.py` checks all 262,144 records per three-use example. It rejects a deliberately miscalibrated vote and certifies the 301-use interval by rational arithmetic. The final logarithms and large-length comparisons use floating point.

Appendix G gives the expected results and precision. [Full replay output](replay.txt) includes the additional numerical comparisons. All assertions must remain enabled. The proofs of the general claims are in the paper.
