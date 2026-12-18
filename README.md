# Positive Upper Rényi Dimension and Coherent Energy Obstructions for Multiplicatively Invariant Circle Measures

**Author:** Shiwei Chen (Nanjing Tech University)  
**ORCID:** [0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)  
**Contact:** `zabc@njtech.edu.cn`

## Overview

This repository contains the manuscript (`main.tex` / `main.pdf`) and exact integer/rational verification script (`verify_certificates.py`) proving unconditional positive upper Rényi dimension bounds for arbitrary multiplicatively invariant circle measures without entropy or ergodicity hypotheses:

1. **General multiplicatively independent pairs $(p, r)$:** Every $T_p, T_r$-invariant probability measure on $\mathbb{T}$ with a nonzero continuous part satisfies $\overline{D}_q(\mu) > 0$ for all $0 < q < 1/2$, and more generally $\overline{D}_q(\mu) > 0$ for all $0 < q < j/(j+1)$ under $j+1$ multiplicatively independent generators.
2. **Explicit numerical bound for $(2, 3)$:** An independent elementary incidence-and-energy proof yields $\overline{D}_q(\mu) \ge \max\{0, (\frac{1}{2} - \frac{q}{1-q})/8, (\frac{263}{525} - \frac{q}{1-q})/16\}$, giving $\overline{D}_{1/3}(\mu) \ge 1/16800$ and positivity for all $q < 263/788$.
3. **Conditional lower Rényi bounds, energy sieves, and finite-relaxation counterexample:** Lower Rényi dimension corollaries under polynomial Shannon entropy growth, unconditional divergence sieves for pinned connection energies and calibrated antisymmetric dyadic fields, and a projectively consistent family of finite-horizon continuous realizations.

## Verification

Run the exact verification script (Python 3.10+, standard library only, zero floating-point arithmetic):

```bash
python verify_certificates.py
```

## Building the PDF

```bash
tectonic main.tex
```
