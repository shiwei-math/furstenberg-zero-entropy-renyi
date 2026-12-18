# Positive upper Rényi dimension and dyadic energy bounds for multiplicatively invariant circle measures

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25377656.svg)](https://doi.org/10.5281/zenodo.25377656)

- **Archival Zenodo DOI:** [10.5281/zenodo.25377656](https://doi.org/10.5281/zenodo.25377656)

**Shiwei Chen**\
Nanjing Tech University, Nanjing 211816, China\
[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) · [ORCID 0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)\
December 18, 2026 · MSC 2020 37A44, 28A80, 11K55

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact finite checks](verify_certificates.py) · [Citation](CITATION.cff)

## Results and scope

Let $T_d x=dx\bmod 1$ on the circle. A probability has a nonzero continuous part if it gives positive mass to the complement of its atoms.

- **Upper Rényi dimension (Theorem 1.1).** For multiplicatively independent integers $p,r\ge2$, every jointly invariant probability $\mu$ with a nonzero continuous part satisfies $\overline D_q(\mu)>0$ for $0<q<1/2$. The generators may share prime factors, and no ergodicity or positive entropy is assumed. For $j+1$ multiplicatively independent generators, every jointly invariant probability with a nonzero continuous part satisfies $\overline D_q(\mu)>0$ for $0<q<j/(j+1)$.
- **Explicit constants for doubling and tripling (Theorem 1.2).** Under the same continuous-part hypothesis, an incidence argument independent of Habegger's theorem uses Rhin's exponent and gives, for every $0<q<1$,

$$
\overline D_q(\mu)\ge\max\left\{0,\frac{1/2-q/(1-q)}{8},\frac{263/525-q/(1-q)}{16}\right\}.
$$

The last term is positive for $0<q<263/788$ and equals $1/16800$ at $q=1/3$.

- **Lower dimension bounds under Shannon growth (Corollary 1.3).** Gives a stronger limsup bound under a hypothesis on the upper growth exponent of Shannon entropy, and liminf conclusions under growth estimates at all sufficiently large depths.
- **Dyadic energy divergence and upper budget (Theorem 1.4(1)–(2)).** For doubling and tripling, Theorem 1.4 gives weighted divergence for the pinned minima when $\mu$ has a nonzero continuous part and a pin has nonzero imbalance, and for calibrated fields when $\mu$ is atomless. Reverse forecasts of an atomless zero-entropy law are calibrated and have unweighted energy sum at most $8\ln 3$ for every jointly invariant law.
- **Nearly invariant finite horizons (Theorem 1.4(3)).** For the half-circle pin, an explicit purely atomic invariant law with imbalance $1/2$ admits, at every horizon $h$, an absolutely continuous probability realizing its exact $6^h$-cell table with simultaneous total-variation invariance error at most $1/h$ under both $\times 2$ and $\times 3$.
- **Open questions.** For two generators, unconditional positivity of the lower dimension, upper-dimension positivity for $1/2\le q<1$ without further assumptions, and Furstenberg's measure rigidity conjecture remain open.

## Exact verification

The paper proves the dynamical and analytic results using the cited inputs. The companion script tests finite instances and arithmetic identities with integers and rational numbers. It requires Python 3.10 or later and only the standard library.

| Group | Checks and selected results |
| --- | --- |
| `PACKET` | 128 commuting rows, normalized coordinates and separations, six dyadic shells, and a multiplicity histogram with 45 double sums for $(6,12)$. |
| `TRACE` | 6,859 triples, mixed convolution, level size 80, third energy 10,381 and trace 8,848. |
| `RATES` | Exponents $62/25$, $1/1050$, $263/525$, $263/788$ and $1/16800$, parameter checks for $1\le j\le10$, and six-cell tail $50/1513$ with capping and Shannon inequalities. |
| `HOST` | 510 frequency tests and exact Parseval for a trimmed block. Retained mass $95/128$, minimum $183/2048$, maximum $191/2048$. |
| `NESTED` | 27,386 cell entries across horizons 1 through 5, coarsenings, pushforwards, and smoothing shifts. Final first and minimum masses $38881/77760$ and $1/77760$. |
| `PINNED` | 189 signed edges for $0\le k\le5$, exact minimizers including $C_2=2418/8035$, direct integration and forecast decomposition. Additional trials on four mixtures with Haar measure. |
| `COLUMNS` | 106,560 rectangle readings and 4,356 changed columns, plus reverse decoding for 4,096 rule and word pairs. |

The script compares all seven groups with `EXPECTED` before printing any results. Run these commands from the repository root.

| Command | Expected exit | Expected result |
| --- | ---: | --- |
| `python -B verify_certificates.py` | 0 | All seven groups and `PASS cases=7` |
| `python -B -O verify_certificates.py` | 1 | Refusal because assertions are disabled |
| `python -B verify_certificates.py --mutate` | 1 | An assertion reports that a corrupted tripling carry changes pinned energy at $k=3$, $3u+e=8$ |
| `python -B verify_certificates.py --unknown` | 2 | Usage message |

Only the empty argument list and a single `--mutate` are accepted. The mutation flips one sign while preserving all masses, so the signed sum disagrees with direct integration.

## Building and citing

Run `tectonic main.tex` to build the PDF. This revision was checked with Tectonic 0.17.0 and CPython 3.14.4. The bibliography is included in the source. [SHA256SUMS.txt](SHA256SUMS.txt) records the distributed files. To check their bytes with GNU Coreutils, run `sha256sum -c SHA256SUMS.txt`.

[CITATION.cff](CITATION.cff) lists the manuscript as the preferred citation. The date identifies this manuscript revision. The [MIT license](LICENSE) covers the manuscript source, PDF, documentation and verification code.

Generative language models assisted with mathematical exploration, proof checking, manuscript editing, and preparation of the verification code. The author takes full responsibility for the statements, proofs, references, and code.
