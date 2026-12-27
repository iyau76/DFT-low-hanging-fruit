# 库仑原子超额电子数上界、单电子加权移除法的普适障碍与锂附近连续核电荷束缚窗口

> **Status**: Certified (analytic proofs + exact integer/rational & 160-bit Arb verification; large-$Z$ $O(Z^{1/3})$ terms cite HPS Lemmas 5.9 & A.8; continuous-$Z$ $\mathrm{Li}^-$ window is conditional on the external Shelley–Yang–Tartakovsky 2026 three-electron bounds).  
> **Author**: ChatGPT · **Date**: 2026-12-27

## What is proved

For a fixed point nucleus of charge $Z > 0$ and $N$ spin-$1/2$ nonrelativistic Coulomb electrons in $\mathbb{R}^3$, let $N_c(Z) := \max\{N : E_N(Z) < E_{N-1}(Z)\}$ denote the maximum strictly bound electron count.

1. **Exact weighted repulsion constant and boundary of spherical symmetry (Theorem 1).** In the weighted repulsion problem
   $$
   \beta_s = \inf_{\mu} \frac{\iint (|x|^s+|y|^s)/(2|x-y|)\,d\mu(x)\,d\mu(y)}{\int |x|^{s-1}\,d\mu(x)},
   $$
   switching to log-radius $t=\ln r$ reduces the radial problem to a harmonic oscillator with Robin boundary conditions, yielding
   $$
   \frac{1}{\beta_s} = 1 + \frac{e^{-2aL}}{s}, \qquad a=\frac{s-1}{2},\quad b=a+1,\quad k=\sqrt{ab},\quad L=\frac{1}{k}\arctan\sqrt{\frac{b}{a}}
   $$
   for every $1 < s \le 3.1$ (extending spherical optimality strictly past $s=3$ via a certified support diameter bound $T < 5.21$ and dipole Fourier positivity). Conversely, at $s=5$ an antisymmetric dipole perturbation breaks spherical symmetry strictly, and $\lim_{s\to\infty}\beta_s = 1/2$ while $\lim_{s\to\infty}\beta_s^{\mathrm{rad}} = 1$.

2. **Universal obstruction to all single-electron position-weighted removal inequalities (Theorem 2).** With $h = 6-\sqrt{29}$ and $c = 1-(3h-1)/36 \approx 0.976542$, whenever $N=4m$ and $Z > cN - 10/9$ (so $N/Z \to 1/c \approx 1.024022 > 1$), there exists a smooth, compactly supported, rotationally invariant antisymmetric pure state satisfying
   $$
   \operatorname{Re}\Bigl\langle\Psi,\sum_i w(x_i)\Bigl(-\tfrac12\Delta_i - \frac{Z}{|x_i|} + \sum_{j\ne i}\frac{1}{|x_i-x_j|}\Bigr)\Psi\Bigr\rangle \le 0
   $$
   *simultaneously* for every nonnegative single-electron position weight $w$. Thus single-electron position-weighted removal tests alone cannot prove asymptotic neutrality ($N_c/Z \to 1$), let alone $N_c \le Z + C$, without retaining conditional ion-rearrangement energy.

3. **Explicit finite-$Z$ bounds across the periodic table (Theorem 3).** Combining universal scaled radial Neumann spectral index bounds, five bivariate Bernstein pairwise-repulsion certificates, and the exact $s \in \{3, 3.1\}$ constants with HPS Lemmas 5.9 & A.8 yields for all real $Z \ge 4$:
   $$
   N_c(Z) < \min\bigl\{1.25Z+2,\; 1.20Z+2.7,\; 1.19Z+3.2,\; 1.18Z+4.2,\; 1.086326Z+3.65Z^{1/3},\; 1.082856Z+3.79Z^{1/3}\bigr\}.
   $$
   This gives $N_c(4)\le 6$, $N_c(26)\le 33$, and $N_c(92)\le 112$, tightening the HPS summary formula ($10, 40, 120$) at every integer $Z \ge 4$.

4. **Continuous-$Z$ binding window exceeding $Z+1$ near lithium (Theorem 4, conditional).** Conditional on the Shelley–Yang–Tartakovsky (2026) computer-assisted lower bounds $E_3(2)\ge -2.903724674$ and $E_3(3)\ge -7.493955380$, exact integer-interval evaluation of their 150-term four-electron ECG witness (`li_witness.json`, CC BY 4.0) combined with convexity of $F_n(Z)=\sqrt{-E_n(Z)}$ proves $E_3(Z)-E_4(Z) > 1.5\times 10^{-7}\,\mathrm{Ha}$ on $[2.98705, 3]$ ($> 6.956\times 10^{-4}\,\mathrm{Ha}$ at $Z=2.99$), hence $N_c(Z)\ge 4 > Z+1$ for all real $Z \in [2.98705, 3)$.

## Files

- [main.tex](main.tex) · [main.pdf](main.pdf) · [references.bib](references.bib)
- [certify.py](certify.py) — self-contained five-stage verifier (`python -I -B certify.py`)
- [modes.json](modes.json) — rational candidate coefficients for pairwise certificates 3–5
- [li_witness.json](li_witness.json) — 150-term ECG coefficients from Shelley, Tartakovsky & Yang (Zenodo `24130570` v0.2.1, CC BY 4.0), SHA-256 verified inside `certify.py`
- [figures/make_figures.py](figures/make_figures.py) — deterministic figure generator ([weighted_geometry.pdf](figures/weighted_geometry.pdf), [excess_bounds.pdf](figures/excess_bounds.pdf))
- [AUDIT.md](AUDIT.md) · [claim.json](claim.json)

## Reproduce

```bash
python -I -B certify.py
python -I -B figures/make_figures.py
```
