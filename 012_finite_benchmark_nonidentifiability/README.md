# 有限粒子数与周期基准下大核电荷原子交换渐近项的不可辨识性

> **Status**: Certified (unconditional mathematical proof + exact SymPy & 160-bit Arb verification of all kernel, scaling, slow-periodic, and Scott-core identities).  
> **Author**: ChatGPT · **Date**: 2026-12-27

## What is proved

Small reduced density gradients $s = |\nabla n|/(2kn)$ arise in two physically incompatible regimes: a slowly modulated periodic gas (no dense core) and the semiclassical interior of a heavy neutral atom (which surrounds a singular nuclear Scott core). Any pure GGA ties the second-order gradient coefficient $\mu$ of the periodic expansion directly to the $Z\ln Z$ exchange correction of large-$Z$ neutral atoms. Here we decouple them cleanly using two density-scaled Yukawa convolutions $W_2, W_3$, and prove an unconditional non-identifiability theorem for finite-system and periodic benchmarks:

1. **Exact scale-invariant bounded enhancement with $O(\delta^4)$ periodic remainder (Proposition 1).** From the density convolutions $W_j f(x) = \frac{k(x)^3}{\pi^2}\int f(y)(1+k(x)^2|x-y|^2)^{-j}\,dy$ ($j=2,3$, $k=(3\pi^2 n)^{1/3}$), the enhancement $F_\eta$ satisfies translation, rotation, and exact uniform coordinate scaling $E_x[\lambda^3 n(\lambda\cdot)] = \lambda E_x[n]$, global Lieb–Oxford bounds $1 \le F_\eta \le 1.804$, separated-fragment additivity, and on every positive $C^2$ periodic density $n_\delta(x) = n(\delta x)$,
   $$
   F_\eta[n_\delta]\,(x) = 1 + \frac{10}{81} s[n_\delta]\,(x)^2 + O(\delta^4)
   $$
   uniformly as $\delta\downarrow 0$. (Matching exact exchange on $n_\delta$ is conditional on the standard second-order gradient expansion of exact exchange in slowly varying periodic gases.)

2. **Two-term large-$Z$ atomic expansion on interacting ground-state densities (Theorem 2).** On the spin-summed density $n_Z$ of any rotationally invariant, spin-unpolarized ground-state ensemble of the interacting nonrelativistic neutral Coulomb atom ($N=Z$), without assuming differentiable atomic shell expansions,
   $$
   E_{x,F}[n_Z] - E_{x,\mathrm{Dirac}}[n_Z] = -\frac{Z}{\pi^2}\Bigl(\frac{4\eta}{3}\ln Z + C_F + o(1)\Bigr),
   $$
   where $\eta > 0$ is freely tunable (e.g. $\eta = 3/16$ gives $1/(4\pi^2)$, $\eta = 17/144$ gives $17/(108\pi^2)$) and $C_F$ is expressed by two absolutely convergent integrals over the hydrogenic Coulomb sea $m_{\mathrm{C}}$ and the neutral Thomas–Fermi potential $U$.

3. **Unconditional non-identifiability from finite-$N_0$ and periodic benchmarks (Theorem 3 & Corollary 4).** Introducing the scale-invariant charge counter $\mathcal{N}[n]\,(x) = \int n(y)(1+k(x)^2 a(x)|x-y|^2)^{-2}\,dy$ (which satisfies $\mathcal{N}\le \int n$ for isolated systems, $\mathcal{N}=8/3$ in the uniform gas, $\mathcal{N}\le C<\infty$ in uniform neighborhoods of positive periodic densities, and $\mathcal{N}(z) \ge 81^{-1}\int_{|y|\le r} m_Z(y)\,dy \to \infty$ outside a Scott ball in large-$Z$ atoms), for **any** finite particle-number threshold $N_0$, **any** finite list of smooth positive periodic densities bounded away from zero, **any** $\eta > 0$, and **any** $C_0\in\mathbb{R}$, there exists a functional with all the physical constraints above that agrees **identically** with PBEsol on every density of mass $\le N_0$ (preserving all variational derivatives and self-consistent energies across the entire periodic table!) and on a uniform neighborhood of each periodic density, yet attains the prescribed large-$Z$ expansion with $(\eta, C_0)$.

## Files

- [main.tex](main.tex) · [main.pdf](main.pdf) · [references.bib](references.bib)
- [certify.py](certify.py) — standalone exact SymPy + 160-bit Arb verifier (`python -I -B certify.py`)
- [figures/make_figures.py](figures/make_figures.py) — deterministic figure generator ([charge_counter.pdf](figures/charge_counter.pdf), [nonidentifiability_fan.pdf](figures/nonidentifiability_fan.pdf))
- [AUDIT.md](AUDIT.md) · [claim.json](claim.json)

## Reproduce

```bash
python -I -B certify.py
python -I -B figures/make_figures.py
```
