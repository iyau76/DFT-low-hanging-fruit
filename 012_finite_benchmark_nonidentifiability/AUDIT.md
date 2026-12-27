# Audit of `012_finite_benchmark_nonidentifiability`

## Scope and theorem status

Every theorem proved in `main.tex` (Proposition 1, Theorem 2, Theorem 3, and Corollary 4) is **unconditional** inside this self-contained note: it does not invoke external unpublished preprints for exact atomic exchange or exact periodic exchange. Specifically:

- **Proposition 1** proves exact translation, rotation, and uniform coordinate scaling invariance, global bounds $1 \le F_\eta \le 1.804$, separated-fragment additivity, and the uniform slow-periodic expansion $F_\eta[n_\delta] = 1 + \frac{10}{81}s[n_\delta]^2 + O(\delta^4)$. We explicitly note in Remark~1 that identifying $\mu = 10/81$ with exact periodic exchange relies on the standard second-order gradient expansion of Antoniewicz–Kleinman (1985) and Svendsen–von Barth (1996).
- **Theorem 2** proves the two-term asymptotic expansion of $E_{x,F}[n_Z] - E_{x,\mathrm{Dirac}}[n_Z]$ on the *interacting* spherically symmetric neutral Coulomb ground-state density $n_Z$, relying only on published classical theorems: Solovej–Spitzer (2003) Scott correction bounds, Lieb–Simon (1977) Thomas–Fermi theory, Lieb–Thirring (1975), Lieb–Oxford (1981), Feynman–Kac (Simon 2005), and Gilbarg–Trudinger (1983) local subsolution estimates.
- **Theorem 3 & Corollary 4** prove exact non-identifiability of both $(\eta, C_0) \in (0,\infty)\times\mathbb{R}$ from exact agreement with PBEsol (or any bounded smooth GGA with $\mu=10/81$) on all densities of mass $\le N_0$ and on uniform neighborhoods of any finite list of smooth positive periodic densities.

## Machine-checked components (`certify.py`)

`certify.py` runs in isolated mode (`python -I -B certify.py`) using `sympy` and `python-flint` (160-bit Arb) and verifies:
1. Exact 3D Yukawa kernel normalizations $W_2[1]=1$, $W_3[1]=1/4$, exact Fourier multipliers $e^{-|q|/k}$ and $\frac{1+|q|/k}{4}e^{-|q|/k}$, exact uniform-gas charge invariant $\mathcal{N}_{\mathrm{UEG}} = 8/3$, and algebraic Lieb–Oxford / monotonicity bounds on $T_\eta$.
2. Exact scaling exponents under $n_\lambda(x) = \lambda^3 n(\lambda x)$ and explicit periodic uniform-neighborhood upper bounds on $\mathcal{N}$.
3. Exact 160-bit Arb slow-periodic cosine-modulated 3D evaluation verifying $|B-1|=O(\delta)$, $g = O(\delta^4)$, $\mathcal{N} \to 8/3$, and $(F_\eta[n_\delta]-1)/(\frac{10}{81}s^2) \to 1 + O(\delta^2)$ down to $\delta = 10^{-4}$.
4. Exact Scott-core bound $\mathcal{N}(z) \ge 81^{-1}\int_{|y|\le r} m_Z(y)\,dy$, exact dyadic-shell integral $-\frac{4\eta}{3\pi^2}Z\ln Z$, and logarithmic divergence of the inner-band linear shift $\Delta C_F(A)\to\pm\infty$ as $A\to\infty$.

Infinite-dimensional operator analysis (Feynman–Kac heat bounds, coherent-state wave-packet localization, and elliptic subsolution estimates) is proved analytically in `main.tex`.
