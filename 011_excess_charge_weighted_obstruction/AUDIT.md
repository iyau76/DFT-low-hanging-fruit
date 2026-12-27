# Audit of `011_excess_charge_weighted_obstruction`

## Scope and dependency split

| Component | Proof type | External dependencies |
|---|---|---|
| Theorem 1: exact $\beta_s$ ($1<s\le 3.1$), $s=5$ symmetry breaking, $\lim_{s\to\infty}\beta_s = 1/2$ | Analytic PDE/variational + 160-bit Arb (`Stage 1`) | None |
| Theorem 2: universal obstruction ($N/Z \to 1/c \approx 1.024022 > 1$) | Analytic construction + exact SymPy radical verification (`Stage 1`) | None |
| Theorem 3 (first four linear bounds, $Z\ge 4$) | Analytic Pauli/spectral reduction + exact integer Neumann index (`Stage 2`) + five exact bivariate Bernstein certificates (`Stage 3`) | None |
| Theorem 3 (last two $O(Z^{1/3})$ bounds, $Z\ge 4$) | Analytic virial/oscillator $R^{-1}$ bound + 160-bit Arb endpoint checks (`Stage 4`) | Hundertmark–Pattakos–Schulz (`arXiv:2504.18487`), Lemmas 5.9 and A.8 |
| Theorem 4: $N_c(Z)\ge 4 > Z+1$ on $Z\in[2.98705, 3)$ | Convexity of $F_3(Z)=\sqrt{-E_3(Z)}$ + exact integer-interval Rayleigh quotient (`Stage 5`) | Shelley–Yang–Tartakovsky (`HexagonMath 2611.00325v1`), $E_3(2)\ge -2.903724674$ and $E_3(3)\ge -7.493955380$ |

## Verification contract

- `certify.py` checks `__debug__` (assertions active) and runs in isolated mode (`python -I -B certify.py`) using only `sympy`, `python-flint`, and the Python standard library.
- `modes.json` is an untrusted candidate input verified strictly by exact bivariate Bernstein positivity; floating-point optimization plays no role in certification.
- `li_witness.json` stores the 150 integer rows of `li4-anion/source/checks/li_anion/witness.txt` from Shelley, Tartakovsky, and Yang (Zenodo `10.5281/zenodo.24130570` v0.2.1, CC BY 4.0). `Stage 5` reconstructs the exact ASCII file and verifies its SHA-256 digest (`e8d6c204910384d1be42937d5a0189825a801185457f068cf7a177e636411a7f`) before evaluating the Rayleigh quotient in exact integer interval arithmetic.
- What is **not** mechanically checked: infinite-dimensional analysis (HVZ exponential decay, $H^1$ point-capacity core density, Lebesgue dominated convergence in Legendre series, and the two external results cited in the table above).
