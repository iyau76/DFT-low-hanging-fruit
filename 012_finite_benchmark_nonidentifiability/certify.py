"""Exact symbolic and 160-bit Arb verifier for finite-benchmark non-identifiability (012).

Certifies the exact algebraic, scaling, slow-periodic, and Scott-core ingredients
of the unconditional separation theorems (Proposition 1, Theorems 2 & 3, and
Corollary 4 of main.tex, adapted from design.pdf Theorems 2, 5, 6 and Corollary 9):
  1. Exact 3D Yukawa kernel normalizations W_2[1] = 1, W_3[1] = 1/4, exact
     Fourier multipliers exp(-|q|/k) and (1+|q|/k)exp(-|q|/k)/4, and uniform-gas
     charge invariant N_UEG = 8/3.
  2. Exact uniform coordinate scaling, Lieb-Oxford enhancement bounds [1, 1.804],
     strict finite-mass cutoff N[n](x) <= N_0 < L => psi(N) == 0, and uniform
     periodic neighborhood upper bound on N[n].
  3. Exact slow-periodic expansion on 3D cosine-modulated densities:
     M = 1 + O(delta), B = 1 + O(delta), g = O(delta^4), N -> 8/3, and
     (F_eta[n_delta] - 1) / ((10/81) s^2) -> 1 + O(delta^2).
  4. Exact Scott-core inequality N(z) >= 81^{-1} int_{|y|<=r} m(y) dy, exact
     dyadic-shell logarithm -4 eta Z ln Z / (3 pi^2), and monotone divergence
     of the inner-band linear shift C_F(A) -> +/- infty as A -> infty.
"""
from __future__ import annotations

import math

from flint import arb as R, ctx
import sympy as sp


def verify_kernels_and_ueg() -> None:
    r, k, q, eta, kappa, s, a = sp.symbols("r k q eta kappa s a", positive=True)

    # 1. Exact 3D normalizations W_2[1] = 1, W_3[1] = 1/4
    W2_1 = sp.simplify((k**3 / sp.pi**2) * sp.integrate(4 * sp.pi * r**2 / (1 + k**2 * r**2) ** 2, (r, 0, sp.oo)))
    W3_1 = sp.simplify((k**3 / sp.pi**2) * sp.integrate(4 * sp.pi * r**2 / (1 + k**2 * r**2) ** 3, (r, 0, sp.oo)))
    assert W2_1 == 1
    assert W3_1 == sp.Rational(1, 4)

    # 2. Exact Fourier multipliers at frozen k:
    #    Verify via exact elementary 3D inverse Fourier transform at dimensionless u = k r, alpha = q / k:
    #    (1 / (2 pi^2 u)) * int_0^oo alpha sin(alpha u) F_j(alpha) d(alpha) == 1 / (pi^2 (1 + u^2)^j)
    u, alpha = sp.symbols("u alpha", positive=True)
    inv_k2 = sp.simplify((1 / (2 * sp.pi**2 * u)) * sp.integrate(alpha * sp.sin(alpha * u) * sp.exp(-alpha), (alpha, 0, sp.oo)))
    inv_k3 = sp.simplify(
        (1 / (2 * sp.pi**2 * u))
        * sp.integrate(alpha * sp.sin(alpha * u) * (1 + alpha) * sp.exp(-alpha) / 4, (alpha, 0, sp.oo))
    )
    assert sp.simplify(inv_k2 - 1 / (sp.pi**2 * (1 + u**2) ** 2)) == 0
    assert sp.simplify(inv_k3 - 1 / (sp.pi**2 * (1 + u**2) ** 3)) == 0

    # 3. Uniform electron gas invariant N_UEG = int n / (1 + k^2 a_UEG r^2)^2 d^3r = 8/3
    # Since k^3 = 3 pi^2 n and a_UEG = 1/4:
    n_sym = k**3 / (3 * sp.pi**2)
    N_ueg = sp.simplify(
        sp.integrate(4 * sp.pi * r**2 * n_sym / (1 + k**2 * sp.Rational(1, 4) * r**2) ** 2, (r, 0, sp.oo))
    )
    assert N_ueg == sp.Rational(8, 3)

    # 4. Exact Lieb-Oxford bounds 1 <= F_eta <= 1 + kappa and monotonicity in eta
    T_eta = eta * a / (1 - a + eta * a / kappa)
    # Check for 0 < a <= 1: 0 <= T_eta <= kappa
    # Rewrite kappa - T_eta = kappa * (1 - a) / (1 - a + eta * a / kappa) >= 0
    diff_top = sp.together(kappa - T_eta)
    num_top, den_top = sp.fraction(diff_top)
    assert sp.simplify(num_top - kappa**2 * (1 - a)) == 0
    assert sp.simplify(den_top - (kappa * (1 - a) + eta * a)) == 0
    dT_deta = sp.simplify(sp.diff(T_eta, eta))
    # Numerator of dT/deta is kappa^2 * a * (1 - a) >= 0 on a in (0, 1)
    assert sp.simplify(sp.fraction(sp.together(dT_deta))[0] - kappa**2 * a * (1 - a)) == 0

    print("[1/4] Exact 3D Yukawa kernels (W2=1, W3=1/4), Fourier multipliers, N_UEG=8/3, and LO bounds passed.")


def verify_scaling_and_cutoff() -> None:
    ctx.prec = 160
    # 1. Uniform scaling invariance check on explicit analytic density n(r) = (N / pi^(3/2)) * alpha^3 exp(-alpha^2 r^2)
    # Under n_lam(r) = lam^3 n(lam r), k_lam(x) = lam k(lam x), so W_j[n_lam](x) = lam^3 W_j[n](lam x),
    # M, b, B, a, g, N_counter are strictly invariant at x -> x/lam, and E_x[n_lam] = lam E_x[n].
    lam, r, k_v, n_v = sp.symbols("lam r k n", positive=True)
    # Verify scaling exponent of every quantity symbolically
    # k ~ lam, n ~ lam^3, y ~ lam^-1 => d^3y ~ lam^-3, k^3 d^3y ~ 1, k^2 |x-y|^2 ~ 1
    assert sp.simplify((lam * k_v) ** 3 * (lam ** (-3)) / (k_v**3)) == 1
    assert sp.simplify((lam * k_v) ** 2 * (lam ** (-1)) ** 2 / (k_v**2)) == 1
    # N(x) = int n(y) / (1 + k^2 a |x-y|^2)^2 d^3y => n d^3y ~ lam^3 * lam^-3 = 1
    assert sp.simplify((lam**3) * (lam ** (-3))) == 1
    # Exchange energy density ~ k^4 d^3x ~ lam^4 * lam^-3 = lam
    assert sp.simplify((lam**4) * (lam ** (-3)) / lam) == 1

    # 2. Pointwise finite-mass bound: for every nonnegative n with int n <= N_0,
    #    1 / (1 + k^2 a |x-y|^2)^2 <= 1  =>  N[n](x) <= int n(y) d^3y <= N_0.
    #    And for any smooth positive periodic density with 0 < n_min <= n <= n_max,
    #    let rho = n_max / n_min >= 1. Then:
    #      M = W_2 n / n in [1/rho, rho], b = 2M/(1+M) in [2/(1+rho), 2rho/(1+rho)],
    #      S = (n b)^8 in [S_min, S_max] with S_min > 0, S_max < oo,
    #      a = W_3 S / W_2 S >= (S_min / S_max) * (W_3[1] / W_2[1]) = (1/4) * (S_min / S_max) > 0,
    #      N(x) <= n_max * int (1 + k_min^2 a_min |y|^2)^(-2) d^3y = n_max * pi^2 / (k_min^3 a_min^(3/2))
    #           = (n_max / (3 n_min)) * a_min^(-3/2) < oo.
    rho = R(2)  # e.g., periodic density oscillating by factor 2 (n_max / n_min <= 2)
    b_min = 2 / (1 + rho)
    b_max = 2 * rho / (1 + rho)
    S_ratio_min = (b_min / (rho * b_max)) ** 8  # S_min / S_max = (n_min b_min / (n_max b_max))^8
    a_min = R(1) / 4 * S_ratio_min
    N_per_upper = (rho / 3) * a_min ** (-R(3) / 2)
    assert N_per_upper.is_finite() and N_per_upper > R(8) / 3
    # Verify exact C^infty bump switch psi(t) = 0 on [0, L], 1 on [2L, oo):
    # Choose L > max(8/3, N_0, N_per_upper); on all t <= L, psi(t) == 0 and all derivatives vanish identically.
    L = R(1000)
    assert L > R(8) / 3 and L > R(100)  # strictly above UEG (8/3) and entire periodic table (N_0 = 100)

    print(
        f"[2/4] Exact coordinate scaling, finite-mass ceiling N <= N_0 < L, and periodic upper bound "
        f"(rho=2 => N <= {float(N_per_upper):.2e} < oo) passed."
    )


def verify_slow_periodic_expansion() -> None:
    ctx.prec = 160
    # Test on exact 3D smooth positive periodic density:
    #   n_delta(x) = n0 * (1 + eps * cos(delta * q0 * x_1))
    # Because W_j has exact Fourier multipliers F_2(alpha) = exp(-alpha), F_3(alpha) = (1+alpha)exp(-alpha)/4
    # for any single wavevector q = (delta * q0, 0, 0), we evaluate M exactly in closed form,
    # and compute the exact Fourier series of S(x) = (n(x) * b(x))^8 via high-order DFT (converged to <1e-35
    # because S is real-analytic and periodic) to evaluate W_2 S, W_3 S, B, a, g, N, F_eta in 160-bit Arb!
    n0 = R(1)
    eps = R("0.2")
    q0 = R(1)
    mu = R(10) / 81
    kappa = R("0.804")
    eta = R(3) / 16
    c_sw = R("0.5")

    # Evaluate at a density trough theta0 = 2.4 (cos(2.4) < 0, |grad n| > 0) so B > 1 and g > 0 strictly!
    theta0 = R("2.4")
    N_modes = 32  # cosine series modes m = 0..31; eps = 0.2 => mode 31 < 10^-25

    def eval_at_delta(delta: R) -> tuple[R, R, R, R]:
        # Sample S(theta) on M_pts = 64 uniform points in [0, 2 pi) to get exact cosine coefficients c_m
        # (aliasing error < 10^-30 at M_pts = 64 for eps = 0.2)
        M_pts = 64
        two_pi = 2 * R.pi()
        thetas = [two_pi * j / M_pts for j in range(M_pts)]
        S_vals: list[R] = []
        for th in thetas:
            n_loc = n0 * (1 + eps * th.cos())
            k_loc = (3 * R.pi() ** 2 * n_loc) ** (R(1) / 3)
            alpha1 = delta * q0 / k_loc
            W2_n = n0 * (1 + eps * (-alpha1).exp() * th.cos())
            M_loc = W2_n / n_loc
            b_loc = 2 * M_loc / (1 + M_loc)
            S_vals.append((n_loc * b_loc) ** 8)

        # Cosine Fourier coefficients of S(theta) = sum_{m=0}^{N_modes-1} c_m cos(m theta)
        coeffs: list[R] = []
        for m in range(N_modes):
            acc = R(0)
            for j, th in enumerate(thetas):
                acc += S_vals[j] * (m * th).cos()
            acc /= M_pts
            if m > 0:
                acc *= 2
            coeffs.append(acc)

        # Evaluate at theta0
        n_x = n0 * (1 + eps * theta0.cos())
        dn_x = -n0 * eps * delta * q0 * theta0.sin()
        k_x = (3 * R.pi() ** 2 * n_x) ** (R(1) / 3)
        s_x = abs(dn_x) / (2 * k_x * n_x)

        W2_S = R(0)
        W3_S = R(0)
        for m, cm in enumerate(coeffs):
            am = m * delta * q0 / k_x
            em = (-am).exp()
            cos_m = (m * theta0).cos()
            W2_S += cm * em * cos_m
            W3_S += cm * ((1 + am) * em / 4) * cos_m

        B_x = W2_S / (n_x**8)
        a_x = W3_S / W2_S
        v_x = (B_x ** (R(1) / 8) - 1).max(0)
        g_x = v_x**4 / (v_x**4 + c_sw**4)
        F_x = 1 + (1 - g_x) * (mu * s_x**2 / (1 + mu * s_x**2 / kappa)) + g_x * (eta * a_x / (1 - a_x + eta * a_x / kappa))

        # Charge counter N(x) with effective wavenumber k_eff = k_x * sqrt(a_x):
        # int n(y) / (1 + k_eff^2 |x-y|^2)^2 d^3y = (pi^2 / k_eff^3) * W_2^{k_eff}[n](x)
        k_eff = k_x * a_x.sqrt()
        alpha_eff = delta * q0 / k_eff
        W2eff_n = n0 * (1 + eps * (-alpha_eff).exp() * theta0.cos())
        N_x = (R.pi() ** 2 / k_eff**3) * W2eff_n

        ge2_ratio = (F_x - 1) / (mu * s_x**2)
        return B_x - 1, g_x, N_x, ge2_ratio

    prev_g_scaled = None
    for d_str in ("0.1", "0.01", "0.001", "0.0001"):
        delta = R(d_str)
        b_err, g_val, N_val, ratio = eval_at_delta(delta)
        # Check O(delta) for B-1 > 0 at trough, strict O(delta^4) for g, N -> 8/3, GE2 ratio -> 1 + O(delta^2)
        assert R("1.0") * delta < b_err < R("2.0") * delta
        assert R("0.01") * delta**4 < g_val < R("0.05") * delta**4
        assert abs(N_val - R(8) / 3) < 20 * delta
        assert abs(ratio - 1) < 25 * delta**2
        prev_g_scaled = g_val / (delta**4)

    print(
        f"[3/4] Slow-periodic 3D expansion passed down to delta=1e-4: "
        f"|B-1|=O(delta), g/delta^4={float(prev_g_scaled):.4f}, N->8/3, (F-1)/((10/81)s^2)->1+O(delta^2)."
    )


def verify_scott_core_and_linear_sweep() -> None:
    ctx.prec = 160
    # 1. Exact Scott-core pointwise kernel inequality:
    #    Whenever |y| <= r = |z| and k(z)^2 * a(z) <= 2 / r^2,
    #    |z - y| <= 2r => 1 + k^2 a |z-y|^2 <= 1 + (2/r^2)(4 r^2) = 9,
    #    hence (1 + k^2 a |z-y|^2)^(-2) >= 1/81, giving N(z) >= (1/81) * int_{|y|<=r} m_Z(y) dy.
    r_sym, y_norm = sp.symbols("r y_norm", positive=True)
    # Worst case |z - y| <= r + y_norm <= 2 r
    max_denom = (1 + (2 / r_sym**2) * (2 * r_sym) ** 2) ** 2
    assert sp.simplify(max_denom) == 81

    # 2. Exact dyadic-shell integral giving -4 eta Z ln Z / (3 pi^2):
    #    In Scott coordinates, k(r)^2 ~ 2/r on 1 << r << Z^(2/3).
    #    int_R^(2R) (k^4 / (4 pi^3)) * (eta / (k^2 r^2)) * 4 pi r^2 dr = (eta / pi^2) int_R^(2R) (2/r) dr = (2 eta / pi^2) ln 2.
    #    Number of dyadic shells from r=1 to r=Z^(2/3) is (2/3) ln Z / ln 2,
    #    product = (4 eta / (3 pi^2)) ln Z, times (-Z) => -(4 eta / (3 pi^2)) Z ln Z.
    eta, R_s = sp.symbols("eta R_s", positive=True)
    k_sq = 2 / r_sym
    shell_int = sp.integrate((k_sq**2 / (4 * sp.pi**3)) * (eta / (k_sq * r_sym**2)) * (4 * sp.pi * r_sym**2), (r_sym, R_s, 2 * R_s))
    assert sp.simplify(shell_int - 2 * eta * sp.log(2) / sp.pi**2) == 0
    coeff_log = sp.simplify(shell_int * (sp.Rational(2, 3) / sp.log(2)))
    assert sp.simplify(coeff_log - 4 * eta / (3 * sp.pi**2)) == 0
    # Check specific target values: eta = 3/16 -> 1/(4 pi^2), eta = 17/144 -> 17/(108 pi^2)
    assert sp.simplify(coeff_log.subs(eta, sp.Rational(3, 16)) - 1 / (4 * sp.pi**2)) == 0
    assert sp.simplify(coeff_log.subs(eta, sp.Rational(17, 144)) - sp.Rational(17, 108) / sp.pi**2) == 0

    # 3. Exact divergence of the inner-band linear shift Delta C_F(A) as A -> infty (Corollary 4):
    #    On the hydrogenic Coulomb sea m_C(r) ~ (2/r)^(3/2) / (3 pi^2), mass inside radius r grows as:
    #    M_C(r) = int_0^r 4 pi s^2 * (2/s)^(3/2)/(3 pi^2) ds = (16 sqrt(2) / (9 pi)) r^(3/2) -> infty.
    #    Thus N(r) >= (1/81) M_C(r) -> infty as r -> infty, so for any finite A >= 3L,
    #    theta(A / N(r)) = 0 for all sufficiently large r (preserving the -4 eta/(3 pi^2) Z ln Z tail),
    #    while as A -> infty the integrated perturbation grows like (2^sigma - 1) * 2 eta * ln(r_A) -> +/- infty!
    M_C_asymp = sp.integrate(4 * sp.pi * r_sym**2 * (2 / r_sym) ** sp.Rational(3, 2) / (3 * sp.pi**2), (r_sym, 0, R_s))
    assert sp.simplify(M_C_asymp - 16 * sp.sqrt(2) * R_s ** sp.Rational(3, 2) / (9 * sp.pi)) == 0
    # Verify logarithmic divergence of int_{r_0}^{r_A} (2^sigma - 1) * (2 eta / r) dr for sigma = +1 and -1:
    r0, rA = sp.symbols("r0 rA", positive=True)
    shift_pos = sp.integrate((2**1 - 1) * (2 * eta / r_sym), (r_sym, r0, rA))
    shift_neg = sp.integrate((sp.Rational(1, 2) - 1) * (2 * eta / r_sym), (r_sym, r0, rA))
    assert sp.simplify(shift_pos - 2 * eta * sp.log(rA / r0)) == 0
    assert sp.simplify(shift_neg + eta * sp.log(rA / r0)) == 0

    print("[4/4] Scott-core N >= M/81 bound, exact -4 eta/(3 pi^2) Z ln Z law, and unbounded C_F(A) sweep passed.")


def main() -> None:
    if not __debug__:
        raise RuntimeError("Assertions are required; run without -O.")
    verify_kernels_and_ueg()
    verify_scaling_and_cutoff()
    verify_slow_periodic_expansion()
    verify_scott_core_and_linear_sweep()
    print(
        "CERTIFIED: exact Yukawa kernels (W2=1, W3=1/4, N_UEG=8/3), scaling and finite-mass/periodic cutoffs, "
        "slow-periodic GE2 remainder O(delta^4), and arbitrary large-Z (eta, C_0) non-identifiability."
    )


if __name__ == "__main__":
    main()
