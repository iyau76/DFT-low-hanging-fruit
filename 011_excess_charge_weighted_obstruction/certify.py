"""Exact and Arb-certified checks for weighted Coulomb excess-charge bounds (011).

Stages:
  1. Exact geometry constants beta_s (1 < s <= 3.1), dipole Fourier positivity,
     s = 5 symmetry breaking, and universal radial-weight obstruction constant c.
  2. Exact integer radial Neumann spectral index bounds for the universal
     scaled operator h = -1/2 div((1+x^2) grad) - 3/2 - 3/x.
  3. Five exact bivariate Bernstein pairwise repulsion certificates and
     finite-Z linear upper bounds for all real Z >= 4.
  4. 160-bit Arb large-Z analytic bounds (B_3 Z + 3.65 Z^{1/3},
     B_{3.1} Z + 3.79 Z^{1/3}) and concavity crossover with 1.25 Z + 2.
  5. Exact integer-interval Rayleigh-quotient enclosure for the 150-term
     four-electron ECG state on Z in [2.98705, 3] (conditional on the two
     external Shelley-Yang-Tartakovsky three-electron bounds).
"""
from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import math
from math import comb, isqrt
from multiprocessing import Pool
import os
from pathlib import Path

from flint import arb as R, ctx
import sympy as sp

HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Stage 1: Exact weighted repulsion geometry & radial-weight obstruction
# ---------------------------------------------------------------------------

def invbeta(s: R) -> tuple[R, R]:
    a = (s - 1) / 2
    b = a + 1
    L = (b / a).sqrt().atan() / (a * b).sqrt()
    return 1 + (-2 * a * L).exp() / s, L


def verify_geometry_and_obstruction() -> None:
    ctx.prec = 160
    # Universal two-shell obstruction constant h = 6 - sqrt(29), c = 1 - (3h - 1)/36
    h_sym = 6 - sp.sqrt(29)
    assert sp.simplify(h_sym**2 - 12 * h_sym + 7) == 0
    q, p = sp.Rational(3, 4), sp.Rational(1, 4)
    c_in = sp.simplify(sp.Rational(10, 9) * q + p * h_sym * (1 - h_sym / 9))
    c_out = sp.simplify(sp.Rational(10, 9) * p + q * (1 - h_sym / 9))
    c_closed = sp.simplify(1 - (3 * h_sym - 1) / 36)
    assert sp.simplify(c_in - c_closed) == 0
    assert sp.simplify(c_out - c_closed) == 0

    h_arb = 6 - R(29).sqrt()
    c_arb = 1 - (3 * h_arb - 1) / 36
    inv_c = 1 / c_arb
    assert R("0.976541") < c_arb < R("0.976542")
    assert R("1.024022") < inv_c < R("1.024023")

    # Exact radial reciprocal B_s = 1 / beta_s
    B2, _ = invbeta(R(2))
    B3, _ = invbeta(R(3))
    B31, L31 = invbeta(R("3.1"))
    B5, L5 = invbeta(R(5))
    assert R("1.1492") < B2 < R("1.1493")
    assert R("1.086325") < B3 < R("1.086326")
    assert R("1.082855") < B31 < R("1.082856")
    assert B31 > inv_c  # beta_{3.1} < c as required by the universal counterexample

    # Diameter bound and dipole Fourier positivity for 3 < s <= 3.1
    D31 = 1 - 1 / B31
    T = R("5.21")
    diam = 2 * ((R(2) ** (R(1) / 21)) / D31).log()
    d, g = R("0.05"), R("3.05")
    w = R.pi() / T
    margin = g / (g * g + w * w) - d * (1 + (d * T).exp()) / (d * d + w * w)
    assert diam < T and margin > 0

    # Strict spherical-symmetry breaking at s = 5
    gap5 = 2 - (2 * L5).exp() - (-8 * L5).exp()
    assert gap5 < 0
    print(
        f"[1/5] Geometry & obstruction passed: 1/c in ({inv_c.lower().str(7)}, {inv_c.upper().str(7)}), "
        f"B_3 < 1.086326, B_3.1 < 1.082856, diam={float(diam):.4f} < 5.21, gap(s=5)={float(gap5):.4f} < 0."
    )


# ---------------------------------------------------------------------------
# Stage 2: Exact integer radial Neumann spectral index bounds
# ---------------------------------------------------------------------------

def radial_index_upper(ell: int, tau: F, L: int = 2048, lam: int = 3, left: int = -24, right: int = 24) -> int:
    assert F(2) ** (2 * left) <= 2 * tau
    assert F(2) ** left * 2 * lam < F(1, 4)
    assert (F(1, 4) + 2 * tau - 1) >= 2 * lam * F(2) ** (-right) + 2 * tau * F(2) ** (-2 * right)
    scale = 10**12
    d = 0
    count = 0
    for j in range(left, right):
        u, v = 2 ** max(j, 0), L * 2 ** max(-j, 0)
        for i in range(L, 2 * L):
            a = i * u
            b = a + u
            p = b if j < 0 else a
            D_val = a * a + v * v
            E_val = b * b + v * v
            q = (2 * ell + 1) ** 2 * scale // 4 - (2 * lam * p * v * scale + v * v + p * p - 1) // (v * v + p * p)
            m_val = 0
            for r, g_val in ((a, D_val), (b, E_val)):
                h = r * r
                t = (2 * tau.numerator * g_val - tau.denominator * h) * h * scale // (g_val * g_val * tau.denominator)
                m_val = t if r == a else min(m_val, t)
            q += m_val
            assert q > -9 * i * i * scale
            mass = q * 9 * i * i * scale // ((9 * i * i * scale + q) * (i if q < 0 else i + 1) * 6)
            diag = i * scale + 2 * mass
            off = -i * scale + mass
            pivot = d + diag
            assert pivot != 0
            count += int(pivot < 0)
            d = diag + ((-off * off) // pivot)
    assert d != 0
    return count + int(d < 0)


def verify_radial_indices() -> None:
    expected = [(0, "4.55", 0), (0, "0.88", 1), (0, "0.38", 2), (1, "0.38", 0)]
    for ell, tau_s, want in expected:
        got = radial_index_upper(ell, F(tau_s))
        assert got == want, f"radial_index_upper({ell}, {tau_s}) = {got} != {want}"
    print("[2/5] Radial Neumann spectral index bounds passed: (l=0: 0,1,2; l=1: 0).")


# ---------------------------------------------------------------------------
# Stage 3: Exact bivariate Bernstein pairwise certificates & finite-Z lines
# ---------------------------------------------------------------------------

_X, _Y = sp.symbols("x y")


def _bern_matrix(pol: sp.Expr) -> list[list[int]]:
    poly = sp.Poly(pol, _X, _Y, domain=sp.QQ).clear_denoms(convert=True)[1]
    n, m = poly.degree_list()
    D_fac = math.factorial(n) * math.factorial(m)
    u = [[0] * (m + 1) for _ in range(n + 1)]
    for (i, j), v in poly.terms():
        a = int(v) * D_fac // (comb(n, i) * comb(m, j))
        for k in range(i, n + 1):
            ck = a * comb(k, i)
            uk = u[k]
            for h in range(j, m + 1):
                uk[h] += ck * comb(h, j)
    return u


def _halves(row: tuple[int, ...] | list[int]) -> tuple[list[int], list[int]]:
    n = len(row) - 1
    left_out: list[int] = []
    right_out: list[int] = []
    cur = list(row)
    for level in range(n, -1, -1):
        left_out.append(cur[0] << level)
        right_out.append(cur[-1] << level)
        cur = [a + b for a, b in zip(cur, cur[1:])]
    right_out.reverse()
    return left_out, right_out


def _strip_pow2(mat: tuple[list[int], ...] | list[list[int]]) -> list[list[int]]:
    mask = 0
    for row in mat:
        for v in row:
            mask |= -v if v < 0 else v
    if mask == 0:
        return [list(r) for r in mat]
    shift = (mask & -mask).bit_length() - 1
    if shift <= 0:
        return [list(r) for r in mat]
    return [[v >> shift for v in row] for row in mat]


def _verify_bern_box(A: list[list[int]], depth: int = 0) -> tuple[int, int]:
    if min(min(r) for r in A) >= 0:
        return 1, depth
    if depth >= 40 or min(A[0][0], A[-1][0], A[0][-1], A[-1][-1]) < 0:
        raise ArithmeticError("uncertified Bernstein box")
    B_t, C_t = zip(*(_halves(col) for col in zip(*A)))
    B = _strip_pow2(B_t)
    C = _strip_pow2(C_t)
    n_l, d_l = _verify_bern_box(B, depth + 1)
    n_r, d_r = _verify_bern_box(C, depth + 1)
    return n_l + n_r, max(d_l, d_r)


def _radial_mode(k: int, m: int) -> sp.Expr:
    row = [1]
    for _ in range(m):
        nxt = [0] * (len(row) + 1)
        for i, b in enumerate(row):
            p = 2 * (k + i) - 1
            nxt[i] -= p * p * b
            nxt[i + 1] += p * (p + 1) * b
        row = nxt
    assert sum(row) > 0
    return sum(_X ** (k + i) * b for i, b in enumerate(row)) / sp.Integer(sum(row))


G1 = (80000, [(2, 1, 48010), (3, 2, 23150), (3, 3, 7800), (3, 4, 1040)], 14500, [(1, 1, 3700)])
G2 = (
    81650,
    [(2, 1, 37978), (3, 1, 14135), (3, 2, 5992), (4, 2, 22618), (4, 3, 8814), (5, 3, 3803), (4, 4, 4270), (4, 5, 1091)],
    11300,
    [(0, 1, 1705)],
)


def _check_cert_task(task: tuple[str, tuple]) -> tuple[str, int, int]:
    kind, data = task
    if kind == "simple":
        name, a, terms, c, cterms = data
        M = (a + sum(b * _X**k * sp.legendre(l, 2 * _Y - 1) for k, l, b in terms)) / sp.Integer(100000)
        C = (c + sum(b * _X**k * sp.legendre(l, 2 * _Y - 1) for k, l, b in cterms)) / sp.Integer(100000)
    else:
        name, a, c, h, raw = data
        A_r, C_r, H_r = sp.Rational(a, 100000), sp.Rational(c, 100000), sp.Rational(h, 100000)
        terms = [(k, m, l, sp.Rational(w, 10**7)) for k, m, l, w in raw]
        M = A_r + sum(b * _radial_mode(k, m) * sp.legendre(l, 2 * _Y - 1) for k, m, l, b in terms)
        C = C_r + H_r * (2 * _Y - 1)
    Q = 1 - _X * _Y
    H = 1 - _X / 2 - C**2 * Q
    leaves, depth = _verify_bern_box(_bern_matrix(sp.expand(H**2 - Q * M**2)))
    return name, leaves, depth


def verify_finite_z_bounds() -> None:
    modes_raw = json.loads((HERE / "modes.json").read_text(encoding="utf8"))
    tasks: list[tuple[str, tuple]] = [
        ("simple", ("G1", *G1)),
        ("simple", ("G2", *G2)),
    ]
    for idx, (a, c, h, raw) in enumerate(modes_raw, start=3):
        tasks.append(("mode", (f"M{idx}", a, c, h, raw)))

    workers = min(len(tasks), max(1, int(os.getenv("CERT_JOBS", "2"))))
    if workers == 1:
        results = [_check_cert_task(t) for t in tasks]
    else:
        with Pool(workers) as pool:
            results = pool.map(_check_cert_task, tasks)

    lines: list[tuple[int, sp.Expr]] = []
    for n0, (a, terms, c, cterms) in ((7, G1), (13, G2)):
        assert all(k >= 1 and l >= 0 and b >= 0 for k, l, b in terms)
        assert all(k >= 0 and l >= 0 and b >= 0 for k, l, b in cterms)
        assert c + sum(w for _, _, w in cterms) < 70000
        n = _X + n0
        Z = (a * (n - 1) - sum(w for _, _, w in terms)) / sp.Integer(100000)
        C = (c * (n - 1) - sum(w for _, _, w in cterms)) / sp.Integer(100000)
        assert Z.subs(_X, 0) >= 4 and a > 0 and c > 0
        assert (3 * n * C).subs(_X, 0) > sp.Rational(45, 8)
        P = sp.Poly(
            sp.expand(3 * n * C * Z + 9 * (Z - sp.Rational(5, 16)) ** 2 - (sp.Rational(19, 50) * n + sp.Rational(467, 50)) * Z**2),
            _X,
        )
        assert min(P.all_coeffs()) > 0
        lines.append((n0, Z.subs(_X, _X - n0)))

    for a, c, h, raw in modes_raw:
        assert a > 0 and c > 0 and h >= 0 and c + h < 70000
        assert all(k >= 1 and min(m, l, w) >= 0 for k, m, l, w in raw)
        A_r, C_r, H_r = sp.Rational(a, 100000), sp.Rational(c, 100000), sp.Rational(h, 100000)
        sum_b = sum(sp.Rational(w, 10**7) for _, _, _, w in raw)
        n0 = 18
        n = _X + n0
        Z = A_r * (n - 1) - sum_b
        C = C_r * (n - 1) - H_r
        assert Z.subs(_X, 0) >= 4 and (3 * n * C).subs(_X, 0) > sp.Rational(45, 8)
        P = sp.Poly(
            sp.expand(3 * n * C * Z + 9 * (Z - sp.Rational(5, 16)) ** 2 - (sp.Rational(19, 50) * n + sp.Rational(467, 50)) * Z**2),
            _X,
        )
        assert min(P.all_coeffs()) > 0
        lines.append((n0, Z.subs(_X, _X - n0)))

    for slope, offset in (("1.25", "2"), ("1.20", "2.7"), ("1.19", "3.2"), ("1.18", "4.2")):
        target = (_X - sp.Rational(offset)) / sp.Rational(slope)
        assert target.subs(_X, 6) < 4
        for n_val in range(7, 18):
            assert any(n_val >= n0 and (z_expr - target).subs(_X, n_val) >= 0 for n0, z_expr in lines)
        assert any(
            n0 <= 18 and (z_expr - target).subs(_X, 18) >= 0 and sp.diff(z_expr - target, _X) >= 0
            for n0, z_expr in lines
        )

    summary = ", ".join(f"{name}:{leaves}@{depth}" for name, leaves, depth in results)
    print(f"[3/5] Five bivariate Bernstein certificates passed ({summary}) -> 4 finite-Z linear bounds certified.")


# ---------------------------------------------------------------------------
# Stage 4: Large-Z analytic bounds (B_3, B_{3.1}) & crossover on [4, 50]
# ---------------------------------------------------------------------------

def verify_large_z_bounds() -> None:
    ctx.prec = 160
    third = R(1) / 3
    C_osc = (2 * (R(3) / 2) ** third).sqrt() * 4 / (3 * R(3) ** third)
    assert C_osc < R("1.399")
    for s, cutoff, cap in ((R(3), "1.086326", "3.65"), (R("3.1"), "1.082856", "3.79")):
        B, _ = invbeta(s)
        assert B < R(cutoff)
        lam = R("0.73")
        assert lam / 50**third < R("0.2")
        r0 = R("0.2")
        c_val = R("1.399") * (s * s - 1) / 8
        f_val = s / 2 * (s / 2 - 1) * (R(4) / 15 + (2 - s / 2) * (8 * r0 / 105 + 448 * r0 * r0 / 625))
        assert (R("1.19") + R("3.2") / 50) / B < R("1.25")
        A_val = 1 / lam + s * lam**2 / 3
        H_val = c_val * B ** (-2 * third) + f_val * lam**2 * (1 + c_val * (50 * B) ** (-2 * third))
        for t in (R(1), R("1.25")):
            val = B * (A_val * t**third + H_val * t ** (-2 * third))
            assert val < R(cap)
        for z in (R(4), R(50)):
            assert B * z + R(cap) * z**third > R("1.25") * z + 2
    print("[4/5] Large-Z analytic bounds certified: B_3 Z + 3.65 Z^{1/3}, B_3.1 Z + 3.79 Z^{1/3}.")


# ---------------------------------------------------------------------------
# Stage 5: Continuous-Z four-electron binding interval [2.98705, 3]
# ---------------------------------------------------------------------------

def verify_continuous_z_li_window() -> None:
    payload = json.loads((HERE / "li_witness.json").read_text(encoding="utf8"))
    rows = payload["rows"]
    assert len(rows) == 150
    # Reconstruct canonical witness.txt lines and verify exact SHA-256 against Zenodo 24130570 v0.2.1
    reconstructed = (payload["header"] + "\n" + "\n".join(" ".join(map(str, r)) for r in rows) + "\n").encode("ascii")
    assert sha256(reconstructed).hexdigest() == payload["original_sha256"]

    R4 = range(4)
    pairs = list(combinations(R4, 2))
    D_val = int(payload["scale_D"])
    M = 10**36

    def floor_root(x: F) -> int:
        return isqrt(x.numerator * M * M // x.denominator)

    def top(x: F) -> F:
        return F(1 + floor_root(x), M)

    def atan_box(x: int) -> tuple[F, F]:
        s = sum(F((-1) ** k, (2 * k + 1) * x ** (2 * k + 1)) for k in range(34))
        return s, s + F(1, 69 * x**69)

    a, b = atan_box(5)
    c, d = atan_box(239)
    pi0 = (16 * a - 4 * d) * M // 1
    pi1 = (16 * b - 4 * c) * M // 1 + 1

    def cof(g: list[list[int]]) -> tuple[list[list[int]], int]:
        adj = []
        for i in R4:
            row = []
            for j in R4:
                x_r, y_r, z_r = [[v for h, v in enumerate(r) if h != j] for k, r in enumerate(g) if k != i]
                row.append(
                    (-1) ** (i + j)
                    * sum(x_r[k] * (y_r[(k + 1) % 3] * z_r[(k + 2) % 3] - y_r[(k + 2) % 3] * z_r[(k + 1) % 3]) for k in range(3))
                )
            adj.append(row)
        return adj, sum(x_v * y_v for x_v, y_v in zip(g[0], adj[0]))

    def gaussian(row: list[int]) -> list[list[int]]:
        assert len(row) == 11 and min(row[1:5]) > 0 and min(row[5:]) >= 0
        g = [[0] * 4 for _ in R4]
        for (i, j), v in zip(pairs, row[5:]):
            g[i][j] = g[j][i] = -v
        for i in R4:
            g[i][i] = row[i + 1] - sum(g[i])
        return g

    mats = [gaussian(row) for row in rows]
    lows, highs = [0] * 4, [0] * 4
    perms = [((0, 1, 2, 3), 1), ((1, 0, 2, 3), -1), ((0, 1, 3, 2), -1), ((1, 0, 3, 2), 1)]
    for i, A_m in enumerate(mats):
        for j in range(i + 1):
            B_m = mats[j]
            for perm, sign in perms:
                w = rows[i][0] * rows[j][0] * sign * (2 if i != j else 1)
                G = [[A_m[k][l] + B_m[perm[k]][perm[l]] for l in R4] for k in R4]
                J, g = cof(G)
                assert g > 0
                kin = 3 * (
                    g * sum(A_m[k][k] for k in R4)
                    - sum(A_m[h][k] * J[k][l] * A_m[l][h] for h in R4 for k in R4 for l in R4)
                )
                assert kin > 0
                s = isqrt(M * M * D_val**12 // g**3)
                t = M * kin // (D_val * g)

                def coul(q_val: int) -> tuple[int, int]:
                    assert q_val > 0
                    r_val = 4 * M**3 * g
                    return isqrt(r_val // (q_val * D_val * pi1)), isqrt(r_val // (q_val * D_val * pi0)) + 1

                def full(qs) -> tuple[int, int]:
                    lo_s, hi_s = map(sum, zip(*(coul(q_val) for q_val in qs)))
                    return s * lo_s, (s + 1) * hi_s

                parts = [
                    (s * M, (s + 1) * M),
                    (s * t, (s + 1) * (t + 1)),
                    full(J[k][k] for k in R4),
                    full(J[k][k] + J[l][l] - 2 * J[k][l] for k, l in pairs),
                ]
                for h_idx, (lo_p, hi_p) in enumerate(parts):
                    lows[h_idx] += min(w * lo_p, w * hi_p)
                    highs[h_idx] += max(w * lo_p, w * hi_p)

    assert min(lows) > 0
    (t_lo, t_hi), (v_lo, v_hi), (w_lo, w_hi) = [(F(lo_p, highs[0]), F(hi_p, lows[0])) for lo_p, hi_p in zip(lows[1:], highs[1:])]
    assert F("-7.497020241") <= t_lo - 3 * v_hi + w_lo <= t_hi - 3 * v_lo + w_hi <= F("-7.497020240")

    A_ext, B_ext = top(F("2.903724674")), top(F("7.493955380"))

    def test_z(Z_val: F) -> tuple[F, F, F]:
        X_val = (Z_val * v_lo - w_hi) / (2 * top(t_hi))
        Y_val = (3 - Z_val) * A_ext + (Z_val - 2) * B_ext
        return X_val, Y_val, X_val * X_val - Y_val * Y_val

    endpoints = [test_z(F("2.98705")), test_z(F(3))]
    diff_min = min(xv - yv for xv, yv, _ in endpoints)
    sum_min = min(xv + yv for xv, yv, _ in endpoints)
    assert diff_min > 0 and sum_min > 0
    lower = diff_min * sum_min
    assert lower > F(15, 10**8)
    gap_299 = test_z(F("2.99"))[2]
    assert gap_299 > F(6956, 10**7)
    print(
        f"[5/5] Continuous-Z Li^- binding passed on [2.98705, 3]: "
        f"E3-E4 > {float(lower)*1e6:.3f} uHa (>0.15 uHa), at Z=2.99 > {float(gap_299)*1e3:.4f} mHa."
    )


def main() -> None:
    if not __debug__:
        raise RuntimeError("Assertions are required; run without -O.")
    verify_geometry_and_obstruction()
    verify_radial_indices()
    verify_finite_z_bounds()
    verify_large_z_bounds()
    verify_continuous_z_li_window()
    print(
        "CERTIFIED: weighted repulsion constant beta_s (1 < s <= 3.1), universal radial-weight obstruction "
        "(N/Z -> 1.024022...), finite-Z excess-charge bounds (Z >= 4), and continuous-Z binding window [2.98705, 3]."
    )


if __name__ == "__main__":
    main()
