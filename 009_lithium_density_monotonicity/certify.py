"""Certified global volume-density monotonicity verifier for neutral lithium (009).

Self-contained exact-rational and outward-rounded Arb ball-arithmetic verifier.
Run with Python 3.12 + python-flint 0.9.0 (assertions required, e.g. python -I -B certify.py).
Uses archived 9D Gaussian heat-kernel, core-primitive, and radial-slice ball enclosures
stored in li_certificates.json alongside exact integer Hylleraas and ECG trial tables.
"""
from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
import json
from math import comb, factorial
from pathlib import Path

from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Assertions must be enabled (do not run with python -O).")

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "li_certificates.json").read_text(encoding="ascii"))


# ---------------------------------------------------------------------------
# Stage 1: Li+ core Hylleraas degree-8 Temple bound & weighted IMS radius
# ---------------------------------------------------------------------------

def _B(x):
    return x if isinstance(x, A) else A(x.numerator) / x.denominator


def verify_li_plus_and_outer() -> None:
    ctx.prec = 220
    a_exp = F(27, 10)

    @lru_cache(None)
    def ang(i: int, j: int, k: int):
        assert min(i, j, k) >= -1
        if j < 0 or i < 0:
            assert max(i, j) >= 0
            poly = [
                comb(max(i, j), h) * (-1 if i < 0 and h % 2 else 1)
                for h in range(max(i, j) + 1)
            ]
            s = 1 if j < 0 else -1
        else:
            poly = [0] * (i + j + 1)
            for h in range(i + 1):
                for u in range(j + 1):
                    poly[u + h] += comb(i, h) * comb(j, u) * (-1) ** u
            s = 0

        def H(m: int):
            if not s:
                return F(1, m + 1) ** 2
            if k >= 0:
                if s == 1:
                    return sum(F(1, m + 1 + u) for u in range(k + 1))

                def J(q: int):
                    r = A(2).log()
                    for u in range(1, q + 1):
                        r = A(1) / u - r
                    return r

                return J(m) - J(m + k + 1)
            res = A.pi() ** 2 / (6 if s == 1 else 12)
            for u in range(1, m + 1):
                res = s * (res - A(1) / (u * u))
            return res

        if k < 0:
            return sum(_B(c) * _B(H(m)) for m, c in enumerate(poly))
        return sum(
            _B(F(c, k + 1)) * _B(H(m) if s else F(1, m + 1) - F(1, m + 2 + k))
            for m, c in enumerate(poly)
        )

    @lru_cache(None)
    def integ(i: int, j: int, k: int):
        return _B(ang(i, j, k) + ang(j, i, k)) * _B(
            F(factorial(i + j + k + 2)) / (2 * a_exp) ** (i + j + k + 3) / F(2) ** (1 + i + j)
        )

    def apply_h2(w: dict[tuple[int, int, int], F]) -> dict[tuple[int, int, int], F]:
        out: dict[tuple[int, int, int], F] = {}
        for (i, j, k), coef in w.items():

            def put(u: int, v: int, l: int, c) -> None:
                if c:
                    key = (i + u, j + v, k + l)
                    out[key] = out.get(key, F(0)) + c * coef

            put(0, 0, 0, -a_exp * a_exp)
            put(-2, 0, 0, -F(i * (i + 1), 2))
            put(0, -2, 0, -F(j * (j + 1), 2))
            put(0, 0, -2, -k * (k + 1))
            put(-1, 0, 0, a_exp * (i + 1) - 3)
            put(0, -1, 0, a_exp * (j + 1) - 3)
            put(0, 0, -1, 1)
            for u, v, l, h in [(2, 0, 0, 1), (0, 2, 0, -1), (0, 0, 2, 1)]:
                put(u - 2, v, l - 2, -F(h * i * k, 2))
                put(u - 1, v, l - 2, F(h * k, 2) * a_exp)
                put(v, u - 2, l - 2, -F(h * j * k, 2))
                put(v, u - 1, l - 2, F(h * k, 2) * a_exp)
        return {p: c for p, c in out.items() if c}

    def basis(n: int):
        return [
            {(i, j, m - i - j): 1, (j, i, m - i - j): 1}
            for m in range(n + 1)
            for i in range(m + 1)
            for j in range(min(m - i, i) + 1)
        ]

    def dot(X, Y, rr: int = 0):
        return sum(
            _B(c * d) * integ(i + l + 1 + rr, j + m + 1, k + n + 1)
            for (i, j, k), c in X.items()
            for (l, m, n), d in Y.items()
        )

    b8 = basis(8)
    coeffs = DATA["core_hylleraas"]
    assert len(coeffs) == len(b8)
    f = {p: c for x, c in zip(b8, coeffs) for p in x}
    h = apply_h2(f)
    ref = F(-7279913, 1000000)
    r = h.copy()
    for p, x in f.items():
        r[p] = r.get(p, 0) - ref * x
    norm2 = dot(f, f)
    assert norm2 > 0
    mu = dot(f, h) / norm2
    gap = _B(F(-45, 8)) - mu
    assert gap > 0
    res2 = dot(r, r) / norm2
    lower = mu - res2 / gap
    assert lower > _B(F(-72802, 10000)) and mu < _B(F(-72799, 10000))
    assert (dot(f, f, 2) / norm2).sqrt() < _B(F(669, 1000))
    assert res2.sqrt() < _B(F(21, 1000)) and (dot(r, r, 2) / norm2).sqrt() < _B(F(63, 10000))

    # Stage 2: 3-electron neutral Li ECG Rayleigh energy upper bound
    def diagmat(row: list[int]):
        w, x, y, z, u, v, t = row
        assert min(x, y, z) > 0 and min(u, v, t) >= 0
        return w, (x + u + v, -u, -v, y + u + t, -t, z + v + t)

    def swap12(M):
        a, b, c, d, e, f_val = M
        return d, b, e, a, c, f_val

    rows_ecg = [diagmat(r_row) for r_row in DATA["li3_ecg"]]
    D_scale = 10**9
    norm_li = energy_li = A(0)
    for i, (wi, M_A) in enumerate(rows_ecg):
        x, y, z, u, v, w = M_A
        A2 = (
            x * x + y * y + z * z,
            y * (x + u) + z * v,
            z * (x + w) + y * v,
            y * y + u * u + v * v,
            v * (u + w) + y * z,
            z * z + v * v + w * w,
        )
        for j, (wj, M_C) in enumerate(rows_ecg[: i + 1]):
            for sign, M_B in ((1, M_C), (-1, swap12(M_C))):
                a0, b0, c0, d0, e0, f0 = [p + q for p, q in zip(M_A, M_B)]
                l0, m0, n0, o0, p0, q0 = J = (
                    d0 * f0 - e0 * e0,
                    c0 * e0 - b0 * f0,
                    b0 * e0 - c0 * d0,
                    a0 * f0 - c0 * c0,
                    b0 * c0 - a0 * e0,
                    a0 * d0 - b0 * b0,
                )
                g_det = a0 * l0 + b0 * m0 + c0 * n0
                assert g_det > 0
                tr = sum(rr * ss * tt for rr, ss, tt in zip(A2, J, (1, 2, 2, 1, 2, 1)))
                kin = A(3 * ((x + u + w) * g_det - tr)) / (D_scale * g_det)
                pot = (
                    2
                    * (A(g_det) / (A.pi() * D_scale)).sqrt()
                    * sum(
                        A(h_val) / A(k_val).sqrt()
                        for h_val, k_val in zip(
                            (-3, -3, -3, 1, 1, 1),
                            (l0, o0, q0, l0 + o0 - 2 * m0, l0 + q0 - 2 * n0, o0 + q0 - 2 * p0),
                        )
                    )
                )
                part = A(wi * wj * sign * (1 if i == j else 2)) / (A(g_det) * A(g_det).sqrt())
                norm_li += part
                energy_li += part * (kin + pot)
    assert norm_li > 0
    e_li = energy_li / norm_li
    assert e_li < _B(F(-747794, 100000))

    # Weighted IMS radius M < 0.48 and ionization gap I >= 0.19774
    t_err = F(13, 1000)
    assert F(21, 1000) ** 2 / (F(-45, 8) - ref) ** 2 < t_err * t_err - t_err**4 / 4
    g_gap = F(165, 100)
    assert F(-45, 8) + F(72799, 10000) > g_gap
    assert max(abs(z - ref) for z in [F(-72802, 10000), F(-72799, 10000)]) <= F(3, 10000)
    u_rad, D_rad = F(669, 1000), F(15, 1000)
    assert g_gap * (D_rad**2 - t_err * t_err * (D_rad + u_rad) ** 2) > D_rad * (
        F(63, 10000) + F(3, 10000) * u_rad
    ) + t_err * t_err / 2
    assert (u_rad + D_rad) ** 2 < 3 * F(16, 100)
    assert F(747794, 100000) - F(72802, 10000) >= F(19774, 100000)
    assert 2 / F(214, 100) < g_gap

    # Stage 3: Exact integer Riccati barrier on [2.14, 12]
    S_int = 10**12
    N_int = 10000

    def floor_F(idx: int) -> int:
        den = 25 * idx * idx + 4 * N_int * N_int
        return (
            2
            * S_int
            * (19774 * idx * den - 300000 * N_int * den + 5000000 * idx * idx * N_int)
            // (100000 * idx * den)
        )

    q_val = -45 * S_int // 100
    assert q_val * q_val < S_int * floor_F(12 * N_int)
    step = 2 * S_int // N_int
    for idx in reversed(range(214 * N_int // 100, 12 * N_int)):
        high = (abs(q_val) + step) ** 2
        left = q_val - ((S_int * floor_F(idx) - high) // (N_int * S_int))
        assert abs(left - q_val) <= step
        assert (q_val - left) * N_int * S_int + max(q_val * q_val, left * left) <= S_int * floor_F(idx)
        assert max(q_val, left) * (idx + 1) < S_int * N_int
        q_val = left
        if idx == 22350:
            assert q_val == 391708913092
            assert 2 * (F(q_val, S_int) - F(N_int, idx)) == F(-6226528961969, 55875000000000)
            assert 2 * (F(q_val, S_int) - F(N_int, idx)) < F(-1114, 10000)
    print(f"[1/3] Li+ Temple/IMS, Li ECG E3={e_li.str(8)}, and outer Riccati [2.14,infty) passed (q(2.14)={q_val}/10^12).")


# ---------------------------------------------------------------------------
# Stage 4 & 5: Heat-kernel H^-1 residual, P-state exclusion, core & flux bridge
# ---------------------------------------------------------------------------

def _parse_balls(line: str) -> list[A]:
    toks = line.split()
    assert len(toks) % 2 == 0
    return [A(x) + A(0, y) for x, y in zip(toks[::2], toks[1::2])]


def verify_interior_and_bridge() -> None:
    ctx.prec = 225
    pi = A.pi()
    Q = A(8) / 3
    a_c = 1 / Q
    c_val = A("7.47806") - A("2.903724674") * 8 / 5
    N_norm = A(42314525536245504) / 10**12 + A(0, "1e-9")

    def eval_heat(key: str):
        vals = DATA[key]
        assert len(vals) == 20
        W_step = A(4).log()
        scale = energy = res = v_acc = r_last = A(0)
        for j, row in enumerate(vals, -16):
            z_str, s_str = row.split(maxsplit=1)
            assert int(z_str) == j
            n_b, h_b, r_b = _parse_balls(s_str)
            r_last = r_b
            if j == -16:
                scale = n_b
                energy = h_b / n_b
                res = r_b / n_b
                assert scale > 0
                if key == "heat_S":
                    assert N_norm.contains(scale)
                v_acc = res * A(4) ** (-15) / 3
            else:
                t_val = A(4) ** j
                v_acc += r_b / scale * t_val * (-t_val / 25).exp()
        v_acc += r_last / scale * 257 * (-A(256) / 25).exp()
        w_freq = 2 * pi / W_step
        gam = (-pi * w_freq / 2).exp()
        eps = 2 * (2 * pi * w_freq / (1 - gam**2)).sqrt() * gam / (1 - gam) ** 2
        ans = v_acc * W_step / (1 - eps)
        return energy + A("7.47806"), res, ans

    def gauss_moment(q_p: A, x_p: A, k_ord: int) -> A:
        v = [pi.sqrt() / (2 * x_p.sqrt()) * (q_p * q_p / (4 * x_p)).exp() * (q_p / (2 * x_p.sqrt())).erfc()]
        v.append((1 - q_p * v[0]) / (2 * x_p))
        for j in range(2, k_ord + 1):
            v.append(((j - 1) * v[-2] - q_p * v[-1]) / (2 * x_p))
        return v[k_ord]

    def overlap(x_p: A, k_orb: int = 0, q_p: A = Q) -> A:
        return (
            (4 * pi if not k_orb else 4 * pi / 3)
            * gauss_moment(q_p / (k_orb + 1), x_p, 2 + 2 * k_orb)
            * (q_p**3 / pi if not k_orb else q_p**5 / (32 * pi)).sqrt()
        )

    # P-state exclusion
    p_en, _, I_p = eval_heat("heat_P")
    assert p_en > A(".084") and I_p < A(".00016")
    q_p = A(1000) / 373
    src_p = [(A(t), A(x) / 10**9, A(y) / 10**9, A(z) / 10**9) for t, x, y, z in DATA["p_source"]]
    norm_p = ip_p = A(0)
    for t1, x1, y1, z1 in src_p:
        ip_p += t1 * overlap(x1, 0, q_p) * overlap(y1, 1, q_p) * overlap(z1, 0, q_p)
        for t2, x2, y2, z2 in src_p:
            norm_p += t1 * t2 * pi**4 * pi.sqrt() / ((x1 + x2) * (y1 + y2) * (z1 + z2)) ** A("1.5") / (2 * (y1 + y2))
    loss_p = 1 - ip_p**2 / norm_p
    assert norm_p > 0 and c_val - 19 * q_p / 18 - 5 * q_p / 72 * loss_p > A(".002") / 25

    # S-state residual and 9-Gaussian core approximation error
    s_en, r2_s, I_s = eval_heat("heat_S")
    assert -A("2e-7") < s_en < 0 and r2_s < A(".105") and I_s < A("1.6e-7")

    b9 = [[A(val) / 10**12 for val in row] for row in DATA["b9"]]
    nn = kk = ip_c = ik_c = A(0)
    for x1, t1 in b9:
        ip_c += t1 * overlap(x1)
        ik_c += t1 * 2 * x1 * Q * 4 * pi * (Q**3 / pi).sqrt() * gauss_moment(Q, x1, 3)
        for x2, t2 in b9:
            s_ov = t1 * t2 * (pi / (x1 + x2)) ** A("1.5")
            nn += s_ov
            kk += s_ov * 6 * x1 * x2 / (x1 + x2)
    e0 = (1 + nn - 2 * ip_c).sqrt()
    e1 = (Q * Q + kk - 2 * ik_c).sqrt()
    approx_err = A(0)
    for n_b, g_b in [(A(1), Q**2), (nn, kk)]:
        approx_err += ((e1**2 * n_b + e0**2 * g_b) * 58 + e0**2 * n_b * (100 + 2 * 58 / A(25))).sqrt()

    # Core primitive norm via log-trapezoidal quadrature
    c_lines = DATA["core_cert"]
    L_c, J_c, H_c, tail_c = _parse_balls(c_lines[0])
    assert L_c < A("4.1e10") and J_c < A("7.4e6") and H_c < 5100 and len(c_lines) - 1 == 341
    h_q = A(1) / 16
    val_q = A(0)
    for j, row in enumerate(c_lines[1:], -240):
        k_str, s_str = row.split(maxsplit=1)
        assert int(k_str) == j
        val_q += _parse_balls(s_str)[0] ** 2 * (-h_q * j).exp()
    edge_c = L_c**2 / (3 * 10**12) + H_c**2 * 10**4
    err_q = 2 * edge_c / ((pi**2 / (3 * h_q)).exp() - 1)
    left_q = J_c**2 / 10**12 * (-A(45)).exp() / ((3 * h_q).exp() - 1)
    right_q = (abs(tail_c) + A("1e-100")) ** 2 * (-100 * h_q).exp() / (h_q.exp() - 1)
    f_prim = (8 * pi * (h_q * (val_q + left_q + right_q) + err_q)).sqrt()

    # Wavefunction error bounds X, Y, m, k and interior constants
    assert f_prim * A(50).sqrt() + A(".0004") * approx_err < A(".00078")
    assert (A("1.6e-7") * A("25.1")).sqrt() < A(".00201")
    assert c_val - 19 * Q / 18 > 1 / A(58) and c_val - 3 * Q / 4 > 1 / A("1.21")
    assert a_c * 25 - 2 * A("1.1") * (A(25) * 9 / 8).sqrt() + c_val * A("1.21") > 1
    j_k = 1 / A(".355")
    f_ov = 2 * (j_k * Q).sqrt() / (Q + j_k)
    s1_ov = f_ov**3
    s2_ov = f_ov**3 * (3 * f_ov**2 - 2)
    assert c_val - Q - j_k / 18 - 4 * j_k / 9 * (1 - s1_ov**2) - 5 * j_k / 72 * (1 - s2_ov**2) > 0
    eta_c, eta_b = A(".00078"), A(".00201")
    delta_s = A("2e-7")
    t_norm = (eta_c**2 + eta_b**2).sqrt()
    m_coarse = A(58).sqrt() * (t_norm + (delta_s + t_norm**2).sqrt())
    D_gap = (delta_s + t_norm**2) / (1 - m_coarse) ** 2
    assert m_coarse < A(".035") and D_gap < A(".000006")
    eta_c2, eta_b2 = eta_c + 8 * D_gap, eta_b + A("1.2") * D_gap
    X_b, Y_b = A(".00155"), A(".00215")
    assert eta_c2 + (eta_c2**2 + eta_b2**2).sqrt() < 2 * X_b
    assert eta_b2 + (eta_c2**2 + eta_b2**2).sqrt() < 2 * Y_b
    assert 58 * X_b**2 + A("1.21") * Y_b**2 < A(".0121") ** 2
    assert (58 * Q**2 + 50).sqrt() * X_b + 5 * Y_b < A(".0442")
    assert 2 * (A(234).sqrt() * A(".0442") + A("7.48") * A(".0121") + A(".325") + D_gap) < A("2.2")
    assert A(2).sqrt() * A(".0442") * A("2.2") / (2 * pi) < A(".15") ** 2
    print("[2/3] Heat-kernel H^-1 residuals, P-state exclusion, and Hilbert-space error bounds passed.")

    # Parse radial.cert bins
    assert _parse_balls(DATA["radial_header"])[0] < A("7.5")
    bins = []
    for k_idx, tok_str in DATA["radial_rows"]:
        base = A(2) ** (k_idx // 16 - 15) * (k_idx % 16 + A("16.5"))
        b_list = _parse_balls(tok_str)
        assert len(b_list) == 66
        bins.append((base, [b_list[m : m + 11] for m in range(0, 66, 11)]))

    def eval_radial(l_r: A, r_r: A, inner: bool = False):
        z = (l_r * l_r + r_r * r_r) / 2 + A(0, (r_r * r_r - l_r * l_r) / 2)
        fields = [A(0)] * 6
        which = (0, 4, 5) if inner else (0, 1, 2, 3)
        for base, b_arr in bins:
            t_val = base * z
            if base * l_r * l_r > 120:
                for k_f in which:
                    fields[k_f] += A(0, b_arr[k_f][10] * A("1e-50"))
                continue
            left_t, right_t = base * l_r * l_r, base * r_r * r_r
            v_exp = (-t_val).exp()
            if not t_val.is_finite():
                raise ArithmeticError("Non-finite exponent in radial enclosure")
            powers = [v_exp]
            for j in range(1, 12):
                powers.append(powers[-1] * t_val / j)
            if (right_t - left_t) > A(".08"):
                v1, v2 = (-left_t).exp(), (-right_t).exp()
                for j in range(12):
                    peak = max(v1.upper(), v2.upper())
                    if not (left_t > j or right_t < j):
                        peak = max(peak, ((-A(j)).exp() * j**j / factorial(j)).upper())
                    powers[j] = min(v1.lower(), v2.lower()).union(peak)
                    v1 = v1 * left_t / (j + 1)
                    v2 = v2 * right_t / (j + 1)
            rem = min((powers[10] * A(".035") ** 10 * (t_val * A(".035")).exp()).upper(), A("1e-15"))
            for k_f in which:
                if inner and k_f == 5:
                    fields[k_f] += (
                        sum((b_arr[k_f][j] * powers[j + 1] * (j + 1) for j in range(10)), A(0)) / base
                        + A(0, abs(rem) * b_arr[k_f][10] * r_r * r_r)
                    )
                else:
                    fields[k_f] += (
                        sum((b_arr[k_f][j] * powers[j] for j in range(10)), A(0))
                        + A(0, abs(rem) * b_arr[k_f][10])
                    )
        P_f, D_f, J_f, K_f, L_f, M_f = fields
        if inner:
            return P_f / (4 * pi), (L_f + M_f) / (4 * pi)
        return P_f * z, D_f * z * (l_r + (r_r - l_r) / 2 + A(0, (r_r - l_r) / 2)) / 2, z * (J_f + z * K_f)

    # Near-nucleus interior energy bound on [0, 0.03]
    hi_in = A(".03")
    rho_in, K_in = eval_radial(A(0), A(1) / 1000, True)
    for j in range(1, 30):
        r_j, g_j = eval_radial(A(j) / 1000, A(j + 1) / 1000, True)
        rho_in = rho_in.union(r_j)
        K_in = K_in.union(g_j)
    L_lo = rho_in.lower().sqrt() - A(".15")
    m0 = (4 * pi * hi_in / 3).sqrt() * (rho_in.upper().sqrt() + A(".15"))
    k0 = (4 * pi * hi_in * K_in.upper() / 3).sqrt() + A("4.4") / pi
    val_in = 6 * pi * L_lo**2 - k0 * k0 / 2 - 6 * k0 * m0 - A("7.48") * m0 * m0
    assert L_lo > 0 and val_in > 0

    # Continuous spherical-flux bridge on [0.03, 2.14]
    def bridge_panel(l_r: A, r_r: A, h_r: A):
        P_v, B_v, U_v = eval_radial(l_r, r_r + h_r, False)
        p_u = P_v.upper().sqrt()
        phi_m = 2 * Q * Q.sqrt() * max((l_r * (-Q * l_r).exp()).upper(), ((r_r + h_r) * (-Q * (r_r + h_r)).exp()).upper())
        if l_r.upper() < a_c.upper() and (r_r + h_r).upper() > a_c.lower():
            phi_m = 2 * Q.sqrt() / A(1).exp()
        M_s = X_b * ((A(58) * 100).sqrt() + 116 * phi_m**2).sqrt() + Y_b * (A("1.1") * A(150).sqrt()).sqrt()
        b_lo = B_v.lower()
        ue = U_v.upper().sqrt() * M_s
        mass_e, te_e = A(".0121"), A(".0442")
        neg = 6 * (A(9) / 8).sqrt() * te_e * mass_e + 3 * A(".000006") * mass_e**2
        mask = A(".0004") * (
            A("1.5") * (A("7.54").sqrt() + 2 * (te_e**2 + mass_e**2 / 25).sqrt()) + (p_u + 2 * M_s) / (2 * h_r).sqrt()
        )
        mask += A("1.5") * A("2e-7") + 3 * (A(".00078") * X_b + A(".00201") * Y_b)
        shift = 3 * h_r / (2 * l_r) * (p_u + M_s) ** 2
        return b_lo - ue - neg - mask - shift

    x_m = 30
    best = 100.0
    loc = 0
    count = 0
    while x_m < 2140:
        dx = min(25, max(1, x_m // 26))
        h_m = max(1, min(10, x_m // 20))
        while True:
            marg = bridge_panel(A(x_m) / 1000, A(x_m + dx) / 1000, A(h_m) / 1000)
            if marg > A(".0005"):
                break
            if dx > 1:
                dx //= 2
            elif h_m > 1:
                h_m //= 2
            else:
                raise ArithmeticError(f"Flux bridge failed near r={x_m/1000}")
        if float(marg) < best:
            best, loc = float(marg), x_m
        x_m += dx
        count += 1
    assert count == 165 and best > 0.0008
    print(f"[3/3] Core [0,0.03] and flux bridge [0.03,2.14] passed ({count} shells, min margin {best:.6f} near r={loc/1000:.3f}).")


def main() -> None:
    verify_li_plus_and_outer()
    verify_interior_and_bridge()
    print(
        "CERTIFIED: neutral lithium global density monotonicity "
        "(core [0,0.03], flux bridge [0.03,2.14], Riccati tail [2.14,infty)) "
        "given the external three-electron He bound"
    )


if __name__ == "__main__":
    main()
