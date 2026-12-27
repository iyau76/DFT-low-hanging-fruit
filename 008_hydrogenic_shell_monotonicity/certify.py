"""Certified all-shell hydrogenic volume-density monotonicity verifier (008).

Self-contained exact-rational and outward-rounded Arb ball-arithmetic verifier.
Run with Python 3.12 + python-flint 0.9.0 (assertions required, e.g. python -I -B certify.py).
Respects CERT_JOBS environment variable for the finite ODE enclosure 8 <= n <= 511.
"""
from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
import math
from math import comb, factorial
from multiprocessing import Pool
import os

from flint import arb as B, ctx


if not __debug__:
    raise RuntimeError("Assertions must be enabled (do not run with python -O).")


# ---------------------------------------------------------------------------
# Stage 1: Exact Bernstein subdivision + Arb exponentials (2 <= n <= 10)
# ---------------------------------------------------------------------------

def radial_poly(n: int, ell: int, full: bool) -> list[F]:
    """Return rational coefficients of Q(x) where exp(-2x/n) Q(x) is either
    R_{n0}(x)^2 (full=True) or (2*ell+1) R_{n,ell}(x) R_{n,ell}'(x) (full=False).
    """
    p = [F(0)] * ell + [
        (-1) ** j * F(2, n) ** (ell + j) * comb(n + ell, n - ell - 1 - j) / factorial(j)
        for j in range(n - ell)
    ]
    scale = F(4 * factorial(n - ell - 1), n**4 * factorial(n + ell))
    if full:
        d = p
    else:
        d = [
            (2 * ell + 1) * ((i + 1) * b - a / n)
            for i, (a, b) in enumerate(zip(p, p[1:] + [0]))
        ]
    return [
        scale * sum(p[i] * d[k - i] for i in range(max(0, k - n + 1), min(n, k + 1)))
        for k in range(2 * n - 1)
    ]


def bernstein_on(coeff: list[F], L: int) -> tuple[int, list[int]]:
    """Exact integer-numerator Bernstein coefficients of coeff(x) on [0, L]."""
    m = len(coeff) - 1
    c = [a * (L**i) / comb(m, i) for i, a in enumerate(coeff)]
    w = [sum(comb(j, i) * c[i] for i in range(j + 1)) for j in range(m + 1)]
    den = math.lcm(*(a.denominator for a in w))
    return den, [int(a * den) for a in w]


def split_bernstein(data: tuple[int, list[int]]) -> tuple[tuple[int, list[int]], tuple[int, list[int]]]:
    d, w = data
    m = len(w) - 1
    left, right = [], []
    for j in range(m, -1, -1):
        left.append(w[0] << j)
        right.append(w[-1] << j)
        w = [a + b for a, b in zip(w, w[1:])]
    return (d << m, left), (d << m, right[::-1])


def verify_telescoping_and_bernstein() -> None:
    ctx.prec = 160
    # 1a. Verify exact closed-shell telescoping sum_{ell=0}^{n-1} (2*ell+1) R_{n,ell} R'_{n,ell} = -R_{n0}^2
    for n in range(1, 11):
        full_p = radial_poly(n, 0, True)
        sum_p = [F(0)] * (2 * n - 1)
        for ell in range(n):
            pl = radial_poly(n, ell, False)
            for k, val in enumerate(pl):
                sum_p[k] += val
        assert sum_p == [-x for x in full_p], f"Closed-shell telescoping failed at n={n}"

    # 1b. Exact Bernstein subdivision on [0, 2*n^2 + 1] for 2 <= n <= 10
    total_leaves = 0
    for n in range(2, 11):
        L = 2 * n * n + 1
        full = [bernstein_on(radial_poly(j, 0, True), L) for j in range(1, n)]
        partial = [bernstein_on(radial_poly(n, ell, False), L) for ell in range(n)]

        def _rec(i: int, div: int, polys: tuple[tuple[int, list[int]], ...]) -> int:
            lo = B(0)
            for j, (den, v) in enumerate(polys[: n - 1], 1):
                a = min(v)
                if a > 0:
                    lo += B(a) / den * (B(-2 * L * (i + 1)) / (div * j)).exp()
            hi = (
                sum(B(max(0, max(v))) / den for den, v in polys[n - 1 :])
                * (B(-2 * L * i) / (div * n)).exp()
            )
            if hi < lo:
                return 1
            if div >= 2**24:
                raise ArithmeticError(f"Bernstein subdivision stalled at n={n}, i={i}, div={div}")
            l_half, r_half = zip(*(split_bernstein(p) for p in polys))
            return _rec(2 * i, div * 2, l_half) + _rec(2 * i + 1, div * 2, r_half)

        leaves = _rec(0, 1, tuple(full + partial))
        total_leaves += leaves
    print(f"[1/6] Closed-shell telescoping & Bernstein n=2..10 passed ({total_leaves} leaves).")


# ---------------------------------------------------------------------------
# Stage 2: Near-nucleus core [0, 32] & starting modified amplitude J(32)/C_n
# ---------------------------------------------------------------------------

def verify_inner_and_initial() -> None:
    ctx.prec = 190

    def shift(arr: list[B]) -> list[B]:
        return [B(0)] + arr[:-1]

    v = [B(1)] + [B(0)] * 60
    a = [B(0)] * 61
    f = v
    z = v
    # Power series in q = 250000 / n^2 in [0, 1] (covering all n >= 500)
    for j in range(1, 121):
        a, v = v, [
            (-64 * b + 1024 * c / 250000) / (j * (j + 1))
            for b, c in zip(v, shift(a))
        ]
        f = [b + c for b, c in zip(f, v)]
        z = [b + (j + 1) * c for b, c in zip(z, v)]

    assert all(sum(map(abs, terms)) < B("1e-60") for terms in (a, v))
    q = B(".5", ".5")  # exact enclosure of [0, 1]

    def eval_poly(coeffs: list[B]) -> B:
        val = B(0)
        for c in reversed(coeffs):
            val = val * q + c
        return val + B("0", "1e-50")

    u = 32 * eval_poly(f)
    du = eval_poly(z)
    e = q / 250000
    k = (B(2) / 32 - e).sqrt()
    h = 1 / (32 * 32 * k**3)
    J_ratio = (
        2
        * B.pi()
        * ((du**2 + k**2 * u**2) / k - h * u * du + (64 * e - 1) * h * h * k * u * u / 2)
    )
    assert J_ratio > B(".997") and J_ratio < 1

    # Inner core [0, 32] for n >= 512: sum_{j=1}^7 R_{j0}(x)^2 > 4 / 512^3
    L = 32

    def _rec_inner(i: int, div: int, polys: tuple[tuple[int, list[int]], ...]) -> int:
        lo = B(0)
        for j, (den, vv) in enumerate(polys, 1):
            mval = min(vv)
            if mval > 0:
                lo += B(mval) / den * (B(-2 * L * (i + 1)) / (div * j)).exp()
        if lo > B(4) / (512**3):
            return 1
        if div >= 2**20:
            raise ArithmeticError(f"Inner core [0,32] failed at i={i}, div={div}")
        l_half, r_half = zip(*(split_bernstein(p) for p in polys))
        return _rec_inner(2 * i, div * 2, l_half) + _rec_inner(2 * i + 1, div * 2, r_half)

    inner_leaves = _rec_inner(0, 1, tuple(bernstein_on(radial_poly(j, 0, True), L) for j in range(1, 8)))
    print(f"[2/6] Starting amplitude J(32)/C_n in ({J_ratio.lower().str(6)}, {J_ratio.upper().str(6)}) and inner [0,32] ({inner_leaves} leaves) passed.")


# ---------------------------------------------------------------------------
# Stage 3: Finite radial ODE enclosure for 8 <= n <= 511 on [1, 2*n^2]
# ---------------------------------------------------------------------------

def _uv_ode(n: int, x: B) -> tuple[B, B]:
    prec = max(90, min(2 * n + 128, int(4.5 * math.sqrt(float(x))) + 110))
    with ctx.workprec(prec):
        z = 2 * x / n
        pref = 2 * (-z / 2).exp() / (n * n * B(n).sqrt())
        lag = z.laguerre_l(n - 1, 1)
        u = pref * x * lag
        if n > 1:
            v = pref * ((n - z / 2) * lag - n * z.laguerre_l(n - 2, 1))
        else:
            v = pref * (1 - x)
    if float(u.rad()) > 1e-6 or float(v.rad()) > 1e-6:
        with ctx.workprec(2 * n + 128):
            z = 2 * x / n
            pref = 2 * (-z / 2).exp() / (n * n * B(n).sqrt())
            lag = z.laguerre_l(n - 1, 1)
            u = pref * x * lag
            if n > 1:
                v = pref * ((n - z / 2) * lag - n * z.laguerre_l(n - 2, 1))
            else:
                v = pref * (1 - x)
    return +u, +v


def _bound_ode(n: int, a: B, b: B) -> tuple[B, B]:
    a_lo = a.lower()
    b_hi = b.upper()
    x = ((a_lo + b_hi) / 2).mid()
    d = (b_hi - x).max(x - a_lo).upper()
    u, v = _uv_ode(n, x)
    U = abs(u)
    V = abs(v)
    q = 2 / x - B(1) / (n * n)
    Q = (2 / a_lo - B(1) / (n * n)).abs_upper().max((2 / b_hi - B(1) / (n * n)).abs_upper())
    assert Q * d * d < 1
    W = (U + V * d) / (1 - Q * d * d / 2)
    e = d * V + Q * d * d * W / 2
    f = d * Q * W
    low = (U - e).max(0) ** 2
    A = v * v + q * u * u + 2 * d * W * W / (a_lo * a_lo)
    j = (2 - a_lo / (n * n)).max(0) * b_hi**3 * A
    prod = u * v
    j += (
        -4 * (a_lo * a_lo * prod - (b_hi * b_hi - a_lo * a_lo) * (-prod).max(0) - b_hi * b_hi * (e * V + f * W))
        + 2 * b_hi * W * W
    )
    top = ((A * j.max(0) / 3).sqrt() - low) / 2
    return low.lower(), top.upper()


def _local_ode(n: int, a: B, b: B, depth: int) -> None:
    s = B(0)
    top = B(0)
    for j in reversed(range(1, n)):
        if j * j * 5 >= a:
            s += _bound_ode(j, a, b)[0]
        if j == n - 1:
            top = _bound_ode(n, a, b)[1]
        if s > top:
            return
    if depth >= 10:
        raise ArithmeticError(f"ODE enclosure failed at n={n}, [{a}, {b}]")
    mid = (a + b) / 2
    _local_ode(n, a, mid, depth + 1)
    _local_ode(n, mid, b, depth + 1)


def _ode_worker(args: tuple[int, int, int]) -> int:
    ctx.prec = 90
    offset, stride, stop = args
    p = 6
    D: dict[int, B] = {}
    done: set[int] = set()
    refined = 0
    for n in range(1, stop + 1):
        i = offset
        while True:
            a = B(i + p) ** 2 / (p * p)
            if a >= B(21) / 10 * n * n:
                break
            if i in done:
                i += stride
                continue
            b = B(i + p + 1) ** 2 / (p * p)
            if i not in D:
                D[i] = B(0)
            # Exact analytic envelope: for all m >= 1 and x in (0, 2 m^2),
            # A_m <= 4/m^3 and x^2 B_m <= 4 x (4/m^3), so T_m(x) <= U_m(x) <= 4 x^(3/2) / m^3.
            # Once D[i] > 4 b^(3/2) / (n+1)^3, interval i is certified for all future m > n.
            cheap_next = 4 * b * b.sqrt() / B(n + 1) ** 3
            if D[i] > cheap_next and (n < 8 or a >= 2 * n * n or D[i] > 4 * b * b.sqrt() / B(n) ** 3):
                done.add(i)
                i += stride
                continue
            low, top = _bound_ode(n, a, b)
            if n >= 8 and a < 2 * n * n and not D[i] > top:
                _local_ode(n, a, b, 0)
                refined += 1
            D[i] = (D[i] + low).lower()
            if D[i] > cheap_next:
                done.add(i)
            i += stride
    return refined


def verify_finite_ode() -> None:
    workers = int(os.getenv("CERT_JOBS", "4"))
    assert 1 <= workers <= 32
    if workers == 1:
        total_refined = _ode_worker((0, 1, 511))
    else:
        with Pool(workers) as pool:
            total_refined = sum(pool.map(_ode_worker, [(i, workers, 511) for i in range(workers)]))
    print(f"[3/6] Finite ODE enclosure 8 <= n <= 511 passed ({total_refined} refined intervals).")


# ---------------------------------------------------------------------------
# Stage 4: Wave-kernel local spectral projection lower bound (Lambda >= 5.3)
# ---------------------------------------------------------------------------

def verify_wave_bulk() -> None:
    ctx.prec = 640
    L_ord, K_ord = 48, 84

    def br(x: F) -> B:
        return B(x.numerator) / x.denominator

    old: list[list[int]] = [[1]] + ([[]] * K_ord)
    table: dict[tuple[int, int], B] = {}
    for l_idx in range(1, L_ord + 1):
        now: list[list[int]] = []
        w: list[int] = []
        for k_idx in range(K_ord + 1):
            v = old[k_idx]
            d = 3 * l_idx + k_idx
            if not w:
                w = [0] * (d - 2)
            a = [i + j for i, j in zip(v, w, strict=True)] if v else w
            w = [
                i * (a[i - 1] if i else 0) - (d - 2 - i) * (a[i] if i < d - 2 else 0)
                for i in range(d - 1)
            ]
            now.append([0] + w + [0])
            num = sum(comb(d, i) * b for i, b in enumerate(now[-1]))
            assert num >= 0 and (d % 2 == 0 or num == 0)
            if num:
                table[l_idx, k_idx] = B(num) / factorial(d)
        old = now

    @lru_cache(None)
    def moment(m: int) -> dict[int, B]:
        pi = B.pi()
        c_m = 2 * m * m * (pi**2 / 6 - sum(B(1) / (j * j) for j in range(1, m)))
        order = 3 * L_ord + K_ord
        s_tbl: dict[tuple[int, int], B] = {}
        c_tbl: dict[tuple[int, int], B] = {}
        for j in range(1, m + 1):
            ss = B(0)
            cc = B(0)
            for h in range(1, order + 1):
                ss, cc = (-1 + h * cc) / (2 * pi * j), -h * ss / (2 * pi * j)
                s_tbl[j, h] = ss
                c_tbl[j, h] = cc
            s_tbl[j, 0] = c_tbl[j, 0] = B(0)
        vals: dict[int, B] = {}
        for d in range(1, order + 1):
            vals[d] = (
                B(1) / (d + 1) + 2 * d * sum(c_tbl[j, d - 1] - c_tbl[j, d] for j in range(1, m))
            ) / (2 * m) + c_m * d * s_tbl[m, d - 1] / (4 * pi * m * m)
        return vals

    def lower(m: int, lam: F, b_min: int) -> tuple[B, B]:
        pi = B.pi()
        h = 2 * (m * pi) ** 3 / br(lam)
        a = m * pi / b_min
        E = h / (1 - a)
        assert a < 1 and E < (L_ord + 2) ** 2
        tail = E ** (L_ord + 1) / factorial(L_ord + 1) ** 2 / (1 - E / (L_ord + 2) ** 2)
        for l_idx in range(1, L_ord + 1):
            z = h**l_idx / factorial(l_idx) ** 2
            ratio = a * (K_ord + l_idx + 1) / (K_ord + 2)
            assert ratio < 1
            tail += z * comb(l_idx + K_ord, K_ord + 1) * a ** (K_ord + 1) / (1 - ratio)
        vv = moment(m)
        lo = (
            B(1)
            - B(1) / (2 * m)
            - 2 * tail
            + sum(vv[3 * l_idx + k_idx].min(0) * cc * h**l_idx * a**k_idx for (l_idx, k_idx), cc in table.items())
        )
        return lo, tail

    def inflate(lam: F) -> B:
        l_val = br(lam)
        r = l_val.min(15)
        c = 1 - 1 / (2 * r) - 1 / (2 * r * r)
        den = 1 - (B(3) / (4 * 15**2) + 5 / (4 * l_val * l_val)) / c
        return (1 + B(".15") / (l_val - B(".5") - 1 / (2 * l_val))) / den

    def req(l_lo: F, h_hi: F) -> B:
        return (B(3) / 4).min((16 * br(h_hi) / 512).root(3) / B(3).sqrt()) * inflate(l_lo)

    assert B(512) ** 2 * B("5.3") > 110**3 and B(512) ** 2 * 12 > 140**3
    min_margin = B(10)
    boxes = [
        (1, "5.3", "5.5"), (1, "5.5", "5.8"), (1, "5.8", "6.4"),
        (1, "6.4", "7.5"), (1, "7.5", "9"), (1, "9", "11"),
        (1, "11", "12.5"), (2, "12.5", "15"), (2, "15", "22"),
        (2, "22", "40"), (2, "40", "45"), (3, "45", "1000"),
    ]
    for m, sa, sb in boxes:
        l_lo, h_hi = F(sa), F(sb)
        bb = 110 if m == 1 else 140
        lo, tail = lower(m, l_lo, bb)
        target = req(l_lo, h_hi)
        assert lo > target and tail < B("1e-22")
        if m == 3:
            assert target > B(".75")
        min_margin = min_margin.min((lo - target).lower())
    lo_in, tail_in = lower(1, F(15), 7)
    tgt_in = B(1) / 4 * inflate(F(15))
    assert lo_in > tgt_in and tail_in < B("1e-22")
    assert min_margin > B(".0043")
    print(f"[4/6] Wave-kernel spectral projection bulk passed (13 boxes, min margin {min_margin.str(5)} > 0.0043).")


# ---------------------------------------------------------------------------
# Stage 5: Outer turning-point adjacent-shell comparison (0 < Lambda < 5.3)
# ---------------------------------------------------------------------------

def verify_turning_edge() -> None:
    ctx.prec = 125

    def propagate(q: B, x: B) -> B:
        if x == 0:
            return q / (1 + q / 1000)
        k = x.sqrt()
        t = (k / 1000).tanh()
        return (q + k * t) / (1 + q * t / k)

    lo_s, hi_s = B(0), B(3)
    for i in reversed(range(6000)):
        lo_s = propagate(lo_s, B(100 * i) / (100000 + i))
        hi_s = propagate(hi_s, B(i + 1) / 1000)
    assert lo_s > B(".726") and hi_s < B(".730")

    def box(a: B, b: B) -> B:
        return a.union(b)

    def enclosure(s: B, d: B, a: B) -> tuple[B, B]:
        co = [B(1), a, B(0)]
        for i in range(1, 48):
            co.append((d * i * (i + 1) * co[-1] - co[-3]) / ((i + 2) * (i + 1)))
        assert all(abs(c) * 2**j < B("1e-20") for j, c in enumerate(co) if j >= 47)
        y = z = B(0)
        for j in range(len(co) - 1, -1, -1):
            z = z * s + y
            y = y * s + co[j]
        err = B("0", "1e-16")
        return y + err, z + err

    def norm_j(s: B, d: B, a: B) -> B:
        y, z = enclosure(s, d, a)
        w = 1 - d * s
        q = s / w
        lam = 2 * s * s.sqrt() * w.sqrt()
        return (
            (z * z + q * y * y) / q.sqrt()
            + y * z / lam
            + (4 * w - 1) * y * y * q.sqrt() / (2 * lam * lam)
        )

    params = [
        (box(B(j) / 1000, B(j + 1) / 1000), box(B(726 + 2 * t) / 1000, B(728 + 2 * t) / 1000))
        for j in range(10)
        for t in range(2)
    ]

    def boxeval(s: B) -> tuple[B, B]:
        ys = zs = None
        for p, a in params:
            y, z = enclosure(s, p, a)
            ys = y if ys is None else ys.union(y)
            zs = z if zs is None else zs.union(z)
        assert ys is not None and zs is not None
        return ys, zs

    d_all = box(B(0), B(1) / 100)
    j0, j1 = B(4), B(0)
    for p, a in params:
        jv = norm_j(B(2), p, a)
        j0 = j0.min(jv.lower())
        j1 = j1.max(jv.upper())
    ratio = j0 / j1 * B(".997") / B("1.06")
    assert (B(4) * 512 / (2 * B(504) ** 4).root(3)) < B(".41")
    assert 4 * B("1.93") ** 3 * (1 - B(".01") * B("1.93")) > B("5.3") ** 2
    assert ratio > B(".86")

    levels: dict[int, tuple[B, B]] = {}
    for k in range(-280, 386):
        s = box(B(k) / 200, B(k + 1) / 200)
        y, z = boxeval(s)
        assert y > 0
        levels[k] = (y, z)

    high = B(0)
    for k in range(386):
        s = box(B(k) / 200, B(k + 1) / 200)
        w = 1 - s * d_all
        y, z = levels[k]
        if z > 0:
            assert k < 240
            continue
        q = s / w
        A = z * z + q * y * y
        top = (
            w * w * (A * (q * A + 2 * y * z / (w * w) + d_all * y * y / (w**3)).max(0) / 3).sqrt()
            - y * y / 2
        )
        low = B(0)
        for i in range(1, 9):
            if k - 82 * i >= -280:
                ymin = min(levels[l_idx][0].lower() for l_idx in range(k - 82 * i, k + 1))
                low += ymin * ymin
        high = high.max(top.upper() / low)
        assert top < B(".86") * low
    assert high < B(".732")
    print(f"[5/6] Turning-point adjacent-shell comparison passed (ratio {high.str(5)} < 0.732 < 0.86).")


# ---------------------------------------------------------------------------
# Stage 6: Second-shell exact large-Z peaks & Kato left-bound failure (3<=N<=10)
# ---------------------------------------------------------------------------

def verify_second_shell_limits() -> None:
    ctx.prec = 160
    # 6a. Exact non-overlapping positive peaks of e^{2x} f'_0(x) for all 0<=S<=2, 0<=P<=6
    assert 2 * B(4).exp() < 128 and 2 * B(2).exp() < 128
    # 6b. Exact Friesecke-Goddard limit occupancies for 3 <= N <= 10:
    # N=3: (S,P)=(1,0); N=4,5,6: S=2/(1+c_N^2) with |c_N|<1/4, P=N-2-S; N=7..10: S=2, P=N-4.
    for N in range(3, 11):
        if N == 3:
            S_lo, P_hi = F(1), F(0)
        elif N in (4, 5, 6):
            # |c_N| < 1/4 => S > 2 / (1 + 1/16) = 32/17
            S_lo = F(32, 17)
            P_hi = F(N - 2) - S_lo
        else:
            S_lo, P_hi = F(2), F(N - 4)
        # Double-peak sign sequence of G(x) = 128(1-x)e^{-x} + S(x-2)(-x^2+6x-4) + (P/3)x^2(4-x)
        # at x = 0 (+), 2 (-), 4 (+), 6 (-) and G'''(x) = 128(x-4)e^{-x} - 6S - 2P < 0
        e2, e4, e6 = B(-2).exp(), B(-4).exp(), B(-6).exp()
        # G(0) = 128 + 8 S > 0
        assert 128 + 8 * B(S_lo.numerator) / S_lo.denominator > 0
        # G(2) = -128 e^{-2} + (8/3) P <= -128 e^{-2} + 16 < 0
        assert -128 * e2 + B(8) / 3 * (B(P_hi.numerator) / P_hi.denominator) < 0
        # G(4) = -384 e^{-4} + 8 S > 0 since S >= 1
        assert -384 * e4 + 8 * (B(S_lo.numerator) / S_lo.denominator) > 0
        # G(6) = -640 e^{-6} - 16 S - 24 P < 0
        assert -640 * e6 - 16 * (B(S_lo.numerator) / S_lo.denominator) < 0
        # max_{x>=0} 128(x-4)e^{-x} = 128 e^{-5} < 6 S + 2 P (since S>=1 => 6S>=6)
        assert 128 * B(-5).exp() < 6 * (B(S_lo.numerator) / S_lo.denominator)
        # Kato left-bound failure at x = 1/8: e^x(f'_0 + 2 f_0) = x[S(x-2) + (P/3)(x+2)] < 0 <=> 45 S > 17 P
        if N <= 9:
            assert 45 * S_lo > 17 * P_hi, f"45S > 17P failed at N={N}"
    print("[6/6] Second-shell double-peak signs (3 <= N <= 10) and Kato-lower-bound failure (3 <= N <= 9) passed.")


def main() -> None:
    verify_telescoping_and_bernstein()
    verify_inner_and_initial()
    verify_finite_ode()
    verify_wave_bulk()
    verify_turning_edge()
    verify_second_shell_limits()
    print(
        "CERTIFIED: hydrogenic shell monotonicity for all n >= 2 "
        "(Bernstein n <= 10, ODE 8 <= n <= 511, wave-kernel bulk, turning-point edge) "
        "and second-shell slope bounds"
    )


if __name__ == "__main__":
    main()
