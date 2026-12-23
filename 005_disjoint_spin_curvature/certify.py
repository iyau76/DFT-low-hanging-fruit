"""Integer certificate for separated magnetization probes in the Coulomb torus."""


if not __debug__:
    raise RuntimeError("Assertions required")
from fractions import Fraction as F
import json
from itertools import product

SCALE = 10**16
PI_LO = F(3141592653589793, 10**15)
PI_HI = F(3141592653589794, 10**15)


def atan_bounds(x, n_even):
    partial = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(n_even))
    return partial, partial + x**(2*n_even+1) / (2*n_even+1)


def norm4_tail(cutoff):
    return F(26, cutoff)


def kernel_bounds(q, cutoff):
    # Each integer term is rounded down in units 1/SCALE.
    kinetic_sum = 0
    conv_sum = 0
    pair_sum = 0
    npoints = (2 * cutoff + 1) ** 3
    axis = range(-cutoff, cutoff + 1)
    for x, y, z in product(axis, repeat=3):
        p2 = x*x + y*y + z*z
        r2 = (x-q)**2 + y*y + z*z
        if p2 and r2:
            conv_sum += SCALE // (2 * p2**2 * r2)
            pair_sum += SCALE * q*q // (4 * p2**2 * r2**2)
        p4 = p2**2 if p2 else 1
        r4 = r2**2 if r2 else 1
        p_comp = x if p2 else 0
        r_comp = x - q if r2 else 0
        numerator = q*(p_comp*r4 + r_comp*p4)
        denominator = p4*r4
        kinetic_sum += SCALE*numerator**2 // (4*(p2+r2)*denominator**2)

    center = F(2, q**6) + F(conv_sum + pair_sum - kinetic_sum, SCALE)
    scale = 1 - F(q, cutoff + 1)
    conv_tail = F(26, 6 * cutoff**3) / scale**2
    pair_tail = F(26 * q*q, 20 * cutoff**5) / scale**4
    kinetic_tail = F(13, 3 * cutoff**3) * (1 + scale**-3)**2
    rounding = F(npoints, SCALE)
    return center - rounding - kinetic_tail, center + 2*rounding + conv_tail + pair_tail


def signed_multiply(a, b):
    bounds = [x*y for x in a for y in b]
    return min(bounds), max(bounds)


def certify():
    a_lo, a_hi = atan_bounds(F(1, 5), 12)
    b_lo, b_hi = atan_bounds(F(1, 239), 4)
    assert PI_LO < 16*a_lo - 4*b_hi < 16*a_hi - 4*b_lo < PI_HI
    small = 8
    norm4_bound = norm4_tail(small)
    for x, y, z in product(range(-small, small + 1), repeat=3):
        p2 = x*x + y*y + z*z
        if p2:
            norm4_bound += F(1, p2**2)
    assert norm4_bound < 19
    qmax = 24
    cutoff = 32
    lows = []
    highs = []
    for q in range(1, qmax + 1):
        if q % 4 == 0 and q != 4:
            continue
        if q == 4:
            weight = (F(1, 32), F(1, 32))
        else:
            sin_squared = F(1, 2) if q % 2 else F(1)
            numerator = 32 * sin_squared
            denominator = (16 - q*q)**2
            weight = (numerator / denominator / PI_HI**2, numerator / denominator / PI_LO**2)
        if q % 2:
            weight = (-weight[1], -weight[0])
        lo, hi = signed_multiply(kernel_bounds(q, cutoff), weight)
        lows.append(lo)
        highs.append(hi)

    # Use the exact lattice bound |K2(q)| < 32 uniformly.
    tail = F(2*32*16, 3*qmax**3) / PI_LO**2 / (1 - F(16, (qmax+1)**2))**2
    # Even probability mollifier on [-eta, eta], eta = 1/1000; ||f'||² = 2.
    smoothing = F(64, 10**6)
    lo = sum(lows) - tail - smoothing
    hi = sum(highs) + tail + smoothing
    assert F(197, 10000) < lo < hi < F(253, 10000)
    # Analytic disk remainder, divided by lambda**2, at the worst endpoint.
    lam = F(1,10**9)
    assert F(197,10000)-F(9*10**6,8)*lam/(1-1000*lam) > F(18,1000)
    assert F(18,1000)/(F(1,4)+F(9,8)*lam+F(18,1000)*lam**2) > F(71,1000)
    return {
        "max_kernel": 32,
        "cutoff_max_norm": cutoff,
        "qmax": qmax,
        "finite_interval_in_trillionths": [str(sum(lows)*10**12//1), str(-(-sum(highs)*10**12//1))],
        "fourier_tail": str(tail),
        "mollification_error": str(smoothing),
        "certified_cross_interval_in_trillionths": [str(lo*10**12//1), str(-(-hi*10**12//1))],
        "asserted_cross_interval": ["0.0197", "0.0253"],
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
    print("CERTIFIED: cross curvature > 0.018 lambda^2 for 0 < lambda <= 10^-9 under the analytic bounds in main.tex")
