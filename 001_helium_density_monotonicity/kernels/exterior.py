"""Riccati comparison using integer arithmetic. No imports from other projects."""
from fractions import Fraction as F
from itertools import combinations

N = 2000
S = 10**15
END = 12
GAP = F(3, 8)
T = F(1097, 1000)


def lower_envelope(lo, hi):
    # Affine lower bounds A-B*beta on I, from products and the threshold state.
    lines = [(F(0), F(0)), (F(245, 1000)*T, F(245, 1000))]
    for j in range(17):
        a = 1 - F(5*j, 256)
        lines.append((2*a - a*a - F(1, 2), F(5, 8)*a))
    vertices = {lo, hi}
    for (a, b), (c, d) in combinations(lines, 2):
        if b == d:
            continue
        t = (a-c)/(b-d)
        if lo < t < hi and a-b*t == max(x-y*t for x, y in lines):
            vertices.add(t)
    return [(int(t*S), int(max(x-y*t for x, y in lines)*S)) for t in vertices]


def ceil(a, b):
    return -(-a//b)


def certify(lo, hi, radius, *, trace=None):
    table = lower_envelope(lo, hi)
    # On r >= END both r*(I+gap) and r*(I+beta*r/(1+r*r)) increase.
    for b, i in table:
        assert END*(i + min(S*3//8, b*END//(1+END**2))) >= S
    assert (radius*N).denominator == 1
    p = 0
    if trace is not None:
        trace.append((END,0))
    gap = 100*S
    for j in range(END*N-1, int(radius*N)-1, -1):
        v = min(S*k*N//(k*k+N*N) for k in (j, j+1))
        bound = min(i + min(S*3//8, b*v//S) for b, i in table)
        a = 2*(ceil(N*S, j) - bound)
        L = p + ceil(a + ceil(p*p, S), N)
        for _ in range(10):
            rhs = p + ceil(a + ceil(max(L*L, p*p), S), N)
            if L >= rhs:
                break
            L = rhs
        assert (L-p)*N*S >= a*S + max(L*L, p*p)
        gap = min(gap, N*S//(j+1)-max(L, p))
        assert gap > 0, (lo, hi, j, N, gap)
        p = L
        if trace is not None:
            trace.append((j/N,L/S))
    print(f"beta in [{lo},{hi}], R={radius}, min gap >= {F(gap,S)}")


if __name__ == "__main__":
    certify(F(0), T, F(9, 10))
    certify(F(1), F(1), F(7, 10))
    certify(F(0), F(1, 2), F(2, 5))
    certify(F(0), F(1, 3), F(3, 10))
    certify(F(0), F(1, 5), F(1, 5))
    certify(F(0), F(1, 10), F(13, 100))
