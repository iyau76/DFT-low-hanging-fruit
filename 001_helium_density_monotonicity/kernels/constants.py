"""Exact hand-checks for the Z>=2 proof. Uses only Python's standard library."""
from fractions import Fraction as F
from math import factorial, comb


def check_moments():
    for power, ref in [(0, 1), (1, F(35, 16)), (-1, F(5, 8)), (-2, F(2, 3))]:
        moment = sum(c*factorial(j+power)/2**(j+power+1)
                     for j, c in enumerate((F(1, 2), F(1), F(2, 3)), 2))
        assert moment == ref


def check_bounds():
    g = F(3, 8)
    for l, r, b, m in [
            (F(16, 35), F(".49"), F(".036"), F(".06545")),
            (F(".49"), F(".515"), F(".053"), F(".06631")),
            (F(".515"), F(5, 8), F(".066"), F(".06718"))]:
        k = (1-b/g)/47
        vertex = (1+256*k)/(560*k)
        x = max(l, min(vertex, r))
        assert x-k*(280*x*x-256*x+80) <= 2*b
        assert 2*b < l
        assert ((F(2, 3)-l*l)/4+b*l)/2 < m < F(".26")**2
    # Use 3.14 < pi < 22/7. Bound exp(x) by summing through order six.
    assert 7+F(2, 3)*F(22, 7)**2 < F("3.69")**2
    for x, limit in [(F(".4"), 1/F(".67")), (F(".8"), F("2.23"))]:
        assert sum(x**j/factorial(j) for j in range(7)) + x**7/factorial(7)/(1-x/8) < limit
    assert F(".954")**2 < 1-F(".066")/(2*g)
    assert F(".67")*(2*F(".954")-F("3.69")*F(".26")) > F(".635")
    assert F(".364")**2 > 2*F(".066")
    assert 4*(F(".52")+F(".364"))**2/F("3.14")**2 < F(".318")
    assert (1-F(".55")*F(".4")*F("2.23")/3)*F(".635")**2 > F(".337")


def check_exterior():
    # q = sum_{j=0}^3 q_j r^{-j}. Coefficients ordered by increasing power.
    q = [F(t, 1000) for t in (-640, 696, 278, -22)]
    r = F(2, 5)
    assert sum(t/r**i for i, t in enumerate(q)) < 1/r
    assert 1920*r*r+608*r-278 > 0
    res = [F(0)]*7
    res[6], res[5] = F(217, 512), F(-2)
    for j, a in enumerate(q):
        res[5-j] += j*a
        for k, b in enumerate(q):
            res[6-j-k] -= a*b
    p = [F(0)]*9
    p[7] = 1
    for j, a in enumerate(res):
        p[j] += a
        p[j+2] += a
    assert [8000000*t for t in p] == [
        -3872, 97856, -905152, 1224768, 3638112, -7746048, 4653217, -872960, 113825]
    for k in range(9):
        assert sum(t*comb(j, k) for j, t in enumerate(p)) > 0
        assert sum(t*comb(j, i)*r**(j-i)*comb(8-j, k-i)
                   for j, t in enumerate(p) for i in range(min(j, k)+1)) > 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check_moments()
    check_bounds()
    check_exterior()
    print("Verified the moment, inner-bound and exterior-polynomial arithmetic.")
