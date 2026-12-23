"""Portable two-sided enclosure. Python + NumPy object arrays of Python integers."""
from fractions import Fraction
import json, math
from pathlib import Path
import numpy as np

N = 100
M = N + 3
u, t = 9, 40  # distance and derivative multipliers
K = 2 * u**3 * t**2


def X(p, axis):
    """Multiply a Laguerre series by its coordinate."""
    a = np.moveaxis(p, axis, 0)
    b = a.copy()
    for i in range(M + 1):
        b[i] = (2*i + 1) * a[i]
        if i:
            b[i] -= i * a[i-1]
        if i < M:
            b[i] -= (i+1) * a[i+1]
    return np.moveaxis(b, 0, axis)


def Y(p, axis):
    """Twice the derivative including the exponential."""
    a = np.moveaxis(p, axis, 0)
    b = a - 2 * np.cumsum(a[::-1], axis=0, dtype=object)[::-1]
    return np.moveaxis(b, 0, axis)


def r(p): return 10*X(p, 0) + 3*X(p, 2)
def s(p): return 10*X(p, 1) + 3*X(p, 2)
def d(p): return 10*(X(p, 0) + X(p, 1))
def R(p): return 9*Y(p, 0) - 9*Y(p, 1) + 30*Y(p, 2)
def S(p): return 9*Y(p, 1) - 9*Y(p, 0) + 30*Y(p, 2)
def D(p): return 9*Y(p, 0) + 9*Y(p, 1) - 30*Y(p, 2)


def apply(p):
    rp, sp, dp = R(p), S(p), D(p)
    rd, sd = R(dp), S(dp)
    h = r(s(d(R(rp) + S(sp) + 2*D(dp))))
    h += u*t*(2*s(d(rp)) + 2*r(d(sp)) + 4*r(s(dp)))
    h += s(r(r(rd)) + d(d(rd)) - s(s(rd)))
    h += r(s(s(sd)) + d(d(sd)) - r(r(sd)))
    h += 2*u*t**2*(r(d(p)) + s(d(p))) - t**2*r(s(d(p)))
    return h, 2*u*t**2*r(s(p))



F = Fraction

def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def upper_root(x):
    check(x >= 0)
    scale = 10**24
    return F(1 + math.isqrt(x.numerator * scale**2 // x.denominator), scale)


def norm(R, q):
    # q=3: all axes with exponent -2/3. q=2: last two axes with -1/2.
    base = q*q
    c, w = [1], [1]
    for i in range(M):
        for vals, num in ((c, q-1), (w, 1)):
            a, rem = divmod(vals[-1]*(base*i + q*num), i+1)
            check(rem == 0)
            vals.append(a)
    powers = np.array([base**i for i in range(M+1)], dtype=object)
    a = R.copy()
    idx = a.nonzero()
    exp = M - sum(idx)
    check(np.all(exp >= 0))
    a[idx] *= powers[exp]
    c = np.array(c, dtype=object)
    for axis in range(3-q, 3):
        z = np.moveaxis(a, axis, 0)
        b = z.copy()
        for j in range(M):
            line = z[:,j,:]
            for i in range(M-j):
                m = M-j-i
                b[i,j,:m] += c[1:m+1] @ line[i+1:i+m+1,:m]
        a = np.moveaxis(b, 0, axis)
    w = np.array(w, dtype=object)*powers
    w0 = w if q == 3 else powers*powers
    v = sum(w0[i]*(w[:L] @ (a[i,:L,:L]**2) @ w[:L])
            for i in range(M+1) for L in (M+1-i,))
    check(type(v) is int and v > 0)
    return F(v, base**(2*M))


def evaluate(details=None):
    rec = json.loads(Path(__file__).with_name("trial.json").read_text())
    check((rec["N"], rec["A"], rec["C"]) == (100,"9/10","3"))
    p = np.zeros((M+1,)*3, dtype=object)
    values = iter(rec["coeff"])
    for degree in range(N+1):
        for i in range(degree+1):
            for j in range(min(i, degree-i)+1):
                a = next(values)
                check(type(a) is int)
                p[i,j,degree-i-j] = p[j,i,degree-i-j] = a
    check(next(values, False) is False)
    H, V = apply(p)
    h, v = np.sum(H*p), np.sum(V*p)
    check(type(h) is int and type(v) is int and h > v > 0)
    check(h*rec["den"] == K*rec["H"] and v*rec["den"] == K*rec["V"])
    g = F(h,v)
    R = H*v - V*h
    del H
    check(np.array_equal(R, R.swapaxes(0,1)))
    dp = d(p)
    mu = F(np.sum(dp*V), u*v)
    variance = F(np.sum(dp*d(V)), u*u*v) - mu**2
    del V, dp, p
    # Holder: Gamma(4/3) <= 1. AM-GM: (4 A^2 C)^(2/3) < 114/25.
    check(F(114,25)**3 > (4*F(9,10)**2*3)**2)
    delta2 = F(342,25)*norm(R,3)/(K*v**3)
    # pi < 22/7, sqrt(A C) < 5/3
    check(F(5,3)**2 > F(27,10))
    D = upper_root(F(110,21)*norm(R,2)/(K*v**3))
    gap = g-1
    Delta = delta2/gap
    check(0 < Delta/gap < F(1,10000))
    # 2(1-sqrt(1-y)) <= y/(1-y) by rationalization.
    e2 = Delta/(gap-Delta)
    eta = upper_root(e2)
    root = upper_root(mu)
    A = gap*(1-e2)
    B = D + Delta*root + 2*gap*e2*root
    C = gap*e2*mu + e2/4
    X = (B + upper_root(B*B+4*A*C))/(2*A)
    bound = mu + 2*eta*upper_root(variance) + X**2
    if details is not None:
        details.update(g=g, mu=mu, variance=variance, delta2=delta2, D=D,
                       gap=gap, Delta=Delta, eta=eta, X=X, inverse_B=bound)
    return 1/(g+Delta), 1/g, 1/bound


if __name__ == "__main__":
    lo, hi, B = evaluate()
    for name, x, up in (("Z lower",lo,0),("Z upper",hi,1),("B lower",B,0)):
        print(name, (x.numerator*10**15//x.denominator+up), "/ 10^15",flush=True)
    check(F("0.911028210655250") < lo < hi < F("0.911028224078377") < 1/F("1.097"))
    check(B > F("0.245036691319253"))
    print("CERTIFIED: trial forms, weighted residual bounds and threshold inequalities")
