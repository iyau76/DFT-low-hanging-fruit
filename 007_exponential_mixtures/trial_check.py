"""Arb enclosure of a five-radius test for one specified degree-20 trial only.

At Z=2 the radius in this test and the trial radius both equal twice the
radius in bohr. No bound on the difference from the exact density is used.
"""
import json
from pathlib import Path
from flint import arb, ctx, fmpq as Q, fmpq_poly as P


def laguerre(x, n):
    basis = [P([1]), 1-x]
    for i in range(1, n):
        basis.append(((2*i+1-x)*basis[i] - i*basis[i-1])/(i+1))
    return basis


def trial():
    src = Path(__file__).resolve().parent/"figures"/"helium_trial.json"
    data = json.loads(src.read_text(encoding="utf8"))
    n = data["N"]
    if (n, data["beta"], data["A"], data["C"]) != (20, "1/2", "2", "4"):
        raise ValueError("Different trial")
    entries = iter(data["coeff"])
    basis = {}
    for total in range(n+1):
        for i in range(total+1):
            for j in range(min(i, total-i)+1):
                k = total-i-j
                w = next(entries)
                if type(w) is not int:
                    raise ValueError("Noninteger coefficient")
                basis[i,j,k] = basis[j,i,k] = w
    if next(entries, None) is not None:
        raise ValueError("Extra trial coefficient")
    return n, basis


def marginal(r, n, basis):
    # a = r*t, c = r*(1-t), y = 2b. Integrate first against exp(-y) dy.
    a = P([0,r])
    c = P([r,-r])
    la, lc = laguerre(2*a,n), laguerre(4*c,n)
    p = [P([]) for _ in range(n+2)]
    for (i,j,k), w in basis.items():
        p[j] += w * la[i] * lc[k]
    # q represents y times the trial polynomial, including the degree n+1 term.
    q = [(2*j+1)*p[j] for j in range(n+2)]
    for j in range(n+1):
        q[j+1] -= (j+1)*p[j]
        q[j] -= (j+1)*p[j+1]
    poly = sum((a*u+v/2)*(c*u+v/2) for u,v in zip(p,q))
    # Integrate exp(2*r*t) t^k over [0,1] by parts. All other factors
    # independent of r cancel on division by the contact value.
    if not r:
        return arb(sum(x/(i+1) for i,x in enumerate(poly.coeffs())))
    z = arb(2*r)
    end = z.exp()
    moment = (end-1)/z
    value = arb(0)
    for i,x in enumerate(poly.coeffs()):
        if i:
            moment = (end-i*moment)/z
        value += moment*x
    return (-2*z).exp()*value


def verify():
    n, basis = trial()
    h, R, b = Q(37,1000), Q(24), Q(23,20)
    with ctx.workprec(768):
        contact = marginal(Q(0),n,basis)
        if not contact > 0:
            raise ArithmeticError("Nonpositive contact density")
        f1, f2, f3, fR = [marginal(x,n,basis)/contact for x in (h,2*h,3*h,R)]
        a, c = arb(-b*h).exp(), arb(-2*h).exp()
        D = a*c*c-(2*a*c+c*c)*f1+(a+2*c)*f2-f3
        tail = arb(b*R).exp()*fR
        score = D+(1-a)*(1-c)**2*tail
        print("Trial core / weighted tail / five-point value:",
              D.str(17), tail.str(17), score.str(17))
        if not (arb("-2.256e-7") < score < arb("-2.255e-7")):
            raise ArithmeticError("Trial enclosure failed")


if __name__ == "__main__":
    verify()
