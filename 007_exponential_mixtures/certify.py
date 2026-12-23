"""Exact identities for the cusp, trial energy, and five-point test."""
from sympy import symbols, expand, Rational as Q, factorial, Poly
if not __debug__:
    raise RuntimeError("Use an interpreter without -O")


def zero(poly):
    if expand(poly) != 0:
        raise ArithmeticError(poly)


Z,A,B,t,s,b,h = symbols("Z A B t s b h")
d1 = -Z
d2 = 2*(Z**2+Z**2/4+A+B)/3
d3 = -7*Z**3/12 - Z*A - 5*Z*B/3
C = d2 - d1**2
T = d3 - 3*d1*d2 + 2*d1**3
zero(C-2*(A+B-Z**2/4)/3)
zero(T-Z*C/2-2*Z*A/3)
mom = [1,-d1,d2,-d3]
integrand = Poly((t-b)*(t-Z)**2, t)
avg = sum(mom[i]*integrand.nth(i) for i in range(4))
zero(avg - (Z-b)*C + T)
# Exponential 1s trial radial density 4 a^3 r^2 exp(-2ar).
# With a=1, the Coulomb integral is 32 int s^2 exp(-4s)(s/2+1/4) ds.
u = Poly(32*s*s*(s/2+Q(1,4)),s)
coul = sum(u.nth(i)*factorial(i)/4**(i+1) for i in range(4))
assert coul == Q(5,8)
a = (Z-Q(5,16))/2
energy = 2*a*a - 2*a*Z + a*coul
zero(energy+(Z-Q(5,16))**2/2)
I = -Z**2/4 - energy
for expr in [I-Z**2/16, -(Z-1)**2/4-energy-Z**2/4]:
    assert all(q > 0 for q in Poly(expr.subs(Z, Q(3,2)+s),s).all_coeffs())
# Check the Taylor coefficients of the five-sample functional in QQ[Z,A,B,b].
def expo(x):
    return sum((-x*h)**j/factorial(j) for j in range(4))
def dens(k):
    return sum(d*(k*h)**j/factorial(j) for j,d in enumerate([1,d1,d2,d3]))
x,y,z=symbols("x y z")
poly = Poly((x-z)*(z-y)**2,z)
zero(poly.as_expr()-(x*y*y-(2*x*y+y*y)*z+(x+2*y)*z*z-z**3))
expr=sum(poly.nth(k).subs({x:expo(b),y:expo(Z)})*dens(k) for k in range(4))
zero(expand(expr - h**3*avg).as_poly(h).rem(Poly(h**4,h)).as_expr())
# For c <= a <= u <= 1 the deficit is at most (1-a)(1-c)^2.
# Here x=a, y=c, z=u. Both terms on the right are nonnegative.
zero((1-x)*(1-y)**2 - (z-x)*(z-y)**2
     - (1-z)*((1-y)**2+(z-x)*(1+z-2*y)))
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("trial_check.py")), run_name="__main__")
print("CERTIFIED: cusp identities, Coulomb moment, gap, five-point polynomial and degree-20 trial violation")
