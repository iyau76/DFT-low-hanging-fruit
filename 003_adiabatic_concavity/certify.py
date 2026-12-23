"""Exact checks of the constants and polynomial lemmas in the proof."""

if not __debug__:
    raise RuntimeError("Assertions required")
from fractions import Fraction as Q
from itertools import product

# Shell integral: radial split rho^3/(3 rho)+(1-rho^2)/2.
assert Q(1, 3)-Q(1, 2) == -Q(1, 6)
mean_inverse_distance = 3*(Q(1, 2)-Q(1, 6)*Q(3, 5))
assert mean_inverse_distance == Q(6, 5)
small_ball_factor = 2*16*Q(2**2, 2)*Q(3, 4)*mean_inverse_distance
assert small_ball_factor == Q(288, 5)
assert 1-small_ball_factor/400-Q(1, 4) >= Q(1, 2)
assert Q(2, 32)*4 == Q(1, 4)
assert Q(1, 2)*(1-Q(1, 4)/Q(1, 2)) == Q(1, 4)
# Polynomial certificates with indeterminates, including the mixed
# kinetic term.  The conclusion uses the Sobolev chain rule analytically.
from sympy import symbols, diff, cancel
def zero(x):
    if cancel(x) != 0:
        raise ArithmeticError(x)

x,theta,t,u,g,dg,du,b,I,kappa,D,V,lam,delta = symbols(
    "x theta t u g dg du b I kappa D V lam delta")
H = x**2/(1+x**2)
zero((1-2*x*diff(H,x))*(1+x**2)**2 - (x**2-1)**2)
zero((1-2*x*(1-H))*(1+x**2) - (x-1)**2)
zero((1+x**2)*H - x**2)
# Product derivative of sqrt(1+tg)*u. One real component and
# one spatial direction suffice, followed by summation.
w = 1+t*g
transformed = (w*du+t*dg*u/2)**2/(2*w)
zero(transformed-du**2/2-t*(g*du**2+dg*u*du)/2-t**2*u**2*dg**2/(8*w))
assert 2*Q(1, 2)*2 + Q(1, 2) <= 3
assert Q(1, 8)/(1-Q(1, 2)) == Q(1, 4)
# The two swaps preserve the four h factors and reverse the sign of S.
a = symbols("a0:4")
h = symbols("h0:4")
def alternating(x):
    return x[0]+x[3]-x[1]-x[2]
from math import prod
signed = 0
for r,c in product(range(2), repeat=2):
    perm = [2*(i^r)+(j^c) for i,j in product(range(2),repeat=2)]
    sign = (-1)**(r+c)
    zero(alternating([a[i] for i in perm])-sign*alternating(a))
    zero(prod(h[i] for i in perm)-prod(h))
    signed += sign*a[perm[0]]
zero(signed-alternating(a))
# Endpoint perturbations t=-bs. Linear terms must cancel exactly.
def cost(s):
    step = -b*s
    return step*D+kappa*step**2+(lam+s)*(V+step*I)-lam*V
zero((1-theta)*cost(-theta*delta)+theta*cost((1-theta)*delta)
     + b*(I-kappa*b)*theta*(1-theta)*delta**2)
zero(x**2/2-2*x*b+2*b**2-(x-2*b)**2/2)
print("CERTIFIED: exact shell, exclusion, gradient-cost, four-corner signs and quadratic interpolation constants")
