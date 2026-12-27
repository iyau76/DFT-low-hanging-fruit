"""Bohr two-point exchange logarithms to arbitrary formal order.
Only the smooth bulk part H is computed here. The endpoint residues in
the global coefficient are a distinct calculation (cf. ray_log.py).
Recompute the heat coefficients and contractions independently at a
rational energy-shell momentum and compare with the all-order expression.
"""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import csv
import sympy as sy

def midpoint(j):
    return Q(sy.bernoulli(2*j,sy.Rational(1,2)))/factorial(2*j)
def moment(d,j):
    return midpoint(j)*Q(factorial(d+2*j-1),factorial(d-1))
def bulk(j):
    return (-Q(1,2)*(moment(4,j+1) - sum(moment(2,i)*moment(2,j+1-i) for i in range(j+2))),moment(2,j)/6)

def rational_tests():
    a,b,u=sy.symbols('a b u')
    for k in range(4):
        for l in range(4):
            c=2*k-1
            d=2*l-1
            # The retained product is the sum of opposite-traveling modes.
            slow=sum((c+sg*sy.I*a*u)*(d-sg*sy.I*b*u)*
                     sum((sg*sy.I*(a-b)*u)**i/factorial(i) for i in range(5))
                     for sg in (-1,1))*u**(c+d-2)/4
            s0,s2=(sy.factor(slow.expand().coeff(u,p)) for p in (0,-2))
            t0={(0,0):-(a*a-b*b)**2/16,(1,0):(3*a*a-b*b)/4,
                (0,1):(3*b*b-a*a)/4,(2,0):-sy.Rational(3,2),
                (0,2):-sy.Rational(3,2),(1,1):sy.Rational(1,2)}.get((k,l),0)
            t2={(0,0):(a*a+b*b)/4,(1,0):-sy.Rational(1,2),(0,1):-sy.Rational(1,2)}.get((k,l),0)
            assert sy.expand(s0-t0)==sy.expand(s2-t2)==0
    assert bulk(0)==(Q(1,6),Q(1,6))
    assert bulk(1)==(-Q(1,3),-Q(1,24))
def direct(r,order):
    # Rational polynomial recurrence for the off-diagonal heat kernel
    # at r. Term keys (n,l,k) mean r**(-n) * b**l * u**(2*k).
    from collections import defaultdict
    heat=[{(0,0,0):Q(1)}]
    for j in range(1,order+1):
        rhs=defaultdict(Q)
        for (n,l,k),v in heat[-1].items():
            rhs[n+2,l,k]+=v*n*(n+1)/8
            rhs[n+3,l+1,k]+=v*(n+1)/4
            rhs[n+4,l+2,k]+=v/8
        for m in range(1,j+1):
            for (n,l,k),v in heat[j-m].items():
                rhs[n+2*m+1,l,k+m]+=v/4**m
        w=defaultdict(Q)
        for k in range(j,-1,-1):
            for (n,l,t),v in list(rhs.items()):
                if t!=k or not v:continue
                z=v/(l+1+2*k)
                w[n,l+1,k]+=z
                if k:rhs[n,l+1,k-1]+=k*(2*k-1)*z
        assert all(l+k>=j+1 for (n,l,k),v in w.items() if v)
        heat.append(w)
    # Apply the derivatives first, then form the no-oscillation term
    # from real sine and cosine components. Values are rational throughout.
    p2=Q(2)/r-1
    assert p2>0
    def dp(t):
        out=defaultdict(Q)
        for (n,d,tg),c in t.items():
            if n:out[n-2,d,tg]+=n*c
            out[n-1,d+1,1-tg]+=c*(-1 if tg else 1)
        return out
    terms=[]
    for j,w in enumerate(heat):
        e=defaultdict(Q)
        for (n,l,k),v in w.items():
            t={(0,2*k-1,0):v/r**n}
            for _ in range(l):t=dp(t)
            for key,v1 in t.items():e[key]+=v1
        terms.append(e)
    a=[]
    for j in range(order+1):
        e=defaultdict(Q)
        for i,t in enumerate(terms[:j+1]):
            # D_I = I^-3 D_mu on a function of mu alone,
            # with the exponent of I updated for each differentiated monomial.
            z={(0,k):v for k,v in t.items()}
            for _ in range(2*(j-i)):
                nxt=defaultdict(Q)
                for (ip,k),v in z.items():
                    if ip:nxt[ip-1,k]+=ip*v
                    for k1,w in dp({k:v}).items():nxt[ip-3,k1]+=w
                z=nxt
            for (_,k),v in z.items():e[k]+=v*midpoint(j-i)
        der=defaultdict(Q)
        for (n,d,tg),c in e.items():
            if d:der[n,d-1,tg]+=d*c
            der[n+1,d,1-tg]+=c*(-1 if tg else 1)
        # Only degrees at most 2 survive multiplication with the other factor.
        a.append({k:v for k,v in der.items() if v and k[1]<=2})
    def mean(deg,j):
        out=Q(0)
        for i in range(j+1):
            for (n,d,m),v in a[i].items():
                for (n1,d1,m1),w in a[j-i].items():
                    if d+d1==deg and m==m1:
                        assert (n+n1)%2==0
                        out+=v*w*p2**((n+n1)//2)/2
        return out
    for j in range(order):
        measured=4*r*r*mean(0,j+1)-mean(-2,j)/3
        x,y=bulk(j)
        assert x*r*r+y==measured,(r,j,x,y,measured)
if __name__=='__main__':
    rational_tests()
    for r in [Q(2,7),Q(1),Q(19,10)]:direct(r,7)
    with (Path(__file__).resolve().parents[1]/'results'/'all_logs.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(('j','H_r_squared','H_constant','int_H_without_endpoints'))
        for j in range(16):
            x,y=bulk(j)
            writer.writerow((j,x,y,8*x/3+2*y))
    print('Rational heat polynomial and traveling-wave checks passed through h^12.')
