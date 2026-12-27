"""Verify shell-pair Jacobi and elliptic formulas in exact arithmetic.
Run: python code/jacobi_exchange.py [nmax] [max_diagonal]
"""
from math import comb
import sys
from flint import fmpq as rat, fmpz_poly as P
import shells

u=P([0,1])
v=1-u

def jacobi(l,j):
    return P([(-1)**k*comb(l,k)*comb(l+j+k,k) for k in range(l+1)])

def via_jacobi(n,m):
    N=n+m
    j=n-m
    D=4*n*m
    J=sum((2*s+j+1)*jacobi(s,j)**2 for s in range(m))*v**j
    L=(u*J).derivative()
    # N^2 times the polynomial in braces
    U=D-N**2*u
    F=4*u*U**2*J+(D*v-(6-2*u)*U)*L*v
    H,rest=divmod(F,v**2)
    assert rest==0
    # E[u^k] = binom(2k,k) (nm/N^2)^k
    ktop=len(H)+1
    numerator=sum(int(coef)*comb(2*i+4,i+2)*(n*m)**(i+2)*N**(2*(ktop-i-2))
                   for i,coef in enumerate(H))
    return rat(4*numerator,3*D**2*N**(2*ktop+1))

def via_elliptic(n):
    def coeff(s):
        return rat(sum(comb(2*k,k)**2*comb(2*s-2*k,s-k)**2 for k in range(s+1)),16**s)
    return rat(1,12)*((72*n*n-20*n+3)*coeff(n-1)-(72*n*n+20*n+3)*coeff(n))

def run(nmax=30,diagmax=104):
    table=shells.moments(max(nmax,diagmax))
    for n in range(1,nmax+1):
        for m in range(1,n+1):
            x=via_jacobi(n,m)
            assert x==shells.pair(n,m,table),(n,m)
    print('Jacobi identity vs radial moments:',nmax*(nmax+1)//2,'ordered representatives')
    for n in range(1,diagmax+1):
        assert via_elliptic(n)==shells.pair(n,n,table),n
    print('Elliptic identity vs radial moments:',diagmax,'full shells')
    assert via_elliptic(1)==rat(5,8)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
