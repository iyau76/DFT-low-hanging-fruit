"""All occupied shell pairs of a nonrelativistic, spin-filled Bohr atom.
Exact rational Fock integrals.  No radial grid, numerical extrapolation or fit.
Run: python code/shells.py 22 results/exact.csv
"""
import math,functools,sys,csv,time
from flint import fmpz_poly,fmpq,arb,ctx
from pathlib import Path
@functools.lru_cache(None)
def orbital(n):
    # u_n(r)=2/(n^(5/2) scale) Q(r) exp(-r/n)
    scale=math.factorial(n-1)*n**(n-1)
    Q=fmpz_poly([0]+[math.comb(n,j+1)*(-2)**j*(scale//(math.factorial(j)*n**j)) for j in range(n)])
    return Q,Q.derivative(),scale

def moments(K):
    # J_ij=int_0^1 ((1+t)^i(1-t)^j-1)/t dt.  H[i][j]=D*(J_ij+J_ji).
    N=4*K+2
    D=math.lcm(*range(1,N+1))
    H=[[0]*(N+1) for _ in range(N+1)]
    for j in range(1,N+1):
        H[0][j]=H[0][j-1]+(2**j-2)*(D//j)
    for i in range(N):
        for j in range(N-i):
            H[i+1][j]=2*H[i][j]-H[i][j+1]
    assert all(H[i][j]==H[j][i] for i in range(N+1) for j in range(N+1-i))
    # absorb x^2+4xy+y^2
    W=[[H[i+2][j]+4*H[i+1][j+1]+H[i][j+2] for j in range(2*K+1)] for i in range(2*K+1)]
    return D,W

def pair(n,m,table):
    """Positive ordered-shell contribution to -E_x/Z, including the spin factor."""
    D,W=table
    p,dp,a=orbital(n)
    q,dq,b=orbital(m)
    f,g,l,r=[[int(v) for v in poly] for poly in (p*q,dp*dq,p*dq,dp*q)]
    M=n+m
    A=n*m
    B=2*(n+m)
    gcd=math.gcd(A,B); A//=gcd; B//=gcd
    # s!/(2 lambda)^(s+1), s=i+j+2
    powers=[0]*(2*M-1)
    powers[0]=2*A**3*B**(2*M-2)
    for k in range(1,len(powers)):
        powers[k]=powers[k-1]//B*A*(k+2)
    I=sum(f[i]*sum(g[j]*W[i][j]*powers[i+j] for j in range(M-1)) for i in range(2,M+1))
    J=sum(l[i]*sum(r[j]*W[i][j]*powers[i+j] for j in range(1,M)) for i in range(1,M))
    return fmpq(8*(I-J),3*(n*m)**5*(a*b)**2*D*B**(2*M+1))

def run(K,save):
    ctx.dps=65
    T=moments(K)
    value=fmpq(0); t=time.time()
    with open(save,"w",newline="",encoding="utf8") as out:
        w=csv.writer(out)
        w.writerow(['K','Z','X','X_minus_TF','C_after_predicted_log','same_shell','increment'])
        for n in range(1,K+1):
            Z=n*(n+1)*(2*n+1)//3
            diag=pair(n,n,T)
            if n<=3:assert diag==[None,fmpq(5,8),fmpq(125,128),fmpq(305,256)][n]
            add=diag+2*sum(pair(n,m,T) for m in range(1,n))
            value+=add
            lead=4*(arb(2)*Z*Z/3)**(arb(1)/3)/arb.pi()**2
            res=arb(value)-lead
            c=res-7*arb(Z).log()/(27*arb.pi()**2)
            w.writerow([n,Z]+[arb(v).str(36,radius=False) for v in (value,res,c,diag,add)])
            out.flush()
            if n<=5 or n==K or n%10==0:
                print(n,Z,res.str(16),c.str(16),round(time.time()-t,2),flush=True)
if __name__=='__main__':
    run(int(sys.argv[1]),sys.argv[2])
