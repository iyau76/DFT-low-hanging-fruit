"""Positive Bernstein certificate for the local kinetic energy of trial states."""
from .states import *
from flint import fmpz_mpoly_ctx, fmpq, fmpq_poly
from math import comb, factorial

Zac=fmpz_mpoly_ctx.get(['a','c'])
a,c=Zac.gens()
r=a+c

def convert(d):
    A,C,n=d['A'],d['C'],d['n']
    L=math.lcm(A.denominator,C.denominator)
    Al,Cl=int(L*A),int(L*C)
    # Laguerre derivatives of the full amplitude incl. half exponent.
    P=d['P'][:n+1,:n+1,:n+1]
    def der(k):
        return (P-2*rr.tail(P,k))*(Cl if k==2 else Al)
    x,y,z=map(der,range(3))
    R=x-y+z; S=y-x+z; D=x+y-z
    def lag(A):
        return np.array([[math.comb(i,j)*(-A)**j if j<=i else 0
                        for i in range(n+1)] for j in range(n+1)],dtype=object)
    X,Y=lag(Al),lag(Cl)
    M=L**n*factorial(n)
    scale=np.array([[M//(L**(i+k)*factorial(i)*factorial(k))if i+k<=n else 0 for k in range(n+1)] for i in range(n+1)],dtype=object)
    def expand(p):
        t=X@p.transpose(1,0,2)@Y.T
        ps=[]
        for ar in t*scale:
            ps.append(Zac.from_dict({(int(i),int(j)):ar[i,j]for i,j in zip(*ar.nonzero())}))
        return ps
    return [expand(w)for w in (4*L*P,R,S,D)]

def dots(d):
    # X tridiagonal is multiplication by A b. Include degree n+1.
    A=d['A']; u,v=A.numerator,A.denominator
    def vec(X):
        zero=Zac.constant(0)
        q=X+[zero]
        p=[((2*j+1)*q[j]-j*q[j-1]-(j+1)*(q[j+1]if j+1<len(q)else zero))*v for j in range(len(q))]
        return [t*u for t in q],p
    P,R,S,D=[vec(w) for w in convert(d)]
    def dot(X,Y):
        return sum(x*y for x,y in zip(X,Y))
    def prod(x,y):
        X,U=x;Y,V=y
        # moments b^0,b^1,b^2
        return dot(X,Y),dot(X,V),dot(U,V)
    def factor(x):
        t0,t1,t2=prod(x,x)
        return r*(t2+r*t1+a*c*t0)
    rho=factor(P)
    kin=factor(R)+factor(S)+2*factor(D)
    m0,m1,m2=prod(R,D);n0,n1,n2=prod(S,D)
    kin+=2*((a-c)*m2+(a*r+c*(a-c))*m1+a*c*r*m0+r*(n2+r*n1-a*c*n0))
    return rho,kin

def fq(q):return fmpq(q.numerator,q.denominator)

def bernstein_min(P,u):
    # lower bound on [0,u], via polynomial (1+t)^deg P(ut/(1+t))
    m=len(P)-1
    assert m>=0 and P[0]>0
    c=[v*fq(u)**i for i,v in enumerate(P)]
    return min(sum(c[i]*comb(m-i,j-i) for i in range(j+1))/comb(m,j) for j in range(m+1))

def integrate(p,rate,R,K=28):
    # angle integration a=rt,c=r(1-t), t in [0,1], and common e^{-Cr} removed.
    assert rate>=0 and R>0
    deg=max(sum(i) for i,v in p.terms())
    assert not p[(0,0)]
    coeff=[fmpq(0) for _ in range(deg+K+1)]
    # Taylor through K inclusive. For negative summands only, add a tail majorant.
    assert rate*R<K+2
    for (i,j),v in p.terms():
        # initial weight i!j!/(i+j+1)!
        f=fmpq(v,comb(i+j,i)*(i+j+1))
        for k in range(K+1):
            coeff[i+j+k-1]+=f
            f*=fq(rate)*(i+k+1)/((k+1)*(i+j+k+2))
        if v<0:
            coeff[i+j+K]+=f/fq(1-rate*R/(K+2))
    return coeff

def prove(d,L,R,K=28,pair=None):
    if pair is None:pair=dots(d)
    rho,kin=pair
    p=rho*L.numerator**2-kin*L.denominator**2
    c=integrate(p,d['C']-d['A'],R,K)
    assert c[0] > 0, "The normalization must preserve the sign of the slice bound"
    val=bernstein_min(c,R)
    return F(int(val.numerator),int(val.denominator))/F(int(c[0].numerator),int(c[0].denominator))

if __name__=='__main__':
    for bt,n,A,C in [(F(1,2),16,F(2),F(4)),(F(1),22,F(2),F(4)),(F(1097661,10**6),36,F(5,4),F(3))]:
        d=run(bt,n,A,C,border=17)
        t=time.perf_counter()
        pair=dots(d)
        print('dot',time.perf_counter()-t,flush=True)
        for L in map(F,['1.2','1.25','1.3','1.4','1.5']):
            try:print(float(L),float(prove(d,L,F(9,10),pair=pair)),round(time.perf_counter()-t,2),flush=True)
            except AssertionError:print('no',float(L))
