"""An integrable product majorant and a positive-weight residual verification."""
from .residual import *

def root3(p):
    # Upper enclosure rounded out with 20 decimal places.
    d=10**20
    m=1
    while m**3<p:m*=2
    hi=m*d;lo=0
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**3*p.denominator>=d**3*p.numerator:hi=mid
        else:lo=mid
    return F(hi,d)

def rising(n,r):
    # 9^k (r/3)_k / k!. Exact divisibility is checked at each step.
    v=[1]
    for k in range(n):
        num=v[-1]*(9*k+3*r)
        vk,rem=divmod(num,k+1)
        assert not rem
        v.append(vk)
    return v

def norm(a,A,C):
    # Use x=Aa, y=Ab, z=Cc. (a+c)(b+c) >= 9 (a b c /4)^(2/3).
    n=len(a)-1
    c=rising(n,2);w=rising(n,1)
    # Exact triangular basis change into product L_k^(-2/3).
    # Store each coefficient multiplied by 9^(n-i-j-k).
    ijk=a.nonzero()
    m=np.array([9**k for k in range(n+1)],dtype=object)
    a[ijk]*=m[n-sum(ijk)]
    for _ in range(3):
        # For each untransformed pair take one line at a time.
        # A row contains all third coordinates 0<=k<=n-j-i.
        out=a.copy()
        for j in range(n+1):
            b=a[:,j,:]
            for i in range(n-j):
                end=n-j-i+1
                out[i,j,:end-1]+=np.array(c[1:end],dtype=object)@b[i+1:i+end,:end-1]
        a=np.moveaxis(out,0,2)
    w=np.array(w,dtype=object)*m
    v=0
    for i in range(n+1):
        for j in range(n-i+1):
            l=n-i-j+1
            line=a[i,j,:l]
            v+=w[i]*w[j]*(w[:l]@(line*line))
    # Gamma(1/3)=3 Gamma(4/3) <=3 by Holder.
    assert type(v)==int
    return (3*root3((4*A*A*C)**2)*F(v,9**(2*n)),)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('paths',nargs='+')
    for p in ap.parse_args().paths:report(p,norm)
