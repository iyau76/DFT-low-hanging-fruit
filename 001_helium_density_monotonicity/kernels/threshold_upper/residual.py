"""A posteriori two-sided Z_c interval from Hill's one-bound-state theorem.

The residual is a polynomial in three scaled nonnegative variables times
the basis exponential divided by J. No pointwise differentiation or mesh.
"""
from .laguerre import *

def action(M,x):
    out=np.zeros(len(x),dtype=object)
    for i in range(0,len(x),4000):
        j=min(i+4000,len(x))
        t=M.indptr[i:j+1]
        ok=t[1:]!=t[:-1]
        if not ok.any():continue
        sl=slice(t[0],t[-1])
        out[i:j][ok]=np.add.reduceat(M.data[sl]*x[M.indices[sl]],t[:-1][ok]-t[0])
    return out

def residual(rec):
    n=rec['N']+3
    A,C=F(rec['A']),F(rec['C'])
    H,V,d,xyz=matrices(n,A,C)
    assert d==rec['den']
    x=np.zeros(len(xyz),dtype=object)
    assert np.count_nonzero(xyz.sum(axis=1)<=n-3)==len(rec['coeff'])
    x[:len(rec['coeff'])]=rec['coeff']
    y,z=action(H,x),action(V,x)
    h,v=x@y,x@z
    assert h==rec['H'] and v==rec['V'] and h>v>0
    R=y*v-z*h
    l,r,m=xyz.T
    assert np.all(R[l!=r]%2==0)
    R[l!=r]//=2
    a=np.zeros((n+1,)*3,dtype=object)
    a[l,r,m]=R
    a[r,l,m]=R
    # q_g psi = exp(-sum/2) R / (J v d)
    # delta^2 = integral R^2 e^(-sum)/(rs) / (v^3 d)
    return a,v**3*d

def tail(x,axis):
    return np.flip(np.cumsum(np.flip(x,axis),axis=axis),axis)
def norm0(a,A,C):
    # R=R0+(R-R0), R0=R(x,y,0). Cauchy with weights ab and c^2.
    # Use x=Aa, y=Ab, z=Cc.
    n=len(a)-1
    L=math.lcm(*range(1,n+1))
    denom=np.array([L//k for k in range(1,n+1)],dtype=object)
    p=a.sum(2)
    assert np.all(p==p.T)
    edge=p.sum(0)
    assert sum(edge)==0
    te=sum(tail(edge,0)[1:]**2*denom)
    p[0,:]-=edge
    p[:,0]-=edge
    assert np.all(p.sum(0)==0) and np.all(p.sum(1)==0)
    # L_i-L_{i-1}=-x L_{i-1}^1/i. Orthogonality after division by xy.
    t=tail(tail(p,0),1)[1:,1:]
    tx=denom@(t*t)@denom
    # (L_i-1)/z=-sum_{k=1}^i sum_{h=0}^{k-1} L_h/k.
    tz=0
    for row in a:
        z=tail(tail(row[:,1:],1)*denom,1)
        tz+=np.sum(z*z)
    assert type(tx)==type(tz)==int
    # Two edge functions. Use 1/(rs) <= A max(A,C)/(y(x+z)).
    # ||bulk+edges||^2 <= 2||bulk||^2+8||edge||^2.
    return 2*A*A*F(tx,L*L),2*C*C*F(tz,L*L),8*A*max(A,C)*F(te,L)

def fmt(x,up=False,m=24):
    d=10**m
    return ('%d.%0'+str(m)+'d')%divmod((x.numerator*d+(x.denominator-1 if up else 0))//x.denominator,d)
def report(path,method=norm0):
    rec=json.loads(Path(path).read_text())
    t=time.monotonic()
    a,d=residual(rec)
    A,C=F(rec['A']),F(rec['C'])
    g=F(rec['H'],rec['V'])
    raw=method(a,A,C)
    delta2=sum(raw)/d
    b=g+delta2/(g-1)
    lo,hi=1/b,1/g
    print(path,fmt(lo),fmt(hi,True),'gap=%.5g'%(hi-lo),
          ['%.5g'%(u/d)for u in raw],round(time.monotonic()-t,2),flush=True)
    return lo,hi
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('paths',nargs='+')
    for p in ap.parse_args().paths:report(p)
