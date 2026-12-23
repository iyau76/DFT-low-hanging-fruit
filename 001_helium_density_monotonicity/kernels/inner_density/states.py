"""Integer trial states in perimetric Laguerre coordinates, no spectral input needed."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import time, math, json
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from ..critical_density import bounds as b
rr=b.rr
ROOT=Path(__file__).resolve().parent

@lru_cache(2)
def mats(n,A,C):
    H,V,den,xyz=rr.matrices(n+3,A,C)
    # Auxiliary overlap matrix for trial selection, never used for certificates.
    keep=xyz.sum(1)<=n
    x,y,z=xyz.T
    idx=np.full((n+4,)*3,-1,dtype=int)
    idx[x,y,z]=idx[y,x,z]=np.arange(len(x))
    i=np.where(keep)[0]
    rows=[];cols=[];data=[]
    for k in i:
        p,q,r=map(int,xyz[k])
        for l,m,d in [(p,q,2+2*p+2*q),(p+1,q,-p-1),(p-1,q,-p),
                      (p,q+1,-q-1),(p,q-1,-q)]:
            if d and not (p==q and l<m):
                rows.append(idx[l,m,r]);cols.append(k)
                data.append((2 if p!=q and l==m else 1)*d)
    P=sparse.csr_matrix((data,(rows,cols)),shape=(len(x),len(i)))
    S=V[keep]@P
    assert not (S-S.T).nnz
    return H,V,den,xyz,S/float(A),keep

def trial(beta,n,A,C,bits=60,border=None):
    H,V,den,xyz,S,keep=mats(n,A,C)
    tau=float(beta)
    # This step only proposes integers. Failure affects the sharpness of the proof.
    L=H[keep][:,keep]-tau*V[keep][:,keep]
    shift=max(.0001,.5-.625*tau+.156*tau**2-.004*tau**4,.245*(1.09766-tau))
    S=S.tocsr()
    sel=np.ones(keep.sum(),bool)
    if border is not None:sel=xyz[keep,1]+xyz[keep,2]<=border
    inv=splu((shift*S-L)[sel][:,sel].tocsc(),permc_spec='MMD_AT_PLUS_A',
                 diag_pivot_thresh=0.,options={'SymmetricMode':True})
    x=np.zeros(keep.sum());x[0]=1
    for _ in range(30):
        y=np.zeros_like(x);y[sel]=inv.solve((S@x)[sel])
        y/=np.max(abs(y))
        if y[0]<0:y=-y
        if max(abs(y-x))<3.e-13:break
        x=y
    return dict(N=n,A=str(A),C=str(C),beta=str(beta),coeff=rr.integer(y,bits))

def data(rec):
    n=rec['N'];A=F(rec['A']);C=F(rec['C']); beta=F(rec['beta'])
    H,V,den,xyz,S,keep=mats(n,A,C)
    coeff=rec['coeff']
    assert all(type(i)==int for i in coeff) and len(coeff)==sum(keep)
    x=np.zeros(len(xyz),dtype=object);x[keep]=coeff
    P=b.fill(rec,n+3,xyz)
    vol,jd=b.vol(P,A,C)
    mass=F((P*vol).sum(),jd)
    fh,fv=rr.action(H,x),rr.action(V,x)
    h,v=F(x@fh,den)/mass,F(x@fv,den)/mass
    assert v>0 and mass>0
    off=xyz[:,0]!=xyz[:,1]
    assert not np.any(fh[off]%2) and not np.any(fv[off]%2)
    fh[off]//=2;fv[off]//=2
    def make(a):
        T=np.zeros_like(P);i,j,k=xyz.T
        T[i,j,k]=T[j,i,k]=a
        return T
    th,tv=make(fh),make(fv)
    c0=b.times(P.sum(axis=(0,2)),0)
    amp=F(c0@c0)*C/(A*mass) # 4 pi times density of normalized trial at zero
    d1=F((b.dd(P)*vol).sum(),jd)/(A*mass)
    return locals()

def resid(d,beta):
    h,v,jd,den=(d[k]for k in ('h','v','jd','den'))
    i=h-beta*v
    l=math.lcm(den*beta.denominator,jd*i.denominator)
    R=d['th']*(l//den)-d['tv']*int(beta*l/den)-d['vol']*int(i*l/jd)
    assert not (R*d['P']).sum()
    return R,l,i

def norms(d,beta,mode='all'):
    R,l,i=resid(d,beta)
    A,C=d['A'],d['C']
    den=l*l*d['mass']
    raw=b.sqrtup(b.plain(R,A,C)/den)
    if mode=='plain':return raw
    w=b.sqrtup(sum(b.thirds.norm(R.copy(),A,C))/den)
    # d/(rs) <= 1/r+1/s <= 1/sqrt(ac), averaged by symmetry
    D=b.sqrtup(b.half2(R,(0,2))*b.sqrtup(A*C)/den)
    return raw,w,D

def run(beta,n,A,C,border=None):
    start=time.perf_counter()
    rec=trial(beta,n,A,C,border=border)
    d=data(rec)
    err=norms(d,beta)
    print(float(beta),n,str(A),str(C),'i v amp d1',*[round(float(z),7)for z in
         (d['h']-beta*d['v'],d['v'],d['amp'],d['d1'])],
         'sig w D',*['%.4g'%i for i in err],'sec',round(time.perf_counter()-start,2),flush=True)
    return d

if __name__=='__main__':
    for beta in [F(1,2),F(9,10),F(1),F(109,100),F(109766,100000)]:
        for n in (12,18,24): run(beta,n,F(2 if beta<1 else 1),F(4 if beta<1 else 3))
