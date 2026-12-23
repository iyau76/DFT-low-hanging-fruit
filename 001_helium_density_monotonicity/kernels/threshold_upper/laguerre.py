"""Exact integer matrices of a symmetric perimetric Laguerre trial space."""
from fractions import Fraction as F
from functools import lru_cache
import itertools, math, time, json, argparse
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

@lru_cache(None)
def forms():
    import sympy as s
    a,b,c,p,q,w = z = s.symbols("a b c p q w")
    r,t,d=a+c,b+c,a+b
    R,T,D=(p-q+w)/2,(q-p+w)/2,(p+q-w)/2
    J=r*t*d
    lap=(J*(R**2+T**2+2*D**2)+2*t*d*R+2*r*d*T+4*r*t*D
         +t*(r**2+d**2-t**2)*R*D+r*(t**2+d**2-r**2)*T*D)
    return [s.Poly(u,*z,domain=s.QQ).terms() for u in
            (lap/2+(r+t)*d-J/2,r*t)]

def stencil(A,C):
    coeff={}
    for k,expr in enumerate(forms()):
        for mon,c0 in expr:
            c=F(c0)
            for h,t in enumerate((A,A,C)):
                c*=F(t)**(mon[h+3]-mon[h])/2**mon[h+3]
            coeff[mon,k]=c
    den=math.lcm(*(c.denominator for c in coeff.values()))
    return {(k,mon):int(c*den) for (mon,k),c in coeff.items()},den

def matrices(N,A,C):
    """Return H,V,d with common multiple d in the non-normalized symmetric basis."""
    assert 0<=N<=250 and A>0 and C>0
    m=N+3
    n=np.arange(m,dtype=np.int64)
    X=np.diag(1+2*n)-np.diag(n[1:],1)-np.diag(n[1:],-1)
    I=np.eye(m,dtype=np.int64)
    Y=-2*np.triu(I*0+1)+I
    # m<=253. Absolute entries of the one-dimensional factors are
    # bounded by (4*m)^2 * (4*m) by row sums and max element.
    co,den=stencil(A,C)
    u={(p,q): (I,X,X@X)[p]@(I,Y,Y@Y)[q]
       for p,q in itertools.product(range(3),repeat=2)}
    # Bound every intermediate product and partial sum using Python ints.
    norm={k:max(1,int(abs(v).max())) for k,v in u.items()}
    margin=sum(abs(g)*math.prod(norm[e] for e in zip(mon[:3],mon[3:]))
               for (_,mon),g in co.items())
    assert 4*margin<2**63,margin
    xyz=np.array([(a,b,j-a-b) for j in range(N+1)
                  for a in range(j+1) for b in range(j+1-a)],dtype=np.int32)
    tab=np.full((m,m,m),-1,dtype=np.int32)
    keep=xyz[:,0]>=xyz[:,1]
    NN=int(keep.sum())
    tab[tuple(xyz[keep].T)]=np.arange(NN)
    tab[tuple(xyz[keep][:,[1,0,2]].T)]=np.arange(NN)
    ii=tab[tuple(xyz.T)]
    # Accumulate P^t M P directly. There are at most four full entries per pair.
    row=[];col=[];vals=[[],[]]
    for off in itertools.product(range(-2,3),repeat=3):
        if abs(sum(off))>3:continue
        js=xyz+np.array(off,dtype=np.int32)
        jj=tab[tuple(js.T)]
        ok=(jj>=0)&(js.min(1)>=0)
        if not ok.any():continue
        v,w=xyz[ok].T,js[ok].T
        out=np.zeros((2,len(v[0])),np.int64)
        tables=[{pq:M[t,s] for pq,M in u.items()} for s,t in zip(v,w)]
        for (k,e),c0 in co.items():
            if any(t>p for t,p in zip(off,e)):continue
            z=c0
            for table,p,q in zip(tables,e,e[3:]):z=z*table[p,q]
            out[k]+=z
        good=np.any(out,axis=0)
        if not good.any():continue
        row.append(jj[ok][good]);col.append(ii[ok][good])
        for k in range(2):vals[k].append(out[k,good])
    ij=np.concatenate(row),np.concatenate(col)
    def mat(v):
        M=sparse.csr_matrix((np.concatenate(v),ij),shape=(NN,NN),dtype=np.int64)
        M.eliminate_zeros()
        assert (M!=M.T).nnz==0
        return M
    return mat(vals[0]),mat(vals[1]),den,xyz[keep]

def integer(v,bits):
    # Quantize the trial, then discard the eigensolver entirely.
    def rnd(x):
        u,v=float(x).as_integer_ratio()
        return ((u<<bits)+v//2)//v
    return list(map(rnd,v/np.max(abs(v))))

def value(M,x):
    y=np.asarray(x,dtype=object)
    assert all(type(i)==int for i in x)
    s=0
    for a in range(0,len(y),2500):
        b=min(a+2500,len(y))
        t=M[a:b].tocoo()
        s+=sum((y[a:b][t.row]*t.data)*y[t.col])
    assert type(s)==int
    return s

def solve(N,A,C,niter=10,guess=1.097661,bits=68,output=None):
    tic=time.monotonic()
    H,V,d,xyz=matrices(N,A,C)
    t1=time.monotonic()
    L=splu((guess*V-H).tocsc(),permc_spec='MMD_AT_PLUS_A',
        diag_pivot_thresh=0.,options={'SymmetricMode':True})
    x=np.zeros(len(xyz));x[0]=1.
    for _ in range(niter):
        y=L.solve(V@x)
        y/=np.max(abs(y))
        if y[0]<0:y=-y
        if np.linalg.norm(x-y)<1.e-13:break
        x=y
    nnz=L.nnz
    del L
    t2=time.monotonic()
    x=integer(y,bits)
    u,v=value(H,x),value(V,x)
    assert u>0 and v>0
    z=F(v,u)
    upper=(10**24*v+u-1)//u
    print(N,len(x),A,C,H.nnz,nnz,('%d.%024d'%divmod(upper,10**24)),
          *[round(t,3)for t in (t1-tic,t2-t1,time.monotonic()-t2)],flush=True)
    if output:
        info=dict(N=N,A=str(A),C=str(C),den=d,H=u,V=v,coeff=x)
        output.write_text(json.dumps(info,separators=(',',':'))+'\n')
    return z
def check(path):
    info=json.loads(path.read_text())
    H,V,d,xyz=matrices(info['N'],F(info['A']),F(info['C']))
    assert d==info['den'] and len(xyz)==len(info['coeff'])
    u,v=value(H,info['coeff']),value(V,info['coeff'])
    assert u==info['H'] and v==info['V'] and min(u,v)>0
    print(v,u,'%d.%030d'%divmod((10**30*v+u-1)//u,10**30))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--N',type=int,nargs='+',default=[12,24])
    p.add_argument('--A',type=F,nargs='+',default=[F(1)])
    p.add_argument('--C',type=F,nargs='+',default=[F(4)])
    p.add_argument('--save',type=str)
    p.add_argument('--check',type=Path)
    a=p.parse_args()
    if a.check:check(a.check)
    else:
        for N,A,C in itertools.product(a.N,a.A,a.C):
            f=Path(__file__).with_name(a.save+'_%d.json'%N) if a.save else None
            solve(N,A,C,output=f)
