"""Integer residual and density certificates for previous threshold_upper trials.

Run from project root as python -B -m dft.critical_density.bounds 100 --dual 94 --trace
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import argparse, math, json, hashlib
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.sparse.linalg import splu
from scipy.sparse import bmat,csr_matrix
from ..threshold_upper import residual as rr, thirds

ROOT=Path(__file__).resolve().parent
Q=10**32

def sqrtup(x):
    assert x>=0
    return F(math.isqrt(x.numerator*Q**2//x.denominator)+1,Q)
def sqrtlow(x):
    return sqrtup(x)-F(1,Q)
def out(x,up=True,N=16):
    d=10**N
    i=-((-x.numerator*d)//x.denominator) if up else x.numerator*d//x.denominator
    return ("-" if i<0 else "")+("%d.%0"+str(N)+"d")%divmod(abs(i),d)

def times(a,axis):
    # Multiplication by a scaled coordinate in ordinary Laguerre basis.
    b=np.moveaxis(a,axis,0)
    assert not np.any(b[-1])
    shape=(len(b),)+(1,)*(a.ndim-1)
    j=np.arange(len(b),dtype=object).reshape(shape)
    u=b*(2*j+1)
    u[:-1]-=j[1:]*b[1:]
    u[1:]-=j[1:]*b[:-1]
    return np.moveaxis(u,0,axis)

def fill(rec,n,xyz):
    a=np.zeros((n+1,)*3,dtype=object)
    x,y,z=xyz[:len(rec['coeff'])].T
    a[x,y,z]=rec['coeff']
    a[y,x,z]=rec['coeff']
    return a

def dd(a):
    return times(a,0)+times(a,1)

def vol(a,A,C):
    # J=r*s*d. Clear coordinate denominators first.
    L=math.lcm(A.denominator,C.denominator)
    A,C=int(L*A),int(L*C)
    p=times(a,0)*C+times(a,2)*A
    p=times(p,1)*C+times(p,2)*A
    return dd(p)*L**3, A**3*C**2

def half2(a,axes=(1,2),extra=False):
    """Integral of a^2/sqrt(x_i x_j) with product exponential measure, upper."""
    n=len(a)-1
    a=np.moveaxis(a,axes,(-2,-1)).copy()
    ijk=a.nonzero()
    m=np.array([4**k for k in range(n+1)],dtype=object)
    assert np.all(n-sum(ijk)>=0)
    a[ijk]*=m[n-sum(ijk)]
    c=np.array([math.comb(2*k,k) for k in range(n+1)],dtype=object)
    w=c*m
    v=0
    xm=0
    for i in range(n+1):
        l=n+1-i
        b=a[i,:l,:l]
        for _ in range(2):
            u=b.copy()
            for j in range(l-1):
                u[j,:l-j-1]+=c[1:l-j]@b[j+1:,:l-j-1]
            b=u.T
        if extra:
            a[i,:l,:l]=b
        vi=m[i]**2*(w[:l]@(b*b)@w[:l])
        v+=vi
        if extra:
            xm+=(2*i+1)*vi
            if i:
                xm-=2*i*m[i]*m[i-1]*(w[:l]@(b*a[i-1,:l,:l])@w[:l])
    assert type(v)==int
    if extra:
        assert type(xm)==int and xm>=0
        return F(355*v,113*4**(2*n)),F(355*xm,113*4**(2*n))
    return F(355*v,113*4**(2*n))

def quotient(a,axis):
    # [R(x)-R(0)]/x via finite Laguerre differences.
    a=np.moveaxis(a,axis,0)
    l=math.lcm(*range(1,len(a)))
    w=np.array([l//k for k in range(1,len(a))],dtype=object)
    b=np.zeros_like(a)
    b[:-1]=-rr.tail(rr.tail(a[1:],0)*w[:,None,None],0)
    return np.moveaxis(b,0,axis),l

def plain(a,A,C):
    # Write R=xX+yY+zZ. Then x²/(rsd)<=A²/s, z²/(rsd)<=C²/d.
    c=a
    tot=0
    for i,f,ax in [(0,A*A*sqrtup(A*C)/2,(1,2)),
                   (1,A*A*sqrtup(A*C)/2,(0,2)),(2,F(C*C*A,2),(0,1))]:
        u,l=quotient(c,i)
        tot+=sqrtup(f*half2(u,ax))/l
        b=np.zeros_like(c)
        np.moveaxis(b,i,0)[0]=c.sum(i)
        c=b
    assert not c.any()
    return tot**2

def dual(m,A,C,h,v,D,a,xyz,P,J,JD,M,Delta,eta,cache):
    # Solve a small bordered Galerkin problem, then use its rounded integers only.
    n=len(a)-1
    assert m+3<=n
    H,V,den,t=rr.matrices(m+3,A,C)
    assert den==D and np.array_equal(t,xyz[:len(t)])
    L=math.lcm(A.denominator,C.denominator)
    aa,cc=int(A*L),int(C*L)
    rp=times(P,0)*cc+times(P,2)*aa
    vp=(times(rp,1)*cc+times(rp,2)*aa)*L**2
    vd=aa**2*cc**2
    assert F((vp*P).sum(),vd)==F(v,D)
    Jc=F(D*v,JD)
    Vc=M*F(D*v,vd)
    ld=math.lcm(Jc.denominator,Vc.denominator)
    src=J*int(Jc*ld)-vp*int(Vc*ld)
    assert not (src*P).sum()
    keep=(t.sum(axis=1)<=m)
    if m>40:
        keep &= t[:,1]+t[:,2]<=(23 if m==120 else 18)
    size=int(keep.sum())
    ti=t[keep]
    f=np.where(ti[:,0]==ti[:,1],1.,2.)
    rhs=np.asarray(src[tuple(ti.T)],float)*f/float(ld*v)
    b=np.asarray(vp[tuple(ti.T)],float)*f
    b*=D/(np.linalg.norm(b))
    B=csr_matrix(b[:,None])
    Q=H[keep][:,keep]-float(F(h,v))*V[keep][:,keep]
    path=ROOT/f'dual_{n-3}_{m}.json'
    if m==120 and not path.exists():
        path.write_bytes((ROOT/'candidate_120_23.json').read_bytes())
    if path.exists():
        ci=json.loads(path.read_text())
    else:
        mat=bmat([[Q,B],[B.T,None]],format='csc')
        lu=splu(mat,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,
                options={'SymmetricMode':True})
        ci=[round(float(i)) for i in lu.solve(np.r_[rhs,0.])[:-1]]
        del lu,mat
        path.write_text(json.dumps(ci,separators=(',',':'))+'\n')
    assert len(ci)==size
    c=np.zeros(len(t),dtype=object)
    c[keep]=ci
    assert all(type(i)==int for i in c)
    cn=sqrtup(F(c@rr.action(V,c),v))
    ch=fill(dict(coeff=c.tolist()),n,xyz)
    cp=F((ch*vp).sum()*D,v*vd)
    cr=F((ch*a).sum(),v*v)
    q=rr.action(H,c)*v-rr.action(V,c)*h
    odd=t[:,0]!=t[:,1]
    assert not np.any(q[odd]%2)
    q[odd]//=2
    qm=fill(dict(coeff=q.tolist()),n,xyz)
    assert (qm*P).sum()==(ch*a).sum()
    src-=ld*qm
    dn=sqrtup(sum(thirds.norm(src,A,C))/(v**3*D*ld**2))
    cache.update(cn=cn,cp=cp,cr=cr,dn=dn)
    print('dual',m,'norm',float(cn),'overlap',float(cp),'res',float(dn),'cr',float(cr),flush=True)
    return M-2*cr,2*(Delta*(abs(cp)+eta*cn)+eta*dn),dict(
        dual_N=m,dual_norm=out(cn),dual_cross=out(abs(cp)),dual_res=out(dn),
        dual_sha256=hashlib.sha256(path.read_bytes()).hexdigest())

def contacts(P,A,C,v,D,raw,x,Delta,g,lo,hi,zlo,zhi,cache):
    # Partial H^2 trace estimate. Norm of kinetic gradient in one coordinate.
    rootT=x+sqrtup(x*x/2+Delta)
    beta=g+Delta
    # d <= r+s and beta>=1 cancel the positive 2/(rs) cross term pointwise.
    half_lap=raw+Delta*2*(sqrtup(F(1,2))*sqrtup(hi)+rootT)+x/2+sqrtup(8+4*beta**2)*rootT
    lam=sqrtup(half_lap/x)
    err=sqrtup((2*half_lap**2+2*lam**2*rootT**2+lam**4*x**2)/(8*F(333,106)*lam))
    c0=times(P.sum(axis=(0,2)),0)
    c1=times(P.sum(axis=(0,1)),0)
    vals=[F(c0@c0)*C*D/(4*A*v), F(c1@c1)*A**2*D/(4*C**2*v)]
    cache.update(raw=raw,nuclear=vals[0],pair=vals[1])
    result=dict(grad_norm=out(rootT),trace_err=out(err))
    for k,fac,e in zip(['nuclear_contact','pair_contact'],vals,[err,err]):
        l=max(0,sqrtlow(fac/F(355,113))-e)**2*zlo**3/hi
        u=(sqrtup(fac/F(333,106))+e)**2*zhi**3/lo
        result[k]=[out(l,False),out(u)]
    return result

def levy(P,J,JD,A,C,v,D,M,z0,Delta,g,x,cache):
    # Fixed exact nuclear scale z0, not the unknown threshold.
    a=dd(P)
    c=times(P,2)
    U=F((a*a).sum())/A**2+2*F((a*c).sum())/(A*C)
    U*=F(D,v)
    R=(F((a*J).sum())/A+2*F((c*J).sum())/C)*F(D,v*JD)
    l=z0**2*(U/M-F(1,2))
    w=z0**2*Delta/M
    # Compare to the trial in physical coordinates by integrating dilation speed.
    b=P*3
    for axis in range(3):
        p=np.moveaxis(P,axis,0)
        y=np.moveaxis(b,axis,0)
        j=np.arange(1,len(p),dtype=object)[:,None,None]
        y[1:]+=j*p[:-1]
        y[:-1]-=j*p[1:]
    padded=np.zeros((len(P)+1,)*3,dtype=object)
    padded[:-1,:-1,:-1]=b
    b=padded
    jb,jd=vol(b,A,C)
    speed=sqrtup(F((b*jb).sum()*D,4*jd*v)/M)
    cache.update(speed=speed,U=U,R=R)
    err=2*(x/sqrtlow(M)+speed*Delta/g)
    # Use phi for splitting and Cauchy in the common one-body marginal.
    s=sqrtup(Delta/(g-1))
    k=s*sqrtup(R)/M
    assert k<1
    a0=(1-k)/(1+k)
    low=a0**2*(1-s*s)*z0/M
    high=(1/a0**2+s*s)*z0/M
    return dict(scale=[out(z0,False),out(z0)],F=[out(l,False),out(l+w)],
                F_width=out(w),U=out(U),R=out(R),dilation_speed=out(speed),
                rho_fixed_error=out(err),coupling_derivative=[out(low,False),out(high)])

def main(N,dualN,trace):
    path=ROOT.parent/'threshold_upper'/f'trial_{N}.json'
    rec=json.loads(path.read_text())
    A,C=F(rec['A']),F(rec['C'])
    h,v,D=rec['H'],rec['V'],rec['den']
    g=F(h,v)
    a,den=rr.residual(rec)
    n=len(a)-1
    xyz=np.array([(i,j,d-i-j) for d in range(n+1)
                  for i in range(d+1) for j in range(d-i+1) if i>=j])
    P=fill(rec,n,xyz)
    J,JD=vol(P,A,C)
    M=F((J*P).sum()*D,JD*v)
    assert np.array_equal(J,J.swapaxes(0,1))
    print('N',N,'M',float(M),'B',float(1/M),flush=True)
    delta2=sum(thirds.norm(a.copy(),F(A),F(C)))/den
    gap=g-1
    Delta=delta2/gap
    eta2=2*(1-sqrtlow(1-Delta/gap))
    eta=sqrtup(eta2)
    assert g>1 and eta<1
    print('delta2',float(delta2),'eta',float(eta),flush=True)
    dr=sqrtup(half2(a)*sqrtup(A*C)/den)
    print('d-res',float(dr),flush=True)
    # (g-1)[x²-eta²(sqrt(M)+x)²] <= (dr+Delta sqrt M)x + eta²/4
    t=sqrtup(M)
    c2=gap*(1-eta2)
    c1=dr+Delta*t+2*gap*eta2*t
    c0=gap*eta2*M+eta2/4
    x=(c1+sqrtup(c1*c1+4*c0*c2))/(2*c2)
    zlo,zhi=1/(g+Delta),1/g
    data=dict(N=N,trial_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
              Z_interval=[out(zlo,False),out(zhi)],delta2=out(delta2),Vdist=out(eta),
              d_res=out(dr),L2err=out(x),rho_err=out(2*x/sqrtlow(M)))
    cache=dict(g=g,M=M,Delta=Delta,dr=dr)
    data.update(levy(P,J,JD,A,C,v,D,M,zlo,Delta,g,x,cache))
    print(data,flush=True)
    if dualN:
        center,radius,details=dual(dualN,A,C,h,v,D,a,xyz,P,J,JD,M,Delta,eta,cache)
        lo=center-radius-M*eta2
        hi=center+radius+x**2
        data.update(details)
    else:
        lo=(sqrtlow(M)-x)**2
        hi=(sqrtup(M)+x)**2
    assert 0<lo<=hi
    data.update(B=[out(1/hi,False),out(1/lo)],
                W=[out(zlo/hi,False),out(zhi/lo)],
                r_inv=[out((zlo+1/hi)/2,False),out((zhi+1/lo)/2)])
    if trace:
        raw=sqrtup(plain(a,A,C)/den)
        print('raw',float(raw),flush=True)
        data.update(plain_res=out(raw))
        data.update(contacts(P,A,C,v,D,raw,x,Delta,g,lo,hi,zlo,zhi,cache))
    if trace and dualN:
        saved={k:str(y) for k,y in cache.items()}
        saved.update({k:data[k] for k in ('trial_sha256','dual_sha256','N','dual_N')})
        (ROOT/f'ingredients_{N}_{dualN}.json').write_text(json.dumps(saved,indent=2)+'\n')
    print(json.dumps(data,indent=1),flush=True)
    filename=f'bounds_{N}_wide.json' if dualN==120 else f'bounds_{N}.json'
    (ROOT/filename).write_text(json.dumps(data,indent=2)+'\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('degrees',type=int,nargs='+')
    ap.add_argument('--dual',type=int,default=0)
    ap.add_argument('--trace',action='store_true')
    args=ap.parse_args()
    for N in args.degrees:
        main(N,args.dual,args.trace)
