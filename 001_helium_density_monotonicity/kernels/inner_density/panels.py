"""A posteriori a full interval of Coulomb parameters. Run from repository root."""
from .slice import *
from math import isqrt
sqrt=b.sqrtup
sl=b.sqrtlow

def inner(x,y,k):
    return F((x['P']*y[k]).sum(),y['jd' if k=='vol' else 'den'])

def d1(x,y):
    return F((b.dd(x['P'])*y['vol']).sum(),y['jd'])/x['A']

def d2(x,y):
    return F((b.dd(b.dd(x['P']))*y['vol']).sum(),y['jd'])/x['A']**2

def nuc(x,y):
    ac=b.dd(x['P'])
    bc=b.dd(y['P'])
    return F((ac*bc).sum())/x['A']**2+F(2*(ac*b.times(y['P'],2)).sum())/(x['A']*x['C'])

def nuclear(x,y):
    x0=b.times(x['P'].sum(axis=(0,2)),0)
    y0=b.times(y['P'].sum(axis=(0,2)),0)
    return F(x0@y0)*x['C']/x['A']

def full(d):
    ma=d['mass'];i=d['h']-d['beta']*d['v']
    assert d['d1']==d1(d,d)/ma and d['amp']==nuclear(d,d)/ma
    assert d['h']==inner(d,d,'th')/ma and d['v']==inner(d,d,'tv')/ma
    d['i']=i
    d['d2']=d2(d,d)/ma
    # scaling makes neighboring states comparable before interpolation.
    s=F(10**25,1)/sqrt(ma)
    if d['vol'][0,0,0]<0:s=-s
    d['s']=s;d['norms']=norms(d,d['beta'])
    return d

def bound(x,y):
    assert (x['n'],x['A'],x['C'])==(y['n'],y['A'],y['C'])
    ss=x['s']*y['s']
    assert ss>0
    b0,b1=x['beta'],y['beta']; u=b1-b0
    assert u>=0
    # Bernstein coefficients [u0, u01, u1] of the squared interpolant.
    M=[x['s']**2*x['mass'],ss*inner(x,y,'vol'),y['s']**2*y['mass']]
    assert min(M)>0
    def combine(key,cross):
        return [M[0]*x[key],ss*cross,M[2]*y[key]]
    H=combine('h',inner(x,y,'th'))
    V=combine('v',inner(x,y,'tv'))
    A=combine('amp',nuclear(x,y))
    D1=combine('d1',d1(x,y))
    D2=combine('d2',d2(x,y))
    def kinetic(t,r):
        return nuc(t,r)-inner(t,r,'th')-inner(t,r,'vol')/2
    T=[x['s']**2*kinetic(x,x),ss*kinetic(x,y),y['s']**2*kinetic(y,y)]
    assert all(min(C)>0 for C in (V,A,D1,D2))
    def inc(q):return [q[0],(q[0]+2*q[1])/3,(2*q[1]+q[2])/3,q[2]]
    def frac(q):return [t/m for t,m in zip(q,M)]
    def diff(q):return q[0]-2*q[1]+q[2]
    def prod(q,p,t):return [p*q[0],(t*q[0]+2*p*q[1])/3,(2*t*q[1]+p*q[2])/3,t*q[2]]
    I=[h-t for h,t in zip(inc(H),prod(V,b0,b1))]
    im=[t/m for t,m in zip(I,inc(M))]
    ic=max(abs(t-z)/m for t,z,m in zip(I,prod(M,x['i'],y['i']),inc(M)))
    # R_t = chord + t(1-t)(delta beta V + delta i) delta trial.
    w=y['i']-x['i']
    assert min(diff(t)for t in (V,M,T,D1,D2))>=0
    corr=[u*2*sqrt(diff(T))+abs(w)*sqrt(diff(M)),
          sqrt(u*u*diff(V)+2*u*w*diff(M)+w*w*diff(D1)),
          sqrt(u*u*diff(M)+2*u*w*diff(D1)+w*w*diff(D2))]
    ds=max(frac(D1));dsec=max(frac(D2))
    raw,wtd,wide=[(max(p*sqrt(M[0]),q*sqrt(M[2]))+r/4)/sl(min(M))+ic*f
              for p,q,r,f in zip(x['norms'],y['norms'],corr,[1,sqrt(ds),sqrt(dsec)])]
    return dict(b0=b0,b1=b1,amp=min(frac(A)),imin=min(im),imax=max(im),vmin=min(frac(V)),vmax=max(frac(V)),
        raw=raw,wtd=wtd,wide=wide,d1=ds,d2=dsec,ic=ic)

def slope(data,k,m,L,R,parts=32):
    """m+kV is a lower bound on the gap form, relative to the trial energy."""
    z=data
    i,j=z['imin'],z['imax']
    v,ds=z['vmin'],z['d1']; beta=z['b1']
    raw,wtd,wide=z['raw'],z['wtd'],z['wide']
    assert k>0 and m>=0
    D=m+k*v
    # Use q_beta-max(i,0) instead of q_beta-i if a trial is unbound.
    eps=max(F(0),-i)
    assert D>eps
    # <phi,(m+k/d)^-1 phi> <= dbar/(k+m*dbar) by concavity
    l=sqrt(ds/(k+m*ds)-1/(m+k*z["vmax"]))
    sig=wtd/sl(k)
    if m>0:sig=min(sig,raw/sl(m))
    al=1-(sig+eps*l)**2/(D-eps)
    assert al>0
    eta=2*(sig+eps*l)/al
    assert l*eta<1
    for _ in range(3):
        eta=min(eta,sig/(al*(1-l*eta)))
    p=sig*eta/(1-l*eta)
    X=eta/sl(m) if m>0 else None
    # multiplier for the near-threshold region
    f=k+2*m*ds+m*m*z['d2']/k
    offset=wide+eps*sqrt(z['d2'])
    C=((sqrt(f)+offset/sl(k))**2/(D-eps)+1/(4*k))*eta**2
    lin=wide+p*sqrt(z['d2'])
    Xu=(lin+sqrt(lin*lin+4*k*C))/(2*k)
    if X is None or Xu<X:X=Xu
    # L[e] = p ||e||^2+p<phi,e>-<R,e>
    G=X+sqrt((F(1,2)-i)*X**2+p)
    H=raw+p*(1+X)+(F(1,2)+max(abs(i),abs(j)))*X+sqrt(8+4*beta**2+8*max(1-z['b0'],0))*G
    tr=sqrt(2*sqrt(F(2))*G*H)
    m0=sl(z['amp'])-tr
    assert m0>0
    # R/P * integral |grad psi|^2. pi >=333/106.
    c=F(212,333)
    worst=F(0)
    for jx in range(parts):
        l=R*jx/parts;u=l+R/parts
        # int_0^1 x²e^{-2u x} dx, odd Taylor partial sum from below
        weight=sum((-2*u)**q/(factorial(q)*(q+3))for q in range(12))
        assert weight>0
        loss=min(c*G,sqrt(u/3)*tr)
        defect=c*H
        if l:
            loss=min(loss,X/l)
            defect=min(defect,G/l)
        upper=(L*sqrt(u)+(L*loss+sqrt(F(2))*defect)/(m0*sl(weight)))**2
        upper+=2*u*(F(1,2)+j+p+max(beta-1,0))
        worst=max(upper,worst)
    return dict(G=G,H=H,X=X,eta=eta,p=p,m0=m0,k=k,m=m,worst=worst)

def solve(z,L=F('1.25'),R=F('.9'),parts=32):
    results=[]
    b0=z['b0']
    # On 1s^2 perpendicular q_0 <= .125, q_1 <= .012 (hydrogen test).
    for j in range(100):
        tau=F(j,100);k=b0-tau
        m=z['imin']-(F(1,8)*(1-tau)+F('.012')*tau)
        if k>0 and m>=0:
            try:results.append(slope(z,k,m,L,R,parts))
            except AssertionError:pass
    if b0>1:
        try:results.append(slope(z,b0-1,max(F(0),z['imin']),L,R,parts))
        except AssertionError:pass
    return min(results,key=lambda a:a['worst'])if results else None

def finite_hydrogen(d):
    assert d['A']==2 and d['C']==4 and d['beta']==1
    i=d['i'];raw=d['norms'][0]
    p=F(d['vol'][0,0,0],d['jd'])**2/d['mass']
    delta=raw/i
    assert i>0 and delta<1
    ov=sl(p*(1-delta**2))-delta*sqrt(1-p)
    assert ov>0 and (i+raw**2/i)*(1-ov**2)<F('.012')
    return float(ov**2),float(i+raw**2/i)

def bench(t,B,n,A,C,border=None):
    st=time.perf_counter();z=F(t)
    one=full(data(trial(z,n,F(A),F(C),border=border)))
    for width in B:
        two=one if not width else full(data(trial(z+F(width),n,F(A),F(C),border=border)))
        u=bound(one,two)
        floats=lambda y:' '.join('%.4g'%float(i)for i in y)
        w=solve(u,parts=10)
        print(t,width,n,'s wd D ic',floats([u[k]for k in ('raw','wtd','wide','ic')]),
          'X G H k m upper',floats([w[k]for k in ('X','G','H','k','m','worst')]) if w else 'fail',
          round(time.perf_counter()-st,2),flush=True)

if __name__=='__main__':
    for t in ['.5','.7','.85','.95','1.0']:
        bench(t,[0,'.03','.06'],24,'2','4',17)
    bench('1.03',[0,'.02','.04'],31,'2','4',17)
    bench('1.07',[0,'.01','.02'],36,'1.5','3.5',18)
    bench('1.092',[0,'.003','.005661'],52,'1.25','3',22)
