"""Scott-limit Dirac finite part. Rigorous balls using python-flint.
The analytic remainder estimates and definitions are in core_cert.tex.
Set OMP_NUM_THREADS=1. Relative paths are optional. No sampled tail fit.
"""
from flint import arb as R, acb as C, arb_poly as P, arb_series as T, fmpq as Q, ctx
import math,time,sys,json
from pathlib import Path
from importlib.metadata import version

def pm(x):
    return R(0,abs(x).upper())
def scott_shift():
    c=(C(1,R(3).sqrt())/2).polylog(2).imag+(C(-1,R(3).sqrt())/2).polylog(2).imag
    F=R(2).log()/6+R(1)/108+R(3).log()/3-4*c/(9*R(3).sqrt())
    return F,F+R(1)/6,F+((4*R(2).sqrt()).log()+R.const_euler()-R(1)/2)/6

def top(a,b,goal):
    # For s >= a the very tightly bound shells are negligible.
    m=0
    while 48*R(4)**(m+1)*(-R(2)*a/(3*(m+1))).exp() < goal:
        m+=1
    rem=48*R(4)**m*(-R(2)*a/(3*m)).exp() if m else R(0)
    return m,rem

def need(m,b,tol):
    # Positive coefficient majorant at b. This only chooses precision.
    s=0.;old=0.;now=4.;k=1
    while True:
        step=now*b*(8*k+4)/(k*(k+1)*(k+2))+old*4*b*b/((k+1)*(k+2)*(m+1)**2)
        old,now=now,step
        if now>2.**200:
            now*=2.**-150;old*=2.**-150;s+=150.
        if now<old and math.log2(max(now,1.e-300))+s<-tol-80:break
        if now<2.**-150:
            now*=2.**120;old*=2.**120;s-=120.
        k+=1
    # maximum evaluated independently with log-scale positive bound
    def add(l,r):
        x=max(l,r);return x+math.log2(2.**(l-x)+2.**(r-x))
    peak=now=2.;old=-1.e9
    for i in range(1,k+1):
        now,old=add(now+math.log2(b*(8*i+4)/(i*(i+1)*(i+2))),
                    old+math.log2((2*b/(m+1))**2/((i+1)*(i+2)))),now
        peak=max(peak,now)
    return k+4,math.ceil(peak)+tol+68

def density_poly(a,b,bits):
    # In the variable s/b, approximate G=pi rho on a<=s<=b.
    eps=R(2)**-bits
    m,omit=top(a,b,eps)
    kmax,prec=need(m,b,bits)
    with ctx.workprec(prec):
        # The j-th moment is a Hurwitz zeta at 2j+3.
        Z=[R(3+2*i).zeta(R(m+1)) for i in range(kmax//2+1)]
        p=[2*Z[0]]
        A=P([4]);B=P([]);old=R(0)
        for k in range(kmax+1):
            if k>0:
                A,B=(A*((R(b)*(8*k+4))/(k*(k+1)*(k+2)))+
                    B.left_shift(1)*(R(4*b*b)/((k+1)*(k+2)))),A
            step=sum(x*y for x,y in zip(A.coeffs(),Z))
            p.append(step*(b if k%2 else -b)/(k+1))
            if k<kmax:old=step
        L=kmax+1
        assert R(b)*(8*L+4)/(L*(L+1)*(L+2))+R(4*b*b)/((m+1)**2*(L+1)*(L+2))<R(1)/2
        # Every two further steps cost at most a factor 1/2.
        rem=2*b*(old+step)
        assert rem<eps,(kmax,rem,eps)
        # Taylor shift to a [-1,1] panel, in high precision.
        p=P(p)(P([R(a+b)/(2*b),R(b-a)/(2*b)]))
        assert sum(x.rad() for x in p.coeffs())<eps,(m,kmax,prec)
    return p,omit+rem,(m,kmax,prec)

def compact(p,err,goal):
    u=p.coeffs()
    removed=R(0)
    while len(u)>1:
        if not removed+abs(u[-1])<goal:break
        removed+=abs(u.pop())
    return P(u),err+removed

def integrate_density(a,b,bits=119,terms=128,debug=False):
    start=time.monotonic()
    p,e,info=density_poly(a,b,bits)
    if debug:print(a,b,info,'poly',time.monotonic()-start,flush=True)
    goal=R(2)**-bits
    # Guard digits suffice since shifting x in [-1,1] cannot increase
    # the sum of magnitudes of the coefficients under bisection.
    mag=sum(abs(x) for x in p.coeffs())
    prec=bits+54
    while mag>R(2)**(prec-bits-40): prec+=32
    panels=0
    def visit(p,err,x,h,depth):
        nonlocal panels
        assert depth<40
        p,err=compact(p,err,goal)
        c=p.coeffs()
        t=R(0)
        for y in reversed(c[1:]):t=2*(t+abs(y))
        if not t+err<c[0]:
            return sum(visit(p(P([R(i)/2,R(1)/2])),err,x+i*h/2,h/2,depth+1) for i in (-1,1))
        panels+=1
        # Analytic on |z|<=2: Re p(z)>0. The real approximation error
        # is sandwiched pointwise by the constant shifts -err,+err.
        # Monotonicity then sandwiches the integral. Both fixed shifts
        # are enclosed by the same interval polynomial calculation.
        c[0]+=pm(err)
        p0=c[0]
        sup=(x+2*h)**2*(3*R.pi()*(p0+t))**(R(4)/3)
        y=(T(c,prec=terms)*(3*R.pi()))**(R(4)/3)*T([x,h],prec=terms)**2
        val=sum(y[k]/(k+1) for k in range(0,terms,2))
        return 2*h*(val+pm(sup*R(2)**(1-terms)))
    with ctx.workprec(prec):
        ctx.cap=terms
        v=visit(p,e,R(a+b)/2,R(b-a)/2,0)
        # Differentiate before any compression. The real derivative tail
        # is bounded by e since all panel endpoints b are at least one.
        dp=p.derivative()*(R(2)/(b-a))
        def phi(p,err,x,h,depth):
            assert depth<38
            p,err=compact(p,err,goal)
            mag=sum(abs(u) for u in p.coeffs())
            if not mag<2**12/(1+x)**(R(5)/2):
                return sum(phi(p(P([R(i)/2,R(1)/2])),err,x+i*h/2,h/2,depth+1) for i in (-1,1))
            y=p**2 * P([x,h])**5
            return 2*h*(sum(y[k]/(k+1) for k in range(0,y.length(),2))+
                 pm((x+h)**5*err*(2*mag+err)))
        X=phi(dp,e,R(a+b)/2,R(b-a)/2,0)
        return v-4*(b-a),4*R.pi()**2/3*X-R(8)*(b-a)/3,(*info,prec,panels,time.monotonic()-start)


from flint import acb_poly as CP
from math import comb,factorial as fac
def Wcoeff(n,high):
    # Lower W/sqrt(u) or positive returning component W/(u^3 sqrt(8-u)).
    ctx.cap=n+4
    sh=T([1/R(fac(2*i+1)) for i in range(n+5)])
    ch=T([1/R(fac(2*i)) for i in range(n+5)])
    lo=(ch-1)*4/sh
    hi=(ch+1)*4/sh
    x=T([0,1])
    if high:
        Y=(hi-8).reversion()(-x)
        A=-Y.derivative()/sh(Y)**2
        B=1-lo(Y)/8
    else:
        Y=lo.reversion()
        A=Y.derivative()/sh(Y)**2
        B=hi(Y)/8
    d=A*B.rsqrt()
    t=[R(0)]*n
    beta=[R(2)*4**j/((2*j+1)*comb(2*j,j)) for j in range(n)]
    for l in range(n):
        q=R(comb(2*l,l))/32**l
        assert d.prec>=n-l
        for j in range(n-l):
            t[j+l]+=beta[j]*d[j]*q
        d=d/B
    s=T(t)*(8 if high else -8)/(R.pi()*R(8).sqrt())
    if high:s=s/(8-x)**3
    return s.coeffs()[:n]

def wave(N,R0,extra=False):
    # g(R0*y^2)-1 = sum over l,m of d_lm y^-m exp(i*l*omega*y).
    assert N%2==1 and N>=9
    a=2*R(2).sqrt()/(3*R.pi())
    J=N//2
    p=Wcoeff(J+1,False);q=Wcoeff(N-1+int(extra),True)
    P0=[R(0)]*(2*J+1)
    for j,v in enumerate(p):
        P0[2*j]=-v/(2*a)*(R(3)/2+j).gamma()*(R(5)/2-j).rgamma()/R0**j
    assert P0[0].contains(1) and (P0[2]*R0).contains(-R(1)/64)
    P0[0]=R(0)
    O=4*(2*R0).sqrt()
    P1=[C(0)]*(2*N+5)
    i=C(0,1)
    for j,v in enumerate(q):
        nu=j+4
        amp=-v/(2*a)*(R(j)+R(3)/2).gamma()*R0**(-R(j)/2-R(3)/4)*R(8)**(R(j)/2+R(9)/4)*(2/(R.pi()*O)).sqrt()
        amp=amp*((-i)**((j+5)%4))
        for k in range(nu+1):
            P1[j+2+k]+=amp
            amp=amp*i*((nu-k)*(nu+k+1))/(2*O*(k+1))
    assert (P1[2].imag*R0).contains(R(18)/64)
    return {0:CP(P0),1:CP(P1)*R('.5'),-1:CP([v.conjugate() for v in P1])*R('.5')},O

def diff_bound(N):
    # Integral of |W_res^(N)| u^((N-3)/2) du divided by N!
    m=R(13)/2;L=R(799)/100;D=R(3);d=8-m;J=N//2;M0=9000;M1=3
    h=R(N)/2
    V=M0*(2*m.sqrt()/(1-m/L)*L**(-J-1)+L**(1-N)*m**(h-1)/((h-1)*(1-m/L)**(N+1)))
    V+=M0*sum(m**(j-h)/L**j/(h-j) for j in range(J+1))
    V+=M1*comb(N+2,2)*16**3*R(8).sqrt()*(N-1)*d**(-N)*m**J/J
    V+=M1*16**3*2*d.sqrt()*comb(N+3,3)*D**(1-N)*(1-d/D)**(-N-1)*8**(J-1)
    V+=2000*(9*R(2)*8**(J-1)*(R(5)/3)**(-N)+13*R(4)*12**(J-1)*R(2)**(-N)
             +2*R(6)**N*12**(R(1)/2-h)/(h-R(1)/2))
    return V

def norms(poly):
    return sum(abs(x) for f in poly.values() for x in f.coeffs())
def times(a,b):
    ans={}
    for j,row in a.items():
        for k,col in b.items():
            ans[j+k]=ans.get(j+k,CP([]))+row*col
    return ans

def osc(j,O,p,w,fock=False):
    if j==0:
        if fock:
            assert p[2].real.contains(17/(72*w))
            assert p[0].real.contains(R(8)/3) and p[1].real.contains(0)
        else:assert p[2].real.contains(-1/(12*w))
        return sum(z.real/(m-2) for m,z in enumerate(p.coeffs()) if m>=3)
    total=R(0)
    t=C(0,1)*j*O
    e=t.exp()
    for m,z in enumerate(p.coeffs()):
        if m<2:
            if fock and m==1 and abs(j)==1:
                assert z.contains(O/(4*w))
            else:assert z.contains(0)
            continue
        if m>=30:
            total+=pm(abs(z)/(m-2))
            continue
        a=-z/t
        s=a
        for k in range(1,28):
            a=a*(m-2+k)/t
            s+=a
        total+=(s*e).real+pm(abs(a))
    return total

def tail(R0,N,deg=7):
    w=R(R0)
    h=R(N)/2
    pref=3*R.pi()/(4*R(2).sqrt())
    er=pref*fac(N)*diff_bound(N)*w**(-h)
    d,O=wave(N,w)
    A=norms(d)
    assert A+er< R(1)/10
    out={}
    p={0:CP([1])}
    c=R(4)
    for j in range(1,deg+1):
        p=times(p,d)
        c=c*(R(4)/3+1-j)/j
        for k,row in p.items():
            out[k]=out.get(k,CP([]))+row*c
    v=sum(osc(j,O,q,w) for j,q in out.items())*2*w
    # Mean value bound 6 for 4x^(4/3), remaining binomial coefficients <=1.
    u=6*w*er/(h-1)
    p=4*w*A**(deg+1)/(1-A)/deg
    return v+pm(u+p),dict(hankel=u,binomial=p,amplitude=A)



def focktail(R0,N):
    # A=3g/2-sg'. The extra return coefficient allows N integrations
    # by parts also for (1+u d/du)W.
    assert 9<=N<=80
    w=R(R0)
    h=R(N)/2
    b=3*R.pi()/(4*R(2).sqrt())*fac(N)*diff_bound(N)*w**(-h)*10**6
    d,O=wave(N,w,True)
    q={}
    for j,p in d.items():
        r=p.coeffs()
        q[j]=CP([v*(3+m)/2-C(0,1)*j*O*(r[m+1] if m+1<len(r) else 0)/2 for m,v in enumerate(r)])
    assert norms(q)+b<R(1)/4
    q[0]+=R(3)/2
    poly=times(q,q)
    val=sum(osc(j,O,p*(R(32)/27),w,True) for j,p in poly.items())*2*w
    err=5*w*b/(h-1)
    return val+pm(err),err

def flux_offset():
    return R(1)/24-R(2)/9*((4*R(8).sqrt()).log()+R.const_euler()+R(3).log()/2-R(3)/2)

def edge_phi():
    return (-41+11*R(32).log()+22*R.const_euler())/72

def middle_phi(bits=332,start=49):
    with ctx.workprec(bits):
        a=R.pi()/2
        small=R(2)**-start
        y=[R(2)**(-j) for j in range(start,-1,-1)]+[a]
        def fun(t,check):
            lo=2*(t/2).sin()**2;hi=2-lo
            z=t.sin()
            def g(r,d,p):
                return (2*r-2)/9+11/(36*d)+1/(6*d**2)-5/(36*r)+r*r/(6*d*p.sin()**2)
            return z*(g(lo,hi,t**3*(-t*t/4).hypgeom([1],[2,R(5)/2])/6)+g(hi,lo,t+z))-1/t**3-25/(18*t)
        q=R(0)
        for i,j in zip(y,y[1:]):
            val=C.integral(fun,i,j,abs_tol=R(2)**-107,rel_tol=R(2)**-107)
            assert val.is_finite() and val.imag.contains(0),(i,j,val)
            q+=val.real
        q+=pm(10**6 * small**2)
        return q+25*a.log()/18-1/(2*a*a)-R(1)/24-25*R(2).log()/36


def constants(n_L,nPhi):
    from edge_cert import evaluate
    from flint import ctx
    # Recompute the turning coefficient, even if no JSON files exist.
    t_L=evaluate(50,18,26,30,120,248)[0][0]
    ctx.prec=256
    t_X=(R(5)/3-5*R(2).log()-2*R.const_euler())/8
    m_L=R(2)/9-R(2).log()/6
    mPhi=middle_phi()
    m2=middle_phi(400,55)
    assert abs(mPhi-R("0.28059942637378103229"))<R("1e-20")
    assert m2.overlaps(mPhi) and m2.rad()<R("1e-26")
    tPhi=edge_phi()
    n_X=nPhi+flux_offset()
    c_X=nPhi+m2+tPhi
    m_X=c_X-n_X-t_X
    c_L=n_L+m_L+t_L
    c_D=c_X-c_L
    pi2=R.pi()**2
    log=(R(2)/3).log()
    C_L=(c_L+R(4)/9+2*log/27)/pi2
    C_X=(c_X+R(4)/9-7*log/27)/pi2
    C_D=(c_D-log/3)/pi2
    assert (C_X-C_L).overlaps(C_D)
    eps=R('1e-18')
    assert abs(C_D-R("0.05428779815740743315"))<eps
    assert abs(n_X-R("-0.9334108137324857429"))<eps
    C_S=n_X-n_L+scott_shift()[2]
    assert abs(C_S-R("0.0432013401546200056"))<eps
    return {k:v.str(33) for k,v in locals().items() if isinstance(v,R) and k not in {'eps','log','pi2'}}

def enclose(ends,bits,terms,N,deg):
    p=R(0);x=R(0)
    panels=[]
    for a,b in zip(ends,ends[1:]):
        t,phi,info=integrate_density(a,b,bits=bits,terms=terms)
        assert t.is_finite()
        print('inner',a,b,info[:5],t.str(26),flush=True)
        panels.append(dict(a=a,b=b,params=info[:5],interval=t.str(29),phi=phi.str(29)))
        p+=t;x+=phi
    t,ctrl=tail(ends[-1],N,deg)
    p+=R(ends[-1]).log()/12
    v=p+t
    r=R(ends[-1])
    ft,err=focktail(ends[-1],N)
    w=x-17*r.log()/72-(4*(2*r).sqrt()).sin()+ft
    X=w+flux_offset()
    return v,w,X,dict(nPhi=w.str(28),nX=X.str(28),nD=(X-v).str(28),
                  innerPhi=x.str(28),tailPhi=ft.str(28),tailPhiLimit=err.upper().str(8),R=ends[-1],N=N,deg=deg,bits=bits,terms=terms,panels=panels,
                  inner=p.str(29),tail=t.str(29),value=v.str(29),
                  limits={k:x.upper().str(9) for k,x in ctrl.items()})

if __name__=='__main__':
    start=time.monotonic()
    ctx.prec=256
    t=scott_shift()
    print('offsets',*t,flush=True)
    # Count roundoff in all coefficients. Two different dyadic partitions,
    # matching points and orders check the calculations on overlapping ranges.
    a,wa,xa,p=enclose([0]+[3*2**j for j in range(2,14)],121,128,53,6)
    b,wb,xb,q=enclose([0]+[2**j for j in range(4,16)],135,149,69,8)
    print('n_L',a,b,flush=True)
    print("nPhi",wa,wb,"nX",xa,xb,"nD",xb-b,"Cs",xb-b+t[2],flush=True)
    assert abs(b-R('-0.6180005616485231830341695'))<R('1e-24')
    assert abs(wb-R("-0.5189581601335087897"))<R("1e-19")
    assert abs(wa-R("-0.5189581601335"))<R("3e-14")
    assert wa.overlaps(wb) and xa.overlaps(xb) and wb.rad()<R('1e-18')
    assert a.overlaps(b) and b.rad()<R(10)**-22 and a.rad()<R(10)**-17
    z=dict(python_flint=version("python-flint"),offsets=dict(zip(
        ['F','H_star','C1_minus_Cav'],[v.str(45) for v in t])),panels=[p,q],constants=constants(b,wb))
    (Path(__file__).resolve().parents[1]/'results'/'core_bounds.json').write_text(
        json.dumps(z,indent=2)+'\n',encoding='utf8')
    print(z['constants'],flush=True)
    print('PASS',time.monotonic()-start)
