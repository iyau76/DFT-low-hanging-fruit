"""Interval proof of both fractional-power coefficients of the Dirac integral.

The smooth-cutoff finite part is as in higher.tex. Every estimate made by
the program is on a one-dimensional Airy integral. The reduction from the
Coulomb projectors to that integral is a separate analytic argument.
Requires python-flint.  No sampled-tail or floating point input.
"""
from flint import arb as R, acb as C, fmpq as Q, arb_series as S, ctx
from pathlib import Path
import json, time, sys
from importlib.metadata import version

def ar(q):
    return R(q.numerator)/q.denominator
def pm(y):
    return R(0,abs(y).upper())

def formal(N):
    # y=iw, w=1/(sqrt(2) x^(3/2)); p=exp(2i theta). Coefficients
    # are rational on y^n p^m; p is a formal Laurent variable.
    def mult(a,b):
        d={}
        for (i,j),v in a.items():
            for (l,m),u in b.items():
                if l+i<N:
                    t=(l+i,m+j);d[t]=d.get(t,0)+v*u
        return {k:q for k,q in d.items() if q}
    def term(s,f,i=0,j=0):
        return {(n+i,m+j):s*v for (n,m),v in f.items() if n+i<N and v}
    def add(*args):
        d={}
        for a in args:
            for k,t in a.items():d[k]=d.get(k,0)+t
        return {k:q for k,q in d.items() if q}
    def pw(a,alpha):
        assert a[0,0]==1 and all(n or m==0 for n,m in a)
        d={(0,0):Q(1)}
        for n in range(1,N):
            piece={}
            for (j,m),c in a.items():
                if 0<j<=n:
                    fac=((1+alpha)*j-n)*c/n
                    for (l,t),u in d.items():
                        if j+l==n:
                            k=(n,m+t);piece[k]=piece.get(k,0)+fac*u
            d.update({k:v for k,v in piece.items() if v})
        return d
    def coefficients(nu):
        cs=[Q(1)]
        for n in range(1,N+1):
            cs.append(cs[-1]*Q(-3,2*n)*(n-Q(1,2)-nu)*(n-Q(1,2)+nu))
        # Includes the bound for the Taylor remainder of both exact
        # Gamma averages, for the imaginary argument used on the real ray.
        assert sum(abs(c)/32**j for j,c in enumerate(cs) if j)<Q(1,32)
        return {(n,0):c for n,c in enumerate(cs[:-1])}
    def conj(p):return {(i,0):(-1)**i*t for (i,_),t in p.items()}
    f=coefficients(Q(1,3));g=coefficients(Q(2,3))
    u=conj(f);v=conj(g);r=Q(1,4)
    a2=add(term(2*r,mult(f,u)),term(-r,mult(f,f),0,1),term(-r,mult(u,u),0,-1))
    b2=add(term(2*r,mult(g,v)),term(r,mult(g,g),0,1),term(r,mult(v,v),0,-1))
    wab=add(term(-r,mult(f,g),1,1),term(-r,mult(f,v),1),
            term(r,mult(u,g),1),term(r,mult(u,v),1,-1))
    H=add(a2,b2,wab)
    J=term(Q(1,20),add(term(15,add(a2,b2)),term(44,a2,2),term(12,wab)))
    K=term(Q(1,8400),add(term(3969,a2),term(3906,b2),term(996,wab),
            term(-1064,a2,2),term(-25600,b2,2)))
    U=pw(H,Q(1,3));V=pw(H,Q(-2,3))
    F0=mult(H,U)
    F1=mult(add(term(Q(4,3),J),term(-1,H)),U)
    F2=add(mult(add(term(r,H),term(Q(4,3),add(K,term(-1,J)))),U),
             term(Q(2,9),mult(mult(J,J),V)))
    assert all(n!=1 for n,m in F0)  # t_L also exists with an ordinary endpoint
    for j,F in enumerate((F0,F1,F2)):
        assert F.get((0,0),0)==int(j==0)
        assert -F[2,0]/2==[Q(-1,12),Q(-17,24),Q(79,48)][j],(j,F[2,0])
        for (n,m),b in F.items():assert F.get((n,-m),0)==(-1)**n*b
        F.pop((0,0),None);F.pop((2,0))
    return F0,F1,F2

def far_left(X,N,parts):
    w=1/(R(2).sqrt()*R(X)*R(X).sqrt())
    z=1/(3*w)
    rho=32*w
    assert rho < R(1)/3
    out=[];err=[]
    for j,P in enumerate(formal(N)):
        d=2+j; a=R(0);rem=R(0)
        for (n,m),b in P.items():
            if m<0:continue
            zpow=Q(2*(d+1),3)-1-n
            if m==0:
                assert n%2==0 and zpow < -1
                a+=ar(b)*(-1)**(n//2)*w**n/(-ar(zpow)-1)
                continue
            # int_1^infty v^zpow exp(i omega v) dv; smooth cutoff at infinity
            omega=2*m*z
            phase=C(0,omega+m*R.pi()/2).exp()
            factor=C(1); series=C(0)
            for l in range(parts):
                term=factor*C(0,1/omega)
                series+=term
                factor=term*ar(zpow-l)
            assert parts>1+zpow
            c=2*ar(b)*w**n
            a+=c*(phase*series*C(0,1)**n).real
            rem+=abs(c)*abs(factor)/(parts-1-ar(zpow))
        # z/z0=(x/X)^(3/2)
        factor=2*R(X)**(d+1)/3
        error=64*rho**N*R(X)**(d+1)/(R(3*N)/2-d-1)+rem*factor
        out.append(factor*a+pm(error))
        err.append(error)
    return out,err

def far_right(Y):
    assert Y>=12
    z=R(2).sqrt()*Y*R(Y).sqrt()/3
    return 10**5*R(Y)**6*(-8*z/3).exp()/(8*(R(Y)/2).sqrt()/3-R(6)/Y)

def inner(X,Y,terms):
    # Disks of twice the real half-width. The exact ODE controls each
    # complex extension and Cauchy's estimate covers the entire tail.
    k=1/R(2).root(3)
    c=4*(3*R.pi()).root(3)**4
    ctx.cap=terms
    out=[R(0) for _ in range(3)]
    err=[R(0) for _ in range(3)]
    count=0
    def panel(l,r):
        nonlocal count
        x=(l+r)/2
        dx=(r-l)/2; radius=2*dx
        a,b,*_=(k*x).airy()
        a*=k;b*=k*k
        g=(x*x*a*a-a*b-2*x*b*b)/6
        dg=(x*a*a-2*b*b)/4
        assert g>0
        T=abs(x)+radius;L=1+(T/2).sqrt()
        amp=(abs(a)+abs(b)/L)*(L*radius).exp()
        d=radius*abs(dg)+(radius**2/8)*amp**2
        if not d<3*g/4:
            assert dx>R(1)/1024
            panel(l,x);panel(x,r);return
        count+=1
        # Real positive at the centre. |G0-g|<3g/4 on the disk.
        gmax=g+d;gmin=g-d
        j=(15*T**3+22+12*T*L+30*T*T*L**2)*amp**2/120
        h=((3969*T**4+532*T)+996*T*T*L+(25600+7812*T**3)*L**2)*amp**2/50400
        sup=[gmax*gmax.root(3),gmax.root(3)*(T*gmax+4*j/3),
             gmax.root(3)*(T*T*gmax/4+4*(h+T*j)/3)+2*j*j/(9*gmin.root(3)**2)]
        coef=[a,b]
        for n in range(terms-1):
            coef.append((x*coef[n]+(coef[n-1] if n else 0))/(2*(n+1)*(n+2)))
        A=S(coef[:-1]);B=S([i*u for i,u in enumerate(coef)][1:]);s=S([x,1])
        AA=A*A;AB=A*B;BB=B*B
        G=(AA*s**2-AB-2*s*BB)/6
        J=-(15*AA*s**3+22*AA-12*s*AB-30*s**2*BB)/120
        K=((3969*s**4-532*s)*AA-996*s**2*AB+(25600-7812*s**3)*BB)/50400
        power=G**(R(1)/3)
        F=[G*power,(s*G+4*J/3)*power,
           (s*s*G/4+4*(K+s*J)/3)*power+2*J*J/(9*power*power)]
        for i,H in enumerate(F):
            assert H.prec >= terms
            y=R(0)
            for n in reversed(range(0,terms,2)):
                y=y*dx**2+H[n]/(n+1)
            out[i]+=2*dx*c*y
            err[i]+=2*dx*c*sup[i]*R(2)**(1-terms)
    for n in range(-X,Y):panel(R(n),R(n+1))
    return [v+pm(e) for v,e in zip(out,err)],err,count

def evaluate(X=40,Y=16,N=22,parts=24,terms=104,bits=200):
    ctx.prec=bits
    core,ec,count=inner(X,Y,terms)
    left,el=far_left(X,N,parts)
    er=far_right(Y)
    shift=[R(X).log()/12-R(X)**3/3,R(17)*X/24,-R(79)*X**2/96]
    values=[a+b+q+pm(er) for a,b,q in zip(core,left,shift)]
    return values,dict(X=X,Y=Y,N=N,parts=parts,terms=terms,bits=bits,panels=count,
             central=[v.str(25) for v in core], oscillatory_tail=[v.str(25) for v in left],
             subtractions=[v.str(25) for v in shift],
             central_error=[v.upper().str(6) for v in ec],
             left_error=[v.upper().str(6) for v in el],
             right_error=er.upper().str(6))

if __name__=='__main__':
    start=time.monotonic()
    a,p=evaluate()
    print(*a,p,flush=True)
    b,q=evaluate(50,18,26,30,120,248)
    for u,v in zip(a,b):
        assert u.overlaps(v) and v.rad()<R(10)**-17 and u.rad()<R(10)**-12
    assert b[1]<0 and b[2]>0
    print(*b,q,flush=True)
    result=dict(python_flint=version("python-flint"),integrals=['t_L','e_L1','e_L2'],
                primary=[v.str(23) for v in b],comparison=[v.str(20) for v in a],
                parameters=[q,p])
    (Path(__file__).resolve().parents[1]/'results'/'edge_bounds.json').write_text(
        json.dumps(result,indent=2)+'\n',encoding='utf8')
    print('PASS',time.monotonic()-start)
