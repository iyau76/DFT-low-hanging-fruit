"""Poles of the diagonal projector, using y=1/P or y=P and v or v-2*pi.

The Jacobian is halved since D has a quadratic zero in y.
Each product of reflected endpoint cosecants is 2*pi-periodic.
"""
import sympy as s
x=s.symbols('x',positive=True)
p=x
r=2/(1+p**2)
v1=1/r**2;v2=-2/r**3;v3=6/r**4;v4=-24/r**5
g2=v2/(12*p**3)+v1**2/(8*p**5)
g22=v2/12*(9/p**5+15/p**7)+v1**2/8*(15/p**7+35/p**9)
g4=-3*v4/(240*p**5)-15*(v1*v3/120+v2**2/160)/p**7-1155*v1**2*v2/(1440*p**9)-945*v1**4/(1152*p**11)
p2=g2+(3/p+1/p**3)/24
p4=g4-g22/24-7*(60/p+75/p**3+54/p**5+15/p**7)/5760
A=1/p;Ap=-3/p-1/p**3;App=12/p+9/p**3+3/p**5
vp=-4*r/p;vpp=-4*vp+4*r/p**3
Qp=(-1/p-s.Rational(26,3)/p**3-5/p**5)/32
T=-(4*r-3)/(16*r**4*p**6)
z=s.symbols('z')
csc=(1/(2*s.sin(z/2))).series(z,0,11).removeO()
C=[0]+[(-1)**(j-1)*s.diff(csc,z,j-1)/s.factorial(j-1) for j in range(1,6)]
D0=A*C[1]
D1=Ap*C[2]-A*vp*C[3]
D2=2*A*T*C[1]-2*A*Qp*C[2]-App*C[3]+(3*Ap*vp+A*vpp)*C[4]-3*A*vp**2*C[5]
def residues(fun):
    # coefficient of x^-1 of 2*x/(1+x^2)^2 times fun (inner uses p=1/x)
    y=s.symbols('y')
    def term(inner):
        v=(4*(s.atan(y)-y/(1+y*y) if inner else -s.atan(y)-y/(1+y*y))).series(y,0,15).removeO()
        f=s.cancel(fun.subs(x,1/y if inner else y)*2*y/(1+y*y)**2)
        # expand in z first
        P=s.Poly(s.cancel(f*z**6).as_numer_denom()[0],z)
        B=s.cancel(f*z**6).as_numer_denom()[1]
        assert not B.has(z)
        return sum(s.series(c/B*v**(k-6),y,0,0).coeff(y,-1) for (k,),c in P.terms())
    a,b=[term(i) for i in [True,False]]
    print(a,b,s.factor(2*a+2*b/3),flush=True)
    return [a,b]
first=residues(4*r/3*(2*p*p2+D0**2/2))
assert first == [s.Rational(17,72),s.Rational(11,24)]
aa=residues(4*r/3*(2*p*p4+p2**2))
bb=residues(4*r/3*(D1**2/2+D0*D2))
a,b=[x+y for x,y in zip(aa,bb)]
print(a,b,s.factor(2*a+2*b/3))
assert [a,b]==[s.Rational(-11527,403200),s.Rational(-367,3840)]
assert 2*a+2*b/3==s.Rational(-677,5600)