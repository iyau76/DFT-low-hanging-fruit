"""Symbolic subleading logarithm in the local comparison.
All operations use exact rational coefficients."""
import sympy as s
r,p,b=s.symbols('r p b',positive=True)
V=-1/r
V1,V2,V3,V4=[s.diff(V,r,j) for j in range(1,5)]
W0=s.Integer(1)
W2=-b**2*V2/12+b**3*V1**2/24
W4=-b**3*V4/240+b**4*(V1*V3/120+V2**2/160)-b**5*11*V1**2*V2/1440+b**6*V1**4/1152
def hder(W): return s.diff(W,r)-b*V1*W
def thermal(W,Wprev):return s.expand(W/b-2*s.diff(W,b)+hder(hder(Wprev))/4)
def dmu(f,n=1):
 for i in range(n): f=s.expand(s.diff(f,p)/p)
 return f
def inv(W):
 return sum(x*(dmu(p,int(k[0]-1)) if k[0] else p**3/3) for k,x in s.Poly(s.expand(W*b),b).terms())
def dI(f,n):
 I=s.symbols('I')
 for _ in range(n):f=s.expand(s.diff(f,I)+dmu(f)/I**3)
 return f.subs(I,1)
g0=inv(thermal(W0,0));g2=inv(thermal(W2,W0));g4=inv(thermal(W4,W2))
d2=s.expand(g2-dI(g0,2)/24)
d4=s.expand(g4-dI(g2,2)/24+s.Rational(7,5760)*dI(g0,4))
def phys(f):return s.factor(s.cancel(f.subs(p,s.sqrt(2/r-1))))
L0=phys(4*r**2*p*d2)
L2=phys(4*r**2*p*d4+2*r**2*d2**2/p**2)
L2osc=phys(1/(16*r**2*p**6))
t=s.symbols('t',positive=True)
# sin^2(tau)=sin^2(theta-sin(theta)), r=1-cos(theta).
# At the edge use theta=pi-t, tau mod pi=-t-sin(t)
def residues(expr,osc=False):
 a=[]
 for sign in [1,-1]:
  v=expr.subs(r,1-sign*s.cos(t))*s.sin(t)
  if osc:v=v/s.sin(t-sign*s.sin(t))**2
  a.append(s.simplify(v.series(t,0,0).removeO().expand().coeff(t,-1)/2))
 return a
if __name__=='__main__':
 print('thermal',thermal(W2,W0),thermal(W4,W2))
 print('g0,g2,g4',g0,g2,g4)
 print('L0',L0)
 print('L2',s.apart(L2,r))
 print('osc',L2osc)
 a,b1=residues(L2); c,d=residues(L2osc,True)
 print([a,b1,c,d]);print(a+c,b1+d,s.simplify(2*(a+c)+2*(b1+d)/3),float(2*(a+c)+2*(b1+d)/3))

 assert (a,b1,c,d)==(s.Rational(13,5760),-s.Rational(27,640),s.Rational(27,640),s.Rational(4847,120960))
 assert s.simplify(2*(a+c)+2*(b1+d)/3)==s.Rational(248,2835)

