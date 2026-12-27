"""Pure Coulomb identity X_nm = 4/3 int r u_n(r)^2 u_m(r)^2 dr.
No spectral asymptotics are used. Exact polynomial and factorial moments.
python code/radial_pair.py [test 42 | rows 120 results/exact_radial.csv]
"""
import sys,csv,math
from time import monotonic
from pathlib import Path
from flint import fmpz as Z,fmpq as Q,arb as R,ctx
from shells import orbital
def via_density(n,m):
    p,_,a=orbital(n)
    q,_,b=orbital(m)
    c=(p*q)**2
    d=math.gcd(n*m,2*(n+m))
    A=Z(n*m//d);B=Z(2*(n+m)//d)
    t=Z(0);z=Z(1)
    # Descending Horner evaluation of (k+1)!*(A/B)^(k+2).
    for k in range(c.degree(),3,-1):
        t=z*c[k]+t*A*(k+2)
        z*=B
    return Q(64*120*t*A**6,3*Z(n*m)**5*(a*b)**2*z*B**5)
def test(N):
    import shells,jacobi_exchange as jac
    tab=shells.moments(N)
    for i in range(1,N+1):
        for j in range(1,i+1):
            x=via_density(i,j)
            assert x==jac.via_jacobi(i,j)==shells.pair(i,j,tab),(i,j)
    assert via_density(1,1)==Q(5,8)
    print("Exact agreement in three formulas for",N*(N+1)//2,"shell pairs")
def rows(n,path):
    ctx.prec=180
    total=Q(0);start=monotonic()
    def fmt(x):return R(x).str(39,radius=False)
    with open(path,'w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['K','Z','X','X_minus_TF','C_after_predicted_log','same_shell','increment'])
        for i in range(1,n+1):
            d=via_density(i,i)
            v=d+2*sum(via_density(i,j) for j in range(1,i))
            total+=v
            charge=i*(i+1)*(2*i+1)//3
            rem=R(total)-4*(R(2)*charge**2/3)**(1/R(3))/R.pi()**2
            c=rem-7*R(charge).log()/(27*R.pi()**2)
            w.writerow([i,charge,*map(fmt,[total,rem,c,d,v])])
            f.flush()
            if i%32==0 or i==n:print(i,c.str(20),round(monotonic()-start,2),flush=True)
if __name__=='__main__':
    if len(sys.argv)<2 or sys.argv[1]=='test':
        test(int(sys.argv[2]) if len(sys.argv)>2 else 42)
    else:
        assert sys.argv[1]=='rows'
        rows(int(sys.argv[2]),Path(sys.argv[3]))
