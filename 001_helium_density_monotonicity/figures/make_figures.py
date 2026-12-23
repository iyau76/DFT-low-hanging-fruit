"""Generate all three paper figures from the integer H- trial and certificate tables.

Run with Python 3.12, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.1.
The quadrature and graphical summaries do not participate in certify.py.
"""
from pathlib import Path
from fractions import Fraction as F
import json
import os
import sys
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from numpy.polynomial.laguerre import lagvander
from scipy.special import roots_legendre, roots_laguerre
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from matplotlib.patches import Wedge

HERE = Path(__file__).resolve().parent
SRC = HERE.parent
sys.path.insert(0, str(SRC))
from kernels import exterior
DATA = SRC/"kernels"/"inner_density"
INK, BLUE, RED, GRAY = "#152636", "#1261a0", "#ba461f", "#51657a"
plt.rcParams.update({"font.size": 8.6, "font.family": "DejaVu Sans",
    "mathtext.fontset": "stix", "axes.spines.top":False,"axes.spines.right":False,
    "axes.linewidth":.65, "axes.edgecolor":INK,"axes.labelcolor":INK,
    "text.color":INK,"xtick.color":INK,"ytick.color":INK,"xtick.major.size":3,
    "ytick.major.size":3,"xtick.labelsize":8,"ytick.labelsize":8,
    "axes.labelsize":9, "lines.linewidth":1.55, "axes.axisbelow":True,
    "pdf.fonttype":42, "svg.fonttype":"path","svg.hashsalt":"two-electrons",
    "path.simplify":False, "pdf.compression":9})
def pair(left, right, height=2.35):
    f, axes=plt.subplots(1,2,figsize=(6.36,height))
    f.subplots_adjust(left=.095,right=.977,top=.817,bottom=.209,wspace=.35)
    for j, (ax, title) in enumerate(zip(axes,(left,right))):
        f.text(.015+.505*j,.925,'ab'[j],fontsize=11,weight='bold',va='center')
        f.text(.055+.505*j,.925,title,fontsize=9.25,weight='bold',va='center')
        ax.grid(axis='y', color='#d8e0e6',lw=.52)
    return f,*axes

def save(f, name):
    for kind in ("pdf","svg","png"):
        meta={"pdf":{"CreationDate":None,"ModDate":None},"svg":{"Date":None},"png":{}}[kind]
        path = HERE/(name+"."+kind)
        f.savefig(path,dpi=360,metadata=meta)
        if kind == "svg":
            # Use identical path whitespace in Windows and LF Git checkouts.
            lines = path.read_text(encoding="utf8").splitlines()
            path.write_text("\n".join(line.rstrip() for line in lines)+"\n",
                            encoding="utf8", newline="\n")
    plt.close(f)

def density(r,order):
    # At fixed r use a=rt, c=r(1-t), y=A*b. After angular integration
    # m^2=A*C/mass * integral s*d*exp(-Aa-Cc)P^2 exp(-y) dy dt.
    rec=json.loads((DATA/"trials/h0.json").read_text())
    n=rec["N"]
    A,C=float(rec["A"]),float(rec["C"])
    assert (A,C,n)==(2,4,34)
    P=np.zeros((n+1,)*3)
    values=iter(rec["coeff"])
    for degree in range(n+1):
        for i in range(degree+1):
            for j in range(min(i,degree-i)+1):
                P[i,j,degree-i-j]=P[j,i,degree-i-j]=next(values)
    assert next(values,None) is None
    P/=P[0,0,0]
    # Integral of (a+c)(b+c)(a+b) times squared basis expansion.
    def multiply(p,idx):
        x=np.moveaxis(p,idx,0)
        v=np.arange(len(x))[:,None,None]
        out=(2*v+1)*x
        out[1:]-=v[1:]*x[:-1]
        out[:-1]-=v[1:]*x[1:]
        return np.moveaxis(out,0,idx)/(A,A,C)[idx]
    temp=np.pad(P,((0,3),)*3)
    J=temp
    for i,j in [(0,2),(1,2),(0,1)]:
        J=multiply(J,i)+multiply(J,j)
    mass=(temp*J).sum()
    z,w=roots_legendre(order)
    t,wt=(z+1)/2,w/2
    y,wy=roots_laguerre(n+3)
    b=y/A
    a=r[:,None]*t
    c=r[:,None]-a
    L=lagvander(A*a,n).reshape(-1,n+1)
    M=lagvander(C*c,n).reshape(-1,n+1)
    # Contract the a,c variables first, then evaluate in b.
    coeff=np.einsum("ij,ijh->ih",M,(L@P.transpose(0,2,1).reshape(n+1,-1)).reshape(-1,n+1,n+1))
    val=(coeff@lagvander(y,n).T).reshape(len(r),len(t),len(y))
    moment=((c[...,None]+b)*(a[...,None]+b)*val**2)@wy
    return A*C/mass*((np.exp(-A*a-C*c)*moment)@wt)

def hydride():
    r=np.linspace(0,10,501)
    m2=density(r,54)
    assert np.allclose(m2[::10],density(r[::10],72),atol=1e-11,rtol=1e-10)
    # Independent normalization using a full radial quadrature.
    z,w=roots_legendre(180)
    x=32*(z+1)
    assert abs(np.dot(32*w*x*x,density(x,78))-1)<2e-9
    ref=4*np.exp(-2*r)
    cross=brentq(lambda a:density(np.array([a]),54)[0]-4*np.exp(-2*a),2,3)
    def loss(n):
        z,w=roots_legendre(n)
        x=cross*(z+1)/2
        return (x*x*(4*np.exp(-2*x)-density(x,60)))@w*cross/2
    moved=loss(70)
    assert abs(moved-loss(40))<1e-10 and abs(moved-.29205)<.00001
    print("One-electron probability displaced beyond crossing",moved)
    print("H- trial: crossing",cross, "contact m^2",m2[0])
    f,a,b=pair("Density per unit volume","Probability per unit radius")
    a.semilogy(r,ref/(2*np.pi),ls=(0,(4,2)),c=GRAY)
    a.semilogy(r,m2/(2*np.pi),c=BLUE)
    a.set(xlim=(0,6),ylim=(3e-6,1.1),xticks=range(7),yticks=10.**np.arange(-5,1),
          xlabel=r"Radius $R$  ($a_0$)",ylabel=r"$n(R)$  ($a_0^{-3}$)")
    a.yaxis.set_minor_locator(NullLocator())
    a.plot(cross,2/np.pi*np.exp(-2*cross),'o',ms=4,mec=INK,mfc="white",mew=1.0)
    a.annotate(fr"$R_* \approx {cross:.2f}\,a_0$",xy=(cross+.06,2/np.pi*np.exp(-2*cross)),xytext=(2.6,.14),
               arrowprops=dict(arrowstyle="-",lw=.75,color=INK),fontsize=8)
    a.text(4,.0027,r"$\mathrm{H}^{-}$ trial",color=BLUE)
    a.text(2.3,7e-5,r"Bare $1s^2$",color=GRAY)
    b.plot(r,r*r*m2,c=BLUE)
    b.plot(r,r*r*ref,ls=(0,(4,2)),c=GRAY)
    for sign,col in [(1,RED),(-1,BLUE)]:
        b.fill_between(r,r*r*m2,r*r*ref,where=sign*(ref-m2)>0,color=col,alpha=.16,lw=0)
    b.set(xlim=(0,7),ylim=(0,.59),xticks=range(8),xlabel=r"Radius $R$  ($a_0$)",
          ylabel=r"$2\pi R^2 n(R)$  ($a_0^{-1}$)")
    b.text(2.89,.46,f"{moved:.1%} displaced",weight="bold",fontsize=8)
    for xy,end,col in [((1.04,.44),(2.94,.45),RED),((3.13,.097),(3.72,.44),BLUE)]:
        b.annotate("",xy=xy,xytext=end,arrowprops=dict(arrowstyle="-|>",color=col,lw=.8,mutation_scale=8))
    save(f,"hydride")

def angular():
    f,a,b=pair("Moving one electron outwards","Sign of the radial derivative",2.44)
    a.set_position([.015,.062,.435,.785])
    a.set_aspect('equal')
    a.axis("off")
    a.set(xlim=(-1.48,1.54),ylim=(-1.22,1.22))
    r=.60
    theta=np.rad2deg(np.arccos(r))
    for t1,t2,col in [(theta,360-theta,BLUE),(-theta,theta,RED)]:
        a.add_patch(Wedge((0,0),r,t1,t2,facecolor=col,alpha=.12,lw=0))
        a.add_patch(Wedge((0,0),r,t1,t2,width=.021,facecolor=col,lw=0))
    for p in [theta,-theta]:
        xy=r*np.array([np.cos(np.deg2rad(p)),np.sin(np.deg2rad(p))])
        a.plot([0,xy[0],1],[0,xy[1],0],c=GRAY,ls=(0,(3,2)),lw=.76)
    a.plot([0,1],[0,0],lw=.8,c=GRAY)
    for p,col in [(25,RED),(151,BLUE)]:
        unit=np.array([np.cos(np.deg2rad(p)),np.sin(np.deg2rad(p))])
        a.plot([0,r*unit[0]],[0,r*unit[1]],c=col,lw=.9)
        a.annotate("",xy=1.01*unit,xytext=r*unit,
                   arrowprops=dict(arrowstyle="-|>",color=col,lw=1.35,mutation_scale=10))
        a.scatter(*(r*unit),s=21,facecolor=col,edgecolor="white",lw=.6,zorder=4)
    a.plot(0,0,'o',ms=5.5,color=INK)
    a.plot(1,0,'o',ms=6,mec=INK,mfc='white')
    a.text(-.09,-.22,"N",fontsize=8,ha="center")
    a.text(1.0,-.22,r"$y$",ha="center",fontsize=11)
    a.text(-.9,.66,r"$d$ grows",color=BLUE,ha="center")
    a.text(.84,.66,r"$d$ shrinks",color=RED,ha="center")
    a.text(-.06,-.93,r"$r/s=0.6$",ha="center",fontsize=10)
    a.annotate(r"$u=-r/s$",xy=(.36,-.48),xytext=(.73,-.69),fontsize=9,
               arrowprops=dict(arrowstyle="-",color=INK,lw=.65))
    u=np.linspace(-1,1,601)
    radius=.6
    g=radius**2+1+2*radius*u+.12**2
    der=.4*np.exp(-.4/np.sqrt(g))*(radius+u)/g**1.5
    for positive,col in [(True,BLUE),(False,RED)]:
        b.fill_between(u,der,0,where=(der>=0)==positive,color=col,alpha=.18,lw=0)
    b.axhline(0,c=INK,lw=.8)
    b.plot(u,der,c=INK,lw=1.2)
    b.plot(u,der*(1+.7*u),ls=(0,(4,2)),c=BLUE,lw=1.4)
    b.set(xlim=(-1,1),ylim=(-.93,.44),xticks=[-1,-.6,0,.5,1],yticks=[-.8,-.4,0,.4],
          ylabel="Change in edge weight",xlabel=r"Reversed cosine $u=-\hat{x}\cdot\hat{y}$")
    b.text(-.26,-.36,r"$\partial_r W$",fontsize=10)
    b.text(-.26,-.65,r"$(1+0.7u)\,\partial_r W$",color=BLUE,fontsize=10)
    b.plot([-.49,-.31],[-.31]*2,c=INK,lw=1.2)
    b.plot([-.49,-.31],[-.60]*2,c=BLUE,ls=(0,(4,2)),lw=1.4)
    save(f,"angular")

def margins():
    rows=[r for letter in "ijklmno" for r in json.loads((DATA/f"verified_{letter}.json").read_text())["rows"]]
    edges=[float(x["bounds"]["b0"]) for x in rows]+[float(rows[-1]["bounds"]["b1"])]
    upper=np.array([float(x["certificate"]["worst"]) for x in rows])
    assert len(upper)==23 and max(upper)<2.939517
    cells=[]
    exterior.certify(F(0),exterior.T,F(9,10),trace=cells)
    assert len(cells)==22201
    r,q=np.array(cells[::-1]).T
    f,a,b=pair("Inside the matching sphere","Outside the matching sphere",2.61)
    a.set_xscale("log")
    a.set(xlim=(.6,.002),ylim=(2.48,3.08),yticks=[2.5,2.6,2.7,2.8,2.9,3],
          ylabel="Ball test, upper bound",xlabel=r"Repulsion $\beta$  (expanded near threshold)")
    ticks=np.array([.50,.90,1.05,1.09,1.097661])
    a.set_xticks(1.1-ticks,["0.50","0.90","1.05","1.09",r"$\beta_{\rm end}$"])
    a.xaxis.set_minor_locator(NullLocator())
    a.axhline(3,color=RED,ls=(0,(4,2)),lw=1.1)
    a.stairs(upper,1.1-np.array(edges),baseline=None,color=BLUE,lw=1.4)
    a.text(.53,3.017,"Required for stationarity",fontsize=7.6,color=RED)
    a.annotate("2.93952",xy=(.0054,2.93951),xytext=(.046,2.902),fontsize=8,
         arrowprops=dict(arrowstyle="-",lw=.7,color=INK))
    b.set(xlim=(.9,12),ylim=(-.17,1.18),xlabel=r"Scaled radius $r=ZR$",ylabel=r"Comparison for $v'/v$",
          xticks=[.9,3,6,9,12])
    b.axhline(0,c=GRAY,lw=.55)
    b.fill_between(r,1/r,q,color=BLUE,alpha=.12,lw=0)
    b.plot(r,1/r,c=RED,lw=1.35,ls=(0,(4,2)))
    b.plot(r,q,c=BLUE,lw=1.45)
    b.text(4.2,.31,r"$1/r$",color=RED,fontsize=11)
    b.text(2.15,.055,r"$q(r)$",color=BLUE,fontsize=11)
    b.text(5.0,.85,r"$m'/m\leq q-1/r$",fontsize=11)
    b.text(5.0,.66,"Strict gap",color=BLUE,fontsize=8)
    b.annotate("",xy=(7,.14),xytext=(7,.64),arrowprops=dict(arrowstyle="-",lw=.65,color=BLUE))
    save(f,"margins")

if __name__=="__main__":
    hydride()
    angular()
    margins()
