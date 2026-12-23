"""Generate all five paper figures from the integer trials and certificate tables.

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
from matplotlib.patches import Wedge, FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
SRC = HERE.parent
sys.path.insert(0, str(SRC))
from kernels import exterior
DATA = SRC/"kernels"/"inner_density"
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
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

def load_trial(name):
    rec=json.loads((DATA/f"trials/{name}.json").read_text())
    n=rec["N"]
    A,C=float(F(str(rec["A"]))),float(F(str(rec["C"])))
    P=np.zeros((n+1,)*3)
    values=iter(rec["coeff"])
    for degree in range(n+1):
        for i in range(degree+1):
            for j in range(min(i,degree-i)+1):
                P[i,j,degree-i-j]=P[j,i,degree-i-j]=float(next(values))
    assert next(values,None) is None
    P/=P[0,0,0]
    return n,A,C,P

def density(r,order,trial="h0",with_slope=False):
    # At fixed r use a=rt, c=r(1-t), y=A*b. After angular integration
    # m^2=A*C/mass * integral s*d*exp(-Aa-Cc)P^2 exp(-y) dy dt.
    n,A,C,P=load_trial(trial)
    if trial=="h0":
        assert (A,C,n)==(2.0,4.0,34)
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
    y,wy=roots_laguerre(n+4)
    b=y/A
    a=r[:,None]*t
    c=r[:,None]-a
    L=lagvander(A*a,n).reshape(-1,n+1)
    M=lagvander(C*c,n).reshape(-1,n+1)
    Lb=lagvander(y,n)
    def contract(La_mat,Mc_mat):
        coeff=np.einsum("ij,ijh->ih",Mc_mat,(La_mat@P.transpose(0,2,1).reshape(n+1,-1)).reshape(-1,n+1,n+1))
        return (coeff@Lb.T).reshape(len(r),len(t),len(y))
    val=contract(L,M)
    sd=(c[...,None]+b)*(a[...,None]+b)
    exp_ac=np.exp(-A*a-C*c)
    m2=A*C/mass*((exp_ac*((sd*val**2)@wy))@wt)
    if not with_slope:
        return m2
    Dmat=np.zeros((n+1,n+1))
    for k in range(1,n+1):
        Dmat[k,:k]=-1.0
    val_a=contract(L@Dmat.T,M)
    val_c=contract(L,M@Dmat.T)
    t3=t[None,:,None]
    dval=(-0.5*(A*t3+C*(1-t3))*val+A*t3*val_a+C*(1-t3)*val_c)
    dsd=(1-t3)*(a[...,None]+b)+t3*(c[...,None]+b)
    dm2=A*C/mass*((exp_ac*(((dsd*val**2+2*sd*val*dval)@wy)))@wt)
    return m2,dm2/(2*m2)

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

def slopes():
    r=np.linspace(0,8,321)
    _,s_he=density(r,56,"i0",True)
    _,s_h=density(r,56,"h0",True)
    _,s_cr=density(r,56,"o1",True)
    assert abs(s_he[0]+1)<1e-4 and abs(s_h[0]+1)<1e-4 and abs(s_cr[0]+1)<1e-4
    f,a,b=pair("Logarithmic slope across couplings",r"Proof regimes in the $(r,\beta)$ plane",2.50)
    f.subplots_adjust(left=.108,right=.978,top=.817,bottom=.209,wspace=.35)
    a.axhspan(0,.16,color=RED,alpha=.10,lw=0)
    a.axhspan(-1.16,-1,color=GRAY,alpha=.11,lw=0)
    a.axhline(0,color=RED,ls=(0,(4,2)),lw=1.05)
    a.axhline(-1,color=GRAY,ls=(0,(4,2)),lw=1.05)
    a.plot(r,s_he,color=TEAL,lw=1.55)
    a.plot(r,s_h,color=BLUE,lw=1.55)
    a.plot(r,s_cr,color=RED,lw=1.55)
    a.plot(0,-1,"o",ms=4.3,mec=INK,mfc="white",mew=1.05,zorder=5)
    a.set(xlim=(0,8),ylim=(-1.14,.14),xticks=[0,2,4,6,8],yticks=[-1,-.75,-.5,-.25,0],
          xlabel=r"Scaled radius $r=ZR$")
    a.set_ylabel(r"$n'(R)\,/\,[2Zn(R)]$",labelpad=3)
    a.text(4.85,-.83,r"$\mathrm{He}$ ($\beta=0.5$)",color=TEAL,fontsize=7.9)
    a.text(4.85,-.54,r"$\mathrm{H}^{-}$ ($\beta=1$)",color=BLUE,fontsize=7.9)
    a.text(3.45,-.18,r"Near threshold ($\beta\approx\beta_c$)",color=RED,fontsize=7.9)
    a.text(4.45,-1.098,r"Bare $1s^2$ floor ($-1$)",color=GRAY,fontsize=7.5)
    a.text(.30,.042,"Rising density forbidden (> 0)",color=RED,fontsize=7.5)
    a.annotate("Nuclear cusp",xy=(.12,-.99),xytext=(1.35,-.94),fontsize=7.6,
               arrowprops=dict(arrowstyle="-",lw=.65,color=INK))

    b.grid(False)
    bc=1.097661
    rmax=2.7
    b.add_patch(Rectangle((0,0),.4,.5,facecolor=TEAL,alpha=.18,edgecolor="none"))
    b.add_patch(Rectangle((.4,0),rmax-.4,.5,facecolor=TEAL,alpha=.08,edgecolor="none"))
    b.add_patch(Rectangle((0,.5),.9,bc-.5,facecolor=BLUE,alpha=.18,edgecolor="none"))
    b.add_patch(Rectangle((.9,.5),rmax-.9,bc-.5,facecolor=BLUE,alpha=.08,edgecolor="none"))
    b.add_patch(Rectangle((0,bc),rmax,1.22-bc,facecolor="#e9ecef",edgecolor="none"))
    b.axhline(.5,color=TEAL,ls=(0,(3,2)),lw=.9)
    b.axhline(1.0,color=GRAY,ls=":",lw=.85)
    b.axhline(bc,color=RED,lw=1.15)
    b.plot([.4,.4],[0,.5],color=TEAL,lw=1.35)
    b.plot([.9,.9],[.5,bc],color=BLUE,lw=1.35)
    b.set(xlim=(0,rmax),ylim=(0,1.22),xticks=[0,.4,.9,1.8,2.5],
          xticklabels=["0","0.4","0.9","1.8",r"$2.5\rightarrow$"],
          yticks=[0,.5,1.0,bc],yticklabels=["0","0.5","1.0",r"$\beta_c$"],
          xlabel=r"Scaled radius $r=ZR$")
    b.set_ylabel(r"Repulsion $\beta=\lambda/Z$",labelpad=3)
    b.text(.45,.79,"Core ball\nflux test\n(23 panels)",color=BLUE,fontsize=7.3,ha="center",va="center",weight="bold")
    b.text(1.80,.79,"Uniform exterior\nRiccati barrier\n(22,200 cells)",color=BLUE,fontsize=7.4,ha="center",va="center")
    b.text(.20,.25,"Core",color=TEAL,fontsize=7.1,ha="center",va="center",weight="bold")
    b.text(1.55,.25,"Analytic hydrogenic proof\n(rational Riccati barrier)",
           color=TEAL,fontsize=7.4,ha="center",va="center")
    b.text(1.35,1.15,"Unbound continuum",color=GRAY,fontsize=7.4,ha="center",va="center")
    b.text(rmax-.05,.525,"He",color=TEAL,fontsize=7.5,ha="right")
    b.text(rmax-.05,1.015,r"$\mathrm{H}^{-}$",color=GRAY,fontsize=7.5,ha="right")
    save(f,"slopes")

def reflection():
    f,a,b=pair("Reversed-path Feynman–Kac ladder","Hemisphere reflection on the sphere",2.42)
    a.set_position([.02,.08,.455,.76])
    a.axis("off")
    a.set(xlim=(-.38,3.62),ylim=(-.42,1.62))
    xs=np.array([0.0,1.05,2.10,3.15])
    y_top,y_bot=1.18,0.18
    for k in range(3):
        a.annotate("",xy=(xs[k+1]-.13,y_top),xytext=(xs[k]+.13,y_top),
                   arrowprops=dict(arrowstyle="-|>",color=BLUE,lw=1.35,mutation_scale=9))
        a.annotate("",xy=(xs[k+1]-.13,y_bot),xytext=(xs[k]+.13,y_bot),
                   arrowprops=dict(arrowstyle="-|>",color=BLUE,lw=1.35,mutation_scale=9))
    for k in range(4):
        a.plot([xs[k],xs[k]],[y_bot+.12,y_top-.12],color=TEAL,lw=1.3,ls=(0,(3,1.8)))
    a.add_patch(FancyBboxPatch((-.26,.50),.52,.36,boxstyle="round,pad=0.04",
                               facecolor="white",edgecolor=RED,lw=1.0,zorder=4))
    a.text(0.0,.68,r"$L(u_0)$",color=RED,fontsize=8.1,ha="center",va="center",zorder=5)
    for k,x in enumerate(xs):
        a.scatter([x],[y_top],s=46,facecolor=BLUE,edgecolor="white",lw=.8,zorder=5)
        a.scatter([x],[y_bot],s=46,facecolor=INK,edgecolor="white",lw=.8,zorder=5)
        a.text(x,y_top+.21,rf"$\hat{{x}}_{k}$",fontsize=8.6,ha="center",color=BLUE)
        a.text(x,y_bot-.25,rf"$-\hat{{y}}_{k}$",fontsize=8.6,ha="center",color=INK)
    a.text(1.575,y_top+.07,r"$K_J$ (kinetic)",color=BLUE,fontsize=7.7,ha="center")
    a.text(2.16,.68,r"$W_{r_k,s_k}$",color=TEAL,fontsize=8.0,ha="left",va="center",
           bbox=dict(boxstyle="round,pad=0.10",fc="white",ec="none",alpha=.88))
    a.text(1.575,-.39,"Every edge increases with its dot product",color=INK,fontsize=7.8,ha="center",style="italic")

    b.set_position([.515,.05,.465,.80])
    b.set_aspect("equal")
    b.axis("off")
    b.set(xlim=(-1.42,1.38),ylim=(-1.22,1.22))
    R=0.95
    b.add_patch(Wedge((0,0),R,0,180,facecolor=BLUE,alpha=.11,lw=0))
    b.add_patch(Wedge((0,0),R,180,360,facecolor=RED,alpha=.09,lw=0))
    ang=np.linspace(0,2*np.pi,300)
    b.plot(R*np.cos(ang),R*np.sin(ang),color=INK,lw=1.0)
    b.plot([-1.14,1.14],[0,0],color=INK,lw=1.1,ls=(0,(4,2)))
    b.text(-.43,.20,r"$H_+$ ($\eta=+1$)",color=BLUE,fontsize=7.8,ha="center",weight="bold")
    b.text(-.43,-.26,r"$H_-$ ($\eta=-1$)",color=RED,fontsize=7.8,ha="center",weight="bold")
    def pt(deg):
        rad=np.deg2rad(deg)
        return R*np.array([np.cos(rad),np.sin(rad)])
    pw,pnp,pn,pq,prq=pt(126),pt(38),pt(-38),pt(80),pt(-80)
    b.plot([pn[0],pnp[0]],[pn[1],pnp[1]],color=RED,lw=.9,ls=":")
    b.annotate("",xy=pnp,xytext=pn,arrowprops=dict(arrowstyle="-|>",color=RED,lw=1.05,mutation_scale=8))
    b.plot([prq[0],pq[0]],[prq[1],pq[1]],color=GRAY,lw=.85,ls=":")
    b.scatter(*pw,s=38,facecolor=BLUE,edgecolor="white",lw=.7,zorder=5)
    b.scatter(*pnp,s=38,facecolor=BLUE,edgecolor="white",lw=.7,zorder=5)
    b.scatter(*pn,s=38,facecolor="white",edgecolor=RED,lw=1.2,zorder=5)
    b.scatter(*pq,s=26,facecolor=GRAY,edgecolor="white",lw=.6,zorder=5)
    b.scatter(*prq,s=26,facecolor="white",edgecolor=GRAY,lw=1.0,zorder=5)
    b.text(pw[0]-.15,pw[1]+.11,r"$\omega$",fontsize=9.5,color=BLUE,ha="center")
    b.text(pnp[0]+.17,pnp[1]+.08,r"$\nu'$",fontsize=9.5,color=BLUE,ha="center")
    b.text(pn[0]+.17,pn[1]-.13,r"$\nu$",fontsize=9.5,color=RED,ha="center")
    b.text(pq[0]+.16,pq[1]+.11,r"$q_i$",fontsize=8.5,color=GRAY,ha="center")
    b.text(prq[0]+.24,prq[1]-.14,r"$R_H q_i$",fontsize=8.5,color=GRAY,ha="center")
    b.text(1.16,-.14,r"$H$",fontsize=8.8,color=INK,ha="right")
    save(f,"reflection")

if __name__=="__main__":
    hydride()
    slopes()
    reflection()
    angular()
    margins()
