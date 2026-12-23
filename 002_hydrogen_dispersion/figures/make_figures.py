"""Regenerate the mechanism diagrams and certificate plots (no input files).

Run from any directory with Python, Matplotlib, NumPy and python-flint.
The underlying enclosures are recomputed by dipole.py and finite.py.
"""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
plt.rcParams.update({"font.size":8.6, "font.family":"DejaVu Sans",
    "mathtext.fontset":"stix", "axes.spines.top":False, "axes.spines.right":False,
    "axes.linewidth":.65, "axes.edgecolor":INK, "axes.labelcolor":INK,
    "text.color":INK, "xtick.color":INK, "ytick.color":INK,
    "xtick.major.size":3, "ytick.major.size":3, "axes.labelsize":9,
    "xtick.labelsize":8, "ytick.labelsize":8, "lines.linewidth":1.55,
    "axes.axisbelow":True, "pdf.fonttype":42, "svg.fonttype":"path",
    "svg.hashsalt":"hydrogen-dispersion", "path.simplify":False, "pdf.compression":9})


def pair(titles, height=2.35):
    fig, axes = plt.subplots(1, 2, figsize=(6.36, height))
    fig.subplots_adjust(left=.095, right=.983, top=.80, bottom=.21, wspace=.35)
    for j, (ax, title) in enumerate(zip(axes, titles)):
        fig.text(.015+.505*j,.925,"ab"[j],fontsize=11,weight="bold",va="center")
        fig.text(.055+.505*j,.925,title,fontsize=9.25,weight="bold",va="center")
        ax.grid(axis="y",color="#d8e0e6",lw=.52)
    return fig, *axes


def save(fig, name):
    metadata = {"pdf":{"CreationDate":None,"ModDate":None},
                "svg":{"Date":None}, "png":{}}
    for suffix in metadata:
        path = HERE / f"{name}.{suffix}"
        fig.savefig(path, dpi=360, metadata=metadata[suffix])
        if suffix == "svg":
            lines = path.read_text(encoding="utf8").splitlines()
            path.write_text("\n".join(line.rstrip() for line in lines)+"\n",
                            encoding="utf8", newline="\n")
    plt.close(fig)


def dipolar_mechanism():
    fig, a, b = pair(("Static coupling of two spherical clouds", "Kinetic cost of dipole correlation"), 2.52)
    a.set_position([.02,.06,.46,.76])
    a.set_aspect("equal")
    a.set_xlim(-2.0,8.3)
    a.set_ylim(-2.6,2.4)
    a.axis("off")
    R = 6.3
    for center, col in ((0,BLUE),(R,TEAL)):
        for rad in np.linspace(1.85,.22,11):
            a.add_patch(Circle((center,0),rad,fc=col,ec="none",alpha=.042+.028*(1-rad/1.85)))
        a.plot(center,0,'o',color=INK,ms=4.8,zorder=4)
    a.plot([0,R],[0,0],color=GRAY,lw=.9,ls=(0,(3,3)))
    a.text(1.42,-.46,r"$R$",ha="center",color=GRAY)
    p, q = (0,1.43), (R,-1.43)
    for center, end, col, label in (((0,0),p,BLUE,r"$x_\perp$"),((R,0),q,TEAL,r"$-x_\perp$")):
        a.annotate("",xy=end,xytext=center,arrowprops=dict(arrowstyle="-|>",color=col,lw=1.5))
        a.scatter(*end,s=37,color=col,edgecolor="white",linewidth=.75,zorder=5)
        sign = 1 if end[1]>0 else -1
        a.text(end[0]+.28,end[1]+sign*.25,label,color=col,fontsize=11)
    a.plot([p[0],q[0]],[p[1],q[1]],color=RED,lw=1.4)
    a.text(R/2,.66,r"$\sqrt{R^2+4|x_\perp|^2}$",rotation=-24.4,color=RED,ha="center",fontsize=10)
    a.text(0,-2.15,"Nucleus A",fontsize=8,ha="center")
    a.text(R,-2.15,"Nucleus B",fontsize=8,ha="center")
    a.text(R/2,-2.54,"The longitudinal coordinates coincide.",fontsize=7.8,ha="center",color=GRAY)

    t=np.linspace(0,1.7,300)
    b.axhline(0,lw=.65,color=GRAY)
    b.plot(t,t*t,color=TEAL,label="Kinetic")
    b.plot(t,-2*t,color=RED,label="Coulomb")
    b.plot(t,t*t-2*t,color=BLUE,lw=1.8,label="Total")
    b.scatter([1],[-1],s=28,color=BLUE,edgecolor="white",lw=.6,zorder=5)
    b.axvline(1,ymin=.37,ymax=.51,c=GRAY,ls=(0,(2,2)),lw=.7)
    b.annotate(r"Minimum",xy=(1,-1),xytext=(1.33,.38),fontsize=8,ha="center",
               arrowprops=dict(arrowstyle="-",color=BLUE,lw=.75),color=BLUE)
    b.set(xlim=(0,1.7),ylim=(-3.5,3.1),xlabel=r"Response amplitude $t$",
          ylabel=r"Energy shift $R^6\Delta E/C_6$",xticks=[0,.5,1,1.5],yticks=[-3,-2,-1,0,1,2,3])
    b.legend(loc="upper left",frameon=False,fontsize=8,borderpad=.28,handlelength=1.9)
    save(fig,"dipole_mechanism")


def charge_sectors():
    fig, a, b = pair(("Hydrogen cores and overlapping tails", "Energy penalty for core counts"),2.52)
    R,L=24,11.76
    z=np.linspace(-4,28,801)
    d1=np.exp(-2*np.abs(z))/np.pi
    d2=np.exp(-2*np.abs(z-R))/np.pi
    a.axvspan(-L,L,fc=BLUE,alpha=.075,lw=0)
    a.axvspan(R-L,R+L,fc=TEAL,alpha=.075,lw=0)
    a.axvline(L,c=BLUE,ls=(0,(3,2)),lw=.8)
    a.axvline(R-L,c=TEAL,ls=(0,(3,2)),lw=.8)
    a.plot(z,np.log10(d1+d2),color=INK,lw=1.6,label=r"$n_R$")
    a.plot(z,np.log10(d1),color=BLUE,lw=.9,ls=(0,(4,2)),label=r"$\rho_A$")
    a.plot(z,np.log10(d2),color=TEAL,lw=.9,ls=(0,(4,2)),label=r"$\rho_B$")
    a.set(xlim=(-4,28),ylim=(-25,1),xticks=[0,6,12,18,24],yticks=[-24,-18,-12,-6,0],
          xlabel=r"Position along internuclear axis $z/a_0$",ylabel=r"$\log_{10}[n\,a_0^3]$")
    a.legend(loc="lower center",frameon=False,ncol=3,fontsize=7.1,handlelength=1.8,columnspacing=.9)
    a.text(3,-1.5,"Core A",color=BLUE,fontsize=8)
    a.text(16,-1.5,"Core B",color=TEAL,fontsize=8)
    a.annotate("Both tails",xy=(12,-10.62),xytext=(6.2,-15.8),ha="center",fontsize=8,
               arrowprops=dict(arrowstyle="-",lw=.7,color=GRAY),
               bbox=dict(boxstyle="round,pad=0.12",fc="#f4f7f9",ec="none"))
    gap=.375
    eta=(2/(R-L)-1/R-1/(R+2*L))/gap
    var=3/(R*(R-L))**2
    slack=1/(4*L)-1/(2*R)-2*var/(gap*(1-eta))
    counts=np.array([[1,1],[2,0],[0,2],[1,0],[0,1],[0,0]])
    delta=counts-1
    squared=np.sum(delta**2,axis=1)
    total=np.sum(delta,axis=1)
    base=1000*(squared*(1/(4*L)-1/(2*R))+total**2/(2*R))
    conservative=1000*(slack*squared+total**2/(2*R))
    x=np.arange(len(counts))
    b.bar(x,base,color="#d7e2ea",width=.72,label="Coulomb penalty")
    b.bar(x,conservative,color=BLUE,width=.46,label="Net of field loss")
    b.set_yscale("symlog",linthresh=.025)
    b.set(ylim=(0,145),yticks=[0,.1,1,10,100],xticks=x,
          xticklabels=[f"{i},{j}" for i,j in counts],xlabel=r"Core counts $(k_A,k_B)$",ylabel="Penalty (mHartree)")
    b.set_yticklabels(["0","0.1","1","10","100"])
    b.legend(loc="upper left",frameon=False,fontsize=7.1,handlelength=1.2)
    b.text(0,.065,r"Neutral",color=BLUE,fontsize=7.6,ha="center")
    save(fig,"charge_sectors")


def certificates():
    from flint import arb
    from dipole import enclosure
    from finite import upper_gain, lower_gain
    fig,a,b=pair(("Finite-distance gain bounds", "Full-space response enclosure"),2.52)
    R=np.array([24,32,64])
    published_low=["4.65681","6.44635","6.49828"]
    published_high=["9.61123","7.23956","6.65351"]
    for d,low,high in zip(R,published_low,published_high):
        dist=arb(int(d))
        cutoff=arb("0.49")*dist if d<64 else 5*dist.log()
        assert arb(low)<lower_gain(dist)<upper_gain(dist,cutoff)<arb(high)
    certified_low=np.array(published_low,dtype=float)
    certified_high=np.array(published_high,dtype=float)
    a.vlines(R,certified_low,certified_high,color=BLUE,lw=2.5)
    for ends,mark in ((certified_low,"_"),(certified_high,"_")):
        a.plot(R,ends,mark,color=BLUE,ms=8,mew=1.6)
    a.axhline(6.499026705405839,color=RED,ls=(0,(4,2)),lw=1.2)
    a.text(41,6.70,r"$C_6=6.499\ldots$",color=RED,fontsize=8.2)
    a.set(xlim=(18,70),ylim=(4.2,10.1),xticks=R,yticks=[5,6,7,8,9,10],
          xlabel=r"Internuclear separation $R/a_0$",ylabel=r"$G(R)$ (atomic units)")
    a.annotate("Certified interval",xy=(24,8.5),xytext=(34,9.0),fontsize=8,
               arrowprops=dict(arrowstyle="-",lw=.75,color=BLUE),color=BLUE)
    orders=np.array([1,2,4,6,8,12])
    widths=[]
    for order in orders:
        l,h,_=enclosure(int(order))
        widths.append(float(h-l))
    b.plot(orders,widths,"o-",color=BLUE,ms=4.1,mec="white",mew=.5)
    b.set(yscale="log",ylim=(4e-11,4),xlim=(.2,12.8),xticks=orders,yticks=[1,1e-2,1e-4,1e-6,1e-8,1e-10],
          xlabel="Radial polynomial order",ylabel=r"Exact enclosure width for $C_6$")
    b.annotate(r"$2.31\times10^{-10}$",xy=(12,widths[-1]),xytext=(7.5,1.7e-10),fontsize=8.1,
               arrowprops=dict(arrowstyle="-",lw=.75,color=BLUE),color=BLUE,ha="right")
    save(fig,"certificates")


if __name__=="__main__":
    dipolar_mechanism()
    charge_sectors()
    certificates()
