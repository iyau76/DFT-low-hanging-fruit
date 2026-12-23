"""Draw the disjoint probes and their coefficient certificate.

The plotted rational enclosures use the lattice sums in certify.py.  The
enclosures, unlike the plotting calculations, can be checked in integer
arithmetic. All coordinates and energies are in the scaled torus units.
"""
from fractions import Fraction as F
from pathlib import Path
import os
import runpy

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
cert = runpy.run_path(str(HERE.parent / "certify.py"))
INK, BLUE, RED, TEAL, GRAY = "#152636", "#1261a0", "#ba461f", "#1b7868", "#51657a"
plt.rcParams.update({
    "font.size": 8.6, "font.family": "DejaVu Sans", "mathtext.fontset": "stix",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": .65, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": INK, "ytick.color": INK,
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "axes.labelsize": 9, "lines.linewidth": 1.5,
    "axes.axisbelow": True, "pdf.fonttype": 42, "svg.fonttype": "path",
    "svg.hashsalt": "disjoint-spin", "path.simplify": False,
    "pdf.compression": 9,
})


def pair(left, right, height=2.55):
    fig, axes = plt.subplots(1, 2, figsize=(6.36, height))
    fig.subplots_adjust(left=.10, right=.98, top=.83, bottom=.19, wspace=.42)
    for idx, (ax, title) in enumerate(zip(axes, (left, right))):
        fig.text(.012+.52*idx, .94, "ab"[idx], fontsize=11, weight="bold", va="center")
        fig.text(.050+.52*idx, .94, title, fontsize=9.25, weight="bold", va="center")
        ax.grid(axis="y", color="#d8e0e6", lw=.52)
    return fig, *axes


def save(fig, name):
    for kind in ("pdf", "svg", "png"):
        metadata = {"pdf": {"CreationDate": None, "ModDate": None},
                    "svg": {"Date": None}, "png": {}}[kind]
        target = HERE / (name + "." + kind)
        fig.savefig(target, dpi=360, metadata=metadata)
        if kind == "svg":
            lines = target.read_text(encoding="utf8").splitlines()
            target.write_text("\n".join(line.rstrip() for line in lines) + "\n",
                              encoding="utf8", newline="\n")
    plt.close(fig)


def probes():
    fig, ax, bx = pair("Two disjoint spin perturbations", "Coulomb redistribution of pairs")
    x = np.linspace(-np.pi/2, 3*np.pi/2, 2501)
    eta = .001
    node, weight = leggauss(64)
    weight *= np.exp(-1/(1-node**2))
    weight /= weight.sum()
    for center, label, color in [(0, r"$f_s$", BLUE), (np.pi, r"$j_s$", RED)]:
        t = (x[:, None]-center-eta*node+np.pi) % (2*np.pi)-np.pi
        values = (np.where(abs(t) <= np.pi/4, np.sin(4*t), 0)*weight).sum(axis=1)
        ax.axvspan((center-np.pi/4-eta)/np.pi, (center+np.pi/4+eta)/np.pi,
                   color=color, alpha=.08, lw=0)
        ax.fill_between(x/np.pi, values, color=color, alpha=.17)
        ax.plot(x/np.pi, np.where(abs(x-center) <= np.pi/4+eta, values, np.nan), color=color)
        ax.text(center/np.pi+.125, 1.08, label, color=color, ha="center", fontsize=10)
    ax.annotate("separation", xy=(.5, .73), ha="center", color=GRAY, fontsize=7.5)
    ax.annotate("", xy=(.255,.51), xytext=(.745,.51),
                arrowprops={"arrowstyle":"<->", "color": GRAY, "lw":.8})
    ax.axhline(0, color=GRAY, lw=.7)
    ax.set(xticks=[-.5,0,.5,1,1.5], xticklabels=[r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$"],
           xlim=(-.5,1.5), ylim=(-1.15,1.26), xlabel=r"Axial coordinate $x_1$",
           ylabel="Magnetization direction")
    # Axial marginal of the first-order pair density, -4 sum cos(k t)/k^4.
    delta = np.linspace(0,2*np.pi,801)
    change = -4*(np.pi**4/90 - np.pi**2*delta**2/12
                 + np.pi*delta**3/12 - delta**4/48)
    bx.axhline(0, color=GRAY, lw=.7)
    bx.fill_between(delta/np.pi, 0, change, where=change<0, color=BLUE, alpha=.17)
    bx.fill_between(delta/np.pi, 0, change, where=change>0, color=RED, alpha=.17)
    bx.plot(delta/np.pi, change, color=INK)
    bx.text(1, 2.35, "enhanced", color=RED, ha="center", fontsize=8)
    bx.text(.21,-.55,"depleted", color=BLUE, ha="center", fontsize=7)
    bx.set(xticks=[0,.5,1,1.5,2], xticklabels=["0",r"$\pi/2$",r"$\pi$",r"$3\pi/2$",r"$2\pi$"],
           xlim=(0,2), ylim=(-4.8,4.4), xlabel=r"Pair separation $\delta=x_1-y_1$",
           ylabel=r"$\partial_\lambda P(\delta)|_{\lambda=0}$")
    save(fig, "probes")


def weighted_bounds():
    low, high = [], []
    qmax, cutoff = 24, 32
    for q in range(1, qmax+1):
        if q % 4 == 0 and q != 4:
            low.append(0.0)
            high.append(0.0)
            continue
        if q == 4:
            weight = (F(1, 32), F(1, 32))
        else:
            sin_squared = F(1, 2) if q % 2 else F(1)
            numerator = 32*sin_squared
            denominator = (16-q*q)**2
            weight = (numerator/denominator/cert["PI_HI"]**2,
                      numerator/denominator/cert["PI_LO"]**2)
        if q % 2:
            weight = (-weight[1], -weight[0])
        bounds = cert["signed_multiply"](cert["kernel_bounds"](q, cutoff), weight)
        low.append(float(bounds[0]))
        high.append(float(bounds[1]))
    return np.array(low), np.array(high)


def bounds():
    fig, ax, bx = pair("Cancellation between axial modes", "Certified finite-coupling margin", 2.7)
    lo, hi = weighted_bounds()
    q = np.arange(1,len(lo)+1)
    mid = (lo+hi)/2
    ax.axhline(0,color=GRAY,lw=.7)
    ax.bar(q, mid, width=.70, color=np.where(mid>=0,TEAL,RED), linewidth=0)
    ax.errorbar(q,mid,yerr=[mid-lo,hi-mid],fmt="none",ecolor=INK,lw=.7,capsize=1.4)
    ax.set(xticks=[1,4,8,12,16,20,24], xlim=(.25,24.75),
           xlabel=r"Axial mode $k$", ylabel=r"$2(-1)^k |f_k|^2 K_2(ke_1)$")
    ax.text(.97,.96,"Lattice-certified\nmode intervals",transform=ax.transAxes,ha="right",va="top",fontsize=8,color=GRAY)
    lam = np.linspace(0, 1e-9, 501)
    tail = float(F(1024,3*24**3)/cert["PI_LO"]**2/(1-F(16,25**2))**2)
    c_lo = lo.sum()-tail-64e-6
    c_hi = hi.sum()+tail+64e-6
    rem = 9e6*lam/(8*(1-1000*lam))
    bx.fill_between(lam/1e-9,c_lo-rem,c_hi+rem,color=TEAL,alpha=.18,label="Enclosure")
    bx.plot(lam/1e-9,c_lo-rem,color=TEAL,lw=1.1)
    bx.plot(lam/1e-9,c_hi+rem,color=TEAL,lw=1.1)
    bx.axhline(.018,color=RED,ls="--",lw=1.2)
    bx.annotate(r"$0.018$",xy=(.97,.018),xytext=(.97,.0178),color=RED,ha="right",va="top")
    bx.axhline(lo.sum(),color=GRAY,ls=":",lw=.8)
    bx.text(.06,.0231,"finite-mode sum",color=GRAY,fontsize=8)
    bx.text(.06,.02455,"all modes + remainder",color=TEAL,fontsize=8)
    bx.set(xlim=(0,1),ylim=(.0171,.0271),xlabel=r"Coupling $\lambda/10^{-9}$",
           ylabel=r"$c_\lambda/\lambda^2$",yticks=[.018,.020,.022,.024,.026])
    save(fig, "certificate")


if __name__ == "__main__":
    probes()
    bounds()
