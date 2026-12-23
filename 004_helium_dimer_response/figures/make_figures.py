"""Render the specified perturbations and archived FCI density contractions.

Requires NumPy, SciPy and Matplotlib; no electronic-structure solver.
The real-space quadrature is illustrative and is not used by certify.py.
"""
import json
import os
from decimal import Decimal
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.special import erf
from scipy.integrate import cumulative_trapezoid
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, SymLogNorm, LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
CM = LinearSegmentedColormap.from_list("signed", [BLUE, "#f8faf9", RED])
plt.rcParams.update({"font.size": 8.6, "font.family": "DejaVu Sans",
    "mathtext.fontset": "stix", "axes.spines.top":False, "axes.spines.right":False,
    "axes.linewidth":.65, "axes.edgecolor":INK, "axes.labelcolor":INK,
    "text.color":INK, "xtick.color":INK, "ytick.color":INK, "xtick.major.size":3,
    "ytick.major.size":3, "xtick.labelsize":8, "ytick.labelsize":8,
    "axes.labelsize":9, "lines.linewidth":1.45, "axes.axisbelow":True,
    "pdf.fonttype":42, "svg.fonttype":"path", "svg.hashsalt":"he2-response",
    "path.simplify":False, "pdf.compression":9})


def save(fig, name):
    for kind in ("pdf","svg","png"):
        meta = {"pdf":{"CreationDate":None,"ModDate":None},
                "svg":{"Date":None},"png":{}}[kind]
        path = HERE / (name + "." + kind)
        fig.savefig(path, dpi=360, metadata=meta)
        if kind == "svg":
            lines = path.read_text(encoding="utf8").splitlines()
            path.write_text("\n".join(line.rstrip() for line in lines)+"\n",
                            encoding="utf8", newline="\n")
    plt.close(fig)


def well(r):
    return np.divide(erf(r), r, out=np.full_like(r, 2/np.sqrt(np.pi)), where=r!=0)


def bias(z, x):
    return well(np.hypot(z+2.8, x))-well(np.hypot(z-2.8, x))


def ao(z, x, y=0.):
    """Real normalized s and Cartesian p AOs in the archive's PySCF order.

    The He aug-cc-pVDZ primitive exponents and contraction are from
    the installed PySCF 2.15.0 basis; the first contraction is normalized.
    For l=1 the normalized primitive is 2 sqrt(a) r_i times the s Gaussian.
    """
    values = []
    for center in (-2.8, 2.8):
        dz = z-center
        radius2 = dz**2+x**2+y**2
        def primitive(exponent):
            return (2*exponent/np.pi)**.75*np.exp(-exponent*radius2)
        exponents = [38.36, 5.77, 1.24]
        coefficients = np.array([.023809, .154891, .469987])
        a = np.array(exponents)
        overlap = (2*np.sqrt(a[:,None]*a[None,:])/(a[:,None]+a[None,:]))**1.5
        coefficients /= np.sqrt(coefficients @ overlap @ coefficients)
        values.append(sum(c*primitive(e) for e,c in zip(exponents,coefficients)))
        values.extend(primitive(e) for e in (.2976,.07255))
        for e in (1.275,.2473):
            radial = 2*np.sqrt(e)*primitive(e)
            values.extend(radial*coord for coord in (x,y,dz))
    return np.stack(values, axis=-1)


def density(orbitals, matrix):
    return np.einsum("...i,ij,...j->...", orbitals,matrix,orbitals,optimize=True)


def panel(ax, letter, title):
    ax.set_title(r"$\bf{" + letter + "}$   " + title, loc="left", fontweight="semibold", pad=7)


def map_panel(ax, Z, X, data, norm, letter, title):
    result = ax.pcolormesh(Z,X,data,cmap=CM,norm=norm,shading="auto",rasterized=True)
    ax.contour(Z,X,data,levels=[0],colors=[INK], linewidths=.55)
    ax.scatter([-2.8,2.8],[0,0],s=21,color="white",edgecolor=INK,linewidth=.8,zorder=4)
    ax.set_aspect("equal")
    ax.set_xlabel("$z/a_0$")
    ax.set_ylabel("$x/a_0$")
    panel(ax,letter,title)
    return result


archive = np.load(ROOT/"he2_56.npz")
dm = archive["dm_fci"]
coarse = np.array([(dm[1+4*j]-dm[2+4*j])/.002 for j in range(3)])
fine = np.array([(dm[3+4*j]-dm[4+4*j])/.001 for j in range(3)])
D = (4*fine-coarse)/3
K = -np.einsum("aij,bji->ab",archive["operators"],D)
A = K[[0,2],:2]
v = K[3,:2]
d = K[3,2]
c = np.linalg.solve((A+A.T)/2,v)
projected = v@c
remaining = d-projected
compensation = -c[0]*D[0]-c[1]*D[1]
combined = D[2]+compensation

z = np.linspace(-7,7,421)
x = np.linspace(-3,3,181)
Z,X = np.meshgrid(z,x)
f, axes = plt.subplots(1,2,figsize=(6.30,2.32))
f.subplots_adjust(left=.078,right=.87,bottom=.21,top=.88,wspace=.25)
B = bias(Z,X)
norm = TwoSlopeNorm(vcenter=0, vmin=-1, vmax=1)
m = map_panel(axes[0],Z,X,B,norm,"a",r"Local bias $b$")
map_panel(axes[1],Z,X,B-c[1]*Z-c[0]*X,norm,"b",r"Compensated potential $w$")
bar = f.colorbar(m,cax=f.add_axes([.90,.23,.025,.59]),ticks=[-1,0,1])
bar.ax.set_title("a.u.",fontsize=7.5,pad=10)
save(f,"potentials")

# Reconstruct the density response in the xz plane and plane-integrated
# profile using the AO response matrices. The x compensation is negligible:
# it drops out of the plane integral by transverse reflection symmetry.
phi = ao(Z,X)
n_b = density(phi,D[2])
n_w = density(phi,combined)
scale = max(np.max(np.abs(n_b)),np.max(np.abs(n_w)))
norm = SymLogNorm(linthresh=.015,vmin=-scale,vmax=scale)
f, axes = plt.subplots(2,2,figsize=(6.30,4.82))
f.subplots_adjust(left=.105,right=.87,bottom=.11,top=.90,wspace=.38,hspace=.65)
m = map_panel(axes[0,0],Z,X,n_b,norm,"a",r"Response to $b$")
map_panel(axes[0,1],Z,X,n_w,norm,"b",r"Response to $w$")
bar = f.colorbar(m,cax=f.add_axes([.90,.61,.022,.27]),ticks=[-.7,-.05,0,.05,.7])
bar.ax.set_yticklabels(["-0.7","-0.05","0","0.05","0.7"])
bar.ax.set_title("a.u.",fontsize=7.5,pad=10)

zz = np.linspace(-14,14,2801)
radial, weights = np.polynomial.legendre.leggauss(88)
radial = 7*(radial+1)
weights = 7*weights*2*np.pi*radial
ZR,R = np.meshgrid(zz,radial,indexing="ij")
orbitals = ao(ZR,R)
line_b = density(orbitals,D[2]) @ weights
line_c = density(orbitals,-c[1]*D[1]) @ weights
line_w = line_b+line_c
assert abs(np.trapezoid(line_w,zz)) < 1e-8
assert abs(-np.trapezoid(zz*line_b,zz)-K[2,2]) < 1e-8
assert abs(-np.trapezoid(zz*line_w,zz)-(K[2,2]-c[1]*K[2,1])) < 1e-8
ax = axes[1,0]
for axis in axes[1]:
    axis.axhline(0,color=INK,lw=.5)
    for position in (-2.8,2.8):
        axis.axvline(position,color=GRAY,ls=":",lw=.8)
    axis.set_xlim(-8,8)
    axis.set_xlabel("$z/a_0$")
    axis.grid(axis="y",color="#d8e0e6",lw=.52)
ax.plot(zz,line_b,color=BLUE,label=r"$b$")
ax.plot(zz,line_c,color=RED,ls="--",label=r"$-c_z z$")
ax.plot(zz,line_w,color=TEAL,label=r"$w$")
ax.set_ylabel(r"$\int\partial_t n\,dx\,dy$ (a.u.)")
ax.set_ylim(-.23,.28)
ax.legend(loc="upper right",frameon=False,ncol=3,fontsize=8,handlelength=1.45,columnspacing=.8)
panel(ax,"c","Plane-integrated density")
ax = axes[1,1]
for line,col,ls in ((line_b,BLUE,"-"),(line_c,RED,"--"),(line_w,TEAL,"-")):
    ax.plot(zz,cumulative_trapezoid(-zz*line,zz,initial=0),color=col,ls=ls)
ax.set_ylabel("Cumulative dipole (a.u.)")
panel(ax,"d","Dipole cancellation")
save(f,"density")

direct = json.loads((ROOT/"direct.json").read_text(encoding="utf8"),parse_float=Decimal)
steps, slopes, curvatures, dipoles = [], [], [], []
for row in direct["steps"]:
    t = row["plus"]["t"]
    q = np.array([(float((p-m)/(2*t))) for p,m in zip(row["plus"]["q"],row["minus"]["q"])])
    e = ((direct["base"]["E"]-row["plus"]["E"])+(direct["base"]["E"]-row["minus"]["E"]))/t**2
    steps.append(float(t)*1e3)
    slopes.append(q[-1])
    curvatures.append(float(e))
    dipoles.append(np.linalg.norm(q[:3]))
f, axes = plt.subplots(1,3,figsize=(6.30,2.42))
f.subplots_adjust(left=.10,right=.985,bottom=.24,top=.82,wspace=.56)
ax = axes[0]
ax.barh([0], [remaining/d*100],color=TEAL,height=.45)
ax.barh([0], [projected/d*100],left=[remaining/d*100],color=RED,height=.45)
ax.text(47,0,f"{remaining/d:.2%}",color="white",ha="center",va="center",weight="bold",fontsize=11)
ax.set_xlim(0,100)
ax.set_ylim(-.65,.53)
ax.set_xticks([0,50,100])
ax.set_xlabel("Share of $K(b,b)$ (%)")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.text(0,-.43,"Residual",color=TEAL,ha="left",va="center",fontsize=8)
ax.text(100,-.43,f"Dipole  {projected/d:.2%}",color=RED,ha="right",va="center",fontsize=8)
panel(ax,"a","Self-response")
ax = axes[1]
ax.axhline(0,color=INK,lw=.5)
ax.plot(steps,(np.array(slopes)-remaining)*1e7,"o-",color=TEAL,label="Density")
ax.plot(steps,(np.array(curvatures)-remaining)*1e7,"s--",color=BLUE,label="Energy")
ax.set_xlabel(r"Step $t$ ($10^{-3}$ a.u.)")
ax.set_xticks([.5,1,2])
ax.set_ylabel(r"$[K_t(w,w)-S]\,10^7$")
ax.legend(frameon=False,fontsize=7.6,loc="upper left",handlelength=1.35)
panel(ax,"b","Direct curvature")
ax = axes[2]
ax.plot(steps,np.array(dipoles)*1e8,"o-",color=TEAL)
ax.set_ylim(0,3.8)
ax.set_xlabel(r"Step $t$ ($10^{-3}$ a.u.)")
ax.set_xticks([.5,1,2])
ax.set_ylabel(r"$\|K_t(\mathbf{r},w)\|_2\,10^8$")
panel(ax,"c","Dipole slope")
for ax in axes[1:]:
    ax.grid(axis="y",color="#d8e0e6",lw=.52)
save(f,"finite_fields")
