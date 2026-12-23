"""Draw analytic bounds and a degree-20 correlated helium illustration.

The trial coefficients are from 001, kernels/inner_density/trials/i0.json.
They are included locally; no external file or exact density error bound is
used in these floating-point illustrations.
"""
from pathlib import Path
import json
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from numpy.polynomial.laguerre import lagvander
from scipy.special import roots_legendre, roots_laguerre
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

HERE = Path(__file__).resolve().parent
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
plt.rcParams.update({
    "font.size": 8.6, "font.family": "DejaVu Sans", "mathtext.fontset": "stix",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 3,
    "ytick.major.size": 3, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.labelsize": 9, "lines.linewidth": 1.55, "axes.axisbelow": True,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "exponential-mixtures",
    "path.simplify": False, "pdf.compression": 9
})


def pair(left, right, height=2.55):
    fig, axes = plt.subplots(1, 2, figsize=(6.36, height))
    fig.subplots_adjust(left=.11, right=.974, top=.82, bottom=.22, wspace=.35)
    for j, (ax, title) in enumerate(zip(axes, (left, right))):
        fig.text(.015 + .505*j, .94, "ab"[j], fontsize=11, weight="bold", va="center")
        fig.text(.055 + .505*j, .94, title, fontsize=9.25, weight="bold", va="center")
        ax.grid(axis="y", color="#d8e0e6", lw=.52)
    return fig, *axes


def save(fig, name):
    for suffix in ("pdf", "svg", "png"):
        meta = {"pdf": {"CreationDate": None, "ModDate": None},
                "svg": {"Date": None}, "png": {}}[suffix]
        path = HERE / f"{name}.{suffix}"
        fig.savefig(path, dpi=360, metadata=meta)
        if suffix == "svg":
            path.write_text("\n".join(line.rstrip() for line in
                                      path.read_text(encoding="utf8").splitlines())+"\n",
                            encoding="utf8", newline="\n")
    plt.close(fig)


def load_trial():
    trial = json.loads((HERE/"helium_trial.json").read_text())
    degree = trial["N"]
    assert (trial["beta"], trial["A"], trial["C"], degree) == ("1/2", "2", "4", 20)
    coeff = np.zeros((degree+1,)*3)
    values = iter(trial["coeff"])
    for k in range(degree+1):
        for i in range(k+1):
            for j in range(min(i, k-i)+1):
                coeff[i, j, k-i-j] = coeff[j, i, k-i-j] = next(values)
    assert next(values, None) is None
    return degree, coeff/coeff[0, 0, 0]


DEGREE, COEFF = load_trial()


def raw_density(radii, order=72):
    """Unnormalized angular marginal in the scaled coordinates of the paper."""
    z, wt = roots_legendre(order)
    t, wt = (z+1)/2, wt/2
    y, wy = roots_laguerre(DEGREE+4)
    b = y/2
    lb = lagvander(y, DEGREE)
    r = np.asarray(radii, dtype=float)[:, None]
    a, c = r*t, r*(1-t)
    la = lagvander(2*a, DEGREE).reshape(-1, DEGREE+1)
    lc = lagvander(4*c, DEGREE).reshape(-1, DEGREE+1)
    contraction = (la @ COEFF.transpose(0, 2, 1).reshape(DEGREE+1, -1))
    contraction = np.einsum("ij,ijh->ih", lc, contraction.reshape(-1, DEGREE+1, DEGREE+1))
    val = (contraction @ lb.T).reshape(len(r), len(t), len(y))
    sd = (c[..., None]+b)*(a[..., None]+b)
    return (np.exp(-2*a-4*c)*((sd*val**2)@wy))@wt


def density(radii, order=72):
    return raw_density(radii, order)/raw_density([0], order)[0]


def differences(h, b, order=72):
    h = np.asarray(h)
    a, c = np.exp(-b*h), np.exp(-2*h)
    f1, f2, f3 = (density(k*h, order=order) for k in (1, 2, 3))
    return a*c*c - (2*a*c+c*c)*f1 + (a+2*c)*f2 - f3


def rate_gap():
    fig, ax, bx = pair("Rigorous range of tail rates", "Moment condition across rates")
    Z = np.linspace(1.15, 6, 701)
    beta_trial = 2*np.sqrt(np.maximum(0, (Z-5/16)**2/2-Z**2/4))/Z
    ax.axhline(.5, color=RED, ls=(0, (4, 2)), lw=1.1)
    ax.axvline(1.5, color=GRAY, ls=":", lw=1.0)
    ax.plot(Z, beta_trial, color=BLUE)
    ax.fill_between(Z, .5, beta_trial, where=(Z >= 1.5), color=BLUE, alpha=.13, lw=0)
    ax.text(3.0, .54, "Admissible choices of $b/Z$", color=BLUE, fontsize=8)
    ax.text(3.05, .425, r"Required $b/Z>1/2$", color=RED, fontsize=8)
    ax.text(1.61, .83, r"$Z\geq 3/2$", fontsize=8, color=GRAY)
    ax.set(xlim=(1.15, 6), ylim=(.29, .96), xticks=[1.5, 2, 3, 4, 5, 6],
           xlabel=r"Nuclear charge $Z$", ylabel=r"Rate bound divided by $Z$")

    t = np.linspace(0, 1.65, 501)
    p = (t-.5)*(t-1)**2
    bx.axvspan(0, .5, color=RED, alpha=.10, lw=0)
    bx.axvspan(.5, .575, color=GRAY, alpha=.10, lw=0)
    bx.axvline(.575, color=BLUE, ls=(0, (4, 2)), lw=1.0)
    bx.fill_between(t, p, 0, where=p<0, color=RED, alpha=.19, lw=0)
    bx.fill_between(t, p, 0, where=p>0, color=TEAL, alpha=.12, lw=0)
    bx.axhline(0, c=INK, lw=.7)
    bx.plot(t, p, c=INK)
    bx.text(.04, .40, "Excluded\nslow rates", color=RED, fontsize=8, va="top")
    bx.text(.74, .35, r"Support: $t>b$", color=BLUE, fontsize=8)
    bx.annotate("", xy=(1.43, .29), xytext=(.59, .29),
                arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=.8))
    bx.annotate(r"$t=Z$", xy=(1, 0), xytext=(1.02, -.16),
                arrowprops=dict(arrowstyle="-", lw=.65, color=GRAY), fontsize=8)
    bx.set(xlim=(0, 1.65), ylim=(-.53, .53), xticks=[0, .5, 1, 1.5],
           xlabel=r"Decay rate $t/Z$", ylabel=r"$(t/Z-1/2)(t/Z-1)^2$")
    save(fig, "rate_gap")


def five_radii():
    b = 1.15
    h = np.geomspace(.003, .45, 120)
    d = differences(h, b)
    alternate = differences(h, b, order=90)
    assert np.max(abs(d-alternate)) < 5e-13
    R = np.linspace(4, 36, 161)
    far = density(R)
    assert np.allclose(far, density(R, 90), rtol=3e-9, atol=0)
    step = .037
    delta = differences([step], b)[0]
    old_threshold = -delta/(-np.expm1(-b*step))
    threshold = old_threshold/(-np.expm1(-2*step))**2
    print("Trial D_h, required weighted tail, at h =", step, delta, threshold)

    fig, ax, bx = pair("Cancellation in the core", "Remote density requirement")
    ax.set_xscale("log")
    ax.axhline(0, c=INK, lw=.75)
    ax.fill_between(h, d/h**3, 0, where=d<0, color=BLUE, alpha=.16, lw=0)
    ax.plot(h, d/h**3, color=BLUE)
    ax.scatter(step, delta/step**3, s=24, color=BLUE, ec="white", lw=.7, zorder=4)
    ax.annotate(r"$h=0.037$", xy=(step, delta/step**3), xytext=(.009, .006),
                arrowprops=dict(arrowstyle="-", color=GRAY, lw=.7), fontsize=8)
    ax.text(.0039, -.045, r"$D_h<0$", color=BLUE, fontsize=8.5)
    ax.set(xlim=(.003, .45), ylim=(-.052, .035),
           xticks=[.003, .01, .03, .1, .3],
           xticklabels=["0.003", "0.01", "0.03", "0.1", "0.3"],
           xlabel=r"Near-core spacing $h$  (units $a_0/2$)",
           ylabel=r"$D_h(f)/h^3$")
    ax.xaxis.set_minor_locator(NullLocator())

    weighted = np.exp(b*R)*far
    bx.set_yscale("log")
    bx.axhspan(1e-6, threshold, color=BLUE, alpha=.13, lw=0)
    bx.axhline(threshold, color=BLUE, ls=(0, (4, 2)), lw=1.1)
    bx.axhline(old_threshold, color=GRAY, ls=":", lw=.9)
    bx.plot(R, weighted, color=GRAY)
    bx.annotate("Trial tail\nturns upward", xy=(31, np.interp(31, R, weighted)),
                xytext=(18, .33), arrowprops=dict(arrowstyle="-", lw=.7, color=GRAY),
                fontsize=8, color=GRAY)
    bx.scatter(24, np.exp(24*b)*density([24])[0], s=26, color=BLUE, ec="white", lw=.7, zorder=4)
    bx.annotate(r"$R=24$", xy=(24, np.exp(24*b)*density([24])[0]), xytext=(20, 9e-5),
                arrowprops=dict(arrowstyle="-", lw=.7, color=BLUE), fontsize=8, color=BLUE)
    bx.text(5.1, 6e-4, "Sharper threshold", color=BLUE, fontsize=7.3)
    bx.text(5.1, 1.65e-5, "Coarse threshold", color=GRAY, fontsize=7.3)
    bx.set(xlim=(4, 36), ylim=(1e-6, 1e2), xticks=[5, 10, 15, 20, 25, 30, 35],
           yticks=10.**np.arange(-6, 3, 2),
           xlabel=r"Remote radius $R$  (units $a_0/2$)",
           ylabel=r"$e^{bR} f(R)$")
    bx.yaxis.set_minor_locator(NullLocator())
    save(fig, "five_radii")


if __name__ == "__main__":
    rate_gap()
    five_radii()
