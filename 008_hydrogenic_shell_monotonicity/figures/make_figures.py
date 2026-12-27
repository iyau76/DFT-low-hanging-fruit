"""Draw second-shell large-Z profiles and the all-shell monotonicity proof geometry (008).

Self-contained deterministic figure generator using numpy, scipy, and matplotlib.
Generates figures/second_shell.{pdf,svg,png} and figures/all_shell_envelope.{pdf,svg,png}.
"""
from __future__ import annotations

import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.special import eval_genlaguerre, gammaln
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

HERE = Path(__file__).resolve().parent
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
plt.rcParams.update({
    "font.size": 8.6, "font.family": "DejaVu Sans", "mathtext.fontset": "stix",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.65,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 3,
    "ytick.major.size": 3, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.labelsize": 9, "lines.linewidth": 1.55, "axes.axisbelow": True,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "hydrogenic-shells",
    "path.simplify": False, "pdf.compression": 9,
})


def pair(left: str, right: str, height: float = 2.60):
    fig, axes = plt.subplots(1, 2, figsize=(6.36, height))
    fig.subplots_adjust(left=0.11, right=0.974, top=0.82, bottom=0.22, wspace=0.35)
    for j, (ax, title) in enumerate(zip(axes, (left, right))):
        fig.text(0.015 + 0.505 * j, 0.94, "ab"[j], fontsize=11, weight="bold", va="center")
        fig.text(0.055 + 0.505 * j, 0.94, title, fontsize=9.1, weight="bold", va="center")
        ax.grid(axis="y", color="#d8e0e6", lw=0.52)
    return fig, *axes


def save(fig, name: str) -> None:
    for suffix in ("pdf", "svg", "png"):
        meta = {
            "pdf": {"CreationDate": None, "ModDate": None},
            "svg": {"Date": None},
            "png": {},
        }[suffix]
        path = HERE / f"{name}.{suffix}"
        fig.savefig(path, dpi=360, metadata=meta)
        if suffix == "svg":
            path.write_text(
                "\n".join(line.rstrip() for line in path.read_text(encoding="utf8").splitlines()) + "\n",
                encoding="utf8",
                newline="\n",
            )
    plt.close(fig)


def hydrogenic_s_wave(n: int, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return u_n(x) = x R_{n0}(x) and u'_n(x) in unit-charge scaled radius x."""
    z = 2.0 * x / n
    pref = 2.0 * np.exp(-0.5 * z) / (n * n * np.sqrt(n))
    L0 = eval_genlaguerre(n - 1, 1, z)
    u = pref * x * L0
    if n > 1:
        L1 = eval_genlaguerre(n - 2, 1, z)
        du = pref * ((n - 0.5 * z) * L0 - n * L1)
    else:
        du = pref * (1.0 - x)
    return u, du


def plot_second_shell() -> None:
    fig, ax, bx = pair(r"Li-like shell peaks vs. monotone $\rho_0$", "Log-slope dip below nuclear cusp")
    x = np.linspace(0.0, 9.0, 1801)
    s = 64.0 * np.exp(-2.0 * x)
    p2s = (x - 2.0) ** 2 * np.exp(-x)
    f_li = s + p2s
    rad_li = x * x * f_li / 8.0

    ax.fill_between(x, 0.0, x * x * s / 8.0, color=BLUE, alpha=0.14, lw=0)
    ax.fill_between(x, x * x * s / 8.0, rad_li, color=RED, alpha=0.16, lw=0)
    ax.plot(x, rad_li, color=BLUE, lw=1.65, label=r"$dN/dx$ (shell)")
    ax.set_xlim(0.0, 9.0)
    ax.set_ylim(0.0, 1.25)
    ax.set_xlabel(r"Scaled radius $x = Z R / a_0$")
    ax.set_ylabel(r"Radial density $dN/dx$")

    ext_idx = np.where(np.diff(np.sign(np.diff(rad_li))) != 0)[0] + 1
    offsets = [(6, 4), (-22, -14), (4, 8)]
    for k, off in zip(ext_idx, offsets):
        ax.scatter([x[k]], [rad_li[k]], s=18, color=BLUE, ec="white", lw=0.6, zorder=5)
        ax.annotate(f"{x[k]:.2f}", (x[k], rad_li[k]), xytext=off, textcoords="offset points", fontsize=7.5, color=BLUE)
    ax.text(0.95, 0.30, r"$1s^2$", color=BLUE, fontsize=8.5, ha="center")
    ax.text(6.10, 0.08, r"$2s$", color=RED, fontsize=8.5, ha="center")

    # Inset: monotone volume density rho_0(x)/rho_0(0)
    ins = ax.inset_axes([0.52, 0.48, 0.45, 0.45])
    ins.semilogy(x, f_li / 68.0, color=INK, lw=1.25)
    ins.semilogy(x, np.where(p2s > 0, p2s / 68.0, np.nan), color=RED, lw=0.95, ls="--")
    ins.set_xlim(0.0, 7.5)
    ins.set_ylim(3e-5, 1.4)
    ins.set_xticks([0, 2, 4, 6])
    ins.set_yticks([1e-4, 1e-2, 1.0])
    ins.tick_params(labelsize=6.8, length=2, pad=1.5)
    ins.set_title(r"$\rho_0(x)/\rho_0(0)$", fontsize=7.4, pad=2)
    ins.spines["top"].set_visible(False)
    ins.spines["right"].set_visible(False)

    # Panel b: logarithmic slope deviation d ln rho_0 / dx + 2 for N=3, 4, 9
    xb = np.linspace(0.0, 2.35, 941)
    sb = 64.0 * np.exp(-2.0 * xb)
    # Friesecke-Goddard occupancies: N=3 (S=1,P=0), N=4 (S~1.922, P~0.078), N=9 (S=2, P=5)
    configs = [
        (r"$N=3\ (1s^2 2s)$", 1.0, 0.0, RED, "-"),
        (r"$N=4$ (Be-like)", 1.922, 0.078, BLUE, "--"),
        (r"$N=9$ (F-like)", 2.0, 5.0, TEAL, "-."),
    ]
    bx.axhline(0.0, color=INK, lw=0.75, ls=":")
    bx.axvline(0.125, color=GRAY, lw=0.75, ls="--")
    for lbl, S_occ, P_occ, col, ls in configs:
        fb = sb + np.exp(-xb) * (S_occ * (xb - 2.0) ** 2 + (P_occ / 3.0) * xb**2)
        dev = xb * np.exp(-xb) * (S_occ * (xb - 2.0) + (P_occ / 3.0) * (xb + 2.0)) / fb
        if S_occ == 1.0:
            bx.fill_between(xb, 0.0, dev, where=(dev < 0.0), color=RED, alpha=0.14, lw=0)
        bx.plot(xb, dev, color=col, ls=ls, lw=1.5, label=lbl)
    bx.text(0.18, 0.022, r"$x=\frac{1}{8}$", color=GRAY, fontsize=7.6)
    bx.text(1.30, -0.020, "Faster than\nnuclear cusp", color=RED, fontsize=7.3, ha="center")
    bx.set_xlim(0.0, 2.35)
    bx.set_ylim(-0.105, 0.038)
    bx.yaxis.set_major_locator(MultipleLocator(0.02))
    bx.set_xlabel(r"Scaled radius $x = Z R / a_0$")
    bx.set_ylabel(r"$\bar{\rho}_0'(x)/\bar{\rho}_0(x) + 2$")
    bx.legend(frameon=False, loc="lower left", fontsize=7.0, handlelength=1.6)
    save(fig, "second_shell")


def plot_all_shell_envelope() -> None:
    fig, ax, bx = pair(r"Inner damping vs. outer bound ($n=16$)", r"Wave-kernel spectral bound ($\Lambda \geq 5.3$)")

    # Panel a: n=16 exact inner sum D = sum_{j<n} u_j^2 vs single-s outer envelope U
    n = 16
    x = np.linspace(0.5, 2.0 * n * n - 0.5, 1600)
    D = np.zeros_like(x)
    for j in range(1, n):
        uj, _ = hydrogenic_s_wave(j, x)
        D += uj * uj
    un, dun = hydrogenic_s_wave(n, x)
    Q = 2.0 / x - 1.0 / (n * n)
    k = np.sqrt(Q)
    A = dun * dun + Q * un * un
    # Exact 3 x^4 B = x^4 Q A - 4 x^2 u u' + 2 x u^2
    x4B = np.maximum(0.0, (x**4 * Q * A - 4.0 * x * x * un * dun + 2.0 * x * un * un) / 3.0)
    U = 0.5 * (np.sqrt(A * x4B) - un * un)

    t = x / (n * n)
    ax.plot(t, np.pi * D / k, color=BLUE, lw=1.45, label=r"$\pi D(x)/k$ (inner)")
    ax.plot(t, np.pi * U / k, color=RED, lw=1.35, label=r"$\pi U(x)/k$ (outer bound)")
    ax.fill_between(t, np.pi * U / k, np.pi * D / k, where=(D > U), color=TEAL, alpha=0.11, lw=0)
    ax.axhline(1.0, color=GRAY, lw=0.7, ls=":")
    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(0.0, 1.55)
    ax.set_xlabel(r"Normalized radius $t = x/n^2$")
    ax.set_ylabel(r"$(\pi/k)\times\{D,\,U\}$")
    ax.legend(frameon=False, loc="upper left", fontsize=7.6)

    # Panel b: Certified bulk spectral lower bound vs outer-shell target on Lambda in [5.3, 60]
    # Exact certified table values from wave.md / certify.py
    segs = [
        (5.3, 5.5, 0.3544), (5.5, 5.8, 0.3651), (5.8, 6.4, 0.3792),
        (6.4, 7.5, 0.4013), (7.5, 9.0, 0.4286), (9.0, 11.0, 0.4505),
        (11.0, 12.5, 0.4669), (12.5, 15.0, 0.4886), (15.0, 22.0, 0.6118),
        (22.0, 40.0, 0.7088), (40.0, 45.0, 0.7415), (45.0, 62.0, 0.7899),
    ]
    lam_grid = np.geomspace(5.3, 62.0, 400)
    r_val = np.minimum(lam_grid, 15.0)
    c_val = 1.0 - 0.5 / r_val - 0.5 / (r_val * r_val)
    den = 1.0 - (3.0 / (4.0 * 225.0) + 5.0 / (4.0 * lam_grid * lam_grid)) / c_val
    infl = (1.0 + 0.15 / (lam_grid - 0.5 - 0.5 / lam_grid)) / den
    tgt = np.minimum(0.75, ((16.0 * lam_grid / 512.0) ** (1.0 / 3.0)) / np.sqrt(3.0)) * infl

    xs_step, ys_step = [], []
    for lo, hi, val in segs:
        xs_step.extend([lo, hi])
        ys_step.extend([val, val])
    xs_arr, ys_arr = np.array(xs_step), np.array(ys_step)

    bx.set_xscale("log")
    bx.plot(xs_arr, ys_arr, color=BLUE, lw=1.65, label=r"Certified $\mathcal{D}$ lower bound")
    bx.plot(lam_grid, tgt, color=RED, lw=1.45, ls="--", label=r"Outer-shell upper bound")
    bx.fill_between(
        lam_grid,
        tgt,
        np.interp(lam_grid, xs_arr, ys_arr),
        color=TEAL,
        alpha=0.14,
        lw=0,
    )
    bx.axvline(5.3, color=GRAY, lw=0.75, ls=":")
    bx.annotate(
        "Turning layer\n" + r"($\Lambda < 5.3$)",
        xy=(5.3, 0.72), xytext=(7.2, 0.72),
        arrowprops=dict(arrowstyle="-|>", color=GRAY, lw=0.75),
        color=GRAY, fontsize=7.2, va="center",
    )
    bx.set_xlim(4.8, 62.0)
    bx.set_ylim(0.20, 0.88)
    bx.set_xticks([5.3, 10, 20, 45])
    bx.set_xticklabels(["5.3", "10", "20", "45"])
    bx.set_xlabel(r"Semiclassical parameter $\Lambda = x^2 k^3$")
    bx.set_ylabel(r"Normalized bulk bound ($\pi/k$)")
    bx.legend(frameon=False, loc="lower right", fontsize=7.4)
    save(fig, "all_shell_envelope")


if __name__ == "__main__":
    plot_second_shell()
    plot_all_shell_envelope()
