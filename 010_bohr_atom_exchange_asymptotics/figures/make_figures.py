"""Draw exact finite-shell convergence and Airy fractional-power diagnostics for Bohr atoms (010).

Self-contained deterministic figure generator reading ../data/extended.csv and ../data/local_quad.csv.
"""
from __future__ import annotations

import csv
import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
plt.rcParams.update({
    "font.size": 8.6, "font.family": "DejaVu Sans", "mathtext.fontset": "stix",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.65,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 3,
    "ytick.major.size": 3, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.labelsize": 9, "lines.linewidth": 1.55, "axes.axisbelow": True,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "bohr-exchange",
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


def plot_convergence() -> None:
    pi2 = math.pi**2
    C_X = 0.04535346244812245569
    C_L = -0.00893433570928497747
    A1 = -0.02766453221180877996
    A2 = 0.03015607811725006807
    D_X = -(677.0 / 5600.0) * (2.0 / 3.0) ** (2.0 / 3.0) / (3.0 * pi2)
    D_L = (248.0 / 2835.0) * (2.0 / 3.0) ** (2.0 / 3.0) / (3.0 * pi2)

    K_ex, N_ex, C_ex = [], [], []
    with (DATA / "extended.csv").open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            K_ex.append(int(r["K"]))
            N_ex.append(float(r["Z"]))
            C_ex.append(float(r["C_after_predicted_log"]))
    K_ex, N_ex, C_ex = np.array(K_ex), np.array(N_ex), np.array(C_ex)

    K_ld, N_ld, L_rem = [], [], []
    with (DATA / "local_quad.csv").open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            K_ld.append(int(r["K"]))
            N_ld.append(float(r["Z"]))
            L_rem.append(float(r["L_minus_TF"]))
    K_ld, N_ld, L_rem = np.array(K_ld), np.array(N_ld), np.array(L_rem)

    fig, ax, bx = pair("Exact Fock linear constant convergence", r"Airy $N^{7/9}, N^{5/9}$ terms in $E_x^{\mathrm{LDA}}$")

    # Panel a: exact Fock C_after_predicted_log(K) vs certified C_X and subleading D_X ln N / N^(2/3)
    mask_a = K_ex >= 6
    x_a = N_ex[mask_a] ** (-2.0 / 3.0) * np.log(N_ex[mask_a])
    y_a = (C_ex[mask_a] - C_X) * 1e3  # mHa
    ax.axhline(0.0, color=INK, lw=0.75, ls=":")
    ax.plot(x_a, (D_X * x_a) * 1e3, color=RED, lw=1.45, ls="--", label=r"Analytic $\bar{D}_o N^{-2/3}\ln N$")
    ax.scatter(x_a[::3], y_a[::3], s=14, color=BLUE, ec="white", lw=0.45, zorder=4, label=r"Exact rational ($K \leq 104$)")
    ax.set_xlim(0.0, 0.145)
    ax.set_ylim(-0.52, 0.06)
    ax.set_xlabel(r"$N^{-2/3}\ln N$")
    ax.set_ylabel(r"$[-E_x/N - \bar{A}_o N^{2/3} - \bar{B}_o\ln N] - \bar{C}_o$ (mHa)", fontsize=8.0)
    ax.legend(frameon=False, loc="lower left", fontsize=7.0)

    # Panel b: Dirac-LDA residual minus (B_o^LDA ln N + C_o^LDA) vs Airy fractional powers A1 N^(-2/9) + A2 N^(-4/9)
    mask_b = K_ld >= 8
    N_b = N_ld[mask_b]
    res_L = L_rem[mask_b] - (-2.0 / (27.0 * pi2) * np.log(N_b) + C_L)
    airy_sum = A1 * N_b ** (-2.0 / 9.0) + A2 * N_b ** (-4.0 / 9.0)
    after_airy = res_L - airy_sum
    x_b = N_b ** (-2.0 / 9.0)
    bx.axhline(0.0, color=INK, lw=0.75, ls=":")
    bx.plot(x_b, res_L * 1e3, color=BLUE, lw=1.6, label=r"Raw residual")
    bx.plot(x_b, airy_sum * 1e3, color=RED, lw=1.35, ls="--", label=r"Airy $A_1 N^{-2/9} + A_2 N^{-4/9}$")
    bx.plot(x_b, after_airy * 1e3, color=TEAL, lw=1.5, label=r"Minus Airy ($\sim N^{-2/3}\ln N$)")
    bx.set_xlim(0.0, 0.255)
    bx.set_ylim(-5.1, 1.3)
    bx.set_xlabel(r"$N^{-2/9}$")
    bx.set_ylabel("Residual per electron (mHa)")
    bx.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.80), fontsize=6.5)
    save(fig, "asymptotic_convergence")


def plot_gauge_breakdown() -> None:
    # Regional decomposition of B_o = 1/(3 pi^2) across Cartesian midpoint vs exchange-hole gauge
    fig, ax, bx = pair(r"Regional split of $B_o = 1/(3\pi^2)$", "Exact shell-pair exchange spectrum")

    regions = ["Nuclear\ncore", "Classical\nbulk", "Turning\nedge", "Total\n(exact)"]
    mid = [3 / 4, 4 / 9, -7 / 36, 1.0]
    hole = [7 / 12, 4 / 9, -1 / 36, 1.0]
    x = np.arange(len(regions))
    w = 0.36
    ax.axhline(0.0, color=INK, lw=0.75)
    ax.bar(x - w / 2, mid, width=w, color=BLUE, alpha=0.85, label="Midpoint gauge")
    ax.bar(x + w / 2, hole, width=w, color=TEAL, alpha=0.85, label="Exchange-hole gauge")
    for idx, (m_v, h_v) in enumerate(zip(mid, hole)):
        ax.text(idx - w * 0.54, m_v + (0.04 if m_v >= 0 else -0.10), f"{m_v:.2f}", ha="center", fontsize=6.3, color=BLUE)
        ax.text(idx + w * 0.54, h_v + (0.04 if h_v >= 0 else -0.10), f"{h_v:.2f}", ha="center", fontsize=6.3, color=TEAL)
    ax.set_xticks(x)
    ax.set_xticklabels(regions, fontsize=7.6)
    ax.set_ylim(-0.34, 1.24)
    ax.set_ylabel(r"Fraction of $1/(3\pi^2)$")
    ax.legend(frameon=False, loc="upper left", fontsize=7.1)

    # Panel b: exact same-shell diagonal X_{nn} vs large-n asymptotic (16/3)(ln(16n)+gamma)-12 / pi^2
    K_ex, diag_x = [], []
    with (DATA / "extended.csv").open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            K_ex.append(int(r["K"]))
            diag_x.append(float(r["same_shell"]))
    K_ex, diag_x = np.array(K_ex), np.array(diag_x)
    gamma_e = 0.57721566490153286
    asymp_diag = ((16.0 / 3.0) * (np.log(16.0 * K_ex) + gamma_e) - 12.0) / (math.pi**2)
    diff_scaled = (diag_x - asymp_diag) * (math.pi**2) * (K_ex**2)
    bx.axhline(11.0 / 36.0, color=RED, lw=1.35, ls="--", label=r"Exact limit $11/36$")
    bx.plot(K_ex[2:], diff_scaled[2:], color=BLUE, lw=1.55, label=r"$n^2[\pi^2 X_{nn} - \mathrm{lead}(n)]$")
    bx.set_xlim(0, 105)
    bx.set_ylim(0.302, 0.308)
    bx.set_xlabel(r"Principal shell index $n$")
    bx.set_ylabel(r"$n^2$ residual of $\pi^2 X_{nn}$")
    bx.legend(frameon=False, loc="lower right", fontsize=7.2)
    save(fig, "gauge_and_shells")


if __name__ == "__main__":
    plot_convergence()
    plot_gauge_breakdown()
