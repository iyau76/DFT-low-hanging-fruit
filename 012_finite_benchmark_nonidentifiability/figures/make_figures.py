"""Draw charge-counter separation and large-Z non-identifiability fan (012)."""
from __future__ import annotations

import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
from flint import arb as R, ctx
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
plt.rcParams.update({
    "font.size": 8.6, "font.family": "DejaVu Sans", "mathtext.fontset": "stix",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.65,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 3,
    "ytick.major.size": 3, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.labelsize": 9, "lines.linewidth": 1.55, "axes.axisbelow": True,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "nonident-012",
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


def plot_charge_counter() -> None:
    fig, ax, bx = pair(r"Core charge counter $\mathcal{N}(r)$ across scales", r"Slow-periodic suppression $g[n_\delta] = O(\delta^4)$")

    # Panel a: asymptotic Scott-core enclosed mass & lower bound M_C(r)/81 vs finite-N_0 ceiling & UEG 8/3
    r = np.logspace(0.0, 3.6, 400)
    M_c = (16.0 * math.sqrt(2.0) / (9.0 * math.pi)) * (r ** 1.5)
    N_lb = M_c / 81.0
    N0 = 100.0
    L = 120.0
    ax.axhspan(1e-4, N0, color="#eef5fa", zorder=0, label=r"Systems $N \leq 100$ ($\psi\equiv 0$)")
    ax.axhline(8.0 / 3.0, color=GRAY, lw=1.1, ls=":", label=r"Uniform gas $\mathcal{N}_{\mathrm{UEG}}=8/3$")
    ax.axhline(2.0 * L, color=RED, lw=1.15, ls="--", label=r"Switch-on $2L = 240$ ($\psi\equiv 1$)")
    ax.loglog(r, M_c, color=TEAL, lw=1.35, ls="-.", label=r"Coulomb-sea mass $M_{\mathrm{C}}(r)$")
    ax.loglog(r, N_lb, color=BLUE, lw=1.8, label=r"Lower bound $M_{\mathrm{C}}(r)/81$")
    ax.set_xlim(1.0, 4000.0)
    ax.set_ylim(2e-4, 6e4)
    ax.set_xlabel(r"Scott radius $r = Z|x|$")
    ax.set_ylabel(r"Charge-scale counter $\mathcal{N}(r)$")
    ax.legend(frameon=True, facecolor="#eef5fa", edgecolor="none", framealpha=0.95, loc="lower right", fontsize=5.8)

    # Panel b: exact 160-bit Arb 3D slow-periodic cosine density test at density trough theta0 = 2.4
    # (strictly positive B-1 = O(delta), g = O(delta^4), and |GE2 ratio - 1| = O(delta^2))
    ctx.prec = 160
    deltas = np.logspace(-3.5, -0.7, 22)
    n0, eps, q0, th0 = R(1), R("0.2"), R(1), R("2.4")
    mu, kappa, eta, c_sw = R(10) / 81, R("0.804"), R(3) / 16, R("0.5")
    M_pts, N_modes = 48, 22
    two_pi = 2 * R.pi()
    thetas = [two_pi * j / M_pts for j in range(M_pts)]
    n_x = n0 * (1 + eps * th0.cos())
    k_x = (3 * R.pi() ** 2 * n_x) ** (R(1) / 3)
    cos_m_th0 = [(m * th0).cos() for m in range(N_modes)]
    cos_mj = [[(m * th).cos() for th in thetas] for m in range(N_modes)]

    g_vals, ge2_errs = [], []
    for d_f in deltas:
        d = R(f"{d_f:.12e}")
        S_vals = []
        for th in thetas:
            n_loc = n0 * (1 + eps * th.cos())
            k_loc = (3 * R.pi() ** 2 * n_loc) ** (R(1) / 3)
            W2_n = n0 * (1 + eps * (-(d * q0 / k_loc)).exp() * th.cos())
            M_loc = W2_n / n_loc
            b_loc = 2 * M_loc / (1 + M_loc)
            S_vals.append((n_loc * b_loc) ** 8)
        W2_S, W3_S = R(0), R(0)
        for m in range(N_modes):
            cm = sum(S_vals[j] * cos_mj[m][j] for j in range(M_pts)) / M_pts
            if m > 0:
                cm *= 2
            am = m * d * q0 / k_x
            em = (-am).exp()
            W2_S += cm * em * cos_m_th0[m]
            W3_S += cm * ((1 + am) * em / 4) * cos_m_th0[m]
        B_x = W2_S / (n_x**8)
        a_x = W3_S / W2_S
        v_x = (B_x ** (R(1) / 8) - 1).max(0)
        g_x = v_x**4 / (v_x**4 + c_sw**4)
        dn_x = -n0 * eps * d * q0 * th0.sin()
        s_x = abs(dn_x) / (2 * k_x * n_x)
        F_x = 1 + (1 - g_x) * (mu * s_x**2 / (1 + mu * s_x**2 / kappa)) + g_x * (eta * a_x / (1 - a_x + eta * a_x / kappa))
        g_vals.append(float(g_x))
        ge2_errs.append(float(abs((F_x - 1) / (mu * s_x**2) - 1)))

    bx.loglog(deltas, ge2_errs, color=TEAL, lw=1.65, label=r"$|(F_\eta-1)/(\mu s^2) - 1| \sim \delta^2$")
    bx.loglog(deltas, g_vals, color=BLUE, lw=1.65, label=r"Core switch $g[n_\delta] \sim \delta^4$")
    bx.loglog(deltas, 0.3 * deltas**2, color=GRAY, lw=0.95, ls=":", label=r"$\propto \delta^2,\ \delta^4$ slope guides")
    bx.loglog(deltas, 3.0 * deltas**4, color=GRAY, lw=0.95, ls=":")
    bx.set_xlim(2.5e-4, 0.25)
    bx.set_ylim(1e-16, 2e-1)
    bx.set_xlabel(r"Modulation wavenumber $\delta$")
    bx.set_ylabel("Asymptotic residual")
    bx.legend(frameon=False, loc="lower right", fontsize=6.2)
    save(fig, "charge_counter")


def plot_nonidentifiability_fan() -> None:
    fig, ax, bx = pair(r"Identical for $N \leq 100$, arbitrary slope $\eta$", r"Fixed $\eta = 17/144$, arbitrary linear $C_0$")

    # Panel a: exact agreement with PBEsol on N <= N_0 = 100, then fanning out to three different eta slopes
    # Plot illustrative large-Z asymptotic branches -(E_x - E_x^Dirac)/Z = (4 eta / (3 pi^2)) ln Z + C_F / pi^2
    # vs PBEsol (for Z <= 100 the difference is identically zero!).
    Z_fin = np.linspace(2.0, 100.0, 120)
    Z_big = np.logspace(2.0, 6.0, 260)
    # Smooth switch transition illustration above N_0 = 100 (switching on once outer Scott shell reaches 2L)
    t_sw = np.clip((np.log10(Z_big) - 2.0) / 1.4, 0.0, 1.0)
    psi_ill = t_sw**3 * (10.0 - 15.0 * t_sw + 6.0 * t_sw**2)

    pi2 = math.pi**2
    ax.axvspan(2.0, 100.0, color="#eef5fa", zorder=0)
    ax.axvline(100.0, color=INK, lw=0.85, ls=":")
    ax.text(14.0, 0.145, r"$N \leq N_0 = 100$" + "\n" + r"$F \equiv F_{\mathrm{PBEsol}}$", fontsize=7.0, color=INK, ha="center")

    eta_base = 10.0 / 81.0 * (9.0 / 16.0)  # formal PBEsol TF slope = (3/4)*(10/81)/pi^2 = 5/(54 pi^2) => eta_eff = 5/72
    specs = [
        (3.0 / 16.0, RED, "-", r"$\eta = 3/16$ ($B = 1/(4\pi^2)$)"),
        (17.0 / 144.0, BLUE, "-", r"$\eta = 17/144$ ($B = 17/(108\pi^2)$)"),
        (5.0 / 72.0, TEAL, "--", r"$\eta = 5/72$ ($B = 5/(54\pi^2)$)"),
    ]
    for eta_v, col, ls, lbl in specs:
        diff_big = psi_ill * (4.0 * (eta_v - eta_base) / (3.0 * pi2)) * np.log(Z_big / 100.0)
        ax.semilogx(Z_fin, np.zeros_like(Z_fin), color=col, ls=ls, lw=1.6)
        ax.semilogx(Z_big, diff_big, color=col, ls=ls, lw=1.7, label=lbl)
    ax.set_xlim(2.0, 1e6)
    ax.set_ylim(-0.025, 0.21)
    ax.set_xlabel(r"Atomic number $Z$ (log scale)")
    ax.set_ylabel(r"$-\Delta(E_x - E_x^{\mathrm{PBEsol}})/Z$ (Ha)")
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.30, 0.99), fontsize=6.4)

    # Panel b: Fixed eta = 17/144, tuning inner-band cutoff A moves C_F continuously across (-oo, +oo)
    eta_fix = 17.0 / 144.0
    ratio_A = np.logspace(0.0, 3.0, 240)  # A / (3L)
    # Leading inner-band shift from Corollary 4: (2^sigma - 1) * (4/3) * eta * ln(A/(3L))
    # since M_C(r) ~ r^(3/2) => ln(r_A / r_0) = (2/3) ln(A / (3L))
    dC_pos = (2.0 - 1.0) * (4.0 / 3.0) * eta_fix * np.log(ratio_A)
    dC_neg = (0.5 - 1.0) * (4.0 / 3.0) * eta_fix * np.log(ratio_A)
    bx.axhline(0.0, color=INK, lw=0.75, ls=":")
    bx.semilogx(ratio_A, dC_pos, color=BLUE, lw=1.75, label=r"$\sigma = +1$: $\Delta C_F \to +\infty$")
    bx.semilogx(ratio_A, dC_neg, color=RED, lw=1.75, ls="--", label=r"$\sigma = -1$: $\Delta C_F \to -\infty$")
    bx.fill_between(ratio_A, dC_neg, dC_pos, color="#eef5fa", alpha=0.85, zorder=0, label=r"Reachable $C_0 \in \mathbb{R}$")
    bx.set_xlim(1.0, 1000.0)
    bx.set_ylim(-0.75, 1.35)
    bx.set_xlabel(r"Inner-band cutoff ratio $A / (3L)$")
    bx.set_ylabel(r"Linear-term shift $\Delta C_F(A)$")
    bx.legend(frameon=False, loc="upper left", fontsize=6.7)
    save(fig, "nonidentifiability_fan")


if __name__ == "__main__":
    plot_charge_counter()
    plot_nonidentifiability_fan()
