"""Draw weighted-repulsion geometry and finite/continuous-Z excess-charge bounds (011)."""
from __future__ import annotations

import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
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
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "excess-charge-011",
    "path.simplify": False, "pdf.compression": 9,
})


def pair(left: str, right: str, height: float = 2.60):
    fig, axes = plt.subplots(1, 2, figsize=(6.36, height))
    fig.subplots_adjust(left=0.105, right=0.974, top=0.82, bottom=0.22, wspace=0.33)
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


def beta_rad(s: float) -> tuple[float, float]:
    a = 0.5 * (s - 1.0)
    b = a + 1.0
    k = math.sqrt(a * b)
    L = math.atan(math.sqrt(b / a)) / k
    inv_b = 1.0 + math.exp(-2.0 * a * L) / s
    return 1.0 / inv_b, L


def plot_weighted_geometry() -> None:
    fig, ax, bx = pair(r"Optimal radial log-shell density $\mu_{\mathrm{rad}}(t)$", r"Repulsion constant $\beta_s$ and obstruction")

    # Panel a: exact log-radius profiles for s = 2, 3, 3.1
    specs = [(2.0, BLUE, "-", r"$s=2$"), (3.0, TEAL, "-", r"$s=3$"), (3.1, RED, "--", r"$s=3.1$")]
    for s, col, ls, lbl in specs:
        a = 0.5 * (s - 1.0)
        b = a + 1.0
        k = math.sqrt(a * b)
        L = math.atan(math.sqrt(b / a)) / k
        t = np.linspace(-L, L, 400)
        raw = np.exp(-a * t) * np.cos(k * t)
        norm = np.trapezoid(raw, t)
        ax.plot(t, raw / norm, color=col, ls=ls, lw=1.6, label=lbl)
    ax.set_xlim(-1.65, 1.65)
    ax.set_ylim(0.0, 1.25)
    ax.set_xlabel(r"Log-radius $t = \ln r$")
    ax.set_ylabel(r"Density $d\mu_{\mathrm{rad}}/dt$")
    ax.legend(frameon=False, loc="upper right", fontsize=7.5)

    # Panel b: beta_s^rad vs obstruction ceiling c and full-space limit 1/2
    s_cert = np.linspace(1.05, 3.1, 200)
    s_high = np.linspace(3.1, 8.0, 200)
    b_cert = np.array([beta_rad(float(s))[0] for s in s_cert])
    b_high = np.array([beta_rad(float(s))[0] for s in s_high])
    h_obs = 6.0 - math.sqrt(29.0)
    c_obs = 1.0 - (3.0 * h_obs - 1.0) / 36.0

    bx.axvspan(1.0, 3.1, color="#eef5fa", zorder=0)
    bx.axhline(c_obs, color=RED, lw=1.25, ls="--", label=r"Obstruction $\beta_s \leq c \approx 0.9765$")
    bx.axhline(0.5, color=GRAY, lw=1.05, ls=":", label=r"Full-space limit $\lim_{s\to\infty}\beta_s = 1/2$")
    bx.plot(s_cert, b_cert, color=BLUE, lw=1.7, label=r"Exact $\beta_s = \beta_s^{\mathrm{rad}}$ ($1 < s \leq 3.1$)")
    bx.plot(s_high, b_high, color=BLUE, lw=1.35, ls="-.", alpha=0.65, label=r"Radial only $\beta_s^{\mathrm{rad}} \to 1$")
    b5 = beta_rad(5.0)[0]
    bx.scatter([3.1], [beta_rad(3.1)[0]], s=24, color=TEAL, ec="white", lw=0.6, zorder=5)
    bx.scatter([5.0], [b5], s=26, color=RED, ec="white", lw=0.6, zorder=5)
    bx.annotate(
        r"$s=5$: dipole breaks" + "\n" + r"spherical symmetry",
        xy=(5.0, b5), xytext=(3.65, 0.78),
        fontsize=6.8, color=RED,
        arrowprops=dict(arrowstyle="->", color=RED, lw=0.85, shrinkA=2, shrinkB=3),
    )
    bx.set_xlim(1.0, 8.0)
    bx.set_ylim(0.42, 1.04)
    bx.set_xlabel(r"Radial weight exponent $s$")
    bx.set_ylabel(r"Weighted repulsion constant $\beta_s$")
    bx.legend(frameon=False, loc="lower right", bbox_to_anchor=(0.99, 0.16), fontsize=6.3)
    save(fig, "weighted_geometry")


def our_strict_upper(Z: float) -> float:
    B3, _ = beta_rad(3.0)
    B31, _ = beta_rad(3.1)
    inv_B3, inv_B31 = 1.0 / B3, 1.0 / B31
    return min(
        1.25 * Z + 2.0,
        1.20 * Z + 2.7,
        1.19 * Z + 3.2,
        1.18 * Z + 4.2,
        inv_B3 * Z + 3.65 * (Z ** (1.0 / 3.0)),
        inv_B31 * Z + 3.79 * (Z ** (1.0 / 3.0)),
    )


def strict_int_cap(val: float) -> int:
    # Largest integer strictly less than val
    k = math.ceil(val) - 1
    return k


def plot_excess_bounds() -> None:
    fig, ax, bx = pair(r"Excess electron bound $N_c(Z) - Z$ ($Z \geq 4$)", r"Continuous-$Z$ binding near Li")

    # Panel a: excess bound N_c(Z) - Z vs HPS summary bound across periodic table
    Zs = np.arange(4, 93)
    ours_exc = np.array([strict_int_cap(our_strict_upper(float(z))) - z for z in Zs])
    hps_exc = np.array([strict_int_cap(1.1185 * z + 4.0 * (z ** (1.0 / 3.0))) - z for z in Zs])
    nam_exc = np.array([strict_int_cap(1.22 * z + 3.0 * (z ** (1.0 / 3.0))) - z for z in Zs])

    ax.plot(Zs, nam_exc, color=GRAY, lw=1.15, ls=":", label=r"Nam (2012) $1.22Z+3Z^{1/3}$")
    ax.plot(Zs, hps_exc, color=RED, lw=1.45, ls="--", label=r"HPS summary $1.1185Z+4Z^{1/3}$")
    ax.plot(Zs, ours_exc, color=BLUE, lw=1.75, label="This work (Theorem 3)")
    for z_mark, tx, ty in ((4, 15, 1.3), (26, 36, 4.3), (92, 58, 10.0)):
        idx = z_mark - 4
        ax.scatter([z_mark], [ours_exc[idx]], s=20, color=BLUE, ec="white", lw=0.5, zorder=5)
        ax.annotate(
            f"$Z={z_mark}$: {ours_exc[idx]+z_mark} vs {hps_exc[idx]+z_mark}",
            xy=(z_mark, ours_exc[idx]),
            xytext=(tx, ty),
            fontsize=6.5, color=INK,
            arrowprops=dict(arrowstyle="-", color=GRAY, lw=0.65, shrinkA=1, shrinkB=2),
        )
    ax.set_xlim(2, 95)
    ax.set_ylim(0, 35)
    ax.set_xlabel(r"Nuclear charge $Z$")
    ax.set_ylabel(r"Certified upper bound on $N_c(Z) - Z$")
    ax.legend(frameon=False, loc="upper left", fontsize=6.6)

    # Panel b: Continuous-Z binding gap lower bound F_4^2 - F_3^2 >= A(Z)^2 - B(Z)^2
    T_v = 7.496191465
    V_v = 5.895818994
    W_v = 2.694245278
    A_ext = math.sqrt(2.903724674)
    B_ext = math.sqrt(7.493955380)
    z_grid = np.linspace(2.984, 3.0005, 300)
    A_line = (z_grid * V_v - W_v) / (2.0 * math.sqrt(T_v))
    B_chord = (3.0 - z_grid) * A_ext + (z_grid - 2.0) * B_ext
    gap_mha = (A_line**2 - B_chord**2) * 1e3

    bx.axvspan(2.98705, 3.0, color="#e7f4ef", zorder=0, label=r"Certified $N_c(Z)\geq 4 > Z+1$")
    bx.axhline(0.0, color=INK, lw=0.75, ls=":")
    bx.plot(z_grid, gap_mha, color=TEAL, lw=1.7, label=r"Lower bound $A(Z)^2 - B(Z)^2$")
    z_pt = 2.99
    g_pt = (((z_pt * V_v - W_v) / (2.0 * math.sqrt(T_v))) ** 2 - ((3.0 - z_pt) * A_ext + (z_pt - 2.0) * B_ext) ** 2) * 1e3
    bx.scatter([z_pt], [g_pt], s=24, color=RED, ec="white", lw=0.5, zorder=5)
    bx.annotate(
        r"$Z=2.99$: $>0.6956$ mHa",
        xy=(z_pt, g_pt), xytext=(2.9848, 1.75),
        fontsize=6.8, color=RED,
        arrowprops=dict(arrowstyle="->", color=RED, lw=0.8, shrinkA=1, shrinkB=3),
    )
    bx.set_xlim(2.984, 3.0008)
    bx.set_xticks([2.985, 2.990, 2.995, 3.000])
    bx.set_xticklabels(["2.985", "2.990", "2.995", "3.000"])
    bx.set_ylim(-0.9, 3.4)
    bx.set_xlabel(r"Continuous nuclear charge $Z$")
    bx.set_ylabel(r"Lower bound on $E_3(Z) - E_4(Z)$ (mHa)")
    bx.legend(frameon=False, loc="lower right", fontsize=6.4)
    save(fig, "excess_bounds")


if __name__ == "__main__":
    plot_weighted_geometry()
    plot_excess_bounds()
