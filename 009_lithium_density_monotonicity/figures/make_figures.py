"""Draw the interior flux-bridge budget and outer Riccati barrier for neutral lithium (009).

Self-contained deterministic figure generator using numpy, python-flint, and matplotlib.
Reads archived inputs from ../li_certificates.json and ./li_slope.csv (illustrative CCSD only).
"""
from __future__ import annotations

import csv
import json
from math import factorial
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from flint import arb as A, ctx
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
plt.rcParams.update({
    "font.size": 8.6, "font.family": "DejaVu Sans", "mathtext.fontset": "stix",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.65,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 3,
    "ytick.major.size": 3, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.labelsize": 9, "lines.linewidth": 1.55, "axes.axisbelow": True,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "lithium-monotonicity",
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


def compute_bridge_profile():
    ctx.prec = 140
    data = json.loads((ROOT / "li_certificates.json").read_text(encoding="ascii"))
    Q = A(8) / 3
    a_c = 1 / Q
    X_b, Y_b = A(".00155"), A(".00215")

    def parse_b(line: str):
        toks = line.split()
        return [A(x) + A(0, y) for x, y in zip(toks[::2], toks[1::2])]

    bins = []
    for k_idx, tok_str in data["radial_rows"]:
        base = A(2) ** (k_idx // 16 - 15) * (k_idx % 16 + A("16.5"))
        b_list = parse_b(tok_str)
        bins.append((base, [b_list[m : m + 11] for m in range(0, 66, 11)]))

    def eval_rad(l_r: A, r_r: A):
        z = (l_r * l_r + r_r * r_r) / 2 + A(0, (r_r * r_r - l_r * l_r) / 2)
        fields = [A(0)] * 4
        for base, b_arr in bins:
            t_val = base * z
            if base * l_r * l_r > 120:
                for k_f in range(4):
                    fields[k_f] += A(0, b_arr[k_f][10] * A("1e-50"))
                continue
            left_t, right_t = base * l_r * l_r, base * r_r * r_r
            v_exp = (-t_val).exp()
            powers = [v_exp]
            for j in range(1, 12):
                powers.append(powers[-1] * t_val / j)
            if (right_t - left_t) > A(".08"):
                v1, v2 = (-left_t).exp(), (-right_t).exp()
                for j in range(12):
                    peak = max(v1.upper(), v2.upper())
                    if not (left_t > j or right_t < j):
                        peak = max(peak, ((-A(j)).exp() * j**j / factorial(j)).upper())
                    powers[j] = min(v1.lower(), v2.lower()).union(peak)
                    v1 = v1 * left_t / (j + 1)
                    v2 = v2 * right_t / (j + 1)
            rem = min((powers[10] * A(".035") ** 10 * (t_val * A(".035")).exp()).upper(), A("1e-15"))
            for k_f in range(4):
                fields[k_f] += sum((b_arr[k_f][j] * powers[j] for j in range(10)), A(0)) + A(0, abs(rem) * b_arr[k_f][10])
        P_f, D_f, J_f, K_f = fields
        return P_f * z, D_f * z * (l_r + (r_r - l_r) / 2 + A(0, (r_r - l_r) / 2)) / 2, z * (J_f + z * K_f)

    rs, b_trials, margins, errs_ue, errs_mask, errs_other = [], [], [], [], [], []
    x_m = 30
    while x_m < 2140:
        dx = min(25, max(1, x_m // 26))
        h_m = max(1, min(10, x_m // 20))
        while True:
            l_r, r_r, h_r = A(x_m) / 1000, A(x_m + dx) / 1000, A(h_m) / 1000
            P_v, B_v, U_v = eval_rad(l_r, r_r + h_r)
            p_u = P_v.upper().sqrt()
            phi_m = 2 * Q * Q.sqrt() * max((l_r * (-Q * l_r).exp()).upper(), ((r_r + h_r) * (-Q * (r_r + h_r)).exp()).upper())
            if l_r.upper() < a_c.upper() and (r_r + h_r).upper() > a_c.lower():
                phi_m = 2 * Q.sqrt() / A(1).exp()
            M_s = X_b * ((A(58) * 100).sqrt() + 116 * phi_m**2).sqrt() + Y_b * (A("1.1") * A(150).sqrt()).sqrt()
            b_lo = B_v.lower()
            ue = U_v.upper().sqrt() * M_s
            mass_e, te_e = A(".0121"), A(".0442")
            neg = 6 * (A(9) / 8).sqrt() * te_e * mass_e + 3 * A(".000006") * mass_e**2
            mask = A(".0004") * (
                A("1.5") * (A("7.54").sqrt() + 2 * (te_e**2 + mass_e**2 / 25).sqrt()) + (p_u + 2 * M_s) / (2 * h_r).sqrt()
            ) + A("1.5") * A("2e-7") + 3 * (A(".00078") * X_b + A(".00201") * Y_b)
            shift = 3 * h_r / (2 * l_r) * (p_u + M_s) ** 2
            marg = b_lo - ue - neg - mask - shift
            if marg > A(".0005"):
                rs.append((x_m + 0.5 * dx) / 1000.0)
                b_trials.append(float(b_lo))
                margins.append(float(marg))
                errs_ue.append(float(ue))
                errs_mask.append(float(mask))
                errs_other.append(float(neg + shift))
                break
            if dx > 1:
                dx //= 2
            else:
                h_m //= 2
        x_m += dx
    return (
        np.array(rs), np.array(b_trials), np.array(margins),
        np.array(errs_ue), np.array(errs_mask), np.array(errs_other),
    )


def plot_flux_bridge() -> None:
    r, b_u, marg, ue, mask, other = compute_bridge_profile()
    fig, ax, bx = pair("Certified flux lower bound (0.03\u20132.14 $a_0$)", "Error budget fraction across shells")

    ax.set_yscale("log")
    ax.plot(r, b_u, color=GRAY, lw=1.35, ls="--", label=r"Trial flux $b_r(u)$")
    ax.plot(r, marg, color=BLUE, lw=1.65, label=r"Certified lower bound on $b_r(\Psi)$")
    ax.fill_between(r, 3e-4, marg, color=TEAL, alpha=0.14, lw=0)
    k_min = int(np.argmin(marg))
    ax.scatter([r[k_min]], [marg[k_min]], s=20, color=RED, ec="white", lw=0.6, zorder=5)
    ax.annotate(
        f"min {marg[k_min]:.4f}\nat $r={r[k_min]:.2f}$",
        xy=(r[k_min], marg[k_min]), xytext=(1.08, 0.0012),
        arrowprops=dict(arrowstyle="-|>", color=RED, lw=0.75),
        fontsize=7.3, color=RED,
    )
    ax.set_xlim(0.0, 2.20)
    ax.set_ylim(3e-4, 5.0)
    ax.set_xlabel(r"Radius $r$ ($a_0$)")
    ax.set_ylabel(r"Spherical flux $-\pi r^2\rho'(r)$")
    ax.legend(frameon=False, loc="lower left", fontsize=7.0)

    tot_err = ue + mask + other
    bx.stackplot(
        r, ue / b_u, mask / b_u, other / b_u,
        labels=[r"Slice cross term $U_*M_*$", r"$H^{-1}$ residual mask", "Ion & ramp shift"],
        colors=[BLUE, RED, GRAY], alpha=0.62,
    )
    bx.axhline(1.0, color=INK, lw=0.8, ls="--")
    bx.text(0.15, 0.89, "Strict safety margin", color=TEAL, fontsize=7.5, weight="bold")
    bx.set_xlim(0.03, 2.14)
    bx.set_ylim(0.0, 1.05)
    bx.set_xlabel(r"Radius $r$ ($a_0$)")
    bx.set_ylabel(r"Error fraction of $b_r(u)$")
    bx.legend(frameon=False, loc="upper left", fontsize=7.1, bbox_to_anchor=(0.0, 0.85))
    save(fig, "flux_bridge")


def plot_outer_barrier() -> None:
    # Exact integer Riccati recursion on [2.14, 12]
    S_int = 10**12
    N_int = 10000

    def floor_F(idx: int) -> int:
        den = 25 * idx * idx + 4 * N_int * N_int
        return (
            2
            * S_int
            * (19774 * idx * den - 300000 * N_int * den + 5000000 * idx * idx * N_int)
            // (100000 * idx * den)
        )

    q_val = -45 * S_int // 100
    step = 2 * S_int // N_int
    rs_q, ub_q = [], []
    for idx in reversed(range(214 * N_int // 100, 12 * N_int)):
        high = (abs(q_val) + step) ** 2
        q_val = q_val - ((S_int * floor_F(idx) - high) // (N_int * S_int))
        if idx <= 46000 and idx % 20 == 0:
            r_cur = idx / N_int
            rs_q.append(r_cur)
            ub_q.append(2.0 * (q_val / S_int - 1.0 / r_cur))
    rs_q = np.array(rs_q[::-1])
    ub_q = np.array(ub_q[::-1])

    ccsd_r, ccsd_s = [], []
    with (HERE / "li_slope.csv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            ccsd_r.append(float(row["r_bohr"]))
            ccsd_s.append(float(row["dlogrho_dr"]))
    ccsd_r, ccsd_s = np.array(ccsd_r), np.array(ccsd_s)

    fig, ax, bx = pair(r"Outer Riccati slope bound ($r \geq 2.14\,a_0$)", "Ion-gap screening in radial comparison")
    ax.axhline(0.0, color=INK, lw=0.75)
    ax.axvline(2.14, color=TEAL, lw=0.85, ls=":")
    ax.fill_between(rs_q, ub_q, 0.0, color=TEAL, alpha=0.14, lw=0)
    ax.plot(rs_q, ub_q, color=TEAL, lw=1.65, label="Certified upper bound")
    ax.plot(ccsd_r, ccsd_s, color=BLUE, lw=1.35, ls=(0, (4, 2)), label="CCSD / cc-pCVTZ (ref.)")
    j_sh = int(np.argmax(ccsd_s))
    ax.scatter([ccsd_r[j_sh]], [ccsd_s[j_sh]], s=18, color=BLUE, ec="white", lw=0.6, zorder=5)
    ax.annotate(
        r"$r=2.235$", xy=(ccsd_r[j_sh], ccsd_s[j_sh]), xytext=(2.48, -0.64),
        arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=0.7), fontsize=7.4, color=BLUE,
    )
    ax.text(2.19, 0.045, r"$2.14$", color=TEAL, fontsize=7.5)
    ax.set_xlim(1.85, 4.50)
    ax.set_ylim(-1.05, 0.14)
    ax.set_xlabel(r"Radius $r$ ($a_0$)")
    ax.set_ylabel(r"$\rho'(r)/\rho(r)$ ($a_0^{-1}$)")
    ax.legend(frameon=False, loc="upper right", fontsize=7.1)

    r_pot = np.linspace(1.8, 16.5, 500)
    F_scr = 2.0 * (0.19774 - 3.0 / r_pot + 2.0 * r_pot / (r_pot**2 + 0.16))
    F_bare = 2.0 * (0.19774 - 3.0 / r_pot)
    bx.axhline(0.0, color=INK, lw=0.75)
    bx.plot(r_pot, F_scr, color=TEAL, lw=1.65, label=r"Screened $F(r)$ (with $\mathrm{Li}^+$ gap)")
    bx.plot(r_pot, F_bare, color=GRAY, lw=1.35, ls="--", label=r"Unscreened $2(I-3/r)$")
    bx.fill_between(r_pot, 0.0, F_scr, where=(F_scr > 0), color=TEAL, alpha=0.14, lw=0)
    bx.axvline(2.14, color=RED, lw=0.8, ls=":")
    bx.text(2.50, 0.25, r"Join $2.14$", color=RED, fontsize=7.4)
    bx.set_xlim(1.8, 16.5)
    bx.set_ylim(-2.1, 0.55)
    bx.set_xlabel(r"Radius $r$ ($a_0$)")
    bx.set_ylabel(r"Comparison curvature $F(r)$ ($a_0^{-2}$)")
    bx.legend(frameon=False, loc="lower right", fontsize=7.0)
    save(fig, "outer_barrier")


if __name__ == "__main__":
    plot_flux_bridge()
    plot_outer_barrier()
