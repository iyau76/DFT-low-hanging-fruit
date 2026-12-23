"""Draw the four-configuration exchange and the Gaussian variational example.

No external data files are required. The numerical curves are trial-state
energies, computed using two radial generalized Gauss-Laguerre quadratures.
The dashed bound in the second figure follows from exact Gaussian integrals.
"""
from pathlib import Path
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.special import roots_genlaguerre, gamma
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
INK, BLUE, RED, GRAY, TEAL = "#152636", "#1261a0", "#ba461f", "#51657a", "#1b7868"
plt.rcParams.update({"font.size": 8.6, "font.family": "DejaVu Sans",
    "mathtext.fontset": "stix", "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": .65, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 3,
    "ytick.major.size": 3, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.labelsize": 9, "lines.linewidth": 1.55, "axes.axisbelow": True,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "four-configurations",
    "path.simplify": False, "pdf.compression": 9})


def pair(titles, height=2.65):
    fig, axes = plt.subplots(1, 2, figsize=(6.36, height))
    fig.subplots_adjust(left=.105, right=.977, top=.80, bottom=.21, wspace=.38)
    for j, (ax, title) in enumerate(zip(axes, titles)):
        fig.text(.015+.505*j, .925, 'ab'[j], fontsize=11, weight='bold', va='center')
        fig.text(.055+.505*j, .925, title, fontsize=9.25, weight='bold', va='center')
        ax.grid(axis='y', color='#d8e0e6', lw=.52)
    return fig, *axes


def save(fig, name):
    for kind in ("pdf", "svg", "png"):
        meta = {"pdf": {"CreationDate": None, "ModDate": None},
                "svg": {"Date": None}, "png": {}}[kind]
        path = HERE / (name + "." + kind)
        fig.savefig(path, dpi=360, metadata=meta)
        if kind == "svg":
            lines = path.read_text(encoding="utf8").splitlines()
            path.write_text("\n".join(line.rstrip() for line in lines) + "\n",
                            encoding="utf8", newline="\n")
    plt.close(fig)


def exchange():
    fig, ax, table = pair(("Exchange the pairings", "Move probability at four corners"), 2.48)
    ax.set_position([.03, .08, .45, .76])
    ax.set_aspect('equal')
    ax.axis('off')
    p = np.array([[-.62, .36], [.62, -.36]])
    q = np.array([[-.60, -.36], [.60, .36]])
    for i in range(2):
        for j in range(2):
            color = RED if i == j else BLUE
            ax.plot([p[i, 0], q[j, 0]], [p[i, 1], q[j, 1]], c=color,
                    lw=2, ls='-' if i == j else (0, (4, 2)), zorder=1)
    for i in range(2):
        ax.scatter(*p[i], s=49, c=INK, marker='o', zorder=3)
        ax.scatter(*q[i], s=55, facecolor='white', edgecolor=INK, marker='s', zorder=3)
        ax.text(p[i, 0]+(-.09 if i == 0 else .09), p[i, 1]+.12, rf'$X_{i+1}$', ha='center')
        ax.text(q[i, 0]+(-.09 if i == 0 else .09), q[i, 1]+.12, rf'$Y_{i+1}$', ha='center')
    costs = 1/np.linalg.norm(p[:, None, :]-q[None, :, :], axis=-1)
    old = np.trace(costs)
    new = costs[0, 1]+costs[1, 0]
    ax.text(0, -.70, f"Original pairing: {old:.3f} Ha", color=RED, ha='center')
    ax.text(0, -.87, f"Exchanged pairing: {new:.3f} Ha", color=BLUE, ha='center')
    ax.set(xlim=(-1.04, 1.04), ylim=(-1., .72))

    table.set_position([.54, .10, .43, .72])
    table.axis('off')
    table.set(xlim=(-.72, 2.52), ylim=(-.88, 2.40))
    for i in range(2):
        for j in range(2):
            x, y = j+.5, 1.5-i
            color = RED if i == j else BLUE
            table.add_patch(Rectangle((j, 1-i), 1, 1, facecolor=color,
                            alpha=.11, edgecolor='none'))
            table.text(x, y+.12, r'$-\eta$' if i == j else r'$+\eta$',
                       color=color, fontsize=14, weight='bold', ha='center')
            table.text(x, y-.24, rf'$V_{{{i+1}{j+1}}}={costs[i,j]:.2f}$',
                       fontsize=8.6, ha='center')
    for i in range(3):
        table.plot([0, 2], [i, i], color=GRAY, lw=.55)
        table.plot([i, i], [0, 2], color=GRAY, lw=.55)
    for i in range(2):
        table.text(i+.5, 2.16, rf'$Y_{i+1}$', ha='center')
        table.text(-.22, 1.5-i, rf'$X_{i+1}$', ha='center')
        table.text(2.23, 1.5-i, '0', ha='center', color=TEAL, weight='bold')
        table.text(i+.5, -.23, '0', ha='center', color=TEAL, weight='bold')
    table.text(2.29, 2.16, r'$\Sigma_Y$', color=TEAL, ha='center', fontsize=8)
    table.text(-.23, -.23, r'$\Sigma_X$', color=TEAL, ha='center', fontsize=8)
    table.text(1, -.60, rf'$\Delta V=-{old-new:.3f}\,\eta$ Ha', ha='center', fontsize=10)
    save(fig, "exchange")


CENTER = 2**(-1.5)


def coulomb(a, b):
    return 2/np.sqrt(np.pi)*np.sqrt(a*b/(a+b))


I = CENTER**2*(coulomb(2, 2)-2*coulomb(2, 1)+coulomb(1, 1))
G = 2*(3**(-1.5)-CENTER**2)*6*3**(-2.5)
KAPPA = G/4


def kinetic_quadrature(order):
    z, w = roots_genlaguerre(order, .5)
    w /= gamma(1.5)
    f = np.exp(-z)-CENTER
    df = 4*z*np.exp(-2*z)
    g = f[:, None]*f[None, :]
    weighted_grad = (df[:, None]*f[None, :]**2
                     + f[:, None]**2*df[None, :])*(w[:, None]*w[None, :])

    def delta_t(t):
        return t*t/8*np.sum(weighted_grad/(1+t*g))

    return delta_t


def gaussian():
    delta_t = kinetic_quadrature(64)
    check = kinetic_quadrature(96)
    t = np.linspace(-.5, .5, 151)
    assert max(abs(delta_t(x)-check(x)) for x in t) < 2e-12
    fig, ax, bx = pair(("Kinetic cost and Coulomb gain", "Energy below the tangent"), 2.65)
    k = np.array([delta_t(x) for x in t])*1000
    ax.axhline(0, c=GRAY, lw=.65)
    ax.plot(t, k, c=RED, label=r'$T_t-T_0$')
    ax.plot(t, 1000*t*I, c=BLUE, label=r'$V_t-V_0$')
    ax.plot(t, k+1000*t*I, c=INK, label=r'$\Delta(T+V)$')
    b = I/(2*KAPPA)
    ax.scatter([-b], [1000*(delta_t(-b)-b*I)], c=INK, s=22, zorder=5)
    ax.set(xlim=(-.5,.5), xlabel=r'Amplitude parameter $t$', ylabel='Energy change (mHa)',
           xticks=[-.5, -.25, 0, .25, .5])
    ax.legend(frameon=False, loc='upper left', fontsize=7.8)
    coupling = np.linspace(0, 1, 151)
    quadratic = -1000*I*I/(4*KAPPA)*coupling**2
    line = np.array([delta_t(-b*lam)-b*lam**2*I for lam in coupling])*1000
    best = np.array([minimize_scalar(lambda x: delta_t(x)+lam*x*I,
                     bounds=(-.5, .5), method='bounded', options={'xatol':1.e-12}).fun
                     for lam in coupling])*1000
    assert np.all(line <= quadratic+1e-12)
    bx.axhline(0, c=GRAY, lw=.85)
    bx.fill_between(coupling, quadratic, 0, color=RED, alpha=.1)
    bx.plot(coupling, quadratic, c=RED, ls=(0, (4, 2)), label='Analytic bound')
    bx.plot(coupling, line, c=BLUE, label=r'Trial $t=-b\lambda$')
    bx.plot(coupling, best, c=INK, ls=':', label=r'Best over $|t|\leq0.5$')
    bx.set(xlim=(0, 1), xlabel=r'Coupling $\lambda$', ylabel='Energy relative to tangent (mHa)')
    bx.legend(frameon=False, loc='lower left', fontsize=7.8)
    save(fig, 'gaussian')
    print(f'I={I:.12g} G={G:.12g} b={b:.12g}, analytic deficit={-quadratic[-1]:.8f} mHa, '
          f'trial deficit={-line[-1]:.8f} mHa, best trial deficit={-best[-1]:.8f} mHa')


if __name__ == '__main__':
    exchange()
    gaussian()
