"""Draw the physical model and quantitative enclosure from the integer trial.

Python 3 with NumPy and Matplotlib. Run python -I -B figures/make_figures.py.
The schematic model and floating-point plotting coordinates are illustrative;
evaluate() performs the exact finite arithmetic for the quoted enclosure.
"""
from pathlib import Path
from fractions import Fraction as F
import os
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from certify import evaluate
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, BLUE, RED, TEAL, GRAY = '#152636', '#1261a0', '#ba461f', '#1b7868', '#687a88'
plt.rcParams.update({
    'font.size': 8.6, 'font.family': 'DejaVu Sans', 'mathtext.fontset': 'stix',
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .65,
    'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK, 'ytick.color': INK, 'xtick.major.size': 3,
    'ytick.major.size': 3, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'axes.labelsize': 9, 'lines.linewidth': 1.55, 'axes.axisbelow': True,
    'pdf.fonttype': 42, 'svg.fonttype': 'path', 'svg.hashsalt': 'critical-charge',
    'path.simplify': False, 'pdf.compression': 9,
})


def pair(left, right, height=2.62):
    fig, axes = plt.subplots(1, 2, figsize=(6.36, height))
    fig.subplots_adjust(left=.106, right=.975, top=.82, bottom=.20, wspace=.43)
    for j, (ax, title) in enumerate(zip(axes, (left, right))):
        fig.text(.018 + .50*j, .93, 'ab'[j], fontsize=11, weight='bold', va='center')
        fig.text(.059 + .50*j, .93, title, fontsize=9, weight='bold', va='center')
        ax.grid(axis='y', color='#d8e0e6', lw=.52)
    return fig, *axes


def save(fig, name):
    for kind in ('pdf', 'svg', 'png'):
        meta = {'pdf': {'CreationDate': None, 'ModDate': None},
                'svg': {'Date': None}, 'png': {}}[kind]
        path = HERE / (name + '.' + kind)
        fig.savefig(path, dpi=360, metadata=meta)
        if kind == 'svg':
            lines = path.read_text(encoding='utf8').splitlines()
            path.write_text('\n'.join(line.rstrip() for line in lines) + '\n',
                            encoding='utf8', newline='\n')
    plt.close(fig)


def physical_model(g):
    fig, ax, shell = pair('Direct potential of the outer electron',
                          'A distant component in two norms')
    radius = np.linspace(1.25, 16, 500)
    core = 1/radius - np.exp(-2*radius)*(1+1/radius)
    ax.axhline(0, color=GRAY, lw=.8)
    ax.plot(radius, -1/radius + core, color=GRAY, ls='--', label='$b=1$')
    ax.plot(radius, -1/radius + g*core, color=BLUE, label='$b=g$ (trial)')
    ax.plot(radius, (g-1)/radius, color=TEAL, ls=':', label='$(g-1)/r$')
    ax.set(xlim=(1.25, 16), ylim=(-.155, .048), xlabel='Scaled radius $r$',
           ylabel='Potential (scaled a.u.)')
    ax.legend(loc='lower right', frameon=False, fontsize=8)
    ax.annotate('positive tail', xy=(6.5, (g-1)/6.5), xytext=(8.5, -.037),
                color=BLUE, arrowprops={'arrowstyle': '->', 'color': BLUE, 'lw': .75})

    R = np.geomspace(3, 100, 300)
    shell.fill_between(R, 1/(R+2), 1/(R-1), color=BLUE, alpha=.22,
                       label='Allowed $\u2225f_R\u2225_V^2$')
    shell.plot(R, 1/R, color=BLUE, lw=1.05, ls=':')
    shell.axhline(1., color=RED, label='Ordinary $\u2225f_R\u2225_2^2$')
    shell.set(xscale='log', yscale='log', xlim=(3, 100), ylim=(.008, 1.6),
              xlabel='Inner edge $R$ of the outer shell', ylabel='Squared norm')
    shell.set_xticks([3, 10, 30, 100], ['3', '10', '30', '100'])
    shell.legend(loc='upper right', bbox_to_anchor=(1., .84), frameon=False, fontsize=8)
    shell.annotate('$V=1/d$ suppresses\nremote probability', xy=(32, 1/32), xytext=(4.2, .016),
                   color=BLUE, arrowprops={'arrowstyle': '->', 'color': BLUE, 'lw': .75})
    save(fig, 'mechanism')


def enclosure(lo, hi, b_lower, details):
    fig, ax, bx = pair('Two-sided critical charge enclosure',
                       'Bound on critical repulsion')
    z_origin = F('0.911028224')
    z_ref = F('0.91102822407725573')
    offset = lambda z: float((z-z_origin)*10**9)
    left, right, benchmark = [offset(v) for v in (lo, hi, z_ref)]
    ax.axvspan(left, right, fc=BLUE, alpha=.10, ec='none')
    ax.plot([left, right], [.54, .54], color=BLUE, lw=4.5,
            solid_capstyle='butt')
    ax.plot([left, right], [.54, .54], '|', color=BLUE, ms=12, mew=1.7)
    ax.plot(benchmark, .29, 'D', color=RED, ms=4.2)
    ax.annotate('Estienne et al.\nnumerical value', (benchmark, .29), (-3.1, .10),
                ha='right', va='center', color=RED,
                arrowprops={'arrowstyle': '-', 'color': RED, 'lw': .75})
    ax.text((left+right)/2, .76, 'Width $1.34\\times10^{-8}$', ha='center', color=BLUE)
    ax.text(left+.1, .40, 'no binding\nbelow', ha='left', va='top', color=BLUE)
    ax.text(right+.1, .67, 'binding\nabove', ha='left', va='center', color=TEAL)
    ax.set(xlim=(-14.5, 4), ylim=(0, 1), xlabel=r'$(Z-0.911028224)\times10^9$')
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)

    trial_B = float(1/details['mu'])
    b_req, b_bound = .245, float(b_lower)
    bx.axvspan(b_req, b_bound, color=TEAL, alpha=.12)
    bx.axvline(b_req, color=GRAY, ls='--', lw=1)
    bx.axvline(b_bound, color=TEAL, lw=1.3)
    bx.axvline(trial_B, color=BLUE, lw=1.3)
    bx.annotate('', xy=(b_bound, .46), xytext=(trial_B, .46),
                arrowprops={'arrowstyle': '->', 'color': BLUE, 'lw': 1.3})
    bx.text((b_bound+trial_B)/2, .51, 'normalization\nerror budget', ha='center',
            va='bottom', color=BLUE, fontsize=8)
    bx.text(b_req+.000003, .13, '0.245\nneeded', ha='left', color=GRAY, fontsize=8)
    bx.text(b_bound+.000003, .80, '0.24503669\ncertified', ha='left', color=TEAL)
    bx.text(trial_B-.000004, .22, '0.24518906\ntrial estimate', ha='right', color=BLUE)
    bx.set(xlim=(.244985, .245215), ylim=(0, 1), xlabel='Scaled expectation $B$')
    bx.set_xticks([.245, .2451, .2452], ['0.2450', '0.2451', '0.2452'])
    bx.set_yticks([])
    bx.spines['left'].set_visible(False)
    save(fig, 'certificate')


if __name__ == '__main__':
    details = {}
    lo, hi, b_lower = evaluate(details)
    physical_model(float(details['g']))
    enclosure(lo, hi, b_lower, details)
