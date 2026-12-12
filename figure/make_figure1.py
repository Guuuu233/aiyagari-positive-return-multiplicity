"""Figure 1 of the T18 short paper.

Inputs (relative paths given on the command line, no absolute paths):
  RESULTS  verifier v2 output results.jsonl (certified bounds; Tables 1-2)
  CURVE    uncertified_A_curve.csv (from compute_uncertified_curve.py; illustration only)
Output: figure1.pdf and figure1.png next to this script.
Usage: python3 make_figure1.py RESULTS CURVE
What is drawn as certified comes ONLY from RESULTS lines with "ok": true.
The numerical curve is drawn dashed grey and labelled uncertified; its crossings
with D(R) are NOT marked, because they are not proven equilibria.
"""
import sys, os, json, csv
from fractions import Fraction as F
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

alpha, delta, L = F(684, 1000), F(9, 10), F(21, 40)
def D(R): return float(alpha * L / ((1 - alpha) * (F(R) - 1 + delta)))
R0, R1, R2, R3 = 1 + 2**-10, 1.109375, 1.5, 2.25
R_AN = float(alpha + (1 - alpha) * (1 - delta))  # 0.7156

res = [json.loads(l) for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
assert all(r['ok'] for r in res) and len(res) == 36, 'expected 36 verified certificates'
iv = sorted([r for r in res if r['kind'] == 'interval'], key=lambda r: r['Ra'])
pt = sorted([r for r in res if r['kind'] == 'point'], key=lambda r: r['Ra'])
assert len(iv) == 32 and len(pt) == 4
curve = [(float(r['R']), float(r['A_numerical_uncertified'])) for r in csv.DictReader(open(sys.argv[2]))]

BLUE, ORANGE, GREY, INK = '#2a64b5', '#c2571a', '#8a8a8a', '#222222'
plt.rcParams.update({'font.size': 8.5, 'font.family': 'serif', 'axes.linewidth': 0.6,
                     'axes.edgecolor': '#666666', 'xtick.color': '#444444', 'ytick.color': '#444444'})
fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.5), gridspec_kw={'width_ratios': [1.55, 1]})

def draw(ax, xlo, xhi, show_points):
    import numpy as np
    xs = np.linspace(xlo, xhi, 600)
    # existence intervals (Theorem 1(i)): alternate shading, boundaries marked
    if show_points:
        for k, (a, b) in enumerate([(R0, R1), (R1, R2), (R2, R3)]):
            ax.axvspan(a, b, color=ORANGE, alpha=0.10 if k % 2 == 0 else 0.20, lw=0, zorder=0)
    # analytic exclusion region
    ax.axvspan(xlo, R_AN, facecolor='none', edgecolor='#bbbbbb', hatch='////', lw=0, zorder=0)
    # uncertified numerical curve
    cx = [c for c in curve if xlo <= c[0] <= xhi]
    ax.plot([c[0] for c in cx], [c[1] for c in cx], ls=(0, (4, 2)), color=GREY, lw=1.0, zorder=2,
            label='numerical $A(R)$, not certified')
    # demand
    ax.plot(xs, [D(x) for x in xs], color=INK, lw=1.3, zorder=3, label='capital demand $D(R)$')
    # interval certificates: certified upper bound on mean assets over each interval
    first = True
    for r in iv:
        if r['Rb'] < xlo or r['Ra'] > xhi: continue
        ax.plot([r['Ra'], r['Rb']], [r['A_upper']] * 2, color=BLUE, lw=2.0, solid_capstyle='butt', zorder=4,
                label='certified upper bound, interval (32)' if first else None)
        first = False
    if show_points:
        offs = {0: (-0.06, -0.07), 1: (0.07, 0.06), 2: (0.0, -0.07), 3: (0.0, 0.06)}
        for k, r in enumerate(pt):
            # the certified range [A_lower, A_upper] is narrower than the marker (width <= 0.012)
            ax.plot([r['Ra']], [(r['A_lower'] + r['A_upper']) / 2], marker='D', ms=4.5, color=BLUE,
                    mec='white', mew=0.8, ls='none', zorder=6,
                    label='certified bounds at $R_0,\\dots,R_3$ (sign shown)' if k == 0 else None)
            sgn = '$A<D$' if r['verified_sign'] < 0 else '$A>D$'
            dx, dy = offs[k]
            ax.text(r['Ra'] + dx, (r['A_lower'] + r['A_upper']) / 2 + dy, sgn, fontsize=7,
                    color=BLUE, ha='center', va='center', zorder=6)
    ax.set_xlim(xlo, xhi)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.grid(axis='y', color='#e6e6e6', lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel('gross return on saving $R$')

ax = axes[0]; draw(ax, 0.70, 2.35, True)
ax.set_ylim(0.45, 2.0); ax.set_ylabel('mean assets / capital demand ($w=1$)')
ax.axvline(1.0, color='#999999', lw=0.6, ls=':', zorder=1)
ax.text(1.0, 1.93, '$R=1$', ha='right', va='top', fontsize=7.5, color='#555555', rotation=90)
for x, lab in [(R0, '$R_0$'), (R1, '$R_1$'), (R2, '$R_2$'), (R3, '$R_3$')]:
    ax.text(x, 0.47, lab, ha='center', va='bottom', fontsize=7.5, color='#555555')
ax.text(1.68, 1.62, 'a steady state is proved\nin each shaded interval', fontsize=7.5, color='#7a3a10', ha='center')
ax.set_title('(a) Certified signs and existence intervals', fontsize=8.5, loc='left')


ax = axes[1]; draw(ax, 0.70, 1.002, False)
ax.set_ylim(0.85, 1.95)
ax.annotate('analytic exclusion\n($R<0.7156$)', xy=(0.712, 0.90), xytext=(0.74, 0.90), fontsize=6.8, color='#555555', va='center',
            arrowprops=dict(arrowstyle='-', color='#999999', lw=0.6))
ax.set_title('(b) No steady state with $R\\leq R_0=1+2^{-10}$', fontsize=8.5, loc='left')

h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, fontsize=7.2, frameon=False)
fig.tight_layout(rect=(0, 0.11, 1, 1))
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, 'figure1.pdf')); fig.savefig(os.path.join(here, 'figure1.png'), dpi=200)
print('ok')
