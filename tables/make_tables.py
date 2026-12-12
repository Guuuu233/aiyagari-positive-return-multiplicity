"""Generate the LaTeX bodies of Tables 1 and 2 from the verifier output.
Usage: python3 make_tables.py RESULTS.jsonl OUTDIR  -> OUTDIR/table1_rows.tex, OUTDIR/table2_rows.tex
Rounding is for display only; the verifier compares exact rationals."""
import sys, json, os
from fractions import Fraction as F
alpha, delta, L = F(684, 1000), F(9, 10), F(21, 40)
def D(R): return alpha * L / ((1 - alpha) * (F(R) - 1 + delta))
res = [json.loads(l) for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
assert len(res) == 36 and all(r['ok'] for r in res)
iv = sorted([r for r in res if r['kind'] == 'interval'], key=lambda r: r['Ra'])
pt = sorted([r for r in res if r['kind'] == 'point'], key=lambda r: r['Ra'])
def ep(x):
    s = repr(float(x)); return s
def row(r):
    m = r['D_at_Rb'] - r['A_upper']
    assert abs(r['D_at_Rb'] - float(D(F(r['Rb'])))) < 1e-12 and m > 0 and r['verified_sign'] == -1
    reg = 'T' if r['regime'] == 'trunc' else '$\\kappa$'
    return f"$[{ep(r['Ra'])},\\,{ep(r['Rb'])}]$ & {reg} & {r['A_upper']:.4f} & {r['D_at_Rb']:.4f} & {m:.4f}"
half = 16
lines = []
for k in range(half):
    lines.append(row(iv[k]) + ' & ' + row(iv[k + half]) + ' \\\\')
out = sys.argv[2]
open(os.path.join(out, 'table1_rows.tex'), 'w').write('\n'.join(lines) + '\n\\bottomrule\n')
names = ['$R_0=1+2^{-10}$', '$R_1=1.109375$', '$R_2=1.5$', '$R_3=2.25$']
L2 = []
for nm, r in zip(names, pt):
    Dv = float(D(F(r['Ra'])))
    s = '$-$' if r['verified_sign'] < 0 else '$+$'
    if r['verified_sign'] < 0: assert r['A_upper'] < Dv
    else: assert r['A_lower'] > Dv
    n0 = r['policy_checks']['state0']['nodes']; n1 = r['policy_checks']['state1']['nodes']
    L2.append(f"{nm} & {r['A_lower']:.6f} & {r['A_upper']:.6f} & {Dv:.6f} & {s} & {n0:,} / {n1:,} \\\\".replace(',', '{,}'))
open(os.path.join(out, 'table2_rows.tex'), 'w').write('\n'.join(L2) + '\n\\bottomrule\n')
mins = min(iv, key=lambda r: r['D_at_Rb'] - r['A_upper'])
print('min margin', mins['Ra'], mins['Rb'], mins['D_at_Rb'] - mins['A_upper'], (mins['D_at_Rb'] - mins['A_upper']) / mins['D_at_Rb'])
print('max abar', max(r['abar'] for r in res), 'max Na', max(r['Na'] for r in res))
