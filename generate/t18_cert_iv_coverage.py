"""Collect interval certificates (sign = -1) from certiv_*.json and check that they cover
[lo, hi] without gaps (exact rational comparison of endpoints)."""
import sys, json, glob
from fractions import Fraction as F
lo, hi = F(sys.argv[1]), F(sys.argv[2])
cert = []
for f in sorted(glob.glob(sys.argv[3])):
    d = json.load(open(f))
    if not isinstance(d, dict) or 'results' not in d:
        continue
    for r in d['results']:
        if r.get('Z_sign_certified') == -1 and r['Ra'] < r['Rb']:
            cert.append((F(r['Ra']), F(r['Rb']), r, f))
cert.sort(key=lambda t: (t[0], t[1]))
pos, used = lo, []
for a, b, r, f in cert:
    if a <= pos < b:
        used.append((a, b, r, f)); pos = b
    if pos >= hi:
        break
print(json.dumps({'covered': pos >= hi, 'reached': float(pos), 'n_intervals': len(used),
  'intervals': [{'Ra': float(a), 'Rb': float(b), 'regime': r['regime'], 'A_upper': r['A_upper'], 'D_at_Rb_lower': r['D_at_Rb_lower'],
                 'margin': r['D_at_Rb_lower'] - r['A_upper'], 'gap': r['max_policy_gap'], 'file': f.split('/')[-1]} for a, b, r, f in used]}, indent=1))
