"""Uncertified numerical A(R) curve for Figure 1 (illustration only, NOT part of Theorem 1).

Uses the stage-A floating-point solver t18_aiyagari.py (policy iteration on a curved
asset grid + direct stationary distribution). Writes uncertified_A_curve.csv.
Usage: python3 compute_uncertified_curve.py PATH_TO_t18_aiyagari_DIR [n_grid]
"""
import sys, os, csv
import numpy as np
sys.path.insert(0, os.path.abspath(sys.argv[1]))
from t18_aiyagari import a_of_R, two_state
n = int(sys.argv[2]) if len(sys.argv) > 2 else 800
beta, gam = 0.3, 8.0
e, P = two_state(0.05, 0.99, 0.99)
Rs = np.unique(np.concatenate([np.linspace(0.70, 1.00, 61), np.linspace(1.0, 1.4, 81),
                               np.linspace(1.4, 2.4, 101)]))
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'uncertified_A_curve.csv')
with open(out, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['R', 'A_numerical_uncertified', 'n_grid'])
    for R in Rs:
        A = a_of_R(float(R), beta, gam, e, P, n=n)[0]
        w.writerow([f'{R:.6f}', f'{A:.8f}', n])
print('wrote', out, len(Rs), 'points')
