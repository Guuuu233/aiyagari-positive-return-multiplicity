#!/usr/bin/env python3
"""Independent verifier for the T18 sign certificates (Aiyagari model, beta=0.3, gamma=8,
e in {1/20, 1}, P(stay)=99/100, delta=9/10, alpha=684/1000).

Design goals
------------
* Self-contained: standard library + numpy only; shares no code with the search programs.
* No solving: the certificate supplies candidate consumption functions (c_hi, c_lo), node
  witnesses (U, L) and the chain step counts; this program only CHECKS inequalities.
* EXACT arithmetic everywhere that matters: every float in a certificate is a dyadic rational
  and is converted exactly to a Python integer scaled by 2^S.  Model constants are exact
  rationals.  Node tests, cell tests, kappa/support conditions, chain index maps, chain mass
  propagation (integer masses with directed rounding) and the final comparison with capital
  demand are all done in exact integer / rational arithmetic.  No floating-point rounding
  assumption enters any check.  (numpy is used only to decode the file and for int64
  additions/divisions in the chain step, which are exact because all values stay < 2^63.)

What is checked for one certificate on R in [Ra, Rb] (Ra = Rb for a point certificate)
---------------------------------------------------------------------------------------
Notation: x = cash on hand, state i in {0,1}, e_0 = 1/20, e_1 = 1, u'(c) = c^-8.
Candidates c(., i) are piecewise linear through (x_k, c_k), x_k = x0 + k h, k = 0..n-1,
with tails for x > X = x_{n-1}:  c_hi(x) = c_hi(X) + (x - X);  c_lo(x) = max(c_lo(X), kappa x)
('kappa' regime).  In the 'trunc' regime no tail may ever be evaluated (checked).

 (S) structure: c nondecreasing, 0 < c_k <= x_k for all k (so 0 < c <= x everywhere).
 (K) regime conditions.
     kappa: kappa > 0, (1-kappa)^8 Ra^7 >= beta  [=> K_R(kappa x) >= kappa x for all R >= Ra],
            theta = (1-kappa) Rb < 1, abar = (1-kappa)/(1-theta); c_lo(x_k) >= kappa x_k for k >= k0;
     trunc: Rb < 1, abar = 1/(1-Rb), X (1-Rb) >= 1.
 (N) node tests for k = k0..n-1 (x_{k0} <= e_i < x_{k0+1}), for every R in [Ra, Rb]:
     upper  (K_R c_hi)(x_k, i) <= U_k : U_k >= x_k, or U_k^-8 <= beta Ra sum_j P_ij c_hi(Rb (x_k-U_k)+e_j, j)^-8
     lower  (K_R c_lo)(x_k, i) >= L_k : L_k <= x_k and L_k^-8 >= beta Rb sum_j P_ij c_lo(Ra (x_k-L_k)+e_j, j)^-8
 (C) cell tests on every [x_k, x_{k+1}], k = k0..n-2 (K_R c is nondecreasing and x - K_R c is
     nondecreasing):  c_hi(x) >= min(U_{k+1}, U_k + x - x_k)  and  c_lo(x) <= max(L_k, L_{k+1} - (x_{k+1} - x)),
     checked exactly at the two cell ends and at the single breakpoint (both sides are linear between).
 (T) tails (kappa regime): U_{n-1} <= c_hi(X), L_{n-1} >= c_lo(X).
 (M) chain: index maps on a = k ha, k = 0..Na-1, (Na-1) ha >= abar,
       ih[k] = ceil((Rb a + e_i - c_lo(Ra a + e_i)) / ha),  il[k] = floor(max(Ra a + e_i - c_hi(Rb a + e_i), 0) / ha),
     ih <= Na-1; integer masses (unit 2^-56): upper chain starts with 1/2 at the top in each income
     state and rounds up, lower chain starts with 1/2 at 0 and rounds down; P entries exactly 99/100, 1/100.
     A_up = mean of the upper chain after n_upper steps, A_lo = mean of the lower chain after n_lower steps.
 (Z) sign: -1 if A_up < D(Rb), +1 if A_lo > D(Ra), with D(R) = alpha L / ((1-alpha)(R-1+delta)), L = 21/40.

Usage
-----
  python3 -I verify_cert.py --prove CERTDIR           check every certificate listed in CERTDIR/MANIFEST.json
                                                      (file size and SHA-256 first), verify them all, and
                                                      derive the theorem from the results of THIS run only
  python3 -I verify_cert.py CERT.t18c [...]           verify certificates, print JSON lines
  python3 -I verify_cert.py --theorem RESULTS.jsonl   summarize a results log; NOT a verification (the log
                                                      is not re-checked), so its output says so
Options: --out FILE (append JSON lines), --jobs N (parallel processes).

Version 2 (2026-12-12, after the Gate 1 review): explicit checks h > 0, ha > 0, n >= 2, Na >= 2,
0 <= k0 < n-1, kind in {interval, point}, Ra = Rb for point certificates; an exact a-priori bound on
the chain mass (2^56 + 4 Na t < floor(2^63/100), checked before propagation); the --prove mode.
No check of version 1 was weakened.  (N) and (C) at k = k0 use the Coleman root equation extended to
all x > 0 (paper, Appendix A.1); next-period cash R (x - v) + e_j >= e_j stays in the candidates' domain.
"""
import sys, os, json, lzma, hashlib, time, platform
from fractions import Fraction as F
from math import gcd

if not __debug__:
    raise SystemExit('do not run with python -O')

import numpy as np

S = 96                                  # all certificate floats are integer multiples of 2^-S (checked)
TWO_S = 1 << S
BETA = F(3, 10)
P = [[F(99, 100), F(1, 100)], [F(1, 100), F(99, 100)]]
PNUM = [[99, 1], [1, 99]]               # P_ij = PNUM[i][j] / 100
E = [F(1, 20), F(1)]
ENUM20 = [1, 20]                        # e_j = ENUM20[j] / 20
DELTA = F(9, 10)
ALPHA = F(684, 1000)
LBAR = (E[0] + E[1]) / 2                # stationary labour supply, pi = (1/2, 1/2) since P is symmetric
UNIT_EXP = 56                           # chain mass unit 2^-56

class VerifyError(Exception):
    pass

def need(cond, msg):
    if not cond:
        raise VerifyError(msg)

def demand(R):
    return ALPHA * LBAR / ((1 - ALPHA) * (R - 1 + DELTA))

def scaled(f):
    """Exact integer f * 2^S for a finite float f >= 0 (raises if f is not a multiple of 2^-S)."""
    num, den = float(f).as_integer_ratio()
    need(num >= 0, 'negative value where a nonnegative one is required')
    need(TWO_S % den == 0, 'float finer than 2^-S; increase S')
    return num * (TWO_S // den)

def hexf(s):
    return float.fromhex(s)

# ---------------------------------------------------------------------------------------------
def read_cert(path):
    raw = lzma.decompress(open(path, 'rb').read())
    nl = raw.index(b'\n')
    hdr = json.loads(raw[:nl])
    need(hdr.get('format') == 't18c-1', 'unknown format')
    n = hdr['n']
    body = raw[nl + 1:]
    need(len(body) == 8 * n * len(hdr['arrays']), 'body length mismatch')
    arrs = {}
    for t, name in enumerate(hdr['arrays']):
        d = np.frombuffer(body, dtype='<u8', count=n, offset=8 * n * t)
        bits = np.cumsum(np.cumsum(d, dtype=np.uint64), dtype=np.uint64)
        a = bits.view('<f8')
        need(hashlib.sha256(a.astype('<f8').tobytes()).hexdigest() == hdr['array_sha256'][name],
             f'array {name} does not match its recorded SHA256')
        need(bool(np.all(np.isfinite(a))), f'array {name} has non-finite entries')
        arrs[name] = a
    return hdr, arrs

class PL:
    """Exact evaluation of a piecewise-linear candidate (scaled-int nodes) at a positive rational y."""
    def __init__(self, Cs, X0, Hs, kind, regime, Ks, Xs):
        self.C, self.X0, self.Hs, self.kind, self.regime, self.K, self.Xs = Cs, X0, Hs, kind, regime, Ks, Xs
        self.n = len(Cs)
        self.hexp = None

    def eval(self, yn, yd):
        """c(y) for y = yn/yd (yn, yd > 0 ints). Returns (A, B) with c = A/B, B > 0."""
        # position (y - x0)/h = (yn 2^S - X0 yd) / (yd Hs)
        num = yn * TWO_S - self.X0 * yd
        need(num >= 0, 'candidate evaluated below the grid')
        M = yd * self.Hs
        k, r = divmod(num, M)
        n = self.n
        if k < n - 1:
            Ck = self.C[k]
            return Ck * M + (self.C[k + 1] - Ck) * r, TWO_S * M
        if k == n - 1 and r == 0:
            return self.C[n - 1], TWO_S
        # beyond X
        need(self.regime == 'kappa', 'trunc regime: candidate evaluated beyond X')
        if self.kind == 'hi':
            return (self.C[n - 1] - self.Xs) * yd + yn * TWO_S, TWO_S * yd
        return max(self.C[n - 1] * yd, self.K * yn), TWO_S * yd

def verify(path, log=None):
    t0 = time.time()
    hdr, arr = read_cert(path)
    regime = hdr['regime']
    Raf, Rbf = hexf(hdr['Ra']), hexf(hdr['Rb'])
    RA, RB = scaled(Raf), scaled(Rbf)
    Ra, Rb = F(RA, TWO_S), F(RB, TWO_S)
    need(Ra <= Rb, 'Ra > Rb')
    need(hdr['kind'] in ('interval', 'point'), 'unknown certificate kind')
    if hdr['kind'] == 'point':
        need(RA == RB, 'point certificate needs Ra = Rb')
    need(Ra > 1 - DELTA and BETA * Rb < 1, 'interval outside the model domain (1-delta, 1/beta)')
    x0f, hf = hexf(hdr['x0']), hexf(hdr['h'])
    X0, Hs = scaled(x0f), scaled(hf)
    need(Hs > 0 and Hs & (Hs - 1) == 0, 'h must be a positive power of two')
    n = hdr['n']
    need(isinstance(n, int) and n >= 2, 'grid needs at least two nodes')
    xs = [X0 + k * Hs for k in range(n)]           # exact grid (scaled)
    Xs = xs[-1]
    Ks = scaled(hexf(hdr['kappa']))
    res = {'file': os.path.basename(path), 'kind': hdr['kind'], 'regime': regime, 'Ra': Raf, 'Rb': Rbf,
           'claimed_sign': hdr['claimed_sign'], 'n': n}
    C = {name: [scaled(v) for v in arr[name].tolist()] for name in hdr['arrays']}

    # (S) structure
    for name in ('chi0', 'chi1', 'clo0', 'clo1'):
        c = C[name]
        need(c[0] > 0, f'{name}: c(x0) <= 0')
        need(all(c[k] <= c[k + 1] for k in range(n - 1)), f'{name}: not nondecreasing')
        need(all(c[k] <= xs[k] for k in range(n)), f'{name}: c > x at a node')

    # (K) regime conditions and support bound
    if regime == 'kappa':
        kap = F(Ks, TWO_S)
        need(0 < kap < 1, 'kappa not in (0,1)')
        need((1 - kap) ** 8 * Ra ** 7 >= BETA, 'kappa too large: (1-kappa)^8 Ra^7 < beta')
        theta = (1 - kap) * Rb
        need(theta < 1, 'theta >= 1')
        abar = (1 - kap) / (1 - theta)
    elif regime == 'trunc':
        need(Rb < 1, 'trunc regime needs Rb < 1')
        abar = 1 / (1 - Rb)
        need(F(Xs, TWO_S) * (1 - Rb) >= 1, 'trunc regime needs X (1-Rb) >= 1')
    else:
        raise VerifyError('unknown regime')
    res['abar'] = float(abar)

    counts = {}
    for i in range(2):
        chi = PL(C[f'chi{i}'], X0, Hs, 'hi', regime, Ks, Xs)
        clo = PL(C[f'clo{i}'], X0, Hs, 'lo', regime, Ks, Xs)
        cand_hi = [PL(C[f'chi{j}'], X0, Hs, 'hi', regime, Ks, Xs) for j in range(2)]
        cand_lo = [PL(C[f'clo{j}'], X0, Hs, 'lo', regime, Ks, Xs) for j in range(2)]
        Uu, Ll = C[f'U{i}'], C[f'L{i}']
        chs, cls = C[f'chi{i}'], C[f'clo{i}']
        # k0: x_{k0} <= e_i < x_{k0+1}
        eiS = F(ENUM20[i], 20) * TWO_S
        k0 = int((eiS - X0) // Hs)
        need(0 <= k0 < n - 1, 'e_i outside [x_0, X): k0 out of range')
        need(xs[k0] <= eiS < xs[k0 + 1], 'k0 misplaced')
        if regime == 'kappa':
            need(all(cls[k] * TWO_S >= Ks * xs[k] for k in range(k0, n)), f'c_lo{i} below kappa x')
        pi0, pi1 = PNUM[i]
        # common denominators for node tests: y_j = (20 R (x - v) + ENUM20[j] 2^{2S}) / (20 2^{2S})
        Yd = 20 * TWO_S * TWO_S
        triv = 0
        for k in range(k0, n):
            xk = xs[k]
            # ---- upper node
            V = Uu[k]
            need(V > 0, 'U witness not positive')
            if V >= xk:
                triv += 1
            else:
                d = RB * (xk - V)
                A0, B0 = cand_hi[0].eval(20 * d + ENUM20[0] * TWO_S * TWO_S, Yd)
                A1, B1 = cand_hi[1].eval(20 * d + ENUM20[1] * TWO_S * TWO_S, Yd)
                # V^-8 2^{8S} <= (3/10)(RA/2^S)(1/100)(p0 (B0/A0)^8 + p1 (B1/A1)^8)
                lhs = 1000 * (TWO_S ** 9) * (A0 * A1) ** 8
                rhs = 3 * RA * V ** 8 * (pi0 * (B0 * A1) ** 8 + pi1 * (B1 * A0) ** 8)
                if not lhs <= rhs:
                    raise VerifyError(f'upper node test fails: state {i}, k={k}')
            # ---- lower node
            V = Ll[k]
            need(0 < V <= xk, f'lower witness outside (0, x]: state {i}, k={k}')
            d = RA * (xk - V)
            A0, B0 = cand_lo[0].eval(20 * d + ENUM20[0] * TWO_S * TWO_S, Yd)
            A1, B1 = cand_lo[1].eval(20 * d + ENUM20[1] * TWO_S * TWO_S, Yd)
            lhs = 1000 * (TWO_S ** 9) * (A0 * A1) ** 8
            rhs = 3 * RB * V ** 8 * (pi0 * (B0 * A1) ** 8 + pi1 * (B1 * A0) ** 8)
            if not lhs >= rhs:
                raise VerifyError(f'lower node test fails: state {i}, k={k}')
        # (C) cells
        for k in range(k0, n - 1):
            uk, uk1, ck, ck1 = Uu[k], Uu[k + 1], chs[k], chs[k + 1]
            dm = min(max(uk1 - uk, 0), Hs)
            ok = (ck >= min(uk1, uk) and ck1 >= min(uk1, uk + Hs)
                  and ck * Hs + (ck1 - ck) * dm >= min(uk1, uk + dm) * Hs)
            if not ok:
                raise VerifyError(f'upper cell test fails: state {i}, k={k}')
            lk, lk1, ck, ck1 = Ll[k], Ll[k + 1], cls[k], cls[k + 1]
            dm = min(max(lk1 - lk, 0), Hs)
            ok = (ck <= max(lk, lk1 - Hs) and ck1 <= max(lk, lk1)
                  and ck1 * Hs - (ck1 - ck) * dm <= max(lk, lk1 - dm) * Hs)
            if not ok:
                raise VerifyError(f'lower cell test fails: state {i}, k={k}')
        # (T) tails
        if regime == 'kappa':
            need(Uu[n - 1] <= chs[n - 1], f'tail: U(X) > c_hi(X), state {i}')
            need(Ll[n - 1] >= cls[n - 1], f'tail: L(X) < c_lo(X), state {i}')
        counts[f'state{i}'] = {'k0': k0, 'nodes': n - k0, 'cells': n - 1 - k0, 'trivial_upper_nodes': triv}
        if log:
            log(f'  {res["file"]}: state {i} policy sandwich verified ({n - k0} nodes) t={time.time() - t0:.0f}s')
    res['policy_checks'] = counts

    # (M) chains
    haf = hexf(hdr['ha'])
    HA = scaled(haf)
    need(HA > 0 and HA & (HA - 1) == 0, 'ha must be a positive power of two')
    ha = F(HA, TWO_S)
    Na = hdr['Na']
    need(isinstance(Na, int) and Na >= 2, 'chain grid needs at least two points')
    need((Na - 1) * ha >= abar, 'chain grid top below abar')
    ih, il = [], []
    for i in range(2):
        chi = PL(C[f'chi{i}'], X0, Hs, 'hi', regime, Ks, Xs)
        clo = PL(C[f'clo{i}'], X0, Hs, 'lo', regime, Ks, Xs)
        hi_idx, lo_idx = np.empty(Na, dtype=np.int64), np.empty(Na, dtype=np.int64)
        for k in range(Na):
            # x_lo = Ra k ha + e_i, x_hi = Rb k ha + e_i ; common denominator Yd = 20 2^S 2^S
            Yd = 20 * TWO_S * TWO_S
            ylo = 20 * RA * k * HA + ENUM20[i] * TWO_S * TWO_S
            yhi = 20 * RB * k * HA + ENUM20[i] * TWO_S * TWO_S
            if regime == 'trunc':
                need(yhi * TWO_S <= Xs * Yd, 'trunc regime: chain argument beyond X')
            A, B = clo.eval(ylo, Yd)
            # ghi/ha = (yhi/Yd - A/B) / (HA/2^S) = (yhi B - A Yd) 2^S / (Yd B HA)
            num = (yhi * B - A * Yd) * TWO_S
            den = Yd * B * HA
            need(num >= 0, 'negative upper saving bound')
            hi_idx[k] = -((-num) // den)
            A, B = chi.eval(yhi, Yd)
            num = (ylo * B - A * Yd) * TWO_S
            lo_idx[k] = 0 if num <= 0 else num // den_lo(Yd, B, HA)
        need(int(hi_idx.max()) <= Na - 1, 'upper chain leaves the grid')
        need(int(lo_idx.min()) >= 0 and int(lo_idx.max()) <= Na - 1, 'lower chain index out of range')
        ih.append(hi_idx); il.append(lo_idx)
    if log:
        log(f'  {res["file"]}: chain index maps built (Na={Na}) t={time.time() - t0:.0f}s')
    nup, nlo = hdr['n_upper'], hdr['n_lower']
    need(nup >= 1 and nlo >= 1, 'chain step counts must be positive')
    Aup = chain_mean(ih, Na, nup, 'up')
    Alo = chain_mean(il, Na, nlo, 'down')
    A_up = F(Aup, 1 << UNIT_EXP) * ha
    A_lo = F(Alo, 1 << UNIT_EXP) * ha
    Db, Da = demand(Rb), demand(Ra)
    if A_up < Db:
        sign = -1
    elif A_lo > Da:
        sign = 1
    else:
        sign = 0
    res.update({'A_upper': float(A_up), 'A_lower': float(A_lo), 'D_at_Rb': float(Db), 'D_at_Ra': float(Da),
                'margin': float(Db - A_up) if sign == -1 else float(A_lo - Da) if sign == 1 else None,
                'n_upper': nup, 'n_lower': nlo, 'Na': Na, 'verified_sign': sign,
                'ok': sign != 0 and sign == hdr['claimed_sign'], 'seconds': round(time.time() - t0, 1)})
    return res

def den_lo(Yd, B, HA):
    return Yd * B * HA

def seg_sum(p, idx, Na):
    """q[m] = sum_{k: idx[k]=m} p[k], exact int64."""
    order = np.argsort(idx, kind='stable')
    s = idx[order]
    starts = np.flatnonzero(np.r_[True, s[1:] != s[:-1]])
    q = np.zeros(Na, dtype=np.int64)
    q[s[starts]] = np.add.reduceat(p[order], starts)
    return q

def chain_mean(idx, Na, steps, direction):
    """Integer-mass chain with directed rounding. Returns sum_e sum_k m_e[k] * k (Python int),
    i.e. the mean in units of ha * 2^-56."""
    half = 1 << (UNIT_EXP - 1)
    p = [np.zeros(Na, dtype=np.int64), np.zeros(Na, dtype=np.int64)]
    pos = Na - 1 if direction == 'up' else 0
    p[0][pos] = half; p[1][pos] = half
    # precompute sort structure
    pre = []
    for e in range(2):
        order = np.argsort(idx[e], kind='stable')
        s = idx[e][order]
        starts = np.flatnonzero(np.r_[True, s[1:] != s[:-1]])
        pre.append((order, s[starts], starts))
    lim = (1 << 63) // 100
    # A-priori bound (checked BEFORE any int64 arithmetic): total mass starts at 2^56; one step adds less
    # than 4 Na units of rounding mass (at most 1 per target index, per source state, per target state)
    # and never otherwise grows, so after t <= steps steps every entry, every partial sum and every
    # product q * 99 + 99 is below 100 (2^56 + 4 Na steps) <= 2^63.  The test inside the loop is kept
    # as a redundant check.
    need(isinstance(steps, int) and (1 << UNIT_EXP) + 4 * Na * steps < lim,
         'chain parameters exceed the int64 safety bound')
    for _ in range(steps):
        q = []
        for e in range(2):
            order, tgt, starts = pre[e]
            qq = np.zeros(Na, dtype=np.int64)
            qq[tgt] = np.add.reduceat(p[e][order], starts)
            if int(qq.max()) >= lim:
                raise VerifyError('mass overflow risk')
            q.append(qq)
        new = []
        for e2 in range(2):
            t = np.zeros(Na, dtype=np.int64)
            for e in range(2):
                num = q[e] * PNUM[e][e2]
                if direction == 'up':
                    t += (num + 99) // 100          # ceil(num/100), num >= 0
                else:
                    t += num // 100
            new.append(t)
        p = new
    ks = list(range(Na))
    tot = 0
    for e in range(2):
        tot += sum(int(m) * k for m, k in zip(p[e].tolist(), ks) if m)
    return tot

# ---------------------------------------------------------------------------------------------
def theorem(results, verified_in_this_run=False):
    """Combine per-certificate results into the statement of the main theorem.  Only results produced
    by verify() in the same process run count as verified (--prove); a log read from disk does not."""
    ok = [r for r in results if r.get('ok')]
    bad = [r for r in results if not r.get('ok')]
    out = {'source': 'this run (--prove)' if verified_in_this_run else 'results log read from disk; NOT re-verified',
           'n_results': len(results), 'n_ok': len(ok), 'failed': [r.get('file') for r in bad]}
    R0 = F(1) + F(1, 1024)
    # analytic part: for R < alpha + (1-alpha)(1-delta), A <= L/(1-R) < D(R)
    Rstar = ALPHA + (1 - ALPHA) * (1 - DELTA)
    lo_cov = F(703125, 1000000)
    out['analytic_bound'] = float(Rstar)
    need(lo_cov < Rstar, 'analytic region does not reach the first interval')
    ivs = sorted([(F(r['Ra']), F(r['Rb'])) for r in ok if r['kind'] == 'interval' and r['verified_sign'] == -1])
    reach = lo_cov
    for a, b in ivs:
        if a <= reach < b or (a <= reach and b > reach):
            reach = max(reach, b)
    out['negative_sign_covered_up_to'] = float(reach)
    out['covers_[0.703125,R0]'] = reach >= R0
    pts = {F(r['Ra']): r['verified_sign'] for r in ok if r['kind'] == 'point'}
    want = {R0: -1, F(1109375, 1000000): 1, F(3, 2): -1, F(9, 4): 1}
    out['points'] = {str(float(k)): pts.get(k) for k in want}
    out['points_ok'] = all(pts.get(k) == v for k, v in want.items())
    holds = bool(out['covers_[0.703125,R0]'] and out['points_ok'] and not bad)
    if verified_in_this_run:
        out['theorem_verified_in_this_run'] = holds
    else:
        out['log_consistent_with_theorem_NOT_a_verification'] = holds
    return out

def load_manifest(certdir):
    """Check that CERTDIR holds exactly the certificates in MANIFEST.json, with matching size and SHA-256."""
    man = json.load(open(os.path.join(certdir, 'MANIFEST.json')))
    ents = man['certificates']
    names = [e['file'] for e in ents]
    need(len(set(names)) == len(names), 'duplicate file in manifest')
    on_disk = sorted(f for f in os.listdir(certdir) if f.endswith('.t18c'))
    need(on_disk == sorted(names), 'certificate files on disk differ from the manifest')
    paths = []
    for e in ents:
        path = os.path.join(certdir, e['file'])
        data = open(path, 'rb').read()
        need(len(data) == e['bytes'], f"{e['file']}: size differs from manifest")
        need(hashlib.sha256(data).hexdigest() == e['sha256'], f"{e['file']}: SHA-256 differs from manifest")
        paths.append(path)
    return ents, paths

def check_against_manifest(ents, results):
    by = {r.get('file'): r for r in results}
    need(len(by) == len(ents), 'number of results differs from manifest')
    for e in ents:
        r = by.get(e['file'])
        need(r is not None, f"{e['file']}: no result")
        if not r.get('ok'):
            continue
        for k in ('kind', 'regime', 'claimed_sign'):
            need(r[k] == e[k], f"{e['file']}: {k} in certificate header differs from manifest")
        for k in ('Ra', 'Rb'):
            need(F(r[k]) == F(e[k]), f"{e['file']}: {k} in certificate header differs from manifest")

def env():
    return {'python': platform.python_version(), 'numpy': np.__version__, 'machine': platform.machine(),
            'implementation': platform.python_implementation()}

def _job(path):
    try:
        return verify(path, log=lambda s: print(s, file=sys.stderr, flush=True))
    except VerifyError as ex:
        return {'file': os.path.basename(path), 'ok': False, 'error': str(ex)}

def run_all(files, jobs, out):
    results = []
    if jobs > 1:
        from multiprocessing import Pool
        with Pool(jobs) as pool:
            for r in pool.imap_unordered(_job, files):
                results.append(r)
                line = json.dumps(r)
                print(line, flush=True)
                if out:
                    open(out, 'a').write(line + '\n')
    else:
        for p in files:
            r = _job(p)
            results.append(r)
            line = json.dumps(r)
            print(line, flush=True)
            if out:
                open(out, 'a').write(line + '\n')
    return results

def main(argv):
    if argv and argv[0] == '--theorem':
        rs = [json.loads(l) for l in open(argv[1]) if l.strip() and not l.startswith('#')]
        rs = [r for r in rs if 'file' in r]
        print(json.dumps(theorem(rs), indent=1))
        return
    out, jobs, files, prove = None, 1, [], None
    it = iter(argv)
    for a in it:
        if a == '--out':
            out = next(it)
        elif a == '--jobs':
            jobs = int(next(it))
        elif a == '--prove':
            prove = next(it)
        else:
            files.append(a)
    if prove is not None:
        need(not files, '--prove takes a directory, not a list of files')
        ents, files = load_manifest(prove)
        print(f'manifest: {len(files)} certificates, sizes and SHA-256 match', file=sys.stderr, flush=True)
    if out:
        with open(out, 'a') as f:
            f.write('# ' + json.dumps({'env': env(), 'started': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}) + '\n')
    results = run_all(files, jobs, out)
    if prove is not None:
        check_against_manifest(ents, results)
        th = theorem(results, verified_in_this_run=True)
        print('# THEOREM ' + json.dumps(th), flush=True)
        if out:
            open(out, 'a').write('# THEOREM ' + json.dumps(th) + '\n')
        print(json.dumps(th, indent=1), file=sys.stderr, flush=True)
        if not th['theorem_verified_in_this_run']:
            raise SystemExit(1)

if __name__ == '__main__':
    main(sys.argv[1:])
