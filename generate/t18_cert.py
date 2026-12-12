"""T18 stage B: computer-assisted certificate of the sign of excess capital supply Z(R)
in the canonical Aiyagari model (two-state income, CRRA, zero borrowing limit).

Rigor model
-----------
* Only IEEE-754 double +, -, *, / (correctly rounded on x86-64/numpy) are used in the
  rigorous part; after every operation the result is pushed one ulp outward with
  np.nextafter, so [lo, hi] always encloses the exact real value.
* Decimal model constants (beta, delta, alpha, P, e_low) are enclosed by exact-rational
  intervals (Fraction), see const().
* The candidate consumption functions are piecewise linear through float nodes on a
  uniform dyadic grid; their values at interval arguments are enclosed using
  monotonicity (candidates are verified nondecreasing in exact rational arithmetic).
* Sums of nonnegative float terms (bincount, np.sum) are enclosed with the standard
  recursive-summation bound |fl(S)-S| <= gamma_{m-1} S, gamma_k = k u/(1-k u), u=2^-53.

Mathematical argument (see T18_STAGE_B_PROOF_PLAN.md and the stage B report)
* K = Coleman operator, monotone, maps C into C, Kc nondecreasing and x-Kc nondecreasing.
* c_hi in C with K c_hi <= c_hi  ==>  c* <= c_hi ; c_lo in C with K c_lo >= c_lo ==> c* >= c_lo.
* K(kap x) >= kap x analytically for kap <= 1-(beta R)^(1/gamma)/R ; stationary support in [0, abar].
* Coupled finite chains bound A* = E_mu*[a] for every n.
"""
import sys, json, time
from fractions import Fraction as F
import numpy as np

INF = np.inf
U = 2.0 ** -53

def dn(x):
    return np.nextafter(x, -INF)

def up(x):
    return np.nextafter(x, INF)

def const(s):
    """Enclosure [lo, hi] (floats) of the exact decimal/rational s."""
    q = F(s)
    f = float(q)
    if F(f) == q:
        return (f, f)
    if F(f) < q:
        return (f, float(up(f)))
    return (float(dn(f)), f)

# ---- interval arithmetic on (lo, hi) pairs of numpy arrays/floats -------------------
def iadd(a, b):
    return dn(a[0] + b[0]), up(a[1] + b[1])

def isub(a, b):
    return dn(a[0] - b[1]), up(a[1] - b[0])

def imul_pos(a, b):  # both nonnegative
    return dn(a[0] * b[0]), up(a[1] * b[1])

def idiv_pos(a, b):  # a >= 0, b > 0
    return dn(a[0] / b[1]), up(a[1] / b[0])

def ipow8_pos(a):
    s = imul_pos(a, a); s = imul_pos(s, s); s = imul_pos(s, s)
    return s

def inv_pow8_pos(a):
    p = ipow8_pos(a)
    return dn(1.0 / p[1]), up(1.0 / p[0])

def gam_k(k):
    k = float(k)
    return k * U / (1 - k * U)

# ---- model -----------------------------------------------------------------------
class Model:
    def __init__(self, beta='0.3', gamma=8, elow='0.05', stay='0.99', delta='0.9', alpha='0.684'):
        assert gamma == 8, 'rigorous power routine written for gamma = 8'
        self.gamma = gamma
        self.beta = const(beta)
        self.e = [const(elow), (1.0, 1.0)]
        self.P = [[const(stay), const(1 - F(stay))], [const(1 - F(stay)), const(stay)]]
        self.delta = const(delta)
        self.alpha = const(alpha)
        self.beta_f = float(F(beta)); self.elow_f = float(F(elow)); self.stay_f = float(F(stay))
        self.delta_f = float(F(delta)); self.alpha_f = float(F(alpha))
        self.ef = np.array([self.elow_f, 1.0])
        self.Pf = np.array([[self.stay_f, 1 - self.stay_f], [1 - self.stay_f, self.stay_f]])
        # L = pi . e with pi = (1/2, 1/2) exactly (symmetric P)
        self.Lq = (F(elow) + 1) / 2
        self.L = const(self.Lq)

    def demand(self, R):
        """Enclosure of D(R) = alpha L / ((1-alpha)(R-1+delta)), R a float (exact)."""
        rr = iadd(isub((R, R), (1.0, 1.0)), self.delta)
        num = imul_pos(self.alpha, self.L)
        oma = isub((1.0, 1.0), self.alpha)
        den = imul_pos(oma, rr)
        return idiv_pos(num, den)

# ---- float numerics: EGM + Coleman polish on the certificate grid ----------------
def egm_policy(m, R, smax=40.0, ns=6000, tol=1e-14, maxit=5000):
    g = m.gamma
    s = smax * np.linspace(0, 1, ns) ** 2
    beta, ef, Pf = m.beta_f, m.ef, m.Pf
    # initial guess c = x (nodes x = s + c)
    xs = [s + ef[i] + 0.0 for i in range(2)]
    cs = [x.copy() for x in xs]
    for it in range(maxit):
        newx, newc = [], []
        for i in range(2):
            mu = np.zeros_like(s)
            for j in range(2):
                y = R * s + ef[j]
                cj = interp_ext(y, xs[j], cs[j])
                mu += Pf[i, j] * cj ** (-g)
            c = (beta * R * mu) ** (-1.0 / g)
            x = s + c
            # constrained region x < x(0): c = x ; prepend a node at x = e_i
            xi = np.r_[ef[i], x]; ci = np.r_[ef[i], c]
            if x[0] <= ef[i]:
                xi, ci = x, c
            newx.append(xi); newc.append(ci)
        err = max(np.max(np.abs(interp_ext(xs[i], newx[i], newc[i]) - cs[i])) for i in range(2))
        xs, cs = newx, newc
        if err < tol:
            break
    return xs, cs

def interp_ext(y, xp, fp):
    out = np.interp(y, xp, fp)
    hi = y > xp[-1]
    if np.any(hi):
        sl = (fp[-1] - fp[-2]) / (xp[-1] - xp[-2])
        out[hi] = fp[-1] + sl * (y[hi] - xp[-1])
    lo = y < xp[0]
    if np.any(lo):
        out[lo] = np.minimum(y[lo], fp[0])
    return out

class Grid:
    def __init__(self, x0, h, n):
        self.x0, self.h, self.n = x0, h, n
        self.x = x0 + h * np.arange(n)          # exact: x0, h dyadic and n small
        self.X = self.x[-1]

def pl_eval_float(gr, c, y):
    return np.interp(y, gr.x, c)

def K_float(m, R, gr, cfun, xq, i, iters=80):
    """Float estimate of (K c)(x, i) by bisection. cfun(j, y) -> float values."""
    g = m.gamma
    lo = np.zeros_like(xq); hi = xq.copy()
    def H(v):
        s = R * (xq - v)
        mu = np.zeros_like(xq)
        for j in range(2):
            mu += m.Pf[i, j] * cfun(j, s + m.ef[j]) ** (-g)
        return m.beta_f * R * mu
    for _ in range(iters):
        v = 0.5 * (lo + hi)
        # v >= Kc  <=>  v^-g <= max(H(v), x^-g)  (x^-g <= v^-g always for v<=x)
        ok = v ** (-g) <= H(v)
        hi = np.where(ok, v, hi); lo = np.where(ok, lo, v)
    return lo, hi

# ---- rigorous evaluation of candidates ---------------------------------------------
class Candidate:
    """Piecewise-linear nondecreasing candidate on grid nodes, with an explicit tail."""
    def __init__(self, gr, c, kind, kap=None):
        self.gr, self.c, self.kind, self.kap = gr, c, kind, kap
        # exact checks: nondecreasing, 0 < c <= x  (all floats, comparisons exact)
        assert np.all(np.diff(c) >= 0), 'candidate not nondecreasing'
        assert np.all(c > 0) and np.all(c <= gr.x), 'candidate violates 0 < c <= x'
        if kind == 'lo':
            assert kap is not None
            # c_lo >= kap*x at nodes (rigorously: c >= upper bound of kap*x)
            assert np.all(c >= up(kap * gr.x)), 'c_lo below kappa x at a node'

    def _seg(self, y):
        gr = self.gr
        k = np.floor((y - gr.x0) / gr.h).astype(np.int64)
        k = np.clip(k, 0, gr.n - 2)
        # repair possible off-by-one from rounding (x nodes are exact floats)
        k = np.where(gr.x[k] > y, k - 1, k)
        k = np.where(gr.x[np.minimum(k + 1, gr.n - 1)] < y, k + 1, k)
        return np.clip(k, 0, gr.n - 2)

    def upper(self, y):
        """Rigorous upper bound of c(y) for float array y (y >= x0)."""
        gr, c = self.gr, self.c
        out = np.empty_like(y)
        inside = y <= gr.X
        yi = y[inside]
        k = self._seg(yi)
        d = up(c[k + 1] - c[k])                       # >= exact slope numerator
        t = up(up(yi - gr.x[k]) / gr.h)
        t = np.minimum(t, 1.0)
        out[inside] = up(c[k] + up(d * t))
        yo = y[~inside]
        if self.kind == 'hi':
            out[~inside] = up(c[-1] + up(yo - gr.X))
        else:  # lo candidate tail: max(c(X), kap*y)
            out[~inside] = np.maximum(c[-1], up(self.kap * yo))
        return out

    def lower(self, y):
        gr, c = self.gr, self.c
        out = np.empty_like(y)
        inside = y <= gr.X
        yi = y[inside]
        k = self._seg(yi)
        d = dn(c[k + 1] - c[k]); d = np.maximum(d, 0.0)
        t = dn(dn(yi - gr.x[k]) / gr.h); t = np.clip(t, 0.0, 1.0)
        out[inside] = dn(c[k] + dn(d * t))
        yo = y[~inside]
        if self.kind == 'hi':
            out[~inside] = dn(c[-1] + dn(yo - gr.X))
        else:
            out[~inside] = np.maximum(c[-1], dn(self.kap * yo))
        return out

def H_bounds(m, R, cand, x, v, i, want):
    """Enclosure side of H(v) = beta R sum_j P_ij c(R(x-v)+e_j, j)^-gamma (first term only).
    want='lo' -> rigorous lower bound (uses upper bounds of c), 'hi' -> upper bound."""
    xv = isub((x, x), (v, v))
    xv = (np.maximum(xv[0], 0.0), np.maximum(xv[1], 0.0))
    s = imul_pos((R, R), xv)
    acc_lo = np.zeros_like(x); acc_hi = np.zeros_like(x)
    for j in range(2):
        y = iadd(s, m.e[j])
        if want == 'lo':
            cu = cand[j].upper(y[1])
            cl = cu
        else:
            cl = cand[j].lower(y[0])
            cu = cl
        ip = inv_pow8_pos((cl, cu))
        term = imul_pos(m.P[i][j], ip)
        acc_lo = dn(acc_lo + term[0]); acc_hi = up(acc_hi + term[1])
    bR = imul_pos(m.beta, (R, R))
    tot = imul_pos(bR, (acc_lo, acc_hi))
    return tot[0] if want == 'lo' else tot[1]

def verify_K_upper(m, R, cand, x, v, i):
    """True where (K c)(x,i) <= v is rigorously established."""
    trivially = v >= x
    vv = np.minimum(v, x)
    lhs_hi = inv_pow8_pos((vv, vv))[1]
    Hlo = H_bounds(m, R, cand, x, vv, i, 'lo')
    return trivially | (lhs_hi <= Hlo)

def verify_K_lower(m, R, cand, x, v, i):
    """True where (K c)(x,i) >= v is rigorously established (requires v <= x)."""
    ok_dom = v <= x
    lhs_lo = inv_pow8_pos((v, v))[0]
    xg_hi = inv_pow8_pos((x, x))[1]
    Hhi = H_bounds(m, R, cand, x, v, i, 'hi')
    return ok_dom & (lhs_lo >= Hhi) & (lhs_lo >= xg_hi)

def _sterbenz_diff(a, b):
    """b - a, exact when a/2 <= b <= 2a (Sterbenz); returns (diff, ok_mask)."""
    ok = (b >= 0.5 * a) & (b <= 2.0 * a) & np.isfinite(a) & np.isfinite(b)
    with np.errstate(invalid='ignore'):
        d = b - a
    return d, ok

def cell_check_upper(gr, c, Uk):
    """On every cell [x_k, x_{k+1}]: c_hi(x) >= U(x) := min(U_{k+1}, U_k + (x - x_k)) >= (K c_hi)(x).
    c_hi - U is piecewise linear with one breakpoint x_m = x_k + (U_{k+1}-U_k); with t clamped to
    [0,1] the breakpoint test also covers the degenerate orientations. Rigorous: differences are
    exact (Sterbenz, checked), the interpolated value is rounded downward."""
    ok = (c[:-1] >= Uk[:-1]) & (c[1:] >= Uk[1:])
    dU, okU = _sterbenz_diff(Uk[:-1], Uk[1:])
    dc, okc = _sterbenz_diff(c[:-1], c[1:])
    ok &= okU & okc
    with np.errstate(invalid='ignore'):
        t = np.clip(dU / gr.h, 0.0, 1.0)            # exact: h is a power of two
        val_lo = dn(c[:-1] + dn(dc * t))
    # at the clamped ends the value is a node value, known exactly
    val_lo = np.where(t >= 1.0, c[1:], np.where(t <= 0.0, c[:-1], val_lo))
    cand = ok & ~(val_lo >= Uk[1:])
    ok &= val_lo >= Uk[1:]
    # exact rational re-test where the outward-rounded test is inconclusive (e.g. equality on
    # the cell where c_hi = x and K c_hi leaves the constraint)
    for k in np.nonzero(cand)[0]:
        a, b, u0, u1, hh = F(c[k]), F(c[k + 1]), F(Uk[k]), F(Uk[k + 1]), F(gr.h)
        tt = min(max((u1 - u0) / hh, F(0)), F(1))
        if a + (b - a) * tt >= u1:
            ok[k] = True
    return ok

def cell_check_lower(gr, c, Lk):
    """On every cell: c_lo(x) <= B(x) := max(L_k, L_{k+1} - (x_{k+1}-x)) <= (K c_lo)(x).
    Breakpoint x_m = x_{k+1} - (L_{k+1}-L_k), t = (h - dL)/h clamped to [0,1]; value rounded up."""
    ok = (c[:-1] <= Lk[:-1]) & (c[1:] <= Lk[1:])
    dL, okL = _sterbenz_diff(Lk[:-1], Lk[1:])
    dc, okc = _sterbenz_diff(c[:-1], c[1:])
    ok &= okL & okc
    with np.errstate(invalid='ignore'):
        t = np.clip(up(up(gr.h - dL) / gr.h), 0.0, 1.0)
        val_hi = up(c[:-1] + up(dc * t))
    val_hi = np.where(t >= 1.0, c[1:], np.where(t <= 0.0, c[:-1], val_hi))
    cand = ok & ~(val_hi <= Lk[:-1])
    ok &= val_hi <= Lk[:-1]
    for k in np.nonzero(cand)[0]:
        a, b, l0, l1, hh = F(c[k]), F(c[k + 1]), F(Lk[k]), F(Lk[k + 1]), F(gr.h)
        tt = min(max((hh - (l1 - l0)) / hh, F(0)), F(1))
        if a + (b - a) * tt <= l0:
            ok[k] = True
    return ok

# ---- kappa and support bound ---------------------------------------------------------
def kappa_bounds(m, R):
    """kap <= 1 - (beta R)^(1/8)/R rigorously; theta = (1-kap) R; abar = (1-kap)/(1-theta)."""
    bR = imul_pos(m.beta, (R, R))
    t = float((m.beta_f * R) ** 0.125)
    for _ in range(50):
        if ipow8_pos((t, t))[0] >= bR[1]:
            break
        t = float(up(t))
    assert ipow8_pos((t, t))[0] >= bR[1]
    kap = float(dn(1.0 - up(t / R)))
    omk = float(up(1.0 - kap))
    theta = float(up(omk * R))
    assert theta < 1
    abar = float(up(omk / dn(1.0 - theta)))
    return kap, theta, abar

# ---- one certificate at one R ----------------------------------------------------------
def certify(R, h_exp=16, X=None, margin=2e-5, rel=5e-4, ha_exp=13, nsteps=4000, model=None, log=print, dump=None):
    m = model or Model()
    t0 = time.time()
    kap, theta, abar = kappa_bounds(m, R)
    if X is None:
        X = float(np.ceil(1.0 + R * abar + 1.0))
    h = 2.0 ** -h_exp
    x0 = 0.046875                      # 3/64 <= 0.05, dyadic
    n = int(round((X - x0) / h)) + 1
    gr = Grid(x0, h, n)
    log(f"R={R} kap={kap:.6f} theta={theta:.6f} abar={abar:.4f} X={gr.X} n={n}")
    # numerical policy
    xs, cs = egm_policy(m, R, smax=max(40.0, 2 * X))
    cnum = [np.minimum(interp_ext(gr.x, xs[i], cs[i]), gr.x) for i in range(2)]
    cf = lambda cc: (lambda j, y: np.interp(y, gr.x, cc[j]) if True else None)
    # Coleman polish in float on the grid (tail: linear extrapolation)
    def evalf(cc):
        def f(j, y):
            out = np.interp(y, gr.x, cc[j])
            hi = y > gr.X
            out[hi] = cc[j][-1] + (y[hi] - gr.X) * (cc[j][-1] - cc[j][-2]) / h
            return out
        return f
    for it in range(60):
        new = [np.minimum(K_float(m, R, gr, evalf(cnum), gr.x, i, iters=60)[1], gr.x) for i in range(2)]
        d = max(np.max(np.abs(new[i] - cnum[i])) for i in range(2))
        cnum = new
        if d < 1e-13:
            break
    log(f"  polish iters={it+1} last diff={d:.2e}  t={time.time()-t0:.0f}s")
    # candidates
    chi, clo = [], []
    for i in range(2):
        a = np.minimum(gr.x, cnum[i] * (1 + rel) + margin)
        a = np.maximum.accumulate(a)
        chi.append(a)
        b = np.maximum(cnum[i] * (1 - rel) - margin, up(kap * gr.x))
        b = np.minimum(b, gr.x)
        b = np.minimum.accumulate(b[::-1])[::-1]
        clo.append(b)
    # The upper candidate must equal x on the whole cell in which K c_hi stops being
    # constrained (there the only available bound is K c_hi(x) <= min(x, U_{k+1})).
    for rep in range(6):
        Chi = [Candidate(gr, chi[i], 'hi') for i in range(2)]
        changed = False
        for i in range(2):
            Uf = K_float(m, R, gr, lambda j, y: Chi[j].upper(y), gr.x, i, iters=70)[1]
            con = np.nonzero(Uf >= gr.x * (1 - 1e-13))[0]
            if len(con) == 0:
                continue
            kc = int(con.max())
            top = min(kc + 2, gr.n)
            if np.any(chi[i][:top] < gr.x[:top]):
                chi[i][:top] = gr.x[:top]
                chi[i] = np.maximum.accumulate(chi[i])
                changed = True
        if not changed:
            break
    log(f"  kink adjustment rounds={rep+1}")
    Chi = [Candidate(gr, chi[i], 'hi') for i in range(2)]
    Clo = [Candidate(gr, clo[i], 'lo', kap) for i in range(2)]
    res = {'R': R, 'kap': kap, 'theta': theta, 'abar': abar, 'X': float(gr.X), 'n': n, 'h': h, 'margin_abs': margin, 'margin_rel': rel}
    ok_all = True
    UK, LK = [None, None], [None, None]
    for i in range(2):
        k0 = int(np.floor((m.e[i][0] - x0) / h))
        xx = gr.x
        # upper solution
        flo = lambda j, y, C=Chi: C[j].upper(y)
        Lf, Uf = K_float(m, R, gr, lambda j, y: Chi[j].upper(y), xx, i, iters=70)
        Uk = np.minimum(up(up(Uf) * (1 + 1e-12)), xx)   # (K c)(x) <= x always
        vu = verify_K_upper(m, R, Chi, xx, Uk, i)
        Uk = np.where(vu, Uk, np.inf)
        okc = cell_check_upper(gr, chi[i], Uk)[k0:]
        # lower solution
        Lf2, Uf2 = K_float(m, R, gr, lambda j, y: Clo[j].lower(y), xx, i, iters=70)
        Lk = dn(dn(Lf2) * (1 - 1e-12))
        Lk = np.minimum(Lk, xx)
        vl = verify_K_lower(m, R, Clo, xx, Lk, i)
        Lk = np.where(vl, Lk, -np.inf)
        okl = cell_check_lower(gr, clo[i], Lk)[k0:]
        UK[i], LK[i] = Uk, Lk
        nbu, nbl = int((~okc).sum()), int((~okl).sum())
        log(f"  state {i}: upper-solution failed cells={nbu}, lower-solution failed cells={nbl}")
        if nbu:
            bad = np.nonzero(~okc)[0][:5] + k0
            log(f"    first bad hi cells x={gr.x[bad]}")
        if nbl:
            bad = np.nonzero(~okl)[0][:5] + k0
            log(f"    first bad lo cells x={gr.x[bad]}")
        res[f'fail_hi_{i}'] = nbu; res[f'fail_lo_{i}'] = nbl
        ok_all &= (nbu == 0 and nbl == 0)
    res['policy_certified'] = bool(ok_all)
    if dump:
        np.savez_compressed(dump, x0=x0, h=h, n=n, R=R, kap=kap, chi0=chi[0], chi1=chi[1], clo0=clo[0], clo1=clo[1],
                            U0=UK[0], U1=UK[1], L0=LK[0], L1=LK[1])
    gap = max(float(np.max(chi[i] - clo[i])) for i in range(2))
    res['max_policy_gap'] = gap
    log(f"  policy sandwich certified={ok_all} max gap={gap:.2e} t={time.time()-t0:.0f}s")
    # coupled chains
    ha = 2.0 ** -ha_exp
    Na = int(np.ceil(abar / ha)) + 1
    ag = ha * np.arange(Na)
    idx_hi, idx_lo = [], []
    for i in range(2):
        xa = iadd(imul_pos((R, R), (ag, ag)), m.e[i])
        ghi = up(xa[1] - Clo[i].lower(xa[0]))
        glo = dn(xa[0] - Chi[i].upper(xa[1]))
        ih = np.ceil(ghi / ha).astype(np.int64)
        il = np.floor(np.maximum(glo, 0.0) / ha).astype(np.int64)
        assert ih.max() <= Na - 1, 'upper chain leaves grid'
        idx_hi.append(ih); idx_lo.append(np.minimum(il, Na - 1))
    gN = gam_k(Na)
    def step(p, idx, side):
        q = []
        for e in range(2):
            b = np.bincount(idx[e], weights=p[e], minlength=Na)
            q.append(up(b * (1 + gN)) if side == 'hi' else dn(b * (1 - gN)))
        new = []
        for e2 in range(2):
            if side == 'hi':
                t = up(up(m.P[0][e2][1] * q[0]) + up(m.P[1][e2][1] * q[1]))
            else:
                t = dn(dn(m.P[0][e2][0] * q[0]) + dn(m.P[1][e2][0] * q[1]))
            new.append(t)
        return new
    def mean(p, side):
        gS = gam_k(2 * Na)
        if side == 'hi':
            s = up(up(np.sum(up(p[0] * ag))) + up(np.sum(up(p[1] * ag))))
            return float(up(s * (1 + gS)))
        s = dn(dn(np.sum(dn(p[0] * ag))) + dn(np.sum(dn(p[1] * ag))))
        return float(dn(s * (1 - gS)))
    half = const('0.5')
    ph = [np.zeros(Na), np.zeros(Na)]; pl = [np.zeros(Na), np.zeros(Na)]
    for e in range(2):
        ph[e][Na - 1] = half[1]; pl[e][0] = half[0]
    Aup, Alo = np.inf, -np.inf
    hist = []
    for t in range(nsteps):
        ph = step(ph, idx_hi, 'hi'); pl = step(pl, idx_lo, 'lo')
        if t % 25 == 24:
            mu, ml = mean(ph, 'hi'), mean(pl, 'lo')
            Aup = min(Aup, mu); Alo = max(Alo, ml)
            hist.append((t + 1, mu, ml))
            if len(hist) > 4 and abs(hist[-1][1] - hist[-5][1]) < 1e-9 and abs(hist[-1][2] - hist[-5][2]) < 1e-9:
                break
    D = m.demand(R)
    res.update({'A_upper': Aup, 'A_lower': Alo, 'D_lower': float(D[0]), 'D_upper': float(D[1]),
                'chain_steps': hist[-1][0], 'ha': ha})
    if Aup < D[0]:
        sign = -1
    elif Alo > D[1]:
        sign = +1
    else:
        sign = 0
    res['Z_sign_certified'] = sign if ok_all else 0
    log(f"  A in [{Alo:.6f}, {Aup:.6f}]  D in [{D[0]:.6f}, {D[1]:.6f}]  sign={res['Z_sign_certified']}  steps={hist[-1][0]}  t={time.time()-t0:.0f}s")
    return res

if __name__ == '__main__':
    Rs = [float(F(a)) for a in sys.argv[1].split(',')]
    out = sys.argv[2] if len(sys.argv) > 2 else None
    allres = []
    for R in Rs:
        assert F(R) == F(sys.argv[1].split(',')[Rs.index(R)]), 'R must be exactly representable'
        import os
        dd = os.environ.get('T18_WORK_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'work'))
        os.makedirs(dd, exist_ok=True)
        r = certify(R, dump=f'{dd}/cert_R{R:.10f}.npz')
        allres.append(r)
        sys.stdout.flush()
    if out:
        json.dump(allres, open(out, 'w'), indent=1)
