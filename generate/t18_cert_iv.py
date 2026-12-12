"""T18 stage B, version 2: sign certificates of excess capital supply Z(R) that hold for EVERY
R in a closed interval [Ra, Rb] (Ra = Rb gives a point certificate), and for EVERY invariant
measure of the household's asset/income process.

Changes against t18_cert.py (prompted by the same-family review, REVIEW_same_family_v1.md):
* interval-in-R: the pointwise Coleman tests use the worst-case combination of R in the two
  places where R enters H(v) = beta R sum_j P_ij c(R(x-v)+e_j)^-gamma.  Because c is
  nondecreasing and x - v >= 0, H is increasing in the R of the factor and decreasing in the R
  of the argument, so
      H_R(v) >= beta Ra sum P c(Rb (x-v)+e)^-g   and   H_R(v) <= beta Rb sum P c(Ra (x-v)+e)^-g.
  The node tests therefore certify K_R c_hi <= U and K_R c_lo >= L simultaneously for all R in
  [Ra, Rb]; the cell argument (K_R c and x - K_R c nondecreasing) is applied for each R.
* two regimes for the tail / support:
    'kappa'  : kappa <= 1 - (beta Ra)^(1/8)/Ra > 0 (valid for every R >= Ra, because
               R^7 (1-kappa)^8 >= beta is increasing in R); theta = (1-kappa) Rb < 1;
               every invariant measure lives on [0, abar], abar = (1-kappa)/(1-theta).
    'trunc'  : Rb < 1; abar = 1/(1-Rb), X >= abar.  For x <= X the next cash on hand satisfies
               R(x-Kc)+e <= Rx+1 <= X, so the Coleman operator restricted to [e_i, X] is
               self-contained (no tail is needed and none is ever evaluated: checked).
* chain maps use x in [Ra a + e, Rb a + e]:  g*_R(a) <= Rb a+e - c_lo(Ra a+e) and
  g*_R(a) >= Ra a+e - c_hi(Rb a+e).
* summation error factors: rigorous outward  S <= fl(S)/(1-gamma),  S >= fl(S)/(1+gamma)
  with gamma = gamma_k computed with outward rounding (review item m4).
* every proof-critical condition is an explicit check that raises CertError (not an assert),
  and the script refuses to run under python -O (review item m3).
* the dump contains the chain index maps and the final upper/lower mass vectors, so that the
  chain step can be re-done independently in exact integer arithmetic (review item m8).
* the environment (numpy version, subnormal support) is recorded (review item m5).
"""
import sys, os, json, time, platform
from fractions import Fraction as F
import numpy as np

if not __debug__:
    raise SystemExit('t18_cert_iv must not be run with python -O')

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t18_cert import (dn, up, const, iadd, isub, imul_pos, idiv_pos, ipow8_pos, inv_pow8_pos,
                      Model, egm_policy, interp_ext, Grid, Candidate, _sterbenz_diff,
                      cell_check_upper, cell_check_lower, U)

class CertError(Exception):
    pass

def need(cond, msg):
    if not bool(np.all(cond)):
        raise CertError(msg)

def env_info():
    sub = float(np.nextafter(0.0, 1.0))
    need(sub > 0 and sub < 1e-300, 'subnormals flushed to zero: rounding model invalid')
    need(np.nextafter(1.0, 2.0) - 1.0 == 2.0 ** -52, 'unexpected double precision')
    return {'numpy': np.__version__, 'python': platform.python_version(), 'machine': platform.machine(),
            'smallest_subnormal': sub}

def gam_up(k):
    """Rigorous upper bound of gamma_k = k u /(1 - k u), u = 2^-53."""
    num = float(k) * U                      # exact (power-of-two scaling, k < 2^53)
    return float(up(num / dn(1.0 - num)))

# ---- interval-R Coleman tests -----------------------------------------------------------
class ArgTracker:
    def __init__(self):
        self.ymax = -np.inf

def H_bounds_iv(m, RI, cand, x, v, i, want, trk=None):
    """want='lo': rigorous lower bound of H_R(v) valid for all R in RI=(Ra,Rb);
       want='hi': rigorous upper bound."""
    xv = isub((x, x), (v, v))
    xv = (np.maximum(xv[0], 0.0), np.maximum(xv[1], 0.0))
    s = imul_pos(RI, xv)
    acc_lo = np.zeros_like(x); acc_hi = np.zeros_like(x)
    for j in range(2):
        y = iadd(s, m.e[j])
        if trk is not None:
            trk.ymax = max(trk.ymax, float(np.max(y[1])) if y[1].size else -np.inf)
        if want == 'lo':
            cl = cu = cand[j].upper(y[1])
        else:
            cl = cu = cand[j].lower(y[0])
        ip = inv_pow8_pos((cl, cu))
        term = imul_pos(m.P[i][j], ip)
        acc_lo = dn(acc_lo + term[0]); acc_hi = up(acc_hi + term[1])
    bR = imul_pos(m.beta, RI)
    tot = imul_pos(bR, (acc_lo, acc_hi))
    return tot[0] if want == 'lo' else tot[1]

def verify_K_upper_iv(m, RI, cand, x, v, i, trk):
    trivially = v >= x
    vv = np.minimum(v, x)
    lhs_hi = inv_pow8_pos((vv, vv))[1]
    Hlo = H_bounds_iv(m, RI, cand, x, vv, i, 'lo', trk)
    return trivially | (lhs_hi <= Hlo)

def verify_K_lower_iv(m, RI, cand, x, v, i, trk):
    ok_dom = v <= x
    lhs_lo = inv_pow8_pos((v, v))[0]
    xg_hi = inv_pow8_pos((x, x))[1]
    Hhi = H_bounds_iv(m, RI, cand, x, v, i, 'hi', trk)
    return ok_dom & (lhs_lo >= Hhi) & (lhs_lo >= xg_hi)

def K_float_mix(m, Rmult, Rarg, cfun, xq, i, iters=70):
    """Float solution v of v^-g = max(beta Rmult sum P c(Rarg(x-v)+e)^-g, x^-g) by bisection.
    (Rmult, Rarg) = (Ra, Rb) gives the smallest certifiable upper bound of K_R c over R,
    (Rb, Ra) the largest certifiable lower bound."""
    g = m.gamma
    lo = np.zeros_like(xq); hi = xq.copy()
    def H(v):
        s = Rarg * (xq - v)
        mu = np.zeros_like(xq)
        for j in range(2):
            mu += m.Pf[i, j] * cfun(j, s + m.ef[j]) ** (-g)
        return m.beta_f * Rmult * mu
    for _ in range(iters):
        v = 0.5 * (lo + hi)
        ok = v ** (-g) <= H(v)
        hi = np.where(ok, v, hi); lo = np.where(ok, lo, v)
    return lo, hi

def kappa_iv(m, Ra, Rb):
    bR = imul_pos(m.beta, (Ra, Ra))
    t = float((m.beta_f * Ra) ** 0.125)           # starting guess only; verified below
    for _ in range(60):
        if ipow8_pos((t, t))[0] >= bR[1]:
            break
        t = float(up(t))
    need(ipow8_pos((t, t))[0] >= bR[1], 'kappa: t^8 >= beta Ra not established')
    kap = float(dn(1.0 - up(t / Ra)))
    need(kap > 0, 'kappa regime needs kappa > 0 (Ra^7 > beta)')
    omk = float(up(1.0 - kap))
    theta = float(up(omk * Rb))
    need(theta < 1, 'theta = (1-kappa) Rb >= 1')
    abar = float(up(omk / dn(1.0 - theta)))
    return kap, theta, abar

def check_candidate(gr, c, kind, kap):
    need(np.diff(c) >= 0, 'candidate not nondecreasing')
    need((c > 0) & (c <= gr.x), 'candidate violates 0 < c <= x')
    if kind == 'lo':
        need(c >= up(kap * gr.x), 'c_lo below kappa x at a node')

# ---- one certificate on [Ra, Rb] ---------------------------------------------------------
def certify_iv(Ra, Rb, regime, h_exp=16, margin=2e-5, rel=5e-4, ha_exp=13, nsteps=4000, log=print, dump=None):
    m = Model()
    t0 = time.time()
    need(Ra <= Rb, 'Ra > Rb')
    RI = (Ra, Rb)
    if regime == 'kappa':
        kap, theta, abar = kappa_iv(m, Ra, Rb)
        X = float(np.ceil(1.0 + Rb * abar + 1.0))
    elif regime == 'trunc':
        need(Rb < 1, 'trunc regime needs Rb < 1')
        kap, theta = 0.0, Rb
        abar = float(up(1.0 / dn(1.0 - Rb)))
        X = float(np.ceil(abar) + 1.0)
    else:
        raise CertError('unknown regime')
    h = 2.0 ** -h_exp
    x0 = 0.046875
    n = int(round((X - x0) / h)) + 1
    gr = Grid(x0, h, n)
    need(gr.X >= abar, 'grid top below abar')
    log(f"[{Ra}, {Rb}] regime={regime} kap={kap:.6f} theta={theta:.6f} abar={abar:.4f} X={gr.X} n={n}")
    def evalf(cc):
        def f(j, y):
            out = np.interp(y, gr.x, cc[j])
            hi = y > gr.X
            out[hi] = cc[j][-1] + (y[hi] - gr.X) * (cc[j][-1] - cc[j][-2]) / h
            return out
        return f
    Rm = 0.5 * (Ra + Rb)
    xs, cs = egm_policy(m, Rm, smax=max(40.0, 2 * X))
    c0 = [np.minimum(interp_ext(gr.x, xs[i], cs[i]), gr.x) for i in range(2)]
    def polish(cc, Rmult, Rarg, side):
        for it in range(120):
            new = [np.minimum(K_float_mix(m, Rmult, Rarg, evalf(cc), gr.x, i, iters=60)[1 if side == 'hi' else 0], gr.x) for i in range(2)]
            d = max(np.max(np.abs(new[i] - cc[i])) for i in range(2))
            cc = new
            if d < 1e-13:
                break
        return cc, it + 1, d
    cu, itu, du = polish([c.copy() for c in c0], Ra, Rb, 'hi')
    cl, itl, dl = polish([c.copy() for c in c0], Rb, Ra, 'lo')
    log(f"  polish hi iters={itu} diff={du:.1e}; lo iters={itl} diff={dl:.1e}; t={time.time()-t0:.0f}s")
    chi, clo = [], []
    for i in range(2):
        a = np.minimum(gr.x, cu[i] * (1 + rel) + margin)
        chi.append(np.maximum.accumulate(a))
        b = np.maximum(cl[i] * (1 - rel) - margin, up(kap * gr.x))
        b = np.minimum(b, gr.x)
        clo.append(np.minimum.accumulate(b[::-1])[::-1])
    for rep in range(6):
        for i in range(2):
            check_candidate(gr, chi[i], 'hi', None)
        Chi = [Candidate(gr, chi[i], 'hi') for i in range(2)]
        changed = False
        for i in range(2):
            Uf = K_float_mix(m, Ra, Rb, lambda j, y: Chi[j].upper(y), gr.x, i, iters=70)[1]
            con = np.nonzero(Uf >= gr.x * (1 - 1e-13))[0]
            if len(con) == 0:
                continue
            kc = int(con.max()); top = min(kc + 2, gr.n)
            if np.any(chi[i][:top] < gr.x[:top]):
                chi[i][:top] = gr.x[:top]
                chi[i] = np.maximum.accumulate(chi[i]); changed = True
        if not changed:
            break
    for i in range(2):
        check_candidate(gr, chi[i], 'hi', None); check_candidate(gr, clo[i], 'lo', kap)
    Chi = [Candidate(gr, chi[i], 'hi') for i in range(2)]
    Clo = [Candidate(gr, clo[i], 'lo', kap) for i in range(2)]
    res = {'Ra': Ra, 'Rb': Rb, 'regime': regime, 'kap': kap, 'theta': theta, 'abar': abar, 'X': float(gr.X),
           'n': n, 'h': h, 'margin_abs': margin, 'margin_rel': rel}
    ok_all = True
    UK, LK = [None, None], [None, None]
    trk = ArgTracker()
    for i in range(2):
        k0 = int(np.floor((m.e[i][0] - x0) / h))
        need(gr.x[k0] <= m.e[i][0] and gr.x[k0 + 1] > m.e[i][0], 'k0 misplaced')
        xx = gr.x
        Uf = K_float_mix(m, Ra, Rb, lambda j, y: Chi[j].upper(y), xx, i, iters=70)[1]
        Uk = np.minimum(up(up(Uf) * (1 + 1e-12)), xx)
        vu = verify_K_upper_iv(m, RI, Chi, xx, Uk, i, trk)
        Uk = np.where(vu, Uk, np.inf)
        okc = cell_check_upper(gr, chi[i], Uk)[k0:]
        Lf = K_float_mix(m, Rb, Ra, lambda j, y: Clo[j].lower(y), xx, i, iters=70)[0]
        Lk = np.minimum(dn(dn(Lf) * (1 - 1e-12)), xx)
        vl = verify_K_lower_iv(m, RI, Clo, xx, Lk, i, trk)
        Lk = np.where(vl, Lk, -np.inf)
        okl = cell_check_lower(gr, clo[i], Lk)[k0:]
        UK[i], LK[i] = Uk, Lk
        nbu, nbl = int((~okc).sum()), int((~okl).sum())
        log(f"  state {i}: failed cells hi={nbu} lo={nbl}")
        res[f'fail_hi_{i}'] = nbu; res[f'fail_lo_{i}'] = nbl
        ok_all &= (nbu == 0 and nbl == 0)
    if regime == 'trunc':
        res['max_arg_used'] = trk.ymax
        if not trk.ymax <= gr.X:
            ok_all = False
            log(f"  trunc regime: argument {trk.ymax} beyond X")
    res['policy_certified'] = bool(ok_all)
    gap = max(float(np.max(chi[i] - clo[i])) for i in range(2))
    res['max_policy_gap'] = gap
    log(f"  policy sandwich certified={ok_all} max gap={gap:.2e} t={time.time()-t0:.0f}s")
    if not ok_all:
        res['Z_sign_certified'] = 0
        return res
    # coupled chains
    ha = 2.0 ** -ha_exp
    Na = int(np.ceil(abar / ha)) + 1
    ag = ha * np.arange(Na)
    need(ag[-1] >= abar, 'chain grid top below abar')
    idx_hi, idx_lo = [], []
    for i in range(2):
        xa = iadd(imul_pos(RI, (ag, ag)), m.e[i])
        if regime == 'trunc':
            need(xa[1] <= gr.X, 'chain argument beyond X in trunc regime')
        ghi = up(xa[1] - Clo[i].lower(xa[0]))
        glo = dn(xa[0] - Chi[i].upper(xa[1]))
        ih = np.ceil(ghi / ha).astype(np.int64)
        il = np.floor(np.maximum(glo, 0.0) / ha).astype(np.int64)
        need(ih <= Na - 1, 'upper chain leaves grid')
        need(il >= 0, 'negative lower index')
        idx_hi.append(ih); idx_lo.append(np.minimum(il, Na - 1))
    gN = gam_up(Na)
    f_up = float(up(1.0 / dn(1.0 - gN)))     # >= 1/(1-gamma)
    f_dn = float(dn(1.0 / up(1.0 + gN)))     # <= 1/(1+gamma)
    def step(p, idx, side):
        q = []
        for e in range(2):
            b = np.bincount(idx[e], weights=p[e], minlength=Na)
            q.append(up(b * f_up) if side == 'hi' else dn(b * f_dn))
        new = []
        for e2 in range(2):
            if side == 'hi':
                t = up(up(m.P[0][e2][1] * q[0]) + up(m.P[1][e2][1] * q[1]))
            else:
                t = dn(dn(m.P[0][e2][0] * q[0]) + dn(m.P[1][e2][0] * q[1]))
            new.append(t)
        return new
    gS = gam_up(2 * Na)
    s_up = float(up(1.0 / dn(1.0 - gS))); s_dn = float(dn(1.0 / up(1.0 + gS)))
    def mean(p, side):
        if side == 'hi':
            s = up(up(np.sum(up(p[0] * ag))) + up(np.sum(up(p[1] * ag))))
            return float(up(s * s_up))
        s = dn(dn(np.sum(dn(p[0] * ag))) + dn(np.sum(dn(p[1] * ag))))
        return float(dn(s * s_dn))
    half = const('0.5')
    ph = [np.zeros(Na), np.zeros(Na)]; pl = [np.zeros(Na), np.zeros(Na)]
    for e in range(2):
        ph[e][Na - 1] = half[1]; pl[e][0] = half[0]
    Aup, Alo, nup, nlo = np.inf, -np.inf, 0, 0
    best_ph, best_pl = None, None
    hist = []
    for t in range(nsteps):
        ph = step(ph, idx_hi, 'hi'); pl = step(pl, idx_lo, 'lo')
        if t % 25 == 24:
            mu, ml = mean(ph, 'hi'), mean(pl, 'lo')
            if mu < Aup:
                Aup, nup, best_ph = mu, t + 1, [p.copy() for p in ph]
            if ml > Alo:
                Alo, nlo, best_pl = ml, t + 1, [p.copy() for p in pl]
            hist.append((t + 1, mu, ml))
            if len(hist) > 4 and abs(hist[-1][1] - hist[-5][1]) < 1e-9 and abs(hist[-1][2] - hist[-5][2]) < 1e-9:
                break
    Db = m.demand(Rb); Da = m.demand(Ra)
    res.update({'A_upper': Aup, 'A_lower': Alo, 'n_upper': nup, 'n_lower': nlo,
                'D_at_Rb_lower': float(Db[0]), 'D_at_Ra_upper': float(Da[1]), 'chain_steps': hist[-1][0], 'ha': ha, 'Na': Na})
    if Aup < Db[0]:
        sign = -1
    elif Alo > Da[1]:
        sign = +1
    else:
        sign = 0
    res['Z_sign_certified'] = sign
    log(f"  A in [{Alo:.6f}, {Aup:.6f}]  D(Rb)>={Db[0]:.6f} D(Ra)<={Da[1]:.6f}  sign={sign}  t={time.time()-t0:.0f}s")
    if dump:
        np.savez_compressed(dump, x0=x0, h=h, n=n, Ra=Ra, Rb=Rb, regime=regime, kap=kap, theta=theta, abar=abar,
                            chi0=chi[0], chi1=chi[1], clo0=clo[0], clo1=clo[1], U0=UK[0], U1=UK[1], L0=LK[0], L1=LK[1],
                            ha=ha, Na=Na, ih0=idx_hi[0], ih1=idx_hi[1], il0=idx_lo[0], il1=idx_lo[1],
                            nup=nup, nlo=nlo, Aup=Aup, Alo=Alo)
    return res

DD = os.environ.get('T18_WORK_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'work'))

def run_list(items, out, maxdepth=4):
    """items: list of (Ra_str, Rb_str, regime). Failing intervals are bisected at the midpoint."""
    os.makedirs(DD, exist_ok=True)
    allres = {'env': env_info(), 'results': []}
    queue = [(F(a), F(b), r, 0) for a, b, r in items]
    while queue:
        a, b, r, dep = queue.pop(0)
        Ra, Rb = float(a), float(b)
        need(F(Ra) == a and F(Rb) == b, 'interval endpoints must be exactly representable')
        tag = f"{Ra:.10f}_{Rb:.10f}"
        try:
            res = certify_iv(Ra, Rb, r, dump=f"{DD}/certiv_{tag}.npz")
        except CertError as ex:
            res = {'Ra': Ra, 'Rb': Rb, 'regime': r, 'Z_sign_certified': 0, 'error': str(ex)}
            print('  CertError:', ex)
        res['depth'] = dep
        allres['results'].append(res)
        json.dump(allres, open(out, 'w'), indent=1)
        sys.stdout.flush()
        if res['Z_sign_certified'] == 0 and a < b and dep < maxdepth:
            mid = (a + b) / 2
            print(f"  -> bisect at {float(mid)}")
            queue = [(a, mid, r, dep + 1), (mid, b, r, dep + 1)] + queue
    return allres

if __name__ == '__main__':
    spec = json.load(open(sys.argv[1]))
    run_list([tuple(x) for x in spec], sys.argv[2])
