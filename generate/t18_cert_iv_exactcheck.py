"""Independent exact re-check of a t18_cert_iv certificate dump (interval or point).

Exact (no floating point in any test):
 * a random sample of node tests (upper and lower Coleman tests, worst-case R mix), with the
   sample size per state given on the command line;
 * a random sample of cell tests plus the cells next to the borrowing-constraint kink;
 * ALL chain index maps, exhaustively:  ih*ha >= (Rb a+e) - c_lo(Ra a+e)  and
   il*ha <= max((Ra a+e) - c_hi(Rb a+e), 0),  ih <= Na-1;
 * the coupled chains are re-propagated from scratch in exact integer arithmetic (masses scaled
   by 2^52, transition rounded up for the upper chain and down for the lower chain) for the
   number of steps recorded in the dump, and the resulting mean bounds are compared with the
   exact demand D(Rb) (negative sign) or D(Ra) (positive sign);
 * kappa / support / truncation conditions.
This re-implements the chain step independently of t18_cert_iv (review item: "nobody has yet
re-implemented the chain step independently and rigorously")."""
import sys, json, random, time
from fractions import Fraction as F
import numpy as np

BETA, STAY, ELOW, DELTA, ALPHA = F(3, 10), F(99, 100), F(1, 20), F(9, 10), F(684, 1000)
E = [ELOW, F(1)]
P = [[STAY, 1 - STAY], [1 - STAY, STAY]]
L = (ELOW + 1) / 2

def D(R):
    return ALPHA * L / ((1 - ALPHA) * (R - 1 + DELTA))

class PL:
    def __init__(self, x0, h, c, kind, kap):
        self.x0, self.h, self.c, self.kind, self.kap = F(float(x0)), F(float(h)), c, kind, F(float(kap))
        self.n = len(c)
        self.X = self.x0 + self.h * (self.n - 1)
    def __call__(self, y):
        if y > self.X:
            cX = F(float(self.c[-1]))
            return cX + (y - self.X) if self.kind == 'hi' else max(cX, self.kap * y)
        k = int((y - self.x0) / self.h)
        k = min(max(k, 0), self.n - 2)
        xk = self.x0 + self.h * k
        ck, ck1 = F(float(self.c[k])), F(float(self.c[k + 1]))
        return ck + (ck1 - ck) * (y - xk) / self.h

def Hmix(Rmult, Rarg, C, x, v, i, trunc_X=None, viol=None):
    s = Rarg * (x - v)
    tot = F(0)
    for j in range(2):
        y = s + E[j]
        if trunc_X is not None and y > trunc_X:
            viol.append(float(y))
        tot += P[i][j] * C[j](y) ** -8
    return BETA * Rmult * tot

def main(path, nsample=400, seed=7):
    t0 = time.time()
    z = np.load(path)
    d = {k: z[k] for k in z.files}
    Ra, Rb = F(float(d['Ra'])), F(float(d['Rb']))
    regime = str(d['regime'])
    x0, h, n = d['x0'], d['h'], int(d['n'])
    fx0, fh = F(float(x0)), F(float(h))
    Xtop = fx0 + fh * (n - 1)
    kap = F(float(d['kap']))
    Chi = [PL(x0, h, d['chi0'], 'hi', kap), PL(x0, h, d['chi1'], 'hi', kap)]
    Clo = [PL(x0, h, d['clo0'], 'lo', kap), PL(x0, h, d['clo1'], 'lo', kap)]
    tX = Xtop if regime == 'trunc' else None
    viol = []
    rnd = random.Random(seed)
    out = {'Ra': float(Ra), 'Rb': float(Rb), 'regime': regime, 'nodes_checked': 0, 'nodes_failed': 0}
    for i in range(2):
        k0 = int((E[i] - fx0) / fh)
        U, Lb = d[f'U{i}'], d[f'L{i}']
        for k in rnd.sample(range(k0, n), nsample):
            x = fx0 + fh * k
            u, l = F(float(U[k])), F(float(Lb[k]))
            ok_u = (u >= x) or (u ** -8 <= Hmix(Ra, Rb, Chi, x, u, i, tX, viol))
            ok_l = (l <= x) and (l ** -8 >= Hmix(Rb, Ra, Clo, x, l, i, tX, viol)) and (l ** -8 >= x ** -8)
            ok_u &= F(float(d[f'chi{i}'][k])) >= u
            ok_l &= F(float(d[f'clo{i}'][k])) <= l
            out['nodes_checked'] += 2
            out['nodes_failed'] += (not ok_u) + (not ok_l)
    out['trunc_arg_violations'] = len(viol)
    out['cells_checked'] = 0; out['cells_failed'] = 0
    clamp = lambda t: min(max(t, F(0)), F(1))
    for i in range(2):
        k0 = int((E[i] - fx0) / fh)
        U, Lb, ch, cl = d[f'U{i}'], d[f'L{i}'], d[f'chi{i}'], d[f'clo{i}']
        xs = np.asarray(x0 + h * np.arange(k0, n))
        kink = int(np.argmax(ch[k0:] < xs)) + k0
        ks = set(rnd.sample(range(k0, n - 1), nsample)) | set(range(max(k0, kink - 3), min(n - 1, kink + 3)))
        for k in ks:
            Uk, Uk1 = F(float(U[k])), F(float(U[k + 1]))
            Lk, Lk1 = F(float(Lb[k])), F(float(Lb[k + 1]))
            a, b = F(float(ch[k])), F(float(ch[k + 1]))
            okc = a >= Uk and b >= Uk1 and a + (b - a) * clamp((Uk1 - Uk) / fh) >= Uk1
            a, b = F(float(cl[k])), F(float(cl[k + 1]))
            okc &= a <= Lk and b <= Lk1 and a + (b - a) * clamp((fh - (Lk1 - Lk)) / fh) <= Lk
            out['cells_checked'] += 1; out['cells_failed'] += (not okc)
    # ---- chain maps, exhaustive, exact
    ha, Na = F(float(d['ha'])), int(d['Na'])
    ih = [d['ih0'], d['ih1']]; il = [d['il0'], d['il1']]
    abar = F(float(d['abar']))
    out['chain_maps_checked'] = 0; out['chain_maps_failed'] = 0
    for i in range(2):
        for k in range(Na):
            a = ha * k
            xa, xb = Ra * a + E[i], Rb * a + E[i]
            if regime == 'trunc' and xb > Xtop:
                viol.append(float(xb))
            ok = F(int(ih[i][k])) * ha >= xb - Clo[i](xa)
            ok &= F(int(il[i][k])) * ha <= max(xa - Chi[i](xb), F(0))
            ok &= 0 <= int(il[i][k]) <= int(ih[i][k]) <= Na - 1
            out['chain_maps_checked'] += 1; out['chain_maps_failed'] += (not ok)
    out['trunc_arg_violations'] = len(viol)
    # ---- support / tail conditions
    if regime == 'kappa':
        out['kappa_ok'] = kap > 0 and ((1 - kap) * Ra) ** 8 >= BETA * Ra and (1 - kap) * Rb < 1
        out['abar_ok'] = abar >= (1 - kap) / (1 - (1 - kap) * Rb)
    else:
        out['kappa_ok'] = True
        out['abar_ok'] = Rb < 1 and abar >= 1 / (1 - Rb) and Xtop >= abar and Rb * Xtop + 1 <= Xtop
    out['abar_ok'] &= ha * (Na - 1) >= abar
    # ---- exact integer re-propagation of the coupled chains
    S = 2 ** 52
    def run(idx, side, steps):
        p = [np.zeros(Na, dtype=np.int64), np.zeros(Na, dtype=np.int64)]
        for e in range(2):
            p[e][Na - 1 if side == 'hi' else 0] = S // 2
        for _ in range(steps):
            q = []
            for e in range(2):
                b = np.zeros(Na, dtype=np.int64)
                np.add.at(b, idx[e], p[e])
                q.append(b)
            # P = [[99,1],[1,99]]/100
            if side == 'hi':
                p = [(99 * q[0] + q[1] + 99) // 100, (q[0] + 99 * q[1] + 99) // 100]
            else:
                p = [(99 * q[0] + q[1]) // 100, (q[0] + 99 * q[1]) // 100]
            if side == 'hi':
                if max(int(p[0].max()), int(p[1].max())) >= 2 ** 56:
                    raise OverflowError
        ks = np.arange(Na, dtype=object)
        tot = int(np.sum(ks * p[0].astype(object))) + int(np.sum(ks * p[1].astype(object)))
        return ha * F(tot, S)
    A_up = run(ih, 'hi', int(d['nup']))
    A_lo = run(il, 'lo', int(d['nlo']))
    out['A_upper_exact'] = float(A_up); out['A_lower_exact'] = float(A_lo)
    out['A_upper_float_dump'] = float(d['Aup']); out['A_lower_float_dump'] = float(d['Alo'])
    out['Z_negative_exact'] = A_up < D(Rb)
    out['Z_positive_exact'] = A_lo > D(Ra)
    out['D_Rb'] = float(D(Rb)); out['D_Ra'] = float(D(Ra))
    out['seconds'] = round(time.time() - t0)
    return out

if __name__ == '__main__':
    ns = int(sys.argv[1])
    res = [main(p, ns) for p in sys.argv[2:]]
    print(json.dumps(res, indent=1))
