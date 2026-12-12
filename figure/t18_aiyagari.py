"""T18: normalized stationary savings a(R) in the canonical Aiyagari model (w=1, zero borrowing limit).
Equilibrium: (R-1+delta)*a(R) = alpha*L/(1-alpha). See T18_AIYAGARI_MULTIPLICITY_PLAN.md."""
import numpy as np
from numba import njit

def agrid(amax, n, curv=3.0):
    x = np.linspace(0, 1, n)
    return amax * x**curv

@njit(cache=True)
def interp(xp, fp, x):
    # linear interpolation with linear extrapolation on right
    n = xp.shape[0]
    if x <= xp[0]:
        return fp[0]
    if x >= xp[n-1]:
        s = (fp[n-1]-fp[n-2])/(xp[n-1]-xp[n-2])
        return fp[n-1] + s*(x-xp[n-1])
    lo, hi = 0, n-1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if xp[mid] <= x: lo = mid
        else: hi = mid
    t = (x-xp[lo])/(xp[hi]-xp[lo])
    return fp[lo]*(1-t)+fp[hi]*t

@njit(cache=True)
def solve_policy(R, beta, gam, e, P, a, tol=1e-11, maxit=30000):
    S = e.shape[0]; n = a.shape[0]
    c = np.empty((S, n))
    for s in range(S):
        for i in range(n):
            c[s, i] = (R-1.0)*a[i] + e[s] if R > 1.0 else 0.5*(R*a[i]+e[s]) + 1e-12
            if c[s, i] <= 0: c[s, i] = 1e-8 + e[s]
    cnew = np.empty((S, n)); cend = np.empty(n); aend = np.empty(n)
    for it in range(maxit):
        for s in range(S):
            for j in range(n):
                emu = 0.0
                for t in range(S):
                    emu += P[s, t] * c[t, j]**(-gam)
                cend[j] = (beta*R*emu)**(-1.0/gam)
                aend[j] = (cend[j] + a[j] - e[s]) / R
            for i in range(n):
                if a[i] <= aend[0]:
                    cnew[s, i] = R*a[i] + e[s]
                else:
                    cnew[s, i] = interp(aend, cend, a[i])
        diff = 0.0
        for s in range(S):
            for i in range(n):
                d = abs(cnew[s, i]-c[s, i]) / (1.0 + c[s, i])
                if d > diff: diff = d
                c[s, i] = cnew[s, i]
        if diff < tol:
            return c, it
    return c, -1

@njit(cache=True)
def stationary(R, e, P, a, c, tol=1e-13, maxit=500000):
    S = e.shape[0]; n = a.shape[0]
    idx = np.zeros((S, n), dtype=np.int64); wt = np.zeros((S, n))
    top = 0.0
    for s in range(S):
        for i in range(n):
            ap = R*a[i] + e[s] - c[s, i]
            if ap < 0: ap = 0.0
            if ap >= a[n-1]:
                idx[s, i] = n-2; wt[s, i] = 0.0  # all mass at top point
            else:
                lo, hi = 0, n-1
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    if a[mid] <= ap: lo = mid
                    else: hi = mid
                idx[s, i] = lo; wt[s, i] = (a[hi]-ap)/(a[hi]-a[lo])
    mu = np.ones((S, n)) / (S*n)
    new = np.zeros((S, n))
    for it in range(maxit):
        new[:, :] = 0.0
        for s in range(S):
            for i in range(n):
                m = mu[s, i]
                if m == 0.0: continue
                j = idx[s, i]; w = wt[s, i]
                for t in range(S):
                    pm = P[s, t]*m
                    new[t, j] += pm*w
                    new[t, j+1] += pm*(1-w)
        diff = 0.0
        for s in range(S):
            for i in range(n):
                d = abs(new[s, i]-mu[s, i])
                if d > diff: diff = d
                mu[s, i] = new[s, i]
        if diff < tol:
            return mu, it
    return mu, -1

@njit(cache=True)
def transitions(R, e, a, c):
    S = e.shape[0]; n = a.shape[0]
    idx = np.zeros((S, n), dtype=np.int64); wt = np.zeros((S, n))
    for s in range(S):
        for i in range(n):
            ap = R*a[i] + e[s] - c[s, i]
            if ap < 0: ap = 0.0
            if ap >= a[n-1]:
                idx[s, i] = n-2; wt[s, i] = 0.0
            else:
                lo, hi = 0, n-1
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    if a[mid] <= ap: lo = mid
                    else: hi = mid
                idx[s, i] = lo; wt[s, i] = (a[hi]-ap)/(a[hi]-a[lo])
    return idx, wt

def stationary_direct(R, e, P, a, c):
    import scipy.sparse as sp, scipy.sparse.linalg as spl
    S = e.shape[0]; n = a.shape[0]
    idx, wt = transitions(R, e, a, c)
    rows=[]; cols=[]; vals=[]
    for s in range(S):
        for t in range(S):
            if P[s,t]==0: continue
            src = s*n+np.arange(n)
            rows += [src, src]; cols += [t*n+idx[s], t*n+idx[s]+1]
            vals += [P[s,t]*wt[s], P[s,t]*(1-wt[s])]
    T = sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))), shape=(S*n,S*n))
    M = (sp.identity(S*n, format='csr') - T.T).tolil()
    M[0,:] = 1.0
    b = np.zeros(S*n); b[0]=1.0
    mu = spl.spsolve(M.tocsc(), b)
    mu = np.maximum(mu, 0); mu /= mu.sum()
    return mu.reshape(S, n)

def a_of_R(R, beta, gam, e, P, n=400, amax=None, direct=True):
    if amax is None:
        amax = 60.0 * e.max() / max(1e-3, 1.0 - R*beta) if R*beta < 1 else 1e4
        amax = min(max(amax, 20.0*e.max()), 5e4)
    a = agrid(amax, n)
    c, it1 = solve_policy(R, beta, gam, e, P, a)
    if direct:
        mu = stationary_direct(R, e, P, a, c); it2 = 0
    else:
        mu, it2 = stationary(R, e, P, a, c)
    A = float((mu.sum(0)*a).sum())
    topmass = float(mu[:, -5:].sum())
    return A, topmass, it1, it2

def two_state(eps, p_stay_low, p_stay_high):
    e = np.array([eps, 1.0])
    P = np.array([[p_stay_low, 1-p_stay_low], [1-p_stay_high, p_stay_high]])
    return e, P

def rouwenhorst(n, rho, sigma):
    p = (1+rho)/2
    P = np.array([[p, 1-p], [1-p, p]])
    for k in range(3, n+1):
        Z = np.zeros((k, k))
        Z[:k-1, :k-1] += p*P; Z[:k-1, 1:] += (1-p)*P
        Z[1:, :k-1] += (1-p)*P; Z[1:, 1:] += p*P
        Z[1:-1, :] /= 2
        P = Z
    sz = sigma/np.sqrt(1-rho**2)
    z = np.linspace(-sz*np.sqrt(n-1), sz*np.sqrt(n-1), n)
    # stationary
    w, v = np.linalg.eig(P.T); pi = np.real(v[:, np.argmin(abs(w-1))]); pi /= pi.sum()
    e = np.exp(z); e /= (pi*e).sum()
    return e, P

def stat_dist(P):
    w, v = np.linalg.eig(P.T); pi = np.real(v[:, np.argmin(abs(w-1))]); return pi/pi.sum()
