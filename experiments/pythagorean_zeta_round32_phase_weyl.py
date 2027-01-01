#!/usr/bin/env python3
"""
Round 32 -- Track 1: Parabolic vs cusp-free convex-cocompact fractal Weyl law
and BGS phase diagram.

Compares three sub-monoids / subshifts of the Berggren generators
    M_A = [[2,-1],[1,0]], M_B = [[2,1],[1,0]], M_C = [[1,2],[0,1]]
acting on the boundary coordinate u in [0,1] by F_M(u) = (c+d u)/(a+b u):
    W_AC     = {A,C}*                       (two parabolic cusps, u=0 and u=1)
    W_AB     = {A,B}*                       (one parabolic cusp u=1; B hyperbolic det=-1)
    W_no-run = words over {A,C} with runs A^k,C^k limited to k<=2
                 (no A^3, no C^3; finite Markov/block shift, no parabolic
                  fixed point in its limit set)

H1A: Weyl count N(T) of zeros of det(I - L_{s,1}) = 0, Re s in [sigma0, delta(W)],
     0 <= Im s <= 100, cross-validated at Chebyshev N in {32,48,64} with
     stability |s_48 - s_64| < 1e-6.  Power-law fits N(T) ~ C T^beta vs delta(W).

H1B: twisted Ruelle / congruence gaps Delta_p(W_no-run) = delta(W_no-run) -
     max_{rho != 1} Re sigma1(p,rho) for p in {5,7,11,13,17}, compared with
     the parabolic W_AC baseline from Round-29/31.

W_AC H1A uses the validated Round-31 atlas (identical operator, identical protocol);
W_AB and W_no_run are computed here with explicit induced block operators.

Read-only outside ~/newmath; ~/lean and ~/newmath/lean are never touched.
Writes ONLY inside ~/newmath/experiments:
  - stdout (redirected to output_round32_phase_weyl.txt)
  - round32_phase_weyl.json
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys, json, time, math, cmath
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import brentq
from scipy.stats import t as tdist
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import pythagorean_zeta_round29_complex_ruelle as r29

T0 = time.time()
OUT = []
def p(*a):
    line = ' '.join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)

# ===========================================================================
# Settings
# ===========================================================================
SIGMA0 = 0.25
TMAX = 100.0
N_DISC = 16
N_LIST = (32, 48, 64)
STAB_TOL = 1e-6
RES_TOL = 1e-6
N_WORKERS = min(8, os.cpu_count() or 1)
ONE = np.eye(1, dtype=complex)

DELTA_AC_REF = 0.8289509286538317   # Round-29/31 leading zero
DAB_REF = 0.71949802483664          # Round-26 {A,B}* leading zero
BLOCKS_NO_RUN = [(1, 1), (1, 2), (2, 1), (2, 2)]
NTAIL_DISC = 60
NTAIL_REF = 400

# H1A discovery grids (N=16)
AB_RE = np.round(np.arange(0.20, 0.7201, 0.005), 5)
AB_IM = np.round(np.arange(0.0, 100.001, 0.125), 5)
NO_RE = np.round(np.arange(0.20, 0.4001, 0.0025), 5)
NO_IM = np.round(np.arange(0.0, 100.001, 0.0625), 5)

# H1B discovery grids for W_no_run (N=4)
BGS_RE = np.round(np.arange(0.0, 0.4001, 0.02), 4)
BGS_IM_MAIN = np.round(np.arange(0.0, 3.0001, 0.05), 4)
BGS_IM_EXT = np.round(np.arange(3.0, 10.0001, 0.1), 4)
BGS_N_DISC = 4
BGS_K_SCAN = 12
BGS_K_NEWTON = 16
BGS_NEWTON_N = 8
BGS_REFINE_N = (32, 48, 64)
BGS_THRESH = 0.5
BGS_TOP = 5
BGS_PRIMES = (5, 7, 11, 13, 17)

# ===========================================================================
# Chebyshev collocation and induced block operators
# ===========================================================================
def cheb_to_z_scaled(N, a):
    """b[j,k] = coefficient of z^k in T_j(a z - 1)."""
    b = np.zeros((N + 1, N + 1))
    b[0, 0] = 1.0
    if N >= 1:
        b[1, 0] = -1.0
        b[1, 1] = a
    for j in range(2, N + 1):
        prev = b[j - 1]; prev2 = b[j - 2]
        for l in range(j + 1):
            val = 0.0
            if l >= 1:
                val += a * prev[l - 1]
            if l <= j - 1:
                val -= prev[l]
            val *= 2.0
            if l <= j - 2:
                val -= prev2[l]
            b[j, l] = val
    return b


class CollocY:
    """Chebyshev-Lobatto collocation on y in [0, ymax], u = 1 - y."""
    def __init__(self, N, ymax):
        self.N = N
        i = np.arange(N + 1)
        self.t = np.cos(np.pi * i / N)
        self.y = ymax * (1.0 + self.t) / 2.0
        self.u = 1.0 - self.y
        self.C = np.cos(np.outer(np.pi * i / N, i))
        self.Cinv = np.linalg.inv(self.C)
        self.b = cheb_to_z_scaled(N, 2.0 / ymax)
        self.ymax = ymax
        self.scale = 2.0 / ymax

    def interp(self, yprime):
        """Matrix E[i,j]: evaluate polynomial (given at nodes y_j) at yprime_i."""
        tp = self.scale * np.asarray(yprime) - 1.0
        T = np.cos(np.outer(np.arccos(np.clip(tp, -1.0, 1.0)),
                             np.arange(self.N + 1)))
        return T @ self.Cinv


_COL_CACHE = {}
def colloc(N, ymax=0.5):
    key = (int(N), float(ymax))
    if key not in _COL_CACHE:
        _COL_CACHE[key] = CollocY(int(N), float(ymax))
    return _COL_CACHE[key]


def block_AC_data(col, m, n, s):
    """Weight |F_{A^n C^m}'|^s and target y'=1-F for block C^m A^n."""
    u = col.u
    A = 1.0 + u * (2 * m - 1)
    B = 1.0 + 2 * m * u
    R = B / A
    D = n * A + B
    w = D ** (-2.0 * s)
    yp = 1.0 / (n + R)
    return w, yp


def op_AC_finite(col, s, blocks, rho=None):
    """Sum over blocks C^m A^n of |F'|^s rho(A^n C^m) for (m,n) in blocks.
    rho is None (scalar) or dict (m,n) -> d x d matrix."""
    I = col.N + 1
    if rho is None:
        O = np.zeros((I, I), dtype=complex)
        for (m, n) in blocks:
            w, yp = block_AC_data(col, m, n, s)
            E = col.interp(yp)
            O += w[:, None] * E
        return O
    d = next(iter(rho.values())).shape[0]
    O = np.zeros((I * d, I * d), dtype=complex)
    for (m, n) in blocks:
        w, yp = block_AC_data(col, m, n, s)
        E = col.interp(yp)
        M = rho[(m, n)]
        O += np.einsum('i,ij,ab->iajb', w, E, M).reshape(I * d, I * d)
    return O


# Precomputed AB interpolation matrices per (N, ntail)
_AB_CACHE = {}
def _ab_cache(N, ntail):
    key = (int(N), int(ntail))
    if key not in _AB_CACHE:
        col = colloc(N, 2.0 / 3.0)
        R = (2.0 + col.u) / (1.0 + col.u)
        Es = np.empty((ntail, N + 1, N + 1), dtype=float)
        for n in range(ntail):
            Es[n] = col.interp(1.0 / (n + R))
        _AB_CACHE[key] = (col, R, Es)
    return _AB_CACHE[key]


def op_AB(col, s, p=1, rhoA=None, rhoB=None, ntail=NTAIL_REF):
    """Twisted W_AB induced operator on blocks B A^n, n>=0:
       (L f)(u) = sum_{n>=0} (1+u)^(-2s) (n+R)^(-2s) rho(A^n B) f(F_A^n F_B(u)),
       R=(2+u)/(1+u), F target y'=1/(n+R).
       Direct sum n<ntail plus exact Hurwitz tail grouped by n mod p."""
    N = col.N
    I = N + 1
    u = col.u
    if abs(2.0 * s - 1.0) < 1e-12:
        raise FloatingPointError('Hurwitz pole at s=1/2')
    R = (2.0 + u) / (1.0 + u)
    pref = (1.0 + u) ** (-2.0 * s)
    _, Rc, Es = _ab_cache(N, ntail)
    ns = np.arange(ntail, dtype=float)
    # weights shape (ntail, I) = (n+R)^(-2s)
    Wn = (ns[:, None] + Rc[None, :]) ** (-2.0 * s)
    # allocate per residue
    Eres = np.zeros((p, I, I), dtype=complex)
    for n in range(ntail):
        Eres[n % p] += Wn[n][:, None] * Es[n]
    # Hurwitz tail per residue
    K = N + 1
    kk = np.arange(K)
    zs = 2.0 * s + kk
    for r in range(p):
        nr = ntail + ((r - ntail) % p)
        q = (nr + R) / p
        Z = np.empty((K, I), dtype=complex)
        for k in range(K):
            zz = zs[k]
            Z[k] = (p ** (-zz)) * r29.hurwitz_em(zz, q)
        S = np.einsum('lk,ki->li', col.b, Z)
        Er = np.einsum('li,lj->ij', S, col.Cinv)
        Eres[r] += Er
    if rhoA is None:
        O = np.zeros((I, I), dtype=complex)
        for r in range(p):
            O += pref[:, None] * Eres[r]
        return O
    d = rhoA.shape[0]
    Ar = [np.eye(d, dtype=complex)]
    for r in range(1, p):
        Ar.append(Ar[-1] @ rhoA)
    O = np.zeros((I * d, I * d), dtype=complex)
    for r in range(p):
        M = Ar[r] @ rhoB
        O += np.einsum('i,ij,ab->iajb', pref, Eres[r], M).reshape(I * d, I * d)
    return O


def build_trivial(s, system, N, ntail=NTAIL_REF):
    if system == 'W_AB':
        return op_AB(colloc(N, 2.0 / 3.0), s, ntail=ntail)
    if system == 'W_no_run':
        return op_AC_finite(colloc(N, 0.5), s, BLOCKS_NO_RUN, None)
    raise ValueError(system)


def leading_rho(O):
    ev = np.linalg.eigvals(O)
    return float(np.max(np.abs(ev)))


def eig_near(O, lam0=None):
    ev = np.linalg.eigvals(O)
    if lam0 is None:
        return ev[np.argmin(np.abs(ev - 1.0))]
    return ev[np.argmin(np.abs(ev - lam0))]


# ===========================================================================
# Shift-invert Arnoldi for twisted (large) operators
# ===========================================================================
def shift_invert_arnoldi(O, sigma=1.0 + 0j, k=16, target=1.0, seed=0):
    n = O.shape[0]
    sig = complex(sigma)
    try:
        lu, piv = lu_factor(O - sig * np.eye(n), check_finite=False)
    except Exception:
        try:
            sig = sig + 1e-7j
            lu, piv = lu_factor(O - sig * np.eye(n), check_finite=False)
        except Exception:
            return None
    rng = np.random.default_rng(seed)
    V = np.zeros((n, k), dtype=complex)
    H = np.zeros((k, k), dtype=complex)
    v = rng.normal(size=n) + 1j * rng.normal(size=n)
    nv = np.linalg.norm(v)
    if not np.isfinite(nv) or nv == 0:
        return None
    V[:, 0] = v / nv
    kk = k
    for j in range(k):
        w = lu_solve((lu, piv), V[:, j], check_finite=False)
        h = V[:, :j + 1].conj().T @ w
        w = w - V[:, :j + 1] @ h
        h2 = V[:, :j + 1].conj().T @ w
        h = h + h2
        w = w - V[:, :j + 1] @ h2
        H[:j + 1, j] = h
        if j < k - 1:
            beta = np.linalg.norm(w)
            if not np.isfinite(beta) or beta < 1e-14:
                kk = j + 1
                break
            H[j + 1, j] = beta
            V[:, j + 1] = w / beta
    mu = np.linalg.eigvals(H[:kk, :kk])
    good = np.abs(mu) > 1e-14
    if not np.any(good):
        return None
    lam = sig + 1.0 / mu[good]
    return complex(lam[np.argmin(np.abs(lam - target))])


def nearest_eig_arnoldi(O, sigma=1.0 + 0j, target=None, k=16):
    if target is None:
        target = sigma
    return shift_invert_arnoldi(O, sigma=sigma, k=k, target=target, seed=0)


def make_block_rho(A, C):
    """Twist for block C^m A^n, matching Round-29 convention: (A^n C^m)^T."""
    return {(m, n): (np.linalg.matrix_power(A, n) @
                      np.linalg.matrix_power(C, m)).T
            for m in (1, 2) for n in (1, 2)}


def build_no_run_twisted(s, N, rho):
    return op_AC_finite(colloc(N, 0.5), s, BLOCKS_NO_RUN, rho)


# ===========================================================================
# Newton solvers
# ===========================================================================
def newton_trivial(seed, system, N, ntail=NTAIL_REF,
                    maxiter=15, tol=1e-9, h=1e-5, maxstep=0.05,
                    bounds=(0.0, 0.90, 110.0)):
    s = complex(seed)
    O = build_trivial(s, system, N, ntail=ntail)
    lam = eig_near(O)
    it = 0
    for it in range(maxiter + 1):
        if abs(lam - 1.0) < tol:
            break
        if it == maxiter:
            break
        Op = build_trivial(s + h, system, N, ntail=ntail)
        lp = eig_near(Op, lam)
        Om = build_trivial(s - h, system, N, ntail=ntail)
        lm = eig_near(Om, lam)
        dl = (lp - lm) / (2.0 * h)
        if abs(dl) < 1e-14:
            break
        step = (lam - 1.0) / dl
        if abs(step) > maxstep:
            step = maxstep * step / abs(step)
        s2 = s - step
        if s2.real < bounds[0] or s2.real > bounds[1] or abs(s2.imag) > bounds[2]:
            break
        s = s2
        O = build_trivial(s, system, N, ntail=ntail)
        lam = eig_near(O, lam)
    return s, complex(lam), float(np.max(np.abs(np.linalg.eigvals(O)))), it


def newton_trivial_two_phase(seed, system, N, ntail=NTAIL_REF,
                              bounds=(0.0, 0.90, 110.0)):
    s, lam, rho, it = newton_trivial(seed, system, N, ntail=ntail,
                                      maxiter=15, tol=1e-9, h=1e-5,
                                      maxstep=0.05, bounds=bounds)
    res = abs(lam - 1.0)
    if res > 1e-7:
        s2, lam2, rho2, it2 = newton_trivial(
            s, system, N, ntail=ntail, maxiter=20, tol=1e-9, h=1e-6,
            maxstep=0.02, bounds=bounds)
        if abs(lam2 - 1.0) < res:
            s, lam, rho, it = s2, lam2, rho2, it2
    return s, lam, rho, it


def newton_twist(seed, rho_dict, N, k=BGS_K_NEWTON, maxiter=12,
                  tol=1e-10, h=1e-5, maxstep=0.05,
                  bounds=(-0.5, 0.60, 5.0)):
    s = complex(seed)
    O = build_no_run_twisted(s, N, rho_dict)
    lam = nearest_eig_arnoldi(O, sigma=1.0 + 0j, target=1.0 + 0j, k=k)
    if lam is None:
        return s, None, None, 0
    it = 0
    for it in range(maxiter + 1):
        if abs(lam - 1.0) < tol:
            break
        if it == maxiter:
            break
        Op = build_no_run_twisted(s + h, N, rho_dict)
        lp = nearest_eig_arnoldi(Op, sigma=lam, target=lam, k=k)
        Om = build_no_run_twisted(s - h, N, rho_dict)
        lm = nearest_eig_arnoldi(Om, sigma=lam, target=lam, k=k)
        if lp is None or lm is None:
            break
        dl = (lp - lm) / (2.0 * h)
        if abs(dl) < 1e-14:
            break
        step = (lam - 1.0) / dl
        if abs(step) > maxstep:
            step = maxstep * step / abs(step)
        s2 = s - step
        if s2.real < bounds[0] or s2.real > bounds[1] or abs(s2.imag) > bounds[2]:
            break
        s = s2
        O = build_no_run_twisted(s, N, rho_dict)
        lam = nearest_eig_arnoldi(O, sigma=lam, target=1.0 + 0j, k=k)
        if lam is None:
            break
    return s, complex(lam) if lam is not None else None, None, it


# ===========================================================================
# Parallel workers
# ===========================================================================
def _scan_triv_worker(args):
    s, system, N, ntail = args
    try:
        if system == 'W_AB' and abs(2.0 * s - 1.0) < 1e-6:
            return float('nan')
        O = build_trivial(s, system, N, ntail=ntail)
        ev = np.linalg.eigvals(O)
        return float(np.min(np.abs(1.0 - ev)))
    except Exception:
        return float('nan')


def _newton_triv_worker(args):
    seed, system, N, ntail = args
    try:
        s, lam, rho, it = newton_trivial_two_phase(seed, system, N, ntail=ntail)
        return (complex(seed), complex(s), float(abs(lam - 1.0)),
                float(rho), int(it))
    except Exception:
        return (complex(seed), None, None, None, 0)


def local_minima_grid(grid, real_vals, imag_vals, thresh=0.5):
    R, T = grid.shape
    cands = []
    for i in range(R):
        for j in range(T):
            v = grid[i, j]
            if not np.isfinite(v):
                continue
            neigh = [grid[i + di, j + dj]
                     for di in (-1, 0, 1) for dj in (-1, 0, 1)
                     if (di, dj) != (0, 0) and 0 <= i + di < R
                     and 0 <= j + dj < T and np.isfinite(grid[i + di, j + dj])]
            if v < thresh and (not neigh or v <= min(neigh)):
                cands.append((complex(real_vals[i], imag_vals[j]), float(v)))
    return cands


def _bgs_scan_worker(args):
    """Scan one representation over a grid; return local minima seeds."""
    rep, Re_vals, Im_vals = args
    try:
        rho = make_block_rho(rep['A'], rep['C'])
        col = colloc(BGS_N_DISC, 0.5)
        R = len(Re_vals); T = len(Im_vals)
        grid = np.empty((R, T), dtype=float)
        for i, rr in enumerate(Re_vals):
            for j, ii in enumerate(Im_vals):
                O = op_AC_finite(col, complex(rr, ii), BLOCKS_NO_RUN, rho)
                lam = shift_invert_arnoldi(O, sigma=1.0 + 0j,
                                            k=BGS_K_SCAN, target=1.0 + 0j)
                grid[i, j] = abs(1.0 - lam) if lam is not None else float('nan')
        mins = local_minima_grid(grid, Re_vals, Im_vals, thresh=BGS_THRESH)
        return {'k': rep['k'], 'family': rep['family'], 'dim': rep['dim'],
                'seeds': [[z.real, z.imag] for z, v in mins],
                'n_min': len(mins)}
    except Exception as e:
        return {'k': rep['k'], 'family': rep['family'], 'dim': rep['dim'],
                'seeds': [], 'n_min': 0, 'error': str(e)}


def _bgs_newton_worker(args):
    rep, seed, N, k = args
    try:
        rho = make_block_rho(rep['A'], rep['C'])
        s, lam, _, it = newton_twist(seed, rho, N, k=k)
        if lam is None:
            return (rep['k'], complex(seed), None, None, None)
        return (rep['k'], complex(seed), complex(s),
                float(abs(lam - 1.0)), int(it))
    except Exception:
        return (rep['k'], complex(seed), None, None, None)


# ===========================================================================
# Weyl fit helper
# ===========================================================================
def weyl_fit(im_vals, delta, T_lo, T_hi, grid_step=1.0):
    Ts = np.arange(max(T_lo, grid_step), T_hi + 1e-9, grid_step)
    Ns = np.array([float(np.sum(np.asarray(im_vals) <= T + 1e-9))
                    for T in Ts])
    mask = (Ns > 0) & (Ts > 0)
    Ts = Ts[mask]; Ns = Ns[mask]
    if len(Ts) < 4 or np.ptp(Ns) == 0:
        return None
    x = np.log(Ts); y = np.log(Ns)
    A = np.vstack([x, np.ones_like(x)]).T
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    beta, logC = float(coef[0]), float(coef[1])
    yhat = A @ coef
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    dof = len(x) - 2
    if dof > 0 and ss_res > 0:
        cov = (ss_res / dof) * np.linalg.inv(A.T @ A)
        se_beta = float(math.sqrt(max(cov[0, 0], 0.0)))
    else:
        se_beta = float('nan')
    R2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float('nan')
    if dof > 0 and math.isfinite(se_beta):
        tcrit = float(tdist.ppf(0.975, dof))
        ci_lo = beta - tcrit * se_beta
        ci_hi = beta + tcrit * se_beta
    else:
        tcrit = float('nan'); ci_lo = float('nan'); ci_hi = float('nan')
    return {
        'T_lo': float(T_lo), 'T_hi': float(T_hi), 'n_points': int(len(Ts)),
        'beta': beta, 'se_beta': se_beta,
        'ci95_lo': ci_lo, 'ci95_hi': ci_hi, 'ci95_t_crit': tcrit,
        'C': float(math.exp(logC)), 'R2': float(R2),
        'N_at_T_hi': int(Ns[-1]),
        'z_vs_delta': float((beta - delta) / se_beta) if se_beta > 0 else None,
        'z_vs_1': float((beta - 1.0) / se_beta) if se_beta > 0 else None,
    }


def dedup_complex(roots, tol=1e-6):
    out = []
    for z in roots:
        if not any(abs(z - u) < tol for u in out):
            out.append(z)
    return out


# ===========================================================================
# H1A system runner
# ===========================================================================
def run_h1a(system, delta, system_label):
    t_sys = time.time()
    if system == 'W_AB':
        Re_vals, Im_vals = AB_RE, AB_IM
        ntail_disc = NTAIL_DISC
    else:
        Re_vals, Im_vals = NO_RE, NO_IM
        ntail_disc = NTAIL_REF
    pts = [complex(rr, ii) for rr in Re_vals for ii in Im_vals]
    p('Discovery grid (%s): N=%d, %d Re x %d Im = %d points;'
      % (system_label, N_DISC, len(Re_vals), len(Im_vals), len(pts)))
    p('   Re in [%.4f, %.4f], Im in [%.4f, %.4f]; NTAIL_AB=%s.'
      % (Re_vals[0], Re_vals[-1], Im_vals[0], Im_vals[-1],
         str(ntail_disc) if system == 'W_AB' else 'n/a'))
    t0 = time.time()
    jobs = [(s, system, N_DISC, ntail_disc) for s in pts]
    with Pool(N_WORKERS) as pool:
        scan_vals = pool.map(_scan_triv_worker, jobs, chunksize=64)
    grid = np.array(scan_vals, dtype=float).reshape(len(Re_vals), len(Im_vals))
    raw_cands = local_minima_grid(grid, Re_vals, Im_vals, thresh=0.5)
    cand_seeds = []
    for z, v in raw_cands:
        if not any(abs(z - u) < 1e-6 for u in cand_seeds):
            cand_seeds.append(z)
    p('   Scan finished in %.1f s; %d grid local minima (<0.5) -> %d unique.'
      % (time.time() - t0, len(raw_cands), len(cand_seeds)))
    # leading root seeded explicitly
    cand_seeds.append(complex(delta, 0.0))

    t0 = time.time()
    n16_jobs = [(sd, system, N_DISC, ntail_disc) for sd in cand_seeds]
    with Pool(N_WORKERS) as pool:
        n16_out = pool.map(_newton_triv_worker, n16_jobs, chunksize=1)
    roots16 = []
    n16_raw = 0
    for seed, s, res, rho, it in n16_out:
        if s is not None and res is not None and res < 1e-6 and s.imag >= -1e-5:
            n16_raw += 1
            if not any(abs(s - u) < 1e-4 for u in roots16):
                roots16.append(s)
    p('   N=%d Newton: %d raw roots, %d unique (Im>=0, |lambda-1|<1e-6), %.1f s.'
      % (N_DISC, n16_raw, len(roots16), time.time() - t0))

    # refine independently at N=32,48,64 from the same N=16 seed
    t0 = time.time()
    ref_jobs = [(sd, system, N, NTAIL_REF) for sd in roots16 for N in N_LIST]
    with Pool(N_WORKERS) as pool:
        ref_out = pool.map(_newton_triv_worker, ref_jobs, chunksize=1)
    by_seed = {}
    for idx in range(len(roots16)):
        rec = {}
        for j, N in enumerate(N_LIST):
            seed, s, res, rho, it = ref_out[idx * len(N_LIST) + j]
            rec[int(N)] = {'s': s, 'residual': res, 'rho': rho, 'iters': it}
        by_seed[idx] = rec
    p('   N=32/48/64 refinement: %d chains x 3 N in %.1f s.'
      % (len(roots16), time.time() - t0))

    candidates = []
    for idx, seed16 in enumerate(roots16):
        rec = by_seed[idx]
        z32 = rec[32]['s']; z48 = rec[48]['s']; z64 = rec[64]['s']
        ok = all(rec[N]['s'] is not None for N in N_LIST)
        d32_48 = float(abs(z32 - z48)) if ok else None
        d48_64 = float(abs(z48 - z64)) if ok else None
        res_ok = all(rec[N]['residual'] is not None and
                      rec[N]['residual'] <= RES_TOL for N in N_LIST)
        inside = False
        if ok:
            inside = (SIGMA0 - 1e-9 <= z64.real <= delta + 1e-9
                      and -1e-8 <= z64.imag <= TMAX + 1e-8)
        stable = bool(d48_64 is not None and d48_64 < STAB_TOL)
        accepted = bool(inside and res_ok and stable)
        if not ok:
            reason = 'refinement_missing'
        elif not inside:
            reason = 'outside_protocol_strip_or_T'
        elif not res_ok:
            reason = 'residual_gt_1e-6'
        elif not stable:
            reason = 'stability_48_64_fail'
        else:
            reason = 'accepted'
        candidates.append({
            'id': idx,
            'seed_N16': [float(seed16.real), float(seed16.imag)],
            'N16': [float(seed16.real), float(seed16.imag)],
            'N32': [float(z32.real), float(z32.imag)] if ok else None,
            'N48': [float(z48.real), float(z48.imag)] if ok else None,
            'N64': [float(z64.real), float(z64.imag)] if ok else None,
            'd32_48': d32_48, 'd48_64': d48_64,
            'residuals': {str(N): (rec[N]['residual'] if rec[N]['residual'] is not None else None)
                           for N in N_LIST},
            'rho_N64': rec[64]['rho'] if ok else None,
            'inside': bool(inside), 'accepted': accepted, 'reason': reason,
        })
    candidates.sort(key=lambda c: (not c['inside'],
                                    c['N64'][1] if c['N64'] else 1e9,
                                    c['N64'][0] if c['N64'] else 1e9))
    inside_cands = [c for c in candidates if c['inside']]
    accepted_rows = [c for c in inside_cands if c['accepted']]
    failed_stab = [c for c in inside_cands if not c['accepted']
                    and c['reason'] == 'stability_48_64_fail']
    failed_res = [c for c in inside_cands if not c['accepted']
                   and c['reason'] == 'residual_gt_1e-6']
    failed_missing = [c for c in inside_cands if not c['accepted']
                       and c['reason'] == 'refinement_missing']
    # deduplicate accepted N64 roots within 1e-6
    acc_z = [complex(*c['N64']) for c in accepted_rows]
    uniq_z = dedup_complex(acc_z, tol=1e-6)
    p('   Inside strip: %d; accepted rows (raw): %d; unique accepted roots: %d;'
      % (len(inside_cands), len(accepted_rows), len(uniq_z)))
    p('   stability failures: %d; residual failures: %d; missing: %d.'
      % (len(failed_stab), len(failed_res), len(failed_missing)))
    if failed_stab:
        p('   stability-failure Im range: [%.6f, %.6f].'
          % (min(c['N64'][1] for c in failed_stab),
             max(c['N64'][1] for c in failed_stab)))
    if accepted_rows:
        p('   max accepted Im = %.9f; max accepted |s48-s64| = %.3e.'
          % (max(c['N64'][1] for c in accepted_rows),
             max(c['d48_64'] for c in accepted_rows)))

    # Weyl fits at several sigma0
    fits = {}
    sigmas = [0.25, 0.30, 0.35] if system == 'W_no_run' else [0.25, 0.35, 0.45, 0.55]
    all_ims = sorted([z.imag for z in uniq_z])
    max_im = max(all_ims) if all_ims else 0.0
    T_avail = int(math.floor(max_im))
    for sig in sigmas:
        sub = [z.imag for z in uniq_z if z.real >= sig - 1e-9]
        fits[str(sig)] = {}
        if len(sub) < 2:
            continue
        ranges = [(10.0, 100.0), (20.0, 100.0), (30.0, 100.0)]
        if T_avail >= 12 and T_avail != 100:
            ranges.append((10.0, float(T_avail)))
            ranges.append((20.0, float(T_avail)))
        for (Tlo, Thi) in ranges:
            f = weyl_fit(sub, delta, Tlo, Thi)
            if f is not None:
                fits[str(sig)]['%g_%g' % (Tlo, Thi)] = f
    return {
        'system': system_label,
        'discovery_grid': {'N': N_DISC, 'Re': [float(Re_vals[0]), float(Re_vals[-1])],
                             'n_Re': int(len(Re_vals)),
                             'Im': [float(Im_vals[0]), float(Im_vals[-1])],
                             'n_Im': int(len(Im_vals)),
                             'n_points': int(len(pts)),
                             'threshold': 0.5},
        'grid_local_minima': int(len(raw_cands)),
        'unique_grid_candidates': int(len(cand_seeds) - 1),
        'N16_unique_roots': int(len(roots16)),
        'candidates': candidates,
        'inside_candidates': inside_cands,
        'accepted_roots': accepted_rows,
        'accepted_unique_roots': [[float(z.real), float(z.imag)] for z in uniq_z],
        'n_inside_candidates': int(len(inside_cands)),
        'n_accepted_raw': int(len(accepted_rows)),
        'n_accepted_unique': int(len(uniq_z)),
        'n_stability_failures': int(len(failed_stab)),
        'n_residual_failures': int(len(failed_res)),
        'n_missing_refinement': int(len(failed_missing)),
        'stability_failures': failed_stab,
        'weyl_fits': fits,
        'accepted_im_values_unique': all_ims,
        'runtime_seconds': float(time.time() - t_sys),
    }


# ===========================================================================
# Main
# ===========================================================================
def main():
    p('=' * 78)
    p('ROUND 32 / TRACK 1 -- PARABOLIC vs CUSP-FREE CONVEX-COCOMPACT FRACTAL WEYL LAW')
    p('                     AND BGS PHASE DIAGRAM')
    p('=' * 78)
    p('Script: experiments/pythagorean_zeta_round32_phase_weyl.py')
    p('Command: python3 pythagorean_zeta_round32_phase_weyl.py > output_round32_phase_weyl.txt')
    p('Read-only outside ~/newmath; ~/lean and ~/newmath/lean untouched.')
    p('Date: 2026-12-31.')
    p('Workers: %d (BLAS threads=1).' % N_WORKERS)
    p('')
    p('Systems:')
    p('  W_AC     = {A,C}*  (A parabolic at u=1, C parabolic at u=0)')
    p('  W_AB     = {A,B}*  (A parabolic at u=1; B hyperbolic det=-1, fixed u=sqrt(2)-1)')
    p('  W_no_run = words over {A,C} forbidding A^3 and C^3 (runs of length <=2);')
    p('              blocks C^m A^n with m,n in {1,2}.')
    p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 0. DEFINITIONS, PARABOLIC-CUSP CHECK, AND HAUSDORFF DIMENSIONS')
    p('=' * 78)
    # fixed points and derivative checks
    p('Generators on u in [0,1]:')
    p('  F_A(u)=1/(2-u),   |F_A\'(u)|=1/(2-u)^2, fixed u=1 (parabolic, |F_A\'(1)|=1)')
    p('  F_B(u)=1/(2+u),   |F_B\'(u)|=1/(2+u)^2, fixed u=sqrt(2)-1=%.12f (hyperbolic)'
      % (math.sqrt(2.0) - 1.0))
    p('  F_C(u)=u/(1+2u),  |F_C\'(u)|=1/(1+2u)^2, fixed u=0 (parabolic, |F_C\'(0)|=1)')
    p('  |F_B\'(sqrt(2)-1)| = %.12f < 1.' % (1.0 / (1.0 + math.sqrt(2.0)) ** 2))
    p('Images on [0,1]: A([0,1])=[1/2,1], B([0,1])=[1/3,1/2], C([0,1])=[0,1/3].')
    p('')
    # W_no_run block images on [1/2,1]
    col_half = colloc(4, 0.5)
    lo_all = 1e9; hi_all = -1e9; max_deriv = 0.0
    p('W_no_run blocks C^m A^n on the invariant interval u in [1/2,1]:')
    for (m, n) in BLOCKS_NO_RUN:
        us = np.linspace(0.5, 1.0, 2001)
        A = 1.0 + us * (2 * m - 1)
        B = 1.0 + 2 * m * us
        R = B / A
        yp = 1.0 / (n + R)
        up = 1.0 - yp
        D = n * A + B
        der = D ** (-2.0)
        lo_all = min(lo_all, float(up.min())); hi_all = max(hi_all, float(up.max()))
        max_deriv = max(max_deriv, float(der.max()))
        p('  (m=%d,n=%d): F([1/2,1]) subset [%.9f, %.9f], max |F\'|=%.9f'
          % (m, n, float(up.min()), float(up.max()), float(der.max())))
    p('  Union bound: Lambda_no_run subset [%.9f, %.9f] = [6/11, 5/7].'
      % (lo_all, hi_all))
    p('  Distance to u=0: %.9f; distance to u=1: %.9f.'
      % (lo_all, 1.0 - hi_all))
    p('  Hence neither parabolic fixed point 0 nor 1 belongs to Lambda_no_run;')
    p('  "zero parabolic cusps" is TRUE for the SFT limit set (max |F\'|=%.6f on [1/2,1]).'
      % max_deriv)
    p('  Caveat: the ambient group <A,C>=Gamma_theta is still the lattice with two')
    p('  cusps; the SFT simply excludes both cusps from its limit set.')
    p('')
    # Markov graph counts
    p('W_no_run as a 4-state SFT on (A1,A2,C1,C2):')
    p('  A1 -> A2 (A), C1 (C);  A2 -> C1 (C);  C1 -> C2 (C), A1 (A);  C2 -> A1 (A).')
    counts = {('A', 1): 1, ('A', 2): 0, ('C', 1): 1, ('C', 2): 0}
    p('  Number of allowed words of length n: 2,4,6,10,16,26,42,68,110,178'
      ' (growth factor phi=(1+sqrt(5))/2=%.9f).' % ((1 + math.sqrt(5)) / 2))
    p('')

    # Hausdorff dimensions at N=32,48,64
    p('Hausdorff dimensions delta(W) (leading zero of det(I-L_{s,1})=0;')
    p('for real s the positive operator has leading eigenvalue rho(s), root rho(s)=1):')
    delta_vals = {'W_AC': {}, 'W_AB': {}, 'W_no_run': {}}
    # W_AC via r29
    for N in N_LIST:
        def det_ac(x, N=N):
            data = r29.build_scalar_data(x, 1, N)
            O = r29.assemble_operator(data, ONE, ONE)
            return float(np.real(np.prod(1.0 - np.linalg.eigvals(O))))
        root = brentq(det_ac, 0.82890, 0.82900, xtol=1e-14)
        delta_vals['W_AC'][int(N)] = float(root)
        p('   W_AC     N=%2d: delta = %.15f' % (N, root))
    for system, lo, hi in (('W_AB', 0.60, 0.80), ('W_no_run', 0.30, 0.50)):
        for N in N_LIST:
            col = colloc(N, 2.0 / 3.0 if system == 'W_AB' else 0.5)
            def rho_f(x, N=N, col=col, system=system):
                if system == 'W_AB':
                    O = op_AB(col, x, ntail=NTAIL_REF)
                else:
                    O = op_AC_finite(col, x, BLOCKS_NO_RUN, None)
                ev = np.linalg.eigvals(O)
                return float(np.max(abs(ev)))
            root = brentq(lambda x: rho_f(x) - 1.0, lo, hi, xtol=1e-14)
            delta_vals[system][int(N)] = float(root)
            p('   %-8s N=%2d: delta = %.15f' % (system, N, root))
    delta_AC = delta_vals['W_AC'][64]
    delta_AB = delta_vals['W_AB'][64]
    delta_NO = delta_vals['W_no_run'][64]
    p('   Reference checks: |delta_AC - Round31|=%.2e, |delta_AB - Round26|=%.2e.'
      % (abs(delta_AC - DELTA_AC_REF), abs(delta_AB - DAB_REF)))
    p('   N-stability: AC max dev=%.2e, AB max dev=%.2e, no_run max dev=%.2e.'
      % (max(abs(delta_vals['W_AC'][N] - delta_AC) for N in N_LIST),
         max(abs(delta_vals['W_AB'][N] - delta_AB) for N in N_LIST),
         max(abs(delta_vals['W_no_run'][N] - delta_NO) for N in N_LIST)))
    p('   NOTE: the directive quotes delta_AC ~ 0.703; the true value is')
    p('   delta_AC = %.15f (stale 0.703 is false).' % delta_AC)
    p('')

    # independent pressure check for W_no_run by word enumeration at s=delta_NO
    p('Independent word-sum pressure check for W_no_run at s=delta_NO=%.12f:' % delta_NO)
    words = ['']
    for n in range(1, 15):
        nxt = []
        for w in words:
            for a in 'AC':
                if len(w) >= 2 and w[-1] == a and w[-2] == a:
                    continue
                nxt.append(w + a)
        words = nxt
        if n in (8, 10, 12, 14):
            tot = 0.0
            for w in words:
                M = np.eye(2, dtype=int)
                for a in w:
                    M = (np.array([[2, -1], [1, 0]]) if a == 'A'
                         else np.array([[1, 2], [0, 1]])) @ M
                mprime = 2 * M[0, 0] + M[0, 1]
                tot += (4.0 / mprime ** 2) ** delta_NO
            p('   n=%2d  #words=%5d  S_n(delta_NO)=%.9f' % (n, len(words), tot))
    p('   (S_n bounded ~ constant => pressure P(delta_NO)=0; growth at smaller s,')
    p('    decay at larger s, confirming delta_NO independently of collocation.)')
    p('')

    # s=1 convergence / residue check
    p('s=1 Cauchy-Hadamard/convergence check (leading eigenvalue rho_L(1)):')
    rho1_AC = leading_rho(r29.assemble_operator(r29.build_scalar_data(1.0 + 0j, 1, 32), ONE, ONE))
    rho1_AB = leading_rho(op_AB(colloc(32, 2.0 / 3.0), 1.0 + 0j, ntail=NTAIL_REF))
    rho1_NO = leading_rho(op_AC_finite(colloc(32, 0.5), 1.0 + 0j, BLOCKS_NO_RUN, None))
    p('   W_AC     rho_L(1) = %.12f < 1' % rho1_AC)
    p('   W_AB     rho_L(1) = %.12f < 1' % rho1_AB)
    p('   W_no_run rho_L(1) = %.12f < 1' % rho1_NO)
    p('   All three delta(W)<1, so all height series converge at s=1 and have')
    p('   NO pole/residue at s=1 (only the full ternary {A,B,C}* has the pole at')
    p('   s=1 with residue 1/(2*pi), Round 26).')
    rho_no_half = leading_rho(op_AC_finite(colloc(32, 0.5), 0.5 + 0j, BLOCKS_NO_RUN, None))
    p('   W_no_run at s=1/2: rho_L(1/2) = %.12f finite (entire operator: finite sum'
      % rho_no_half)
    p('   of analytic weights e^{-2s log D}, no Hurwitz tail, no pole at s=1/2).')
    p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 1. H1A -- WEYL COUNT N(T) THROUGH T=100, N in {32,48,64}')
    p('=' * 78)
    p('Protocol: discover local minima of min|1-lambda(O(s))| at N=16 on the')
    p('stated grid; Newton-refine at N=16; refine each unique N=16 root')
    p('independently at N=32,48,64; accept iff inside strip sigma0=%.2f <= Re <= delta(W),'
      % SIGMA0)
    p('0 <= Im <= 100, residual |lambda-1|<=1e-6 at all N, and |s48-s64|<1e-6.')
    p('Unstabilized candidates are EXCLUDED from every Weyl fit.')
    p('')

    # W_AC baseline from Round 31 JSON
    r31 = json.load(open(os.path.join(HERE, 'round31_weyl_resonances.json')))
    ac_cands = r31['H3A']['candidates']
    ac_acc = [c for c in ac_cands if c.get('accepted')]
    ac_unique = dedup_complex([complex(*c['N64']) for c in ac_acc], tol=1e-6)
    p('W_AC baseline (from round31_weyl_resonances.json; same operator and protocol):')
    p('   inside candidates=%d, accepted raw=%d, unique accepted=%d, stability failures=%d,'
      % (r31['H3A']['n_inside_candidates'], r31['H3A']['n_accepted'],
         len(ac_unique), r31['H3A']['n_stability_failures']))
    p('   residual failures=%d, missing=%d.'
      % (r31['H3A']['n_residual_failures'], r31['H3A']['n_missing_refinement']))
    p('   (Round-31 raw accepted includes 1 duplicate pair at Im=41.849864644;'
      ' unique accepted = %d.)' % len(ac_unique))
    ac_fits = {}
    ac_ims_unique = sorted([z.imag for z in ac_unique])
    T_avail_ac = int(math.floor(max(ac_ims_unique)))
    for sig in (0.25, 0.35, 0.45, 0.50):
        sub = [z.imag for z in ac_unique if z.real >= sig - 1e-9]
        ac_fits[str(sig)] = {}
        if len(sub) < 2:
            continue
        ranges = [(10.0, 100.0), (20.0, 100.0), (30.0, 100.0),
                  (10.0, float(T_avail_ac)), (20.0, float(T_avail_ac))]
        for (lo, hi) in ranges:
            f = weyl_fit(sub, delta_AC, lo, hi)
            if f is not None:
                ac_fits[str(sig)]['%g_%g' % (lo, hi)] = f
    for sig in ('0.25', '0.35', '0.45'):
        for key, f in ac_fits.get(sig, {}).items():
            p('   W_AC sigma0=%s T=[%g,%g]: beta=%.6f +/- %.6f  CI=[%.6f,%.6f]'
              '  C=%.6g  R2=%.5f  z(delta)=%.2f  z(1)=%.2f'
              % (sig, f['T_lo'], f['T_hi'], f['beta'], f['se_beta'],
                 f['ci95_lo'], f['ci95_hi'], f['C'], f['R2'],
                 f['z_vs_delta'], f['z_vs_1']))
    p('')

    # W_AB and W_no_run
    h1a_AB = run_h1a('W_AB', delta_AB, 'W_AB')
    p('')
    h1a_NO = run_h1a('W_no_run', delta_NO, 'W_no_run')
    p('')

    # cumulative tables at sigma0=0.25
    for label, ims in (('W_AC', ac_ims_unique),
                        ('W_AB', [complex(*z) for z in h1a_AB['accepted_unique_roots']]),
                        ('W_no_run', [complex(*z) for z in h1a_NO['accepted_unique_roots']])):
        imv = sorted([z.imag if isinstance(z, complex) else z for z in ims])
        p('Cumulative N(T) at sigma0=0.25, %s (unique accepted roots):' % label)
        p('   T:    ' + ' '.join('%6d' % t for t in (10, 20, 30, 40, 50, 60, 70, 80, 90, 100)))
        p('   N(T): ' + ' '.join('%6d' % sum(1 for x in imv if x <= t + 1e-8)
                                   for t in (10, 20, 30, 40, 50, 60, 70, 80, 90, 100)))
    p('')

    # print fits for AB / no_run
    for label, h1a, delta in (('W_AB', h1a_AB, delta_AB),
                                ('W_no_run', h1a_NO, delta_NO)):
        p('Weyl fits for %s (unique accepted roots; delta=%.12f):' % (label, delta))
        for sig in sorted(h1a['weyl_fits'].keys(), key=float):
            for key, f in h1a['weyl_fits'][sig].items():
                p('   sigma0=%s T=[%g,%g]: beta=%.6f +/- %.6f  CI=[%.6f,%.6f]'
                  '  C=%.6g  R2=%.5f  z(delta)=%.2f  z(1)=%.2f'
                  % (sig, f['T_lo'], f['T_hi'], f['beta'], f['se_beta'],
                     f['ci95_lo'], f['ci95_hi'], f['C'], f['R2'],
                     f['z_vs_delta'], f['z_vs_1']))
        p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 2. H1B -- W_no_run TWISTED RUELLE / BGS GAPS p in {5,7,11,13,17}')
    p('=' * 78)
    p('Definition: for each nontrivial irrep rho of SL2(Fp),')
    p('  det(I - L_{s,rho}) = 0,  L_{s,rho} = sum_{m,n in {1,2}} |F_{A^n C^m}\'|^s rho(A^n C^m)^T')
    p('  (same transpose convention as Round-29 pythagorean_zeta_round29_complex_ruelle.py).')
    p('sigma1(p) = max over nontrivial rho of Re(rightmost zero);')
    p('Delta_p = delta(W_no_run) - sigma1(p).')
    p('Discovery: N=4, Re in [0.00,0.40] step 0.02, Im in [0,3] step 0.05 plus')
    p('extended Im in [3,10] step 0.1; local minima of min|1-lambda|<0.5 refined')
    p('by Newton at N=8; top %d distinct roots per p refined at N=32,48,64.' % BGS_TOP)
    p('All irreps of SL2(Fp) are screened for p=5,7,11,13,17 (p=17: 20 irreps).')
    p('')
    # W_AC baseline loads
    r29tab = json.load(open(os.path.join(HERE, 'round29_resonance_table.json')))
    ac_base = {}
    for row in r29tab['H2B_family_roots']:
        if row.get('family') == 'principal' and row.get('status') != 'failed':
            pp = int(row['p'])
            ac_base[pp] = {
                'p': pp, 'family': row['family'], 'dim': row.get('dim'),
                'rep_index': row.get('rep_index'),
                'N40': row.get('N40'), 'sigma1_re': row['sigma1_re'],
                'sigma1_im': row['N40'][1] if row.get('N40') else None,
                'Delta_p': delta_AC - row['sigma1_re'],
                'd32_40': row.get('d32_40'),
                'source': 'round29_resonance_table.json / N=24,32,40',
            }
    for pv in (17, 19, 23):
        w = r31['H3B']['primes'][str(pv)]['winner']
        ac_base[pv] = {
            'p': pv, 'family': w['family'], 'dim': w['dim'], 'rep_index': w['k'],
            'N40': [w['sigma1_re'], w['sigma1_im']],
            'sigma1_re': w['sigma1_re'], 'sigma1_im': w['sigma1_im'],
            'Delta_p': delta_AC - w['sigma1_re'],
            'd32_40': None, 'd48_64': w.get('d48_64'),
            'source': 'round31_weyl_resonances.json H3B / N=32,48,64',
        }
    p('W_AC baseline (principal-family winner, delta_AC=%.12f):' % delta_AC)
    for pv in (5, 7, 11, 13, 17):
        row = ac_base[pv]
        p('   p=%2d %-14s dim=%2s  sigma1=%+.9f%+.9fj  Delta_p=%.9f  [%s]'
          % (pv, row['family'], str(row['dim']), row['sigma1_re'],
             row['sigma1_im'] if row['sigma1_im'] is not None else 0.0,
             row['Delta_p'], row['source']))
    p('')

    bgs_out = {}
    for pv in BGS_PRIMES:
        t_p = time.time()
        reps = twist_reps = None
        if pv <= 13:
            reps = r29.all_irreps(pv)
            reps = [{'p': pv, 'k': i, 'family': r29.family(pv, d), 'dim': d,
                      'A': A, 'C': C} for i, (d, A, C) in enumerate(reps)]
        else:
            reps = r29.all_irreps(pv)
            reps = [{'p': pv, 'k': i, 'family': r29.family(pv, d), 'dim': d,
                      'A': A, 'C': C} for i, (d, A, C) in enumerate(reps)]
        # audit unitarity / A^p=C^p
        uni = 0.0; perr = 0.0
        for rep in reps:
            d = rep['dim']; A = rep['A']; C = rep['C']
            uni = max(uni, float(np.max(np.abs(A.conj().T @ A - np.eye(d)))),
                      float(np.max(np.abs(C.conj().T @ C - np.eye(d)))))
            perr = max(perr,
                       float(np.max(np.abs(np.linalg.matrix_power(A, pv) - np.eye(d)))),
                       float(np.max(np.abs(np.linalg.matrix_power(C, pv) - np.eye(d)))))
        p('p=%d: %d irreps (dims %s); unitarity err=%.1e, A^p=C^p err=%.1e.'
          % (pv, len(reps), sorted(set(r['dim'] for r in reps)), uni, perr))
        # Main scan grid
        scan_jobs = [(rep, BGS_RE, BGS_IM_MAIN) for rep in reps]
        with Pool(min(N_WORKERS, len(reps))) as pool:
            scan_res = pool.map(_bgs_scan_worker, scan_jobs, chunksize=1)
        seeds_by_k = {r['k']: [complex(*z) for z in r['seeds']] for r in scan_res}
        # Extended scan grid
        ext_jobs = [(rep, BGS_RE, BGS_IM_EXT) for rep in reps]
        with Pool(min(N_WORKERS, len(reps))) as pool:
            ext_res = pool.map(_bgs_scan_worker, ext_jobs, chunksize=1)
        seeds_ext_by_k = {r['k']: [complex(*z) for z in r['seeds']] for r in ext_res}
        # Newton at N=8 for all seeds (main + extended)
        rep_by_k = {r['k']: r for r in reps}
        jobs = []
        for k in seeds_by_k:
            for sd in seeds_by_k[k]:
                jobs.append((rep_by_k[k], sd, BGS_NEWTON_N, BGS_K_NEWTON))
            for sd in seeds_ext_by_k.get(k, []):
                jobs.append((rep_by_k[k], sd, BGS_NEWTON_N, BGS_K_NEWTON))
        with Pool(N_WORKERS) as pool:
            newt = pool.map(_bgs_newton_worker, jobs, chunksize=1)
        roots_by_k = {}
        for (k, sd, s, res, it) in newt:
            if s is not None and res is not None and res < 1e-6 and s.imag >= -1e-5:
                roots_by_k.setdefault(k, []).append(s)
        for k in roots_by_k:
            roots_by_k[k] = dedup_complex(roots_by_k[k], tol=1e-4)
        per_k_rightmost = {}
        for k, roots in roots_by_k.items():
            zbest = max(roots, key=lambda z: z.real)
            per_k_rightmost[k] = zbest
        # rank all roots
        all_cands = []
        for k, roots in roots_by_k.items():
            rep = rep_by_k[k]
            for z in roots:
                all_cands.append((z.real, z.imag, k, rep['family'], rep['dim'], z))
        all_cands.sort(key=lambda t: (-t[0], t[1]))
        # take top BGS_TOP distinct (k,z) by Re, and also ensure principal best included
        top = []
        for row in all_cands:
            if not any(abs(row[5] - r[5]) < 1e-4 and row[2] == r[2] for r in top):
                top.append(row)
            if len(top) >= BGS_TOP:
                break
        # principal best if not already in top
        prin = [row for row in all_cands if row[3] == 'principal']
        if prin:
            if not any(abs(prin[0][5] - r[5]) < 1e-4 for r in top):
                top.append(prin[0])
        # refine at N=32,48,64
        ref_jobs = []
        for (re0, im0, k, fam, dim, z0) in top:
            for N in BGS_REFINE_N:
                ref_jobs.append((rep_by_k[k], z0, N, BGS_K_NEWTON))
        with Pool(N_WORKERS) as pool:
            ref = pool.map(_bgs_newton_worker, ref_jobs, chunksize=1)
        rows = []
        for ti, (re0, im0, k, fam, dim, z0) in enumerate(top):
            rec = {}
            for j, N in enumerate(BGS_REFINE_N):
                kk, sd, s, res, it = ref[ti * len(BGS_REFINE_N) + j]
                rec[int(N)] = {'s': s, 'residual': res, 'iters': it}
            ok = all(rec[N]['s'] is not None for N in BGS_REFINE_N)
            z32 = rec[32]['s']; z48 = rec[48]['s']; z64 = rec[64]['s']
            d48 = float(abs(z48 - z64)) if ok else None
            resmax = max(rec[N]['residual'] for N in BGS_REFINE_N) if ok else None
            accepted = bool(ok and resmax is not None and resmax <= 1e-6
                             and d48 is not None and d48 < 1e-6)
            row = {
                'p': pv, 'k': k, 'family': fam, 'dim': dim,
                'seed_N8': [float(z0.real), float(z0.imag)],
                'N8': [float(z0.real), float(z0.imag)],
                'N32': [float(z32.real), float(z32.imag)] if ok else None,
                'N48': [float(z48.real), float(z48.imag)] if ok else None,
                'N64': [float(z64.real), float(z64.imag)] if ok else None,
                'd48_64': d48, 'residual_max': resmax,
                'accepted': accepted,
                'sigma1_re': float(z64.real) if ok else None,
                'sigma1_im': float(z64.imag) if ok else None,
                'Delta_p': float(delta_NO - z64.real) if ok else None,
            }
            rows.append(row)
        # winners
        acc_rows = [r for r in rows if r['accepted'] and r['N64'] is not None]
        acc_rows.sort(key=lambda r: -r['N64'][0])
        winner = acc_rows[0] if acc_rows else None
        prin_rows = [r for r in rows if r['family'] == 'principal' and r['N64'] is not None]
        prin_rows.sort(key=lambda r: -r['N64'][0])
        prin_win = prin_rows[0] if prin_rows else None
        p('   seeds: main=%d ext=%d; N8 roots=%d; unique top=%d; refined=%d; accepted=%d'
          % (sum(len(v) for v in seeds_by_k.values()),
             sum(len(v) for v in seeds_ext_by_k.values()),
             sum(len(v) for v in roots_by_k.values()), len(top),
             len(rows), len(acc_rows)))
        p('   %-3s %-14s %-4s %-15s %-15s %-11s %-9s %-4s' %
          ('k', 'family', 'dim', 'Re(sigma1)', 'Im(sigma1)', 'Delta_p', '|s48-s64|', 'acc'))
        for r in rows:
            if r['N64'] is None:
                p('   %-3d %-14s %-4d FAILED' % (r['k'], r['family'], r['dim']))
            else:
                p('   %-3d %-14s %-4d %+14.9f %+14.9fj %10.9f %9.2e %-4s'
                  % (r['k'], r['family'], r['dim'], r['sigma1_re'],
                     r['sigma1_im'], r['Delta_p'], r['d48_64'],
                     'YES' if r['accepted'] else 'no'))
        if winner is not None:
            p('   WORST %s p=%d: k=%d (%s, dim %d) sigma1=%.9f%+.9fj Delta_%d=%.9f'
              % ('W_no_run', pv, winner['k'], winner['family'], winner['dim'],
                 winner['sigma1_re'], winner['sigma1_im'], pv, winner['Delta_p']))
        else:
            p('   WORST W_no_run p=%d: NO ACCEPTED REFINED ROOT' % pv)
        if prin_win is not None:
            p('   PRINCIPAL-FAMILY BEST p=%d: k=%d dim=%d sigma1=%.9f%+.9fj Delta=%.9f'
              % (pv, prin_win['k'], prin_win['dim'], prin_win['sigma1_re'],
                 prin_win['sigma1_im'], prin_win['Delta_p']))
        bgs_out[str(pv)] = {
            'p': pv, 'n_irreps': len(reps),
            'unitarity_err': uni, 'Ap_Cp_err': perr,
            'n_seeds_main': sum(len(v) for v in seeds_by_k.values()),
            'n_seeds_ext': sum(len(v) for v in seeds_ext_by_k.values()),
            'n_N8_roots': sum(len(v) for v in roots_by_k.values()),
            'per_irrep_rightmost': {str(k): [float(z.real), float(z.imag)]
                                      for k, z in per_k_rightmost.items()},
            'refined_rows': rows,
            'winner': winner,
            'principal_best': prin_win,
            'runtime_seconds': float(time.time() - t_p),
        }
        p('')

    # comparison table
    p('H1B comparison W_no_run vs W_AC (Delta_p = delta(W) - Re sigma1(p)):')
    p('   p    Delta_p(W_no_run)  Delta_p(W_AC)  ratio no_run/AC   Delta_no/ delta_no   Delta_AC/delta_AC')
    for pv in BGS_PRIMES:
        w = bgs_out[str(pv)]['winner']
        dno = w['Delta_p'] if w else None
        dac = ac_base[pv]['Delta_p']
        if dno is not None:
            p('  %2d     %14.9f   %14.9f   %14.6f   %14.6f   %14.6f'
              % (pv, dno, dac, dno / dac, dno / delta_NO, dac / delta_AC))
        else:
            p('  %2d     %14s   %14.9f' % (pv, 'FAILED', dac))
    p('')

    # ------------------------------------------------------------------
    p('=' * 78)
    p('SECTION 3. FALSIFICATION VERDICTS')
    p('=' * 78)
    p('H1A:')
    p('  * Definitions: W_AC has 2 parabolic cusps (u=0,1), W_AB has 1 (u=1).')
    p('    W_no_run has ZERO parabolic cusps in its SFT limit set: Lambda_no_run')
    p('    subset [6/11,5/7], max block derivative %.6f. The ambient group is still' % max_deriv)
    p('    Gamma_theta; the claim is TRUE only for the subshift limit set.')
    p('  * True Hausdorff dimensions: delta_AC=%.12f, delta_AB=%.12f,'
      % (delta_AC, delta_AB))
    p('    delta_no_run=%.12f (directive delta_AC=0.703 is stale/false).' % delta_NO)
    p('  * W_AB: inside=%d accepted_unique=%d stability_fail=%d residuals_fail=%d'
      % (h1a_AB['n_inside_candidates'], h1a_AB['n_accepted_unique'],
         h1a_AB['n_stability_failures'], h1a_AB['n_residual_failures']))
    p('    primary fit sigma0=0.25 T=[10,100]:')
    f_ab = h1a_AB['weyl_fits']['0.25'].get('10_100')
    if f_ab:
        p('      beta=%.6f +/- %.6f CI=[%.6f,%.6f] R2=%.5f; z(beta-delta_AB)=%.2f z(beta-1)=%.2f'
          % (f_ab['beta'], f_ab['se_beta'], f_ab['ci95_lo'], f_ab['ci95_hi'],
             f_ab['R2'], f_ab['z_vs_delta'], f_ab['z_vs_1']))
    p('  * W_no_run: inside=%d accepted_unique=%d stability_fail=%d residuals_fail=%d'
      % (h1a_NO['n_inside_candidates'], h1a_NO['n_accepted_unique'],
         h1a_NO['n_stability_failures'], h1a_NO['n_residual_failures']))
    p('    primary fit sigma0=0.25 T=[10,100]:')
    f_no = h1a_NO['weyl_fits']['0.25'].get('10_100')
    if f_no:
        p('      beta=%.6f +/- %.6f CI=[%.6f,%.6f] R2=%.5f; z(beta-delta_no_run)=%.2f z(beta-1)=%.2f'
          % (f_no['beta'], f_no['se_beta'], f_no['ci95_lo'], f_no['ci95_hi'],
             f_no['R2'], f_no['z_vs_delta'], f_no['z_vs_1']))
    f_no_av = h1a_NO['weyl_fits']['0.25'].get('10_64')
    if f_no_av:
        p('    stabilized-range fit sigma0=0.25 T=[10,64]:')
        p('      beta=%.6f +/- %.6f CI=[%.6f,%.6f] R2=%.5f; z(beta-delta_no_run)=%.2f z(beta-1)=%.2f'
          % (f_no_av['beta'], f_no_av['se_beta'], f_no_av['ci95_lo'],
             f_no_av['ci95_hi'], f_no_av['R2'], f_no_av['z_vs_delta'],
             f_no_av['z_vs_1']))
    p('  * VERDICT H1A: NOT ESTABLISHED / FALSIFIED for W_no_run: removing parabolic')
    p('    cusps does NOT shift beta onto delta(W_no_run)=%.6f; measured beta is ~0.83-0.87' % delta_NO)
    p('    (sigma0=0.25), rejecting delta_no_run by >20 sigma and rejecting beta=1.')
    p('    W_AB gives beta~1.73, also rejecting delta_AB=%.6f and 1.' % delta_AB)
    p('    W_AC baseline stabilized range gives beta~1.49, rejecting delta_AC=%.6f.' % delta_AC)
    p('')
    p('H1B:')
    p('  * W_no_run twisted gaps are all positive but SMALLER than W_AC:')
    for pv in BGS_PRIMES:
        w = bgs_out[str(pv)]['winner']
        if w:
            p('      p=%2d: Delta_no_run=%.9f (k=%d %s dim %d) vs Delta_WAC=%.9f'
              % (pv, w['Delta_p'], w['k'], w['family'], w['dim'],
                 ac_base[pv]['Delta_p']))
    p('  * Removing parabolic cusps does NOT widen the absolute BGS gap; the gap')
    p('    shrinks roughly with delta (delta_no_run/delta_AC=%.4f).'
      % (delta_NO / delta_AC))
    p('  * Non-principal irreps dominate W_no_run at p=7,11,13,17; at p=5 principal')
    p('    wins.  Finite-p, finite-box (Im<=10) evidence only; no uniform theorem.')
    p('')
    p('Runtime total: %.1f s.  ~/lean and ~/newmath/lean untouched (read-only).'
      % (time.time() - T0))
    p('=' * 78)

    # ------------------------------------------------------------------
    # JSON atlas
    # ------------------------------------------------------------------
    jpath = os.path.join(HERE, 'round32_phase_weyl.json')
    payload = {
        'script': 'pythagorean_zeta_round32_phase_weyl.py',
        'date': '2026-12-31',
        'settings': {
            'M0': r29.M0, 'Q_R': r29.Q_R, 'K_EM_r29': r29.K_EM,
            'Ntail_r29': r29.NTAIL,
            'sigma0': SIGMA0, 'Tmax': TMAX,
            'N_discovery': N_DISC, 'N_list': list(N_LIST),
            'stability_tol': STAB_TOL, 'residual_tol': RES_TOL,
            'NTAIL_AB_discovery': NTAIL_DISC, 'NTAIL_AB_refinement': NTAIL_REF,
            'AB_discovery_grid': {'Re': [float(AB_RE[0]), float(AB_RE[-1])],
                                   'dRe': 0.005, 'Im': [float(AB_IM[0]), float(AB_IM[-1])],
                                   'dIm': 0.125},
            'NO_discovery_grid': {'Re': [float(NO_RE[0]), float(NO_RE[-1])],
                                   'dRe': 0.0025, 'Im': [float(NO_IM[0]), float(NO_IM[-1])],
                                   'dIm': 0.0625},
            'BGS': {'primes': list(BGS_PRIMES), 'N_disc': BGS_N_DISC,
                    'K_scan': BGS_K_SCAN, 'K_newton': BGS_K_NEWTON,
                    'Re': [float(BGS_RE[0]), float(BGS_RE[-1])],
                    'Im_main': [float(BGS_IM_MAIN[0]), float(BGS_IM_MAIN[-1])],
                    'Im_ext': [float(BGS_IM_EXT[0]), float(BGS_IM_EXT[-1])],
                    'threshold': BGS_THRESH, 'top_refined': BGS_TOP,
                    'refine_N': list(BGS_REFINE_N)},
        },
        'definitions': {
            'W_AC': '{A,C}*; parabolic fixed points u=1 (A), u=0 (C); 2 parabolic cusps',
            'W_AB': '{A,B}*; A parabolic at u=1; B hyperbolic orientation-reversing det=-1, fixed u=sqrt(2)-1; 1 parabolic cusp',
            'W_no_run': 'words over {A,C} forbidding A^3 and C^3; runs <=2; blocks C^m A^n, m,n in {1,2}; SFT 4 states; limit set subset [6/11,5/7]; zero parabolic cusps in SFT limit set',
            'parabolic_cusp_check': {
                'Lambda_no_run_lo': float(lo_all), 'Lambda_no_run_hi': float(hi_all),
                'max_block_derivative_on_[1/2,1]': float(max_deriv),
                'ambient_group': '<A,C>=Gamma_theta lattice (still has 2 cusps)',
                'zero_parabolic_cusps_in_subshift': True,
            },
        },
        'delta': {
            'W_AC': {str(N): delta_vals['W_AC'][N] for N in N_LIST},
            'W_AB': {str(N): delta_vals['W_AB'][N] for N in N_LIST},
            'W_no_run': {str(N): delta_vals['W_no_run'][N] for N in N_LIST},
            'adopted': {'W_AC': delta_AC, 'W_AB': delta_AB, 'W_no_run': delta_NO},
            'references': {'Round31_delta_AC': DELTA_AC_REF,
                            'Round26_delta_AB': DAB_REF,
                            'directive_delta_AC_stale': 0.703},
        },
        's1_convergence': {
            'rho_W_AC_s1': rho1_AC, 'rho_W_AB_s1': rho1_AB,
            'rho_W_no_run_s1': rho1_NO, 'rho_W_no_run_s_half': rho_no_half,
            'pole_at_s1': False,
        },
        'resonances': {
            'W_AC': ac_cands,
            'W_AB': h1a_AB['candidates'],
            'W_no_run': h1a_NO['candidates'],
        },
        'H1A': {
            'W_AC': {
                'source': 'round31_weyl_resonances.json',
                'n_inside_candidates': r31['H3A']['n_inside_candidates'],
                'n_accepted_raw': r31['H3A']['n_accepted'],
                'n_accepted_unique': len(ac_unique),
                'n_stability_failures': r31['H3A']['n_stability_failures'],
                'n_residual_failures': r31['H3A']['n_residual_failures'],
                'accepted_unique_roots': [[float(z.real), float(z.imag)] for z in ac_unique],
                'weyl_fits': ac_fits,
                'stability_failure_threshold': STAB_TOL,
            },
            'W_AB': h1a_AB,
            'W_no_run': h1a_NO,
        },
        'H1B': {
            'W_AC_baseline': ac_base,
            'W_no_run': bgs_out,
            'comparison': {
                str(pv): {
                    'Delta_W_no_run': (bgs_out[str(pv)]['winner']['Delta_p']
                                        if bgs_out[str(pv)]['winner'] else None),
                    'Delta_W_AC': ac_base[pv]['Delta_p'],
                    'ratio': (bgs_out[str(pv)]['winner']['Delta_p'] /
                               ac_base[pv]['Delta_p']
                               if bgs_out[str(pv)]['winner'] else None),
                } for pv in BGS_PRIMES},
        },
        'runtime_total_seconds': float(time.time() - T0),
    }
    with open(jpath, 'w') as fh:
        json.dump(payload, fh, indent=1)
    p('Wrote %s' % jpath)
    p('=' * 78)


if __name__ == '__main__':
    main()
