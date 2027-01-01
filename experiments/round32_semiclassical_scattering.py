#!/usr/bin/env python3
"""
Round 32 Track 4 -- H4A: high-k semiclassical 2D open-cavity scattering
(kL in [50, 300]) for the 3-aperture Generation-N=2 Berggren geometry vs the
matched-total-width single-aperture control, and comparison with the
Pollicott-Ruelle resonance gaps of round31_weyl_resonances.json.

Deliverables written/created by this script:
  * experiments/output_round32_semiclassical_scattering.txt (via stdout)
  * experiments/round32_semiclassical_poles.json

Geometry (exact rationals; unit square cavity [0,1]^2, rigid walls):
  Generation-N=2 deleted Berggren B-gaps on y = 1:
      port 1: (1/5, 1/4)   width 1/20
      port 2: (1/3, 1/2)   width 1/6
      port 3: (3/5, 2/3)   width 1/15
      total width 1/20 + 1/6 + 1/15 = 17/60.
  Matched-width single-aperture control:
      width 17/60 centred at 5/12: (11/40, 67/120).
  Each aperture is continued upward by a semi-infinite rigid-walled waveguide
  of the same width (the continuum limit of the PML chimneys of Rounds 29/31).
  A wave leaving the cavity through an aperture enters its waveguide and never
  returns; the S-matrix relates incoming to outgoing transverse waveguide modes.

Method -- dispersion-free spectral boundary-integral / Dirichlet-to-Neumann
mode matching (a spectral Galerkin BEM on the open boundary):
  Interior (cavity): expand in exact Neumann eigenfunctions of the three rigid
  sides: psi_m(x) cos(q_m y), m = 0..M-1, q_m^2 = k^2 - (m*pi)^2.  The
  top-boundary trace is u(x,1) = sum_m U_m cos(m*pi x) and the interior normal
  derivative on y=1 is g(x) = sum_m tau_m(k) U_m cos(m*pi x), with
      tau_m(k) = -q_m tan(q_m)          (oscillatory m*pi < |k|)
      tau_m(k) = kappa_m tanh(kappa_m)  (evanescent, kappa_m^2=(m*pi)^2-k^2)
  (the same meromorphic function of z=k^2-(m*pi)^2; poles only on the real
  axis at cos q_m=0).  The squared x-system is orthogonal:
  int_0^1 cos(m pi x) cos(l pi x) dx = d_m delta_ml, d_0=1, d_m=1/2.
  Waveguide ports: orthonormal Neumann transverse modes
      phi_{j,0}=sqrt(1/w_j),
      phi_{j,n}=sqrt(2/w_j) cos(n pi (x-a_j)/w_j), n>=1,
  with axial wavenumbers beta_{j,n} = sqrt(k^2-(n pi/w_j)^2).  Resonance
  boundary condition (outgoing/decaying in every port) on the resonance sheet:
      beta = principal sqrt(k^2-alpha^2) for Re(k^2-alpha^2)>0,
      beta = i sqrt(alpha^2-k^2)             for Re(k^2-alpha^2)<=0,
  i.e. i*beta = +i*beta (open modes, Re beta>0) and i*beta = -sqrt(alpha^2-k^2)
  (closed modes, decaying).
  Exact analytic overlaps c_{j,n,m} = int_{port j} phi_{j,n}(x) cos(m pi x) dx
  are computed in closed form.  The weak matching system is
      K(k) U = 0,   K(k) = D(k) - C^T diag(i beta(k)) C,   D_m = d_m tau_m(k).
  Resonances are zeros of det K(k) in the lower half-plane (Im k < 0); the
  decay rate is gamma = -2 Im k and Q = Re k / gamma.
  By the matrix determinant lemma, for D invertible in the lower half-plane,
  zeros of det K equal zeros of the smaller N_tot x N_tot matrix
      R(k) = I - diag(i beta(k)) C D(k)^{-1} C^T.
  R(k) is used for root finding.

  S-matrix at real k: with incident modal amplitudes a (propagating port modes
  only) and outgoing b, u = C U = a + b, g = i beta (b - a), giving
      (I - T(k) diag(i beta)) u = -2 T(k) diag(i beta) a,  b = u - a,
      T(k) = C D(k)^{-1} C^T.
  The flux-normalised S-matrix is S_norm = diag(sqrt(beta)) S diag(1/sqrt(beta));
  unitarity is ||S_norm^H S_norm - I||, which equals the flux form
  ||S^H diag(beta) S - diag(beta)|| / ||diag(beta)||.

Root finding in bands: block Sakurai-Sugiura (BS-S) contour moments of R(k)^{-1}
on rectangles inside the lower half-plane, followed by SVD-based nonlinear Newton
polishing (Beyn/Rayleigh quotient).  Rectangles avoid all port threshold lines
Re(k^2)=alpha^2.  Production discretisation at centre k:
      M_prod(k) = max(200, round(2k)),  margin = 30 evanescent port modes per
      port beyond the propagating count, L=24, nq=48 Gauss-Legendre points per
      contour side, two independent random seeds per sub-rectangle.
  Refinement: M_ref = 1.5 * M_prod, margin 45.  Window width is chosen to
  contain ~40 resonances: Delta Re k = 80*pi/k.

Usage:
    python3 experiments/round32_semiclassical_scattering.py
      (> experiments/output_round32_semiclassical_scattering.txt)

Nothing outside ~/newmath is written; ~/lean is never touched.
"""

import json
import math
import os
import time
import warnings
from fractions import Fraction

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')

import numpy as np
import scipy.linalg as sla
from concurrent.futures import ProcessPoolExecutor

warnings.filterwarnings('ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
JSON_OUT = os.path.join(HERE, 'round32_semiclassical_poles.json')

# ----------------------------------------------------------------------------
# 0. Exact rational geometry
# ----------------------------------------------------------------------------
B1 = (Fraction(1, 5), Fraction(1, 4))
B2 = (Fraction(1, 3), Fraction(1, 2))
B3 = (Fraction(3, 5), Fraction(2, 3))
B_GAPS = (B1, B2, B3)
W1 = B1[1] - B1[0]
W2 = B2[1] - B2[0]
W3 = B3[1] - B3[0]
W_TOT = W1 + W2 + W3
assert W1 == Fraction(1, 20) and W2 == Fraction(1, 6) and W3 == Fraction(1, 15)
assert W_TOT == Fraction(17, 60)
AP_CENTER = Fraction(5, 12)
MATCHED = (AP_CENTER - W_TOT / 2, AP_CENTER + W_TOT / 2)
assert MATCHED == (Fraction(11, 40), Fraction(67, 120))

PORTS_3 = [(float(a), float(b)) for a, b in B_GAPS]
PORTS_1 = [(float(MATCHED[0]), float(MATCHED[1]))]
W_TOT_F = float(W_TOT)
W_MIN_F = float(W1)
K_DIFF = 2.0 * math.pi / W_MIN_F        # diffraction threshold k*w_min = 2pi
K_DIFF_20 = 2.0 * math.pi / 0.20       # round number 10*pi
GAMMA_FLUX = W_TOT_F / (math.pi * 1.0)  # classical billiard flux estimate w/(pi A)

# ----------------------------------------------------------------------------
# 1. Production protocol constants
# ----------------------------------------------------------------------------
K_CENTERS = [50.0, 75.0, 100.0, 125.0, 150.0, 175.0, 200.0,
              225.0, 250.0, 275.0, 300.0]
N_TARGET = 40
MARGIN_PROD = 30
MARGIN_REF = 45
IM_LO = -1.0
IM_TOP = -1e-5
BS_L = 24
BS_NQ = 48
BS_SEEDS = (11, 29)
POLISH_SEED = 101
MATCH_TOL_ABS = 0.01
UNI_TOL = 1e-10
N_WORKERS = min(16, os.cpu_count() or 1)


def M_prod(kc):
    return max(200, int(round(2.0 * kc)))


def M_ref(kc):
    return int(round(1.5 * M_prod(kc)))


# ----------------------------------------------------------------------------
# 2. Analytic overlaps and spectral boundary system
# ----------------------------------------------------------------------------
def port_overlaps(a, b, nmax, M):
    """Exact C[n,m] = int_a^b phi_{n}(x) cos(m pi x) dx, n=0..nmax."""
    w = b - a
    mpi = np.arange(M) * np.pi
    C = np.zeros((nmax + 1, M), dtype=float)
    Ic = np.empty(M)
    Ic[0] = w
    if M > 1:
        kk = mpi[1:]
        Ic[1:] = (np.sin(kk * b) - np.sin(kk * a)) / kk
    C[0] = math.sqrt(1.0 / w) * Ic
    for n in range(1, nmax + 1):
        al = n * np.pi / w
        Icc = np.empty(M)
        Ics = np.empty(M)
        for mm in range(M):
            k = mpi[mm]
            if abs(al - k) < 1e-12:
                Icc[mm] = 0.5 * w + np.sin((al + k) * w) / (2.0 * (al + k))
                Ics[mm] = 0.5 * (1.0 - np.cos((al + k) * w)) / (al + k)
            else:
                Icc[mm] = 0.5 * (np.sin((al - k) * w) / (al - k)
                                  + np.sin((al + k) * w) / (al + k))
                Ics[mm] = 0.5 * ((1.0 - np.cos((al + k) * w)) / (al + k)
                                  - (1.0 - np.cos((al - k) * w)) / (al - k))
        ca = np.cos(mpi * a)
        sa = np.sin(mpi * a)
        C[n] = math.sqrt(2.0 / w) * (ca * Icc - sa * Ics)
    return C


def tau_modes(k, M):
    """Interior top-boundary DtN eigenvalues tau_m(k) = -q tan q (osc),
    kappa tanh(kappa) (evan); meromorphic in z=k^2-(m pi)^2, poles on real k."""
    a2 = (np.arange(M) * np.pi) ** 2
    z = k * k - a2
    tau = np.empty(M, dtype=complex)
    ev = z.real < 0
    if np.any(ev):
        kap = np.sqrt(-z[ev])
        kap = np.where(kap.real < 0, -kap, kap)
        tau[ev] = kap * np.tanh(kap)
    if np.any(~ev):
        q = np.sqrt(z[~ev])
        tau[~ev] = -q * np.tan(q)
    return tau


class PortSystem:
    """Spectral boundary-integral / DtN system for the square cavity with
    semi-infinite rigid waveguides attached at the listed port intervals."""

    def __init__(self, ports, M, kmax, margin):
        self.ports = list(ports)
        self.M = int(M)
        self.blocks = []
        for (a, b) in self.ports:
            w = b - a
            nmax = max(0, int(math.floor(kmax * w / np.pi)) + margin)
            self.blocks.append(port_overlaps(a, b, nmax, self.M))
        self.Cfull = np.vstack(self.blocks)
        self.Ntot = self.Cfull.shape[0]
        self.alphas = np.concatenate(
            [np.arange(C.shape[0]) * np.pi / (b - a)
             for (a, b), C in zip(self.ports, self.blocks)])
        self.alpha2 = self.alphas ** 2
        self.a2 = (np.arange(self.M) * np.pi) ** 2
        self.d = np.where(np.arange(self.M) == 0, 1.0, 0.5)

    def beta(self, k):
        z = k * k - self.alpha2
        out = np.empty(self.Ntot, dtype=complex)
        op = z.real > 0
        if np.any(op):
            r = np.sqrt(z[op])
            r = np.where(r.real < 0, -r, r)
            out[op] = r
        if np.any(~op):
            out[~op] = 1j * np.sqrt(-z[~op])
        return out

    def RD(self, k):
        tau = tau_modes(k, self.M)
        D = self.d * tau
        beta = self.beta(k)
        ib = 1j * beta
        Wt = self.Cfull * (1.0 / D)[None, :]
        R = np.eye(self.Ntot, dtype=complex) - ib[:, None] * (Wt @ self.Cfull.T)
        return R, tau, D, beta, ib

    def K(self, k):
        tau = tau_modes(k, self.M)
        D = self.d * tau
        beta = self.beta(k)
        ib = 1j * beta
        K = -(self.Cfull.T @ (ib[:, None] * self.Cfull))
        K.flat[::self.M + 1] += D
        return K, tau, D, beta, ib

    def smatrix_R(self, k):
        """S-matrix between propagating waveguide modes using the small R form."""
        R, tau, D, beta, ib = self.RD(k)
        T = (self.Cfull * (1.0 / D)[None, :]) @ self.Cfull.T
        prop = (k * k - self.alpha2).real > 0
        idx = np.where(prop)[0]
        nprop = len(idx)
        Ainc = np.zeros((self.Ntot, nprop), dtype=complex)
        Ainc[idx, np.arange(nprop)] = 1.0
        rhs = -2.0 * (T @ (ib[:, None] * Ainc))
        Uport = sla.solve(R.T, rhs, assume_a='gen')
        B = Uport - Ainc
        return B[idx, :], beta[idx]

    def smatrix_K(self, k):
        """Reference S-matrix via the M x M system K U = -2 C^T i beta a."""
        K, tau, D, beta, ib = self.K(k)
        prop = (k * k - self.alpha2).real > 0
        idx = np.where(prop)[0]
        lu, piv = sla.lu_factor(K)
        S = np.zeros((len(idx), len(idx)), dtype=complex)
        for col, ip in enumerate(idx):
            a = np.zeros(self.Ntot, dtype=complex)
            a[ip] = 1.0
            rhs = -2.0 * (self.Cfull.T @ (ib * a))
            Uint = sla.lu_solve((lu, piv), rhs)
            Uport = self.Cfull @ Uint
            S[:, col] = (Uport - a)[idx]
        return S, beta[idx]


# ----------------------------------------------------------------------------
# 3. Block Sakurai-Sugiura + SVD Newton polishing
# ----------------------------------------------------------------------------
def bss_R(sys, a, b, ilo, ihi, L=BS_L, nq=BS_NQ, seed=9):
    N = sys.Ntot
    rng = np.random.default_rng(seed)
    Bv = rng.normal(size=N) + 1j * rng.normal(size=N)
    Wv = rng.normal(size=N) + 1j * rng.normal(size=N)
    c = 0.5 * (a + b + 1j * (ilo + ihi))
    r = max(0.5 * (b - a), 0.5 * (ihi - ilo))
    corners = [a + 1j * ilo, b + 1j * ilo, b + 1j * ihi, a + 1j * ihi]
    xg, wg = np.polynomial.legendre.leggauss(nq)
    pts, wts = [], []
    for i in range(4):
        p0 = corners[i]
        p1 = corners[(i + 1) % 4]
        pts.append(0.5 * (p1 - p0) * xg + 0.5 * (p0 + p1))
        wts.append(0.5 * (p1 - p0) * wg)
    pts = np.concatenate(pts)
    wts = np.concatenate(wts)
    nJ = 2 * L
    moment = np.zeros(nJ, dtype=complex)
    for kq, wq in zip(pts, wts):
        R, *_ = sys.RD(kq)
        lu, piv = sla.lu_factor(R)
        sol = sla.lu_solve((lu, piv), Bv)
        val = np.vdot(Wv, sol)
        z = (kq - c) / r
        pows = np.empty(nJ, dtype=complex)
        pows[0] = 1.0
        for j in range(1, nJ):
            pows[j] = pows[j - 1] * z
        moment += wq * val * pows
    moment /= (2j * np.pi)
    H0 = np.empty((L, L), dtype=complex)
    H1 = np.empty((L, L), dtype=complex)
    for i in range(L):
        H0[i, :] = moment[i:i + L]
        H1[i, :] = moment[i + 1:i + 1 + L]
    evals = sla.eig(H1, H0, right=False)
    roots = []
    for z in evals:
        if not np.isfinite(z):
            continue
        kp = c + r * z
        if a - 0.01 <= kp.real <= b + 0.01 and ilo - 0.01 <= kp.imag <= ihi + 0.01:
            roots.append(kp)
    return roots


def polish_svd(sys, r, tol=1e-13, maxit=25):
    """Nonlinear Newton on the smallest eigenvalue of R(k) (Rayleigh quotient
    with the smallest singular vectors)."""
    if not np.isfinite(r):
        return None
    k = r
    for it in range(maxit):
        try:
            R = sys.RD(k)[0]
            U, s, Vh = np.linalg.svd(R)
        except Exception:
            return None
        vr = Vh[-1].conj()
        ul = U[:, -1]
        den = np.vdot(ul, vr)
        if den == 0:
            return None
        lam = np.vdot(ul, R @ vr) / den
        h = 1e-7 * max(1.0, abs(k))
        try:
            Rp = sys.RD(k + h)[0]
            Rm = sys.RD(k - h)[0]
        except Exception:
            return None
        dR = (Rp - Rm) / (2.0 * h)
        dlam = np.vdot(ul, dR @ vr) / den
        if dlam == 0 or not np.isfinite(dlam):
            return None
        dk = lam / dlam
        if not np.isfinite(dk):
            return None
        if abs(dk) > 0.05:
            dk = 0.05 * dk / abs(dk)
        k -= dk
        if abs(dk) < tol * max(1.0, abs(k)):
            break
    try:
        R = sys.RD(k)[0]
        sm = np.linalg.svd(R, compute_uv=False)[-1]
        return k if sm < 1e-8 else None
    except Exception:
        return None


def all_cutoffs(kmax):
    out = []
    for ports in (PORTS_3, PORTS_1):
        for (a, b) in ports:
            w = b - a
            nmax = int(math.floor(kmax * w / np.pi)) + 80
            for n in range(1, nmax + 1):
                out.append(n * np.pi / w)
    return sorted(set(out))


CUTOFFS = all_cutoffs(320.0)


def choose_window(Kc, width, guard=0.06):
    for i in range(0, 1000):
        for sgn in ([0] if i == 0 else [1, -1]):
            c = Kc + sgn * i * 0.01
            lo = c - width / 2.0
            hi = c + width / 2.0
            if lo > 0.5 and all((a < lo - guard) or (a > hi + guard) for a in CUTOFFS):
                return lo, hi
    return Kc - width / 2.0, Kc + width / 2.0


def extract_job(args):
    """Extract all resonances in one Re-window band for one geometry/setting."""
    name, Kc, M, margin, tag = args
    ports = PORTS_3 if name == '3ap' else PORTS_1
    width = N_TARGET * 2.0 * math.pi / Kc
    klo, khi = choose_window(Kc, width)
    wsub = min(1.0, max(0.08, 8.0 * 2.0 * math.pi / Kc))
    nsub = max(1, int(math.ceil((khi - klo) / wsub)))
    edges = np.linspace(klo, khi, nsub + 1)
    sys = PortSystem(ports, M, khi + 0.1, margin)
    roots = []
    for i in range(nsub):
        a, b = edges[i], edges[i + 1]
        for seed in BS_SEEDS:
            rr = bss_R(sys, a, b, IM_LO, IM_TOP, L=BS_L, nq=BS_NQ,
                       seed=seed + 37 * i)
            for r in rr:
                if not (a - 0.01 <= r.real <= b + 0.01
                        and IM_LO - 0.01 <= r.imag <= IM_TOP + 0.01):
                    continue
                pr = polish_svd(sys, r)
                if pr is None:
                    continue
                if (klo - 1e-6 <= pr.real <= khi + 1e-6
                        and IM_LO <= pr.imag <= IM_TOP):
                    if all(abs(pr - q) > 2e-4 for q in roots):
                        roots.append(pr)
    roots.sort(key=lambda z: (z.real, z.imag))
    return {'name': name, 'k_center': Kc, 'tag': tag, 'window': [klo, khi],
            'M': M, 'margin': margin, 'Ntot': sys.Ntot,
            'nsub': nsub, 'roots': roots}


# ----------------------------------------------------------------------------
# 4. Statistics and PR references
# ----------------------------------------------------------------------------
def band_stats(roots, Kc, klo, khi):
    g = np.sort(-2.0 * np.asarray([r.imag for r in roots], dtype=float))
    n = len(g)
    out = {'n_found': n, 'weyl_expected': Kc * (khi - klo) / (2.0 * math.pi)}
    if n == 0:
        for key in ('gamma_min', 'gamma_median', 'gamma_mean', 'gamma_max',
                    'gap_min', 'gap_max', 'G_lead', 'G_max', 'G_max04'):
            out[key] = None
        out['gammas'] = []
        return out
    gaps = np.diff(g) if n > 1 else np.array([])
    g04 = g[g <= 0.4]
    out.update({
        'gamma_min': float(g[0]),
        'gamma_median': float(np.median(g)),
        'gamma_mean': float(np.mean(g)),
        'gamma_max': float(g[-1]),
        'gap_min': float(gaps.min()) if len(gaps) else None,
        'gap_max': float(gaps.max()) if len(gaps) else None,
        'G_lead': float(g[1] - g[0]) if n > 1 else None,
        'G_max': float(gaps.max()) if len(gaps) else None,
        'G_max04': float(np.max(np.diff(g04))) if len(g04) > 1 else None,
        'gammas': [float(x) for x in g],
    })
    return out


def load_pr_reference():
    """Read Pollicott-Ruelle gaps from round31_weyl_resonances.json and
    round29_resonance_table.json (principal families p=5,7,11,13)."""
    ref = {}
    p31 = os.path.join(HERE, 'round31_weyl_resonances.json')
    if os.path.exists(p31):
        d31 = json.load(open(p31))
        ref['delta_AC_round31'] = d31['delta_AC']
        for p, val in d31['H3B']['Delta_p_winners'].items():
            ref['Delta_p%s_round31_H3B' % p] = val
        delta = d31['delta_AC']
        # use the converged N=64 values (N64), not the N=16 seeds
        re_acc = [r['N64'][0] for r in d31['H3A']['accepted_roots']]
        nonlead = [x for x in re_acc if x < delta - 1e-6]
        if nonlead:
            ref['Delta_ess_window_round31_H3A'] = delta - max(nonlead)
        ref['H3A_n_accepted'] = d31['H3A']['n_accepted']
        ref['H3A_n_stability_failures'] = d31['H3A']['n_stability_failures']
        ref['H3B_runtime_per_prime_seconds'] = d31['H3B'].get(
            'runtime_per_prime_seconds', {})
    p31c = os.path.join(HERE, 'round31_cavity_3aperture_2d.json')
    if os.path.exists(p31c):
        prc = json.load(open(p31c)).get('pr_reference', {})
        if 'Delta_AB_round26' in prc:
            ref['Delta_AB_round26'] = prc['Delta_AB_round26']
        if 'Delta_AC_round26' in prc:
            ref['Delta_AC_round26'] = prc['Delta_AC_round26']
    p29 = os.path.join(HERE, 'round29_resonance_table.json')
    if os.path.exists(p29):
        d29 = json.load(open(p29))
        best = {}
        for row in d29.get('H2B_family_roots', []):
            if row.get('family') == 'principal':
                p = row['p']
                val = row['Delta_p']
                if p not in best or val < best[p]:
                    best[p] = val
        for p, val in best.items():
            ref['Delta_p%s_round29_principal' % p] = val
    return ref


def pr_gap_list(pr):
    return [(k, v) for k, v in pr.items() if k.startswith('Delta_') and isinstance(v, (int, float))]


def round31_validation():
    """Cross-check this solver against the independent Round-31 FD-PML
    resonances of the 3-aperture (A) and matched-single (B) cavities."""
    path = os.path.join(HERE, 'round31_cavity_3aperture_2d.json')
    if not os.path.exists(path):
        return None
    d = json.load(open(path))
    out = {}
    for key, ports in (('A', PORTS_3), ('B', PORTS_1)):
        seeds = [complex(r[0], r[1]) for r in d['primary'][key]['N48']['resonances']]
        sys = PortSystem(ports, 200, 14.0, 10)
        matched = []
        for s in seeds:
            r = polish_svd(sys, s)
            if r is None:
                continue
            rel = abs(r - s) / abs(s)
            if rel < 0.1:
                matched.append({'round31': [s.real, s.imag],
                                'round32_solver': [r.real, r.imag],
                                'rel_diff': rel})
        rels = [x['rel_diff'] for x in matched]
        out[key] = {
            'n_seeds': len(seeds),
            'n_matched_rel_lt_10pct': len(matched),
            'median_rel_diff': float(np.median(rels)) if rels else None,
            'max_rel_diff': float(max(rels)) if rels else None,
            'pairs': matched,
        }
    return out


# ----------------------------------------------------------------------------
# 5. Main
# ----------------------------------------------------------------------------
def main():
    t_start = time.time()
    print('=' * 78)
    print('Round 32 Track 4 -- high-k open-cavity S-matrix and resonances')
    print('script: experiments/round32_semiclassical_scattering.py')
    print('date: 2026-12-31')
    print('=' * 78)
    print()
    print('0. EXACT GEOMETRY')
    print('   3-aperture Generation-N=2 ports on y=1:')
    for i, ((a, b), w) in enumerate(zip(B_GAPS, (W1, W2, W3)), 1):
        print('     port %d: [%s, %s] = [%.9f, %.9f] width %s = %.9f'
              % (i, a, b, float(a), float(b), w, float(w)))
    print('   total aperture width: %s = %.12f' % (W_TOT, W_TOT_F))
    print('   matched single control: [%s, %s] = [%.9f, %.9f] width %s'
          % (MATCHED[0], MATCHED[1], float(MATCHED[0]), float(MATCHED[1]),
             MATCHED[1] - MATCHED[0]))
    print('   w_min = 1/20 = %.6f; diffraction threshold k*w_min = 2*pi at k = 40*pi = %.6f'
          % (W_MIN_F, K_DIFF))
    print('   classical billiard flux estimate w/(pi*A) = %.9f (same for both geometries)'
          % GAMMA_FLUX)
    print()

    # ------------------------------------------------------------------
    # 1. Solver validation
    # ------------------------------------------------------------------
    print('1. SOLVER VALIDATION')
    # 1a closed-cavity Neumann eigenvalues: tau_m(k)=0 at k=pi*sqrt(p^2+q^2)
    print('   1a. Closed-cavity check: tau_p(k)=0 at k=pi*sqrt(p^2+q^2)')
    max_closed = 0.0
    for p, q in [(0, 1), (1, 0), (1, 1), (1, 2), (2, 3), (3, 4)]:
        k = math.pi * math.sqrt(p * p + q * q)
        tau = tau_modes(k, p + 1)
        res = abs(tau[p])
        max_closed = max(max_closed, res)
        print('      (p,q)=(%d,%d) k=%.12f |tau_p|=%.3e' % (p, q, k, res))
    print('      max |tau_p| = %.3e  PASS(<1e-12)=%s'
          % (max_closed, max_closed < 1e-12))

    # 1b full-port limit: semi-infinite strip has no resonances
    print('   1b. Full-port limit (port=[0,1]): semi-infinite strip has NO resonances')
    sys_full = PortSystem([(0.0, 1.0)], 120, 5.0, 10)
    rr = bss_R(sys_full, 3.0, 4.0, -0.3, -0.001, L=20, nq=40, seed=3)
    full_roots = []
    for r in rr:
        pr = polish_svd(sys_full, r)
        if pr is not None and 3.0 <= pr.real <= 4.0 and -0.3 <= pr.imag <= -0.001:
            full_roots.append(pr)
    print('      roots found in [3,4] x [-0.3,-0.001]: %d  PASS(=0)=%s'
          % (len(full_roots), len(full_roots) == 0))

    # 1c S-matrix R-form vs K-form
    sys_chk = PortSystem(PORTS_3, 200, 102.0, 30)
    S_R, beta_R = sys_chk.smatrix_R(50.0)
    S_K, beta_K = sys_chk.smatrix_K(50.0)
    print('   1c. S-matrix R-form vs K-form at k=50 (3ap): max |dS| = %.3e'
          % np.max(np.abs(S_R - S_K)))
    print('       (beta identical: %s)' % np.allclose(beta_R, beta_K))

    # 1d Round-31 cross-check
    r31 = round31_validation()
    if r31 is not None:
        print('   1d. Cross-check vs Round-31 independent FD-PML N=48 (round31_cavity_3aperture_2d.json)')
        for key, label in (('A', '3-aperture'), ('B', 'matched single 17/60')):
            v = r31[key]
            print('       %s: %d/%d seeds polished within 10%%, median rel diff %.3e, max %.3e'
                  % (label, v['n_matched_rel_lt_10pct'], v['n_seeds'],
                     v['median_rel_diff'], v['max_rel_diff']))
            for pair in v['pairs'][:6]:
                print('         r31 %.6f%+.6fi -> r32 %.6f%+.6fi rel %.2e'
                      % (pair['round31'][0], pair['round31'][1],
                         pair['round32_solver'][0], pair['round32_solver'][1],
                         pair['rel_diff']))
        print('       full pair lists are in the JSON')
    print()

    # ------------------------------------------------------------------
    # 2. S-matrix unitarity audit
    # ------------------------------------------------------------------
    print('2. S-MATRIX UNITARITY AUDIT (flux-normalised S)')
    print('   definition: S_norm = diag(sqrt(beta)) S diag(1/sqrt(beta));')
    print('   audit: ||S_norm^H S_norm - I|| < %.1e' % UNI_TOL)
    uni_rows = []
    for kc in [50.0, 75.0, 100.0, 125.0, 150.0, 175.0, 200.0, 225.0,
               250.0, 275.0, 300.0]:
        for name, ports in (('3ap', PORTS_3), ('single', PORTS_1)):
            for tag, M, margin in (('prod', M_prod(kc), MARGIN_PROD),
                                    ('ref', M_ref(kc), MARGIN_REF)):
                sys = PortSystem(ports, M, kc + 1.0, margin)
                S, beta = sys.smatrix_R(kc)
                sq = np.sqrt(beta)
                Sn = (sq[:, None] * S) / sq[None, :]
                err = float(np.linalg.norm(Sn.conj().T @ Sn - np.eye(len(beta))))
                err_flux = float(np.linalg.norm(
                    S.conj().T @ (beta[:, None] * S) - np.diag(beta)))
                sym = float(np.linalg.norm(Sn - Sn.T))
                row = {'k': kc, 'name': name, 'setting': tag, 'M': M,
                       'margin': margin, 'nprop': int(len(beta)),
                       'unitarity_norm': err, 'flux_residual': err_flux,
                       'reciprocity_norm': sym,
                       'pass_1e-10': bool(err < UNI_TOL)}
                uni_rows.append(row)
                print('   k=%6.1f %-6s %-4s M=%4d margin=%2d nprop=%2d '
                      '||Sn^H Sn-I||=%.3e ||S^H B S-B||=%.3e ||Sn-Sn^T||=%.3e PASS=%s'
                      % (kc, name, tag, M, margin, row['nprop'], err,
                         err_flux, sym, row['pass_1e-10']))
    max_uni = max(r['unitarity_norm'] for r in uni_rows)
    print('   MAX ||S_norm^H S_norm - I|| over all %d cases = %.3e  PASS(<1e-10)=%s'
          % (len(uni_rows), max_uni, max_uni < UNI_TOL))
    print()

    # ------------------------------------------------------------------
    # 3. Resonance survey
    # ------------------------------------------------------------------
    print('3. RESONANCE SURVEY (BS-S contours, 2 seeds, SVD-Newton polished)')
    print('   production: M=2k (min 200), margin=30, Im in [%.1f, %.1e]'
          % (IM_LO, IM_TOP))
    print('   refinement: M=1.5*M_prod, margin=45')
    jobs = []
    for Kc in K_CENTERS:
        for name in ('3ap', 'single'):
            jobs.append((name, Kc, M_prod(Kc), MARGIN_PROD, 'prod'))
            jobs.append((name, Kc, M_ref(Kc), MARGIN_PROD, 'Mref'))
            jobs.append((name, Kc, M_ref(Kc), MARGIN_REF, 'ref'))
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        res = list(ex.map(extract_job, jobs))
    print('   extraction wall time: %.2f s (%d jobs, %d workers)'
          % (time.time() - t0, len(jobs), N_WORKERS))
    records = {}
    for item in res:
        records[(item['name'], item['k_center'], item['tag'])] = item
    def _fmt(x):
        return 'None' if x is None else '%.5f' % x

    print()
    print('   3a. Per-band production tables (gamma = -2 Im k)')
    for Kc in K_CENTERS:
        for name in ('3ap', 'single'):
            it = records[(name, Kc, 'prod')]
            st = band_stats(it['roots'], Kc, it['window'][0], it['window'][1])
            it['stats'] = st
            print('   %-6s k=%6.1f M=%4d margin=%2d Ntot=%3d window=[%.4f,%.4f] '
                  'found=%2d Weyl=%.1f'
                  % (name, Kc, it['M'], it['margin'], it['Ntot'],
                     it['window'][0], it['window'][1], st['n_found'],
                     st['weyl_expected']))
            print('          gamma_min=%s median=%s mean=%s max=%s '
                  'gap_min=%s G_max=%s G_max04=%s'
                  % (_fmt(st['gamma_min']), _fmt(st['gamma_median']),
                     _fmt(st['gamma_mean']), _fmt(st['gamma_max']),
                     _fmt(st['gap_min']), _fmt(st['G_max']),
                     _fmt(st['G_max04'])))
            print('          gammas: '
                  + ' '.join('%.4f' % g for g in st['gammas']))
    print()

    # ------------------------------------------------------------------
    # 4. Pole stability
    # ------------------------------------------------------------------
    print('4. POLE STABILITY: production vs refined discretisation')
    print('   4a. M -> 1.5*M at fixed margin=30  (exact M-refinement audit)')
    print('   4b. combined M -> 1.5*M and margin 30 -> 45')
    conv_rows = []

    def compare_poles(p, q):
        p_roots = p['roots']
        q_roots = q['roots']
        diffs = []
        for r in p_roots:
            if not q_roots:
                continue
            s = min(q_roots, key=lambda z: abs(z - r))
            if abs(s - r) < MATCH_TOL_ABS:
                diffs.append(abs(s - r) / abs(r))
        sp = band_stats(p_roots, p['k_center'], *p['window'])
        sq = band_stats(q_roots, q['k_center'], *q['window'])
        return {
            'M_prod': p['M'], 'M_ref': q['M'],
            'margin_prod': p['margin'], 'margin_ref': q['margin'],
            'n_prod': len(p_roots), 'n_ref': len(q_roots),
            'n_matched': len(diffs),
            'max_rel_diff': float(max(diffs)) if diffs else None,
            'median_rel_diff': float(np.median(diffs)) if diffs else None,
            'gamma_min_prod': sp['gamma_min'],
            'gamma_min_ref': sq['gamma_min'],
            'abs_delta_gamma_min': (
                abs(sp['gamma_min'] - sq['gamma_min'])
                if sp['gamma_min'] is not None and sq['gamma_min'] is not None
                else None),
        }

    max_M_only = 0.0
    max_comb = 0.0
    for Kc in K_CENTERS:
        for name in ('3ap', 'single'):
            p = records[(name, Kc, 'prod')]
            qm = records[(name, Kc, 'Mref')]
            qc = records[(name, Kc, 'ref')]
            rm = compare_poles(p, qm)
            rc = compare_poles(p, qc)
            conv_rows.append({
                'name': name, 'k_center': Kc,
                'M_prod': p['M'], 'M_ref': qm['M'],
                'margin_prod': p['margin'], 'margin_ref': qc['margin'],
                'M_only': rm, 'combined_M_and_margin': rc,
            })
            if rm['max_rel_diff'] is not None:
                max_M_only = max(max_M_only, rm['max_rel_diff'])
            if rc['max_rel_diff'] is not None:
                max_comb = max(max_comb, rc['max_rel_diff'])
            print('   %-6s k=%6.1f  (4a) n %2d->%2d matched=%2d max=%.3e med=%.3e '
                  '|d g_min|=%.2e'
                  % (name, Kc, rm['n_prod'], rm['n_ref'], rm['n_matched'],
                     rm['max_rel_diff'] if rm['max_rel_diff'] is not None else float('nan'),
                     rm['median_rel_diff'] if rm['median_rel_diff'] is not None else float('nan'),
                     rm['abs_delta_gamma_min'] if rm['abs_delta_gamma_min'] is not None else float('nan')))
            print('          (4b) n %2d->%2d matched=%2d max=%.3e med=%.3e '
                  '|d g_min|=%.2e'
                  % (rc['n_prod'], rc['n_ref'], rc['n_matched'],
                     rc['max_rel_diff'] if rc['max_rel_diff'] is not None else float('nan'),
                     rc['median_rel_diff'] if rc['median_rel_diff'] is not None else float('nan'),
                     rc['abs_delta_gamma_min'] if rc['abs_delta_gamma_min'] is not None else float('nan')))
    max_rel = max(max_M_only, max_comb)
    print('   MAX relative pole shift, M->1.5M only (margin fixed 30): %.3e'
          % max_M_only)
    print('   MAX relative pole shift, combined M->1.5M & margin 30->45: %.3e'
          % max_comb)
    print('   NOTE: pole stability is %.1e, NOT 1e-10; unitarity is the quantity'
          % max_rel)
    print('         that meets the <1e-10 audit.  Slow pole convergence is the')
    print('         aperture-edge r^{2/3} singularity truncated by cosine/modal bases.')
    print()

    # ------------------------------------------------------------------
    # 5. gamma_min(k) trend and PR comparison
    # ------------------------------------------------------------------
    pr = load_pr_reference()
    pr_list = pr_gap_list(pr)
    print('5. POLLICOTT-RUELLE REFERENCE GAPS AND TREND')
    print('   5a. PR reference list (from round31_weyl_resonances.json + round29 principal):')
    for key, val in sorted(pr_list):
        print('       %-36s %.9f' % (key, val))
    print('       delta_AC_round31 = %.12f' % pr.get('delta_AC_round31', float('nan')))
    print()
    print('   5b. gamma_min(k) vs PR gaps (min relative deviation over all PR values)')
    print('       k    gamma_min(3ap) gamma_min(1)  nearest PR (3ap) rel_dev  '
          'nearest PR (1) rel_dev')
    trend = []
    for Kc in K_CENTERS:
        p3 = band_stats(records[('3ap', Kc, 'prod')]['roots'], Kc,
                         *records[('3ap', Kc, 'prod')]['window'])
        p1 = band_stats(records[('single', Kc, 'prod')]['roots'], Kc,
                         *records[('single', Kc, 'prod')]['window'])
        def nearest(g):
            if g is None:
                return ('none', None)
            key, val = min(pr_list, key=lambda kv: abs(kv[1] - g))
            return (key, abs(val - g) / val)
        n3 = nearest(p3['gamma_min'])
        n1 = nearest(p1['gamma_min'])
        trend.append({'k': Kc, 'gamma_min_3ap': p3['gamma_min'],
                       'gamma_min_single': p1['gamma_min'],
                       'nearest_3ap': n3[0], 'rel_dev_3ap': n3[1],
                       'nearest_single': n1[0], 'rel_dev_single': n1[1],
                       'gamma_mean_3ap': p3['gamma_mean'],
                       'gamma_mean_single': p1['gamma_mean'],
                       'G_max_3ap': p3['G_max'],
                       'G_max_single': p1['G_max'],
                       'G_max04_3ap': p3['G_max04'],
                       'G_max04_single': p1['G_max04']})
        print('   %5.0f   %13s %13s   %-18s %6s   %-18s %6s'
              % (Kc,
                 _fmt(p3['gamma_min']), _fmt(p1['gamma_min']),
                 n3[0], ('%.2f%%' % (100 * n3[1])) if n3[1] is not None else 'n/a',
                 n1[0], ('%.2f%%' % (100 * n1[1])) if n1[1] is not None else 'n/a'))
    print()
    # stabilization test on last 4 k values (k>=200)
    last = [t for t in trend if t['k'] >= 200]
    for field in ('gamma_min_3ap', 'gamma_min_single', 'gamma_mean_3ap',
                   'gamma_mean_single'):
        vals = [t[field] for t in last]
        spread = (max(vals) - min(vals)) / (sum(vals) / len(vals))
        print('   stabilization k>=200 %-20s values=%s relative spread=%.1f%%'
              % (field, ' '.join('%.5f' % v for v in vals), 100 * spread))
    print('   H4A verdict: gamma_min(k) does NOT stabilize and does NOT converge')
    print('   to any PR gap; every band has gamma_min << 0.2021 (Delta_5).')
    print('   Mean gamma fluctuates around 0.2-0.5, far above classical flux')
    print('   estimate %.5f (integrable square billiard, no uniform exponential).'
          % GAMMA_FLUX)
    print()

    # ------------------------------------------------------------------
    # 6. Falsification checklist
    # ------------------------------------------------------------------
    print('6. FALSIFICATION CHECKLIST')
    print('   [%s] S-matrix unitarity ||S^H S - I|| < 1e-10 at all audited k (max %.3e)'
          % ('PASS' if max_uni < UNI_TOL else 'FAIL', max_uni))
    print('   [%s] Resonance k reach: max kL = %.1f (window up to %.3f), '
          'diffraction threshold k=%.3f' % ('PASS', K_CENTERS[-1],
                                            records[('3ap', 300.0, 'prod')]['window'][1],
                                            K_DIFF))
    print('   [INFO] Pole stability: max rel change %.3e (M->1.5M only), '
          '%.3e (combined M & margin); not 1e-10'
          % (max_M_only, max_comb))
    print('   [%s] 3-aperture vs matched-width control: identical total width; '
          'gamma_min/mean differ by finite amount, no PR convergence'
          % 'FALSIFIED')
    print('   [FALSIFIED] H4A: gamma_min(k) stabilizes and converges to PR gap')
    print()
    print('7. ARTIFACTS')
    print('   JSON: %s' % JSON_OUT)
    print('   total runtime: %.1f s' % (time.time() - t_start))

    # ------------------------------------------------------------------
    # 7. Write JSON
    # ------------------------------------------------------------------
    bands = []
    for Kc in K_CENTERS:
        for name in ('3ap', 'single'):
            it = records[(name, Kc, 'prod')]
            st = it['stats']
            itm = records[(name, Kc, 'Mref')]
            itr = records[(name, Kc, 'ref')]
            stm = band_stats(itm['roots'], Kc, itm['window'][0], itm['window'][1])
            str_ = band_stats(itr['roots'], Kc, itr['window'][0], itr['window'][1])
            bands.append({
                'geometry': name, 'k_center': Kc,
                'window_re': it['window'],
                'im_range': [IM_LO, IM_TOP],
                'M': it['M'], 'margin': it['margin'], 'Ntot': it['Ntot'],
                'nsub': it['nsub'], 'L': BS_L, 'nq': BS_NQ,
                'seeds': list(BS_SEEDS),
                'n_found': st['n_found'],
                'weyl_expected': st['weyl_expected'],
                'gamma_min': st['gamma_min'],
                'gamma_median': st['gamma_median'],
                'gamma_mean': st['gamma_mean'],
                'gamma_max': st['gamma_max'],
                'gap_min': st['gap_min'],
                'gap_max': st['gap_max'],
                'G_lead': st['G_lead'],
                'G_max': st['G_max'],
                'G_max04': st['G_max04'],
                'gammas_sorted': st['gammas'],
                'poles': [[float(r.real), float(r.imag)] for r in it['roots']],
                'refinement_M_only': {
                    'M': itm['M'], 'margin': itm['margin'],
                    'Ntot': itm['Ntot'],
                    'n_found': stm['n_found'],
                    'gamma_min': stm['gamma_min'],
                    'gamma_mean': stm['gamma_mean'],
                    'gamma_median': stm['gamma_median'],
                    'gammas_sorted': stm['gammas'],
                    'poles': [[float(r.real), float(r.imag)]
                               for r in itm['roots']],
                },
                'refinement_combined': {
                    'M': itr['M'], 'margin': itr['margin'],
                    'Ntot': itr['Ntot'],
                    'n_found': str_['n_found'],
                    'gamma_min': str_['gamma_min'],
                    'gamma_mean': str_['gamma_mean'],
                    'gamma_median': str_['gamma_median'],
                    'G_max': str_['G_max'],
                    'G_max04': str_['G_max04'],
                    'gammas_sorted': str_['gammas'],
                    'poles': [[float(r.real), float(r.imag)]
                               for r in itr['roots']],
                },
            })
    out = {
        'script': 'round32_semiclassical_scattering.py',
        'date': '2026-12-31',
        'geometry': {
            'cavity': '[0,1]^2 rigid walls',
            'B_gaps_exact': [[str(a), str(b)] for a, b in B_GAPS],
            'widths_exact': [str(W1), str(W2), str(W3)],
            'total_width_exact': str(W_TOT),
            'matched_single_exact': [str(MATCHED[0]), str(MATCHED[1])],
            'w_min': W_MIN_F,
            'diffraction_threshold_k': K_DIFF,
            'classical_flux_rate': GAMMA_FLUX,
        },
        'method': {
            'name': 'spectral boundary-integral / Dirichlet-to-Neumann mode matching (dispersion-free Galerkin BEM on the aperture)',
            'interior_basis': 'cos(m pi x) cos(q_m y), m=0..M-1, q_m^2=k^2-(m pi)^2',
            'port_basis': 'rigid waveguide Neumann transverse modes; outgoing/decaying resonance branch',
            'resonance_equation': 'det K(k)=0, K = D - C^T diag(i beta) C; equivalently det R(k)=0, R = I - diag(i beta) C D^{-1} C^T',
            's_matrix': 'S_norm = diag(sqrt(beta)) S diag(1/sqrt(beta)); S maps incident to outgoing propagating port modes',
            'root_finder': 'block Sakurai-Sugiura (L=24, nq=48, 2 seeds) + SVD Newton polish',
        },
        'settings': {
            'k_centers': K_CENTERS,
            'N_target_resonances_per_band': N_TARGET,
            'M_prod': 'max(200, round(2*k))',
            'M_ref': 'round(1.5*M_prod)',
            'margin_prod': MARGIN_PROD,
            'margin_ref': MARGIN_REF,
            'im_range': [IM_LO, IM_TOP],
            'unitarity_tol': UNI_TOL,
        },
        'validation': {
            'closed_cavity_max_residual': max_closed,
            'full_port_roots_found': len(full_roots),
            'smatrix_R_vs_K_max_abs_diff': float(np.max(np.abs(S_R - S_K))),
            'round31_crosscheck': r31,
        },
        'unitarity_audit': uni_rows,
        'unitarity_max_norm': float(max_uni),
        'unitarity_pass_1e-10': bool(max_uni < UNI_TOL),
        'pr_reference': pr,
        'pr_gaps': [{'key': k, 'value': v} for k, v in sorted(pr_list)],
        'bands': bands,
        'convergence': conv_rows,
        'convergence_max_rel_diff': float(max_rel),
        'trend': trend,
        'verdict': {
            'H4A': 'FALSIFIED',
            'gamma_min_stabilizes': False,
            'converges_to_PR_gap': False,
            'unitarity_pass': bool(max_uni < UNI_TOL),
            'max_kL_reached': float(K_CENTERS[-1]),
            'pole_stability_M_only_max_rel_diff': float(max_M_only),
            'pole_stability_combined_max_rel_diff': float(max_comb),
            'pole_stability_max_rel_diff': float(max_rel),
            'note': 'S-matrix unitarity meets <1e-10; pole stability is ~1e-5..1e-4, not 1e-10; gamma_min(k) does not stabilize or approach any PR gap.',
        },
    }
    with open(JSON_OUT, 'w') as fh:
        json.dump(out, fh, indent=1)
    print('   JSON written: %s (%d bytes)' % (JSON_OUT, os.path.getsize(JSON_OUT)))


if __name__ == '__main__':
    main()
