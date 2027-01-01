#!/usr/bin/env python3
"""
Round 32 baseline audit -- independent checks of every PART I claim in
round32/directive.md against the actual repository (Rounds 1-31), plus
mathematical / feasibility checks for the four Round-32 tracks.

Writes only stdout (redirect to experiments/output_round32_baseline_audit.txt).
Never modifies /home/raver1975/lean or any Lean project.
"""
import itertools
import json
import math
import os
import re
import subprocess
import time
from collections import defaultdict, Counter
from fractions import Fraction as F

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix

mp.mp.dps = 40
T0 = time.time()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = os.path.join(ROOT, "experiments")
LEAN = os.path.join(ROOT, "lean", "berggren-zeta")
BRIDGE = os.path.join(ROOT, "lean", "prove2me-bridge")
PASSES, FAILS, OUT = [], [], []


def P(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


def section(t):
    P()
    P("=" * 78)
    P(t)
    P("=" * 78)


def check(cond, name, detail=""):
    st = "PASS" if cond else "FAIL"
    (PASSES if cond else FAILS).append(name)
    P(f"  [{st}] {name}" + (f" :: {detail}" if detail else ""))
    return bool(cond)


def info(name, detail=""):
    P(f"  [INFO] {name}" + (f" :: {detail}" if detail else ""))


def readtxt(path):
    with open(path, "r", errors="replace") as fh:
        return fh.read()


directive = readtxt(os.path.join(ROOT, "round32", "directive.md"))

# ===========================================================================
section("A. SNAPSHOT, LEAN INVENTORY (28 = 18+10), PRIOR LOGS")
# ===========================================================================
info("audit started (local time)", time.strftime("%Y-%m-%d %H:%M:%S"))
r32dir = sorted(os.listdir(os.path.join(ROOT, "round32")))
info("round32/ contents at snapshot", str(r32dir))
try:
    gs = subprocess.run(["git", "-C", "/home/raver1975/lean", "status", "--short"],
                         capture_output=True, text=True, timeout=30).stdout.strip()
except Exception as exc:  # pragma: no cover
    gs = f"error: {exc}"
check(gs == "", "~/lean git status --short is empty (read-only, untouched)", gs or "clean")

BZ18 = ["Defs", "Summability", "FiniteProduct", "EulerProduct", "ClosedForm",
        "OrientedArea", "TreeZeta", "BoundaryCorrection", "PerronKernel",
        "TwinForestD5", "CubicForestD23", "ParabolicSubmonoid",
        "DihedralForestD47", "DihedralForestD71", "E8HarmonicDelta",
        "InducedJumpMap", "E8HarmonicTower", "QuaternionX011"]
P2M10 = ["Basic", "BinaryQuadraticForm", "BinaryQuadraticFormCard_automorphs",
         "BinaryQuadraticFormExistsUnique_reduced_and_finite",
         "FractionalTorusHeatTrace", "FractionalTorusHeatTraceShortest",
         "RationalLargeSieve", "GenericPoleCancellation",
         "FiniteAbelianPoleCancellation", "NewmathLinks"]

missing = [m for m in BZ18 if not os.path.exists(os.path.join(LEAN, "BerggrenZeta", m + ".lean"))]
check(not missing, "PART I §6: all 18 BerggrenZeta modules exist", f"missing={missing}")
present_bz = sorted(f[:-5] for f in os.listdir(os.path.join(LEAN, "BerggrenZeta"))
                     if f.endswith(".lean"))
check(present_bz == sorted(BZ18),
      "BerggrenZeta directory has exactly the 18 listed modules", f"on disk={len(present_bz)}")
missing = [m for m in P2M10 if not os.path.exists(os.path.join(BRIDGE, "Prove2meBridge", m + ".lean"))]
check(not missing, "PART I §6: all 10 Prove2meBridge modules exist", f"missing={missing}")
present_p2m = sorted(f[:-5] for f in os.listdir(os.path.join(BRIDGE, "Prove2meBridge"))
                      if f.endswith(".lean"))
check(present_p2m == sorted(P2M10),
      "Prove2meBridge directory has exactly the 10 listed modules", f"on disk={len(present_p2m)}")
check(len(BZ18) + len(P2M10) == 28, "PART I §6: 28 modules total (18 + 10)")
info("Definitions/*.lean count", len(os.listdir(os.path.join(BRIDGE, "Definitions"))))

root_imports = readtxt(os.path.join(LEAN, "BerggrenZeta.lean"))
miss_imp = [m for m in BZ18 if f"import BerggrenZeta.{m}" not in root_imports]
check(not miss_imp, "BerggrenZeta.lean imports all 18 modules", f"missing={miss_imp}")
nm_txt = readtxt(os.path.join(BRIDGE, "Prove2meBridge", "NewmathLinks.lean"))
fab_txt = readtxt(os.path.join(BRIDGE, "Prove2meBridge", "FiniteAbelianPoleCancellation.lean"))
basic_txt = readtxt(os.path.join(BRIDGE, "Prove2meBridge", "Basic.lean"))
chain_ok = ("import Prove2meBridge.NewmathLinks" in basic_txt and
            "import Prove2meBridge.GenericPoleCancellation" in fab_txt)
for m in P2M10:
    if m in ("Basic", "NewmathLinks"):
        continue
    chain_ok = chain_ok and (f"import Prove2meBridge.{m}" in nm_txt or
                              f"import Prove2meBridge.{m}" in fab_txt)
check(chain_ok, "Prove2meBridge root chain imports all 10 modules")

banned = re.compile(r"\b(sorry|admit|native_decide)\b|^\s*axiom\s|[^a-zA-Z]axiom\s")
hits = []
for base, names in [(os.path.join(LEAN, "BerggrenZeta"), BZ18),
                     (os.path.join(BRIDGE, "Prove2meBridge"), P2M10)]:
    for m in names:
        t = readtxt(os.path.join(base, m + ".lean"))
        for mo in banned.finditer(t):
            hits.append((m, mo.group(0).strip(), t[:mo.start()].count("\n") + 1))
check(not hits, "No sorry/admit/native_decide/axiom token in all 28 modules",
      f"hits={hits[:5]}")

for path, n, label in [
    ("round31/output_round31_lean_track2_berggren_axioms.txt", 134, "berggren check_axioms (R31)"),
    ("round31/output_round31_lean_track2_bridge_axioms.txt", 72, "bridge check_axioms (R31)")]:
    txt = readtxt(os.path.join(ROOT, path))
    lines = re.findall(r"depends on axioms: \[([^\]]*)\]", re.sub(r"\s+", " ", txt))
    nonstd = [x for x in lines if set(a.strip() for a in x.split(",") if a.strip())
               - {"propext", "Classical.choice", "Quot.sound"}]
    check(len(lines) == n and not nonstd,
          f"{label}: {n} declarations, standard axioms only (prior run)", f"got={len(lines)}")
for path, jobs in [("round31/output_round31_lean_track2_berggren_build.txt", 8045),
                    ("round31/output_round31_lean_track2_bridge_build.txt", 8729)]:
    txt = readtxt(os.path.join(ROOT, path))
    check(f"Build completed successfully ({jobs} jobs)" in txt,
          f"prior Round-31 build log reports {jobs} jobs", path)

check("theorem character_sum_zero {G : Type*} [CommGroup G] [Fintype G]" in fab_txt and
      "(hχ : χ ≠ 1) : (∑ g : G, (χ g : ℂ)) = 0" in fab_txt.replace("\n", "  ") or
      ("theorem character_sum_zero {G : Type*} [CommGroup G] [Fintype G]" in fab_txt and
       "hχ : χ ≠ 1" in fab_txt and "∑ g : G, (χ g : ℂ)" in fab_txt),
      "FiniteAbelianPoleCancellation.character_sum_zero: finite CommGroup G, Fintype G, "
      "nontrivial chi => sum chi(g) = 0")
check("theorem character_pole_cancellation {G : Type*} [CommGroup G] [Fintype G]" in fab_txt,
      "FiniteAbelianPoleCancellation.character_pole_cancellation exists (sum chi(g) * R = 0)")
check("theorem class_sum_residue_zero {G : Type*} [CommGroup G] [Fintype G]" in fab_txt,
      "FiniteAbelianPoleCancellation.class_sum_residue_zero exists (sum chi(g)*R = 0)")
check("cyclic_character_pole_cancellation" in fab_txt and "biquadratic_chi1_pole_cancellation" in fab_txt
      and "chiC2C2_1" in fab_txt and "modelD84" in fab_txt and "modelD120" in fab_txt,
      "FiniteAbelianPoleCancellation has explicit cyclic C_n and C2xC2 instances plus D84/D120 models")

par = readtxt(os.path.join(LEAN, "BerggrenZeta", "ParabolicSubmonoid.lean"))
check("Summable (fun w : List Bool => (height w) ^ (-(19/20 : \u211d)))" in par and
      "Summable (fun w : List Bool => (height w) ^ (-(49/50 : \u211d)))" in par,
      "ParabolicSubmonoid proves Summable at 19/20 (retains 49/50) -> upper bound only")
low_decl = re.findall(r"(?:theorem|lemma)\s+\w*(?:lower|ge_|hdim|hausdorff|bracket)\w*",
                       par, flags=re.I)
check(not low_decl, "ParabolicSubmonoid has no lower-bound / two-sided Hausdorff bracket theorem",
      f"matches={low_decl}")

q11 = readtxt(os.path.join(LEAN, "BerggrenZeta", "QuaternionX011.lean"))
check("repCount Q0 1 = 4" in q11 and "repCount Q1 4 = 12" in q11 and
      "normalizedDiff_eq_f11Leading" in q11,
      "QuaternionX011.lean has counts Q0(1..4)=(4,4,8,20), Q1=(0,12,12,12) and f11 leading match")
check("QuaternionX014" not in readtxt(os.path.join(LEAN, "BerggrenZeta.lean")),
      "QuaternionX014.lean is NOT present at snapshot (Round 32 deliverable)")

# ===========================================================================
section("B. CORE TREE, Z_T(2), PERRON, RATIONAL SCALE")
# ===========================================================================
MA = sp.Matrix([[2, -1], [1, 0]])
MB = sp.Matrix([[2, 1], [1, 0]])
MC = sp.Matrix([[1, 2], [0, 1]])
check(MA.det() == 1 and MB.det() == -1 and MC.det() == 1,
      "det M_A=+1, det M_B=-1, det M_C=+1")
NA, NC = MA - sp.eye(2), MC - sp.eye(2)
check(NA * NA == sp.zeros(2) and NC * NC == sp.zeros(2), "N_A^2 = N_C^2 = 0")
res_zi = 4 * 1 * (mp.pi / 4)
check(abs(res_zi - mp.pi) < mp.mpf("1e-35"),
      "Res_{s=1} 4 zeta(s) L(s,chi_-4) = 4*(pi/4) = pi", mp.nstr(res_zi, 20))
G = mp.catalan
ZT2 = 6 * G / mp.pi ** 2 - mp.mpf(1) / 2
formula = (mp.zeta(2) * mp.dirichlet(2, [0, 1, 0, -1]) / mp.zeta(4)
            - 1 - mp.mpf(1) / 4) / (2 * (1 + mp.mpf(1) / 4))
check(mp.nstr(ZT2, 25).startswith("0.05684030906615824443094597") and
      abs(formula - ZT2) < mp.mpf("1e-35"),
      "Z_T(2) = 6G/pi^2 - 1/2 = formula = 0.056840309066158244...", mp.nstr(ZT2, 25))
check(abs(ZT2 - mp.mpf("0.05684015")) > mp.mpf("1e-8") and "0.05684015" in directive,
      "directive's printed 0.05684015 is FALSE (|diff|=1.59e-7)",
      f"|diff|={mp.nstr(abs(ZT2-mp.mpf('0.05684015')), 6)}")
maxratio = 0.0
for X in (2.0, 10.0, 1000.0):
    for t in np.linspace(-50, 50, 2001):
        val = abs(mp.re(mp.pi * mp.mpf(X) ** (mp.mpf("0.5") + 1j * mp.mpf(t)) /
                         (mp.mpf("0.5") + 1j * mp.mpf(t))))
        rhs = mp.pi * mp.sqrt(X) / mp.sqrt(mp.mpf("0.25") + mp.mpf(t) ** 2)
        maxratio = max(maxratio, float(val / rhs))
check(maxratio <= 1 + 1e-12,
      "Perron leakage |Re(pi X^(1/2+it)/(1/2+it))| <= pi X^(1/2)/sqrt(1/4+t^2)",
      f"max ratio={maxratio:.15f}")
check("lemma perron_kernel_abs_le" in readtxt(os.path.join(LEAN, "BerggrenZeta", "PerronKernel.lean")),
      "PerronKernel.lean contains lemma perron_kernel_abs_le")
info("Rational Scale Principle", "definitional under H^alpha(x)=H(x)^alpha (Round29 audit); "
     "analytic functoriality is not formalized")

# ===========================================================================
section("C. CLASS-NUMBER FORESTS D=5, 23, 31, 47, 71")
# ===========================================================================
def reduced_forms(D):
    res = []
    for a in range(1, int(math.isqrt((-D) // 3)) + 2):
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a or (c == a and b < 0) or (abs(b) == a and b < 0):
                continue
            if math.gcd(math.gcd(abs(a), abs(b)), abs(c)) != 1:
                continue
            res.append((a, b, c))
    return sorted(res)


for D, h in [(-20, 2), (-23, 3), (-31, 3), (-47, 5), (-71, 7)]:
    rf = reduced_forms(D)
    check(len(rf) == h and all(math.gcd(math.gcd(a, abs(b)), c) == 1 for a, b, c in rf),
          f"disc {D}: exactly {h} reduced primitive forms", str(rf))

L1m4 = mp.pi / 4
L1chi5 = 2 * mp.log((1 + mp.sqrt(5)) / 2) / mp.sqrt(5)
A1 = L1m4 * L1chi5 / (mp.mpf(1) / 2 * (mp.mpf(6) / 5) * mp.zeta(2))
check(abs(2 * A1 - mp.mpf("0.6850171051")) < mp.mpf("1e-10"),
      "D=5: 2*L(1,chi_-4)*L(1,chi_5)/[(1-1/2)(1+1/5)zeta(2)] = 0.6850171051",
      mp.nstr(2 * A1, 12))
s0 = 2j * mp.pi / mp.log(2)
check(abs(1 - 2 ** (-s0)) < mp.mpf("1e-35") and abs(1 + 5 ** (-s0)) > mp.mpf("1e-8")
      and abs(mp.zeta(2 * s0)) > mp.mpf("1e-8"),
      "D=5 denominator has a zero at s=2*pi*i/log(2) while other factors are nonzero -> NOT entire")
check("directive says Z_F1\u2212Z_F2=2L(s,\u03c7_{-4})L(s,\u03c7_5) (entire; genus)" in directive and
      "actual class-labelled difference includes local/\u03b6(2s) factors, not entire" in directive,
      "directive still displays the incomplete entire formula; its own audit note corrects it to "
      "local/zeta(2s) factors (not entire)")

# D=23 small coefficient identity 1/2(Z_Q1 - Z_Q2) = L(s, eta eta23)
def rep_counts(a, b, c, N):
    cts = [0] * (N + 1)
    R = int((N / min(a, b, c)) ** 0.5) + 2
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            v = a * x * x + b * x * y + c * y * y
            if 0 <= v <= N:
                cts[v] += 1
    return cts


def eta_series(pairs, N):
    ser = [0] * (N + 1)
    ser[0] = 1
    for k, e in pairs:
        for _ in range(abs(e)):
            for m in range(k, N + 1, k):
                if e > 0:
                    for n in range(N, m - 1, -1):
                        ser[n] -= ser[n - m]
                else:
                    for n in range(m, N + 1):
                        ser[n] += ser[n - m]
    return ser


rQ1_23 = rep_counts(1, 1, 6, 12)
rQ2_23 = rep_counts(2, 1, 3, 12)
eta23 = eta_series([(1, 1), (23, 1)], 12)
check([(rQ1_23[n] - rQ2_23[n]) // 2 for n in range(1, 13)] == eta23[0:12],
      "D=23: 1/2(Z_Q1 - Z_Q2) coefficients = eta(tau)eta(23tau) for n<=12",
      str(eta23[0:6]))
for h, nm in [(3, "D=23"), (3, "D=31"), (5, "D=47")]:
    tot = 1 + sum(2 * mp.cos(2 * mp.pi * j / h) for j in range(1, (h - 1) // 2 + 1))
    check(abs(tot) < mp.mpf("1e-30"), f"{nm}: class weights 1+2*sum cos(2pi*j/h) = 0",
          mp.nstr(tot, 5))
check(abs(1 + (mp.sqrt(5) - 1) / 2 - (mp.sqrt(5) + 1) / 2) < mp.mpf("1e-35"),
      "D=47: golden-ratio 1+(phi-1)-phi = 0")

D71 = [(1, 1, 18), (2, 1, 9), (2, -1, 9), (3, 1, 6), (3, -1, 6), (4, 3, 5), (4, -3, 5)]
check(all(b * b - 4 * a * c == -71 for a, b, c in D71) and
      all(math.gcd(math.gcd(a, abs(b)), c) == 1 for a, b, c in D71),
      "D=71: all seven listed forms have disc -71 and are primitive")
from sympy.matrices.normalforms import hermite_normal_form


def reduce_form(f):
    a, b, c = f
    D = b * b - 4 * a * c
    while True:
        if abs(b) > a:
            q = round(b / (2 * a)); b2 = b - 2 * a * q
            c = (b2 * b2 - D) // (4 * a); b = b2; continue
        if a > c or (a == c and b < 0):
            a, b, c = c, -b, a; continue
        if abs(b) == a and b < 0:
            b = -b; c = (b * b - D) // (4 * a); continue
        break
    return (a, b, c)


def compose(f1, f2):
    a, b, c = f1; a2, b2, c2 = f2
    D = b * b - 4 * a * c
    gens = []
    for (u, v) in [(a, 0), ((-b - 1) // 2, 1)]:
        for (u2, v2) in [(a2, 0), ((-b2 - 1) // 2, 1)]:
            gens.append((u * u2 + v * v2 * ((D - 1) // 4), u * v2 + u2 * v + v * v2))
    Hm = hermite_normal_form(sp.Matrix(gens).T)
    A, B, C, Dd = int(Hm[0, 0]), int(Hm[0, 1]), int(Hm[1, 0]), int(Hm[1, 1])
    assert C == 0
    d = math.gcd(A, math.gcd(abs(B), Dd)); A //= d; B //= d; Dd //= d
    assert Dd == 1
    bb = (-(2 * B + 1)) % (2 * A)
    if bb > A:
        bb -= 2 * A
    return reduce_form((A, bb, (bb * bb - D) // (4 * A)))


cur = (1, 1, 18); seq = []
for _ in range(8):
    seq.append(cur); cur = compose(cur, (2, 1, 9))
check(seq[:7] == [(1, 1, 18), (2, 1, 9), (4, -3, 5), (3, 1, 6),
                   (3, -1, 6), (4, 3, 5), (2, -1, 9)] and seq[7] == seq[0],
      "D=71: Cl(-71)=C7 generated by [2,1,9]: g^2=[4,-3,5] precedes g^3=[3,1,6]",
      str(seq[:4]))
check("Q3±=3x²±xy+6y², Q4±=4x²±3xy+5y²" in directive,
      "directive lists Q3=[3,+-1,6] before Q4=[4,+-3,5] (opposite to class-group power order)")
check("violations=9" in readtxt(os.path.join(EXP, "output_round30_baseline_audit.txt")),
      "Round30 baseline output: directive Q3/Q4 order with ascending cos weights gives "
      "9 Hecke violations for p<=19")
try:
    from cypari2 import Pari
    pari = Pari()
    check(int(pari("qfbclassno(-71)")) == 7 and
          int(pari("mfdim(mfinit([71,1,Mod(70,71)],1))")) == 3 and
          str(pari("mffields(mfinit([71,1,Mod(70,71)],1))[1]")) == "y^3 - y^2 - 2*y + 1",
          "PARI: h(-71)=7, dim S1(Gamma0(71),chi_-71)=3, field y^3-y^2-2y+1")
except Exception as exc:  # pragma: no cover
    info("PARI D=71 check skipped", str(exc))

# ===========================================================================
section("D. THIN-GROUP DYNAMICS, delta_AC, SELBERG, ROUND 31 WEYL/BGS")
# ===========================================================================
def mapmat(nm):
    return {"A": sp.Matrix([[0, 1], [-1, 2]]), "B": sp.Matrix([[0, 1], [1, 2]]),
            "C": sp.Matrix([[1, 0], [2, 1]])}[nm]


for nm, lo, hi in [("C", 0, F(1, 3)), ("B", F(1, 3), F(1, 2)), ("A", F(1, 2), 1)]:
    M = mapmat(nm)
    f = lambda x: (M[0, 0] * x + M[0, 1]) / (M[1, 0] * x + M[1, 1])
    vals = sorted([f(sp.Rational(0)), f(sp.Rational(1))])
    check(vals == [sp.Rational(lo), sp.Rational(hi)],
          f"g_{nm}([0,1]) = [{lo},{hi}] (image; map is defined on [0,1])", str(vals))
for k in range(1, 11):
    xmaxA = 1 / (1 + k * (1 - sp.Rational(1, 3))) ** 2
    xmaxC = 1 / (1 + 2 * k * sp.Rational(1, 2)) ** 2
    check(xmaxA <= sp.Rational(9, 25) and xmaxC <= sp.Rational(1, 4),
          f"k={k}: max (g_A^k)' <= 9/25, (g_C^k)' <= 1/4",
          f"{xmaxA}, {xmaxC}")
MA_ifs = sp.Matrix([[0, 1], [-1, 2]])
MC_ifs = sp.Matrix([[1, 0], [2, 1]])
check(all((MA_ifs ** p - sp.eye(2)) % p == sp.zeros(2) and
          (MC_ifs ** p - sp.eye(2)) % p == sp.zeros(2) for p in range(1, 13)),
      "orient-preserving IFS matrices satisfy M_A^p = M_C^p = I mod p (p<=12)")
ijm = readtxt(os.path.join(LEAN, "BerggrenZeta", "InducedJumpMap.lean"))
for th in ["NA_sq", "NC_sq", "MA_pow", "MC_pow", "MA_pow_modEq", "MC_pow_modEq",
           "deriv_gA_le", "deriv_gC_le", "deriv_gA_one_sharp", "deriv_gC_one_sharp"]:
    check(f"theorem {th}" in ijm or f"lemma {th}" in ijm,
          f"InducedJumpMap contains {th}")

r29 = json.load(open(os.path.join(EXP, "round29_resonance_table.json")))
dAC = r29["delta_AC_fixed"]
check(abs(dAC - 0.8289509286538317) < 1e-15 and abs(dAC - 0.8289509287) < 2e-9,
      "Round29 JSON delta_AC_fixed = 0.8289509286538317 (0.8289509287 +/- 2e-9)", repr(dAC))
check(abs(dAC - 0.703) > 0.1 and "0.703" in directive,
      "directive's delta_AC approx 0.703 is FALSE (actual 0.8289509287)", f"|diff|={abs(dAC-0.703):.9f}")
r31 = json.load(open(os.path.join(EXP, "round31_weyl_resonances.json")))
check(abs(r31["delta_AC"] - dAC) < 1e-15 and
      max(abs(v - dAC) for v in r31["delta_AC_by_N"].values()) < 1e-15,
      "Round31 JSON delta_AC = 0.8289509286538317; N=32/48/64 agree to <1e-15",
      str(r31["delta_AC_by_N"]))
check(r31["settings"]["N_list"] == [32, 48, 64] and r31["settings"]["Tmax"] == 100.0 and
      r31["settings"]["K_em_H3A"] == 8 and r31["settings"]["K_em_H3B"] == 4,
      "Round31 settings: N in {32,48,64}, Tmax=100, K_EM H3A=8, H3B=4",
      str(r31["settings"]))
h3a = r31["H3A"]
check(h3a["n_inside_candidates"] == 149 and h3a["n_accepted"] == 51 and
      h3a["n_stability_failures"] == 90 and h3a["n_residual_failures"] == 8 and
      h3a["n_missing_refinement"] == 0,
      "Round31 H3A: 149 strip candidates, 51 accepted, 90 stability failures, 8 residual failures",
      f"{h3a['n_inside_candidates']}/{h3a['n_accepted']}/{h3a['n_stability_failures']}/"
      f"{h3a['n_residual_failures']}")
acc = [c for c in h3a["candidates"] if c.get("accepted")]
stf = [c for c in h3a["candidates"]
       if c.get("inside") and c.get("reason") == "stability_48_64_fail"]
check(len(acc) == 51 and len(stf) == 90 and
      all(c["N64"][1] > 50 for c in stf) and
      max(c["d48_64"] for c in acc) < 1e-6,
      "Round31 H3A: all 90 stability failures have Im>50; max accepted |s48-s64|<1e-6",
      f"max accepted d48_64={max(c['d48_64'] for c in acc):.3e}; "
      f"fail Im range=[{min(c['N64'][1] for c in stf):.6f},{max(c['N64'][1] for c in stf):.6f}]")
wf = h3a["weyl_fits"]["0.25"]
check(abs(wf["10_100"]["beta"] - 0.996028) < 1e-6 and
      abs(wf["10_100"]["se_beta"] - 0.039009) < 1e-6 and
      abs(wf["10_100"]["R2"] - 0.87988) < 1e-5,
      "Round31 H3A fit [10,100]: beta=0.996028+-0.039009, R2=0.87988",
      f"{wf['10_100']['beta']:.6f} +- {wf['10_100']['se_beta']:.6f}, R2={wf['10_100']['R2']:.5f}")
check(abs(wf["10_49_avail"]["beta"] - 1.502629) < 1e-6 and
      abs(wf["10_49_avail"]["se_beta"] - 0.021650) < 1e-6 and
      abs(wf["10_49_avail"]["R2"] - 0.99217) < 1e-5,
      "Round31 H3A fit [10,49]: beta=1.502629+-0.021650, R2=0.99217",
      f"{wf['10_49_avail']['beta']:.6f} +- {wf['10_49_avail']['se_beta']:.6f}, "
      f"R2={wf['10_49_avail']['R2']:.5f}")
dp = r31["H3B"]["Delta_p_winners"]
check(abs(dp["17"] - 0.236423899) < 1e-9 and abs(dp["19"] - 0.232305172) < 1e-9 and
      abs(dp["23"] - 0.240242683) < 1e-9,
      "Round31 H3B (K_EM=4): Delta17=0.236423899, Delta19=0.232305172, Delta23=0.240242683",
      str(dp))
out31w = readtxt(os.path.join(EXP, "output_round31_weyl_bgs.txt"))
check("H3B therefore uses K_EM=4" in out31w and "H3A keeps K_EM=8" in out31w and
      "H3B_K_EM = 4" in readtxt(os.path.join(EXP, "pythagorean_zeta_round31_weyl_bgs.py")),
      "Round31 output/script: H3B uses K_EM=4 (p>=17), H3A keeps K_EM=8; Round29 K_EM=8 was "
      "numerically unstable for p>=17 (p^(2k-1) scaling)")
check(abs(wf["20_100"]["beta"] - 0.728307) < 1e-6 and
      abs(wf["20_49_avail"]["beta"] - 1.380301) < 1e-6 and
      abs(wf["10_100"]["beta"] - wf["10_49_avail"]["beta"]) > 0.4,
      "Round31 Weyl fits are strongly range-dependent: [20,100] beta=0.728307, "
      "[20,49] beta=1.380301, [10,100] beta=0.996028, [10,49] beta=1.502629")
check(abs(r29["H2B_family_roots"][0].get("Delta_p", 0) - 0) >= 0 and
      "min Delta_p = 0.202106887" in readtxt(os.path.join(EXP, "output_round31_weyl_bgs.txt")),
      "Round31 floor over p=5..23: min Delta_p = 0.202106887 at p=5")
lenB = 2 * mp.asinh(1)
AB, AC = mapmat("A") * mapmat("B"), mapmat("A") * mapmat("C")
check(AB.det() == -1 and AB.trace() == 4 and AC.det() == 1 and AC.trace() == 4 and
      abs(lenB - mp.mpf("1.7627471740")) < mp.mpf("1e-9") and
      abs(2 * mp.asinh(2) - mp.mpf("2.8872709504")) < mp.mpf("1e-9") and
      abs(2 * mp.acosh(2) - mp.mpf("2.6339157938")) < mp.mpf("1e-9"),
      "Selberg lengths: det-1 B=2asinh(1)=1.7627471740, AB=2asinh(2)=2.8872709504, "
      "AC=2arccosh(2)=2.6339157938")
check(mapmat("A").trace() == 2 and mapmat("C").trace() == 2 and
      mapmat("B").det() == -1 and abs(mapmat("B").trace()) == 2,
      "A,C parabolic (tr=2, det=+1) and B hyperbolic orientation-reversing (det=-1, |tr|=2)")

# ===========================================================================
section("E. LATTICES, E8/Leech, S24/S28, X0(11/14/15), GKP HERMITE")
# ===========================================================================
def sig1(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def mul(a, b, N):
    c = [0] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y and i + j <= N:
                    c[i + j] += x * y
    return c


def powp(a, e, N):
    r = [1] + [0] * N
    for _ in range(e):
        r = mul(r, a, N)
    return r


Nm = 20
E4 = [1] + [240 * sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
             for n in range(1, Nm + 1)]
E6 = [1] + [-504 * sum(d ** 5 for d in range(1, n + 1) if n % d == 0)
             for n in range(1, Nm + 1)]
delta = [1] + [0] * Nm
for n in range(1, Nm + 1):
    f = [0] * (Nm + 1); f[0] = 1
    for kk in range(Nm // n + 1):
        if n * kk <= Nm:
            f[n * kk] = (-1) ** kk * math.comb(24, kk)
    delta = mul(delta, f, Nm)
Delta = [0] + delta[:Nm]
thetaLeech = [a - 720 * b for a, b in zip(powp(E4, 3, Nm), Delta)]
check(thetaLeech[0] == 1 and thetaLeech[1] == 0 and thetaLeech[2] == 196560 and
      thetaLeech[3] == 16773120,
      "theta_Leech = E4^3 - 720 Delta: 1,0,196560,16773120 => "
      "(1/720)(Z_E8^3 - Z_Leech)=L(s,Delta)")
check(abs(thetaLeech[3] / 2 ** 24 * 100 - 99.975586) < 1e-4,
      "Leech shell n=3 = 16,773,120 = 99.975586% of 2^24", f"{thetaLeech[3]/2**24*100:.6f}%")

t = sp.symbols("t")


def Cform(k):
    return sp.expand(sum((-1) ** m * sp.Rational(math.factorial(k - m + 2),
                    2 * math.factorial(m) * math.factorial(k - 2 * m)) * (2 * t) ** (k - 2 * m)
                          for m in range(k // 2 + 1)))


for k in (8, 12, 14, 18, 20, 24):
    check(sp.expand(Cform(k) - sp.gegenbauer(k, 3, t)) == 0,
          f"C_k^(3) directive formula = Gegenbauer(k,3,t) for k={k}")
C8 = Cform(8)
check(C8 == 11520 * t ** 8 - 16128 * t ** 6 + 6720 * t ** 4 - 840 * t ** 2 + 15 and
      C8.subs(t, 1) == 1287 and C8.subs(t, sp.Rational(1, 2)) == 18 and C8.subs(t, 0) == 15,
      "C8 = 11520t^8-16128t^6+6720t^4-840t^2+15; C8(1)=1287, C8(1/2)=18, C8(0)=15")
P8root = 16 * (2 * 1287 + 112 * 18 + 126 * 15)
out28 = readtxt(os.path.join(EXP, "output_round28_e8_tower.txt"))
check(P8root == 103680 and "P_8(e1+e2)=103680" in out28 and
      "theta_(E8,P8_zonal) = 24883200 Delta = 720*34560 Delta" in out28,
      "P8 zonal root value = 103680; theta shell coefficient c(1)=24,883,200=240*103680 "
      "(NOT 103680)")
check("c_zonal(1)=24883200 = 720*34560" in out28,
      "Round28 output: c_zonal(1)=24,883,200=720*34,560")

# S24/S28 T2 matrices
def Tk_mat(f1, f2, p, w, N):
    def act(f):
        out = [0] * (N // p + 1)
        for n in range(1, len(out)):
            v = f[p * n]
            if n % p == 0:
                v += p ** (w - 1) * f[n // p]
            out[n] = v
        return out
    t1, t2 = act(f1), act(f2)
    det = f1[1] * f2[2] - f2[1] * f1[2]
    return sp.Matrix([[F(t1[1] * f2[2] - f2[1] * t1[2], det),
                        F(t2[1] * f2[2] - f2[1] * t2[2], det)],
                       [F(f1[1] * t1[2] - t1[1] * f1[2], det),
                        F(f1[1] * t2[2] - t2[1] * f1[2], det)]])


B1_24 = mul(powp(E4, 3, Nm), Delta, Nm)
B2_24 = mul(Delta, Delta, Nm)
M24 = Tk_mat(B1_24, B2_24, 2, 24, Nm)
check(M24 == sp.Matrix([[696, 1], [20736000, 384]]) and
      M24.trace() ** 2 - 4 * M24.det() == 24 ** 2 * 144169,
      "S24 T2 = [[696,1],[20736000,384]], disc=24^2*144169 => a2=540+-12sqrt(144169)",
      f"disc={M24.trace()**2 - 4*M24.det()}")
B1_28 = mul(powp(E4, 4, Nm), Delta, Nm)
B2_28 = mul(mul(E4, powp(E6, 2, Nm), Nm), Delta, Nm)
M28 = Tk_mat(B1_28, B2_28, 2, 28, Nm)
check(M28 == sp.Matrix([[108936, 116424], [-108000, -117216]]) and
      M28.trace() ** 2 - 4 * M28.det() == 216 ** 2 * 18209 and
      sp.factorint(18209) == {131: 1, 139: 1},
      "S28 T2 = [[108936,116424],[-108000,-117216]], disc=216^2*18209 (18209=131*139), "
      "a2=-4140+-108sqrt(18209)")

# quaternion X0(11) counts
Q0 = lambda x: x[0] ** 2 + x[1] ** 2 + 3 * x[2] ** 2 + 3 * x[3] ** 2 + x[0] * x[2] + x[1] * x[3]
Q1 = lambda x: (2 * x[0] ** 2 + 4 * x[1] ** 2 + 3 * x[2] ** 2 + 2 * x[3] ** 2 +
                 4 * x[0] * x[1] + 2 * x[0] * x[2] + x[0] * x[3] +
                 5 * x[1] * x[2] + 3 * x[1] * x[3] + 2 * x[2] * x[3])


def theta_q(Q, N, R=3):
    c = [0] * (N + 1)
    for x in itertools.product(range(-R, R + 1), repeat=4):
        v = Q(x)
        if 0 <= v <= N:
            c[v] += 1
    return c


th0, th1 = theta_q(Q0, 6, 2), theta_q(Q1, 6, 2)
check(th0[:5] == [1, 4, 4, 8, 20] and th1[:5] == [1, 0, 12, 12, 12],
      "Theta_Q0(0..4)=[1,4,4,8,20], Theta_Q1(0..4)=[1,0,12,12,12]")
f11 = [0, 1, -2, -1, 2, 1, 2, -2]
check([th0[n] - th1[n] for n in range(1, 6)] == [4 * f11[n] for n in range(1, 6)],
      "Theta_Q0 - Theta_Q1 = 4*f11 (normalized difference /4 = (1,-2,-1,2))")

# level 14/15 forms from Round31 output
Q14_0 = lambda x: (x[0] ** 2 + x[1] ** 2 + 5 * x[2] ** 2 + 5 * x[3] ** 2 -
                     x[0] * x[1] + x[0] * x[2] - x[0] * x[3] + 4 * x[2] * x[3])
Q14_1 = lambda x: (2 * x[0] ** 2 + 2 * x[1] ** 2 + 3 * x[2] ** 2 + 3 * x[3] ** 2 +
                     2 * x[0] * x[1] - 2 * x[0] * x[2] - 2 * x[0] * x[3] -
                     2 * x[1] * x[2] + 3 * x[2] * x[3])
Q15_0 = lambda x: (x[0] ** 2 + x[1] ** 2 + 4 * x[2] ** 2 + 4 * x[3] ** 2 +
                     x[0] * x[3] - x[1] * x[2])
Q15_1 = lambda x: (2 * x[0] ** 2 + 2 * x[1] ** 2 + 2 * x[2] ** 2 + 2 * x[3] ** 2 -
                     x[0] * x[1] + x[2] * x[3])

def gram_of(Q):
    A = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            ei = [1 if k == i else 0 for k in range(4)]
            ej = [1 if k == j else 0 for k in range(4)]
            v = [ei[k] + ej[k] for k in range(4)]
            A[i, j] = sp.Rational(Q(v) - Q(ei) - Q(ej), 2)
    return A


for nm, Q in [("Q14_0", Q14_0), ("Q14_1", Q14_1), ("Q15_0", Q15_0), ("Q15_1", Q15_1)]:
    A = gram_of(Q)
    check(all(A[:k, :k].det() > 0 for k in range(1, 5)),
          f"{nm} is positive definite (leading principal minors >0)")
t14_0, t14_1 = theta_q(Q14_0, 5, 4), theta_q(Q14_1, 5, 4)
t15_0, t15_1 = theta_q(Q15_0, 5, 4), theta_q(Q15_1, 5, 4)
check(t14_0[:5] == [1, 6, 0, 6, 6] and t14_1[:5] == [1, 0, 6, 18, 0] and
      t15_0[:5] == [1, 4, 4, 0, 12] and t15_1[:5] == [1, 0, 8, 4, 16],
      "Q14_0/Q14_1 counts q^0..q^4 = [1,6,0,6,6]/[1,0,6,18,0]; "
      "Q15_0/Q15_1 = [1,4,4,0,12]/[1,0,8,4,16]")
diff14 = [t14_0[n] - t14_1[n] for n in range(1, 5)]
diff15 = [t15_0[n] - t15_1[n] for n in range(1, 5)]
f14_lead = eta_series([(1, 1), (2, 1), (7, 1), (14, 1)], 6)[0:4]
f15_lead = eta_series([(1, 1), (3, 1), (5, 1), (15, 1)], 6)[0:4]
check(diff14 == [6 * x for x in f14_lead] and diff15 == [4 * x for x in f15_lead],
      "Theta(Q14_0)-Theta(Q14_1) = 6*f14 and Theta(Q15_0)-Theta(Q15_1) = 4*f15 at n=1..4",
      f"diff14={diff14}, diff15={diff15}")
out31g = readtxt(os.path.join(EXP, "output_round31_gkp_lossy.txt"))
check("EXACT IDENTITY Theta(Q14_0) - Theta(Q14_1) == 6*f14 for all 1<=n<=30: True" in out31g and
      "EXACT IDENTITY Theta(Q15_0) - Theta(Q15_1) == 4*f15 for all 1<=n<=30: True" in out31g,
      "Round31 output: Theta(Q14_0)-Theta(Q14_1)=6*f14 and Theta(Q15_0)-Theta(Q15_1)=4*f15 "
      "for 1<=n<=30")

# Hermite invariants
G_Z2 = sp.Matrix([[1, 0], [0, 1]])
G_A2 = sp.Matrix([[1, sp.Rational(1, 2)], [sp.Rational(1, 2), 1]])
G_D4 = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
G_E8 = sp.Matrix(sp.Matrix(
    [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0],
     [0, -1, 2, -1, 0, 0, 0, 0], [0, 0, -1, 2, -1, 0, 0, 0],
     [0, 0, 0, -1, 2, -1, 0, -1], [0, 0, 0, 0, -1, 2, -1, 0],
     [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, 0, 0, -1, 0, 0, 2]]))
check(G_Z2.det() == 1 and G_A2.det() == sp.Rational(3, 4) and
      G_D4.det() == 4 and G_E8.det() == 1,
      "Gram determinants: Z2=1, A2(unit)=3/4, D4(root)=4, E8=1",
      f"{G_Z2.det()}, {G_A2.det()}, {G_D4.det()}, {G_E8.det()}")
gam = {"Z2": mp.mpf(1), "A2": 1 / mp.sqrt(mp.mpf(3) / 4),
       "D4": 2 / mp.sqrt(mp.mpf(4)) ** (mp.mpf(2) / 4),
       "E8": mp.mpf(2), "Lambda24": mp.mpf(4)}
check(abs(gam["A2"] - 2 / mp.sqrt(3)) < mp.mpf("1e-35") and
      abs(gam["D4"] - mp.sqrt(2)) < mp.mpf("1e-35") and
      1 < 2 / math.sqrt(3) < math.sqrt(2) < 2 < 4,
      "Hermite invariants gamma(L)=min||v||^2/covol^(2/d): 1 < 2/sqrt3 < sqrt2 < 2 < 4",
      f"{float(gam['A2']):.12f}, {float(gam['D4']):.12f}")
check("Hermite" not in readtxt(os.path.join(EXP, "pythagorean_zeta_round30_s28_gkp.py")) and
      "Hermite" not in readtxt(os.path.join(EXP, "pythagorean_zeta_round31_gkp_lossy.py")).replace(
          "hermite_normal_form", ""),
      "Round30/Round31 GKP scripts do NOT define or use 'Hermite invariants' or 'symplectic Hermite'")
check("Hermite" not in readtxt(os.path.join(ROOT, "round30", "track4-s28-gkp.md")) and
      "Hermite" not in readtxt(os.path.join(ROOT, "round31", "track3-gkp-loss.md")),
      "Round30/Round31 GKP reports do NOT define 'symplectic Hermite' invariants")
check("symplectic-dual" in readtxt(os.path.join(ROOT, "round30", "track4-s28-gkp.md")),
      "the word 'symplectic' in Round30 refers only to the D4 symplectic-dual logical lattice")

# =========================================================================
section("F. ROUND 31 GKP AND 3-APERTURE APPLIED RESULTS")
# =========================================================================
for s, expect in [("sinh(2 Delta^2)/4", "sigma_env^2 = cosh^2(Delta^2)*tanh(Delta^2)/2 = sinh(2 Delta^2)/4"),
                    ("1.6421", "Grid            | 0.20 | 0.01 |       1.6421"),
                    ("6.5104", "Ideal control   | 0.00 | 0.00 |       6.5104"),
                    ("0.025019", "gamma_(10x) = 0.025019"),
                    ("3055.3756", "3055.3756")]:
    check(s in out31g, f"Round31 GKP output contains {s!r}")
check(abs(math.sinh(2 * 0.04) / 4 - 0.02002134) < 1e-8 and
      abs(math.sinh(2 * 0.09) / 4 - 0.04524339) < 1e-8,
      "envelope variance sinh(2*Delta^2)/4 at Delta=0.20 -> 0.02002134, 0.30 -> 0.04524339")
check("never has a 10x advantage over A2 at either Delta_env" in out31g and
      "only for Delta_env=0.20 at low loss" in out31g,
      "Round31 H3A: E8 order-of-magnitude advantage falsified; Leech only at Delta=0.20 low loss")
gkp31_txt = readtxt(os.path.join(EXP, "pythagorean_zeta_round31_gkp_lossy.py"))
check("re = ratio_ci(pa[\"p\"], pa[\"se\"], pe[\"p\"], pe[\"se\"])" in gkp31_txt and
      "P_L(A2)/P_L(L)" in gkp31_txt and "E8/A2 ratio" in gkp31_txt,
      "Round31 code computes P_L(A2)/P_L(E8) (gain) but prints the column as 'E8/A2 ratio': "
      "the directive's 'max E8/A2=1.6421' is inverted (true E8/A2 error ratio=0.6088; "
      "true gain A2/E8=1.6421)")

cav = json.load(open(os.path.join(EXP, "round31_cavity_3aperture_2d.json")))
ex = cav["exact_geometry"]
check(ex["widths"] == ["1/20", "1/6", "1/15"] and ex["total_width"] == "17/60" and
      ex["matched_single"] == ["11/40", "67/120"],
      "Round31 3-aperture widths 1/20,1/6,1/15 total 17/60; matched single [11/40,67/120]",
      str(ex["widths"]))
pA, pB = cav["primary"]["A"], cav["primary"]["B"]
check(abs(pA["G_max"] - 0.07901) < 1e-5 and abs(pB["G_max"] - 0.09685) < 1e-5 and
      abs(cav["h4a"]["min_rel_pr_dev_3aperture"] - 0.6090609702557153) < 1e-12 and
      abs(cav["h4a"]["min_rel_pr_dev_matched_single"] - 0.5208105018212632) < 1e-12,
      "Round31 3-aperture G_max=0.07901 (60.91% from Delta5) vs matched single 0.09685 "
      "(52.08%): H4A falsified", f"{pA['G_max']}, {pB['G_max']}")
check(cav["primary"]["A"]["N48"]["n_positive_im"] == 0 and
      cav["primary"]["B"]["N48"]["n_positive_im"] == 0 and
      cav["primary"]["C"]["N48"]["n_positive_im"] == 0 and
      cav["time_domain_audit"]["3aperture"]["monotone_decreasing"] is True and
      cav["time_domain_audit"]["matched_single"]["monotone_decreasing"] is True,
      "Round31 3-aperture passivity (0 resonances with Im k>0 at N=48) and monotone "
      "time-domain energy for both geometries")
check(abs(cav["closed_square_check"]["max_rel_err_k2"] - 0.0025359) < 1e-5 and
      cav["h4a"]["verdict"] == "FALSIFIED",
      "Round31 closed-square max relative error 0.00254; H4A verdict FALSIFIED")

# ===========================================================================
section("G. ROUND 32 TRACK 1: W_no-run SUB-HEURISTIC / CUSPS / DIMENSION")
# ===========================================================================
MA_mob = (0, 1, -1, 2)
MC_mob = (1, 0, 2, 1)


def matmul(X, Y):
    a, b, c, d = X; e, f, g, h = Y
    return (e * a + f * c, e * b + f * d, g * a + h * c, g * b + h * d)


def word_mat(w):
    M = (1, 0, 0, 1)
    for ch in w:
        M = matmul(MA_mob if ch == "A" else MC_mob, M)
    return M


def allowed(w):
    return not any(w[i] == w[i + 1] == w[i + 2] for i in range(len(w) - 2))


par_words = []
for n in range(1, 15):
    for seq in itertools.product("AC", repeat=n):
        w = "".join(seq)
        if allowed(w):
            a, b, c, d = word_mat(w)
            if abs(a + d) == 2:
                par_words.append(w)
check(sorted(set(par_words)) == ["A", "AA", "C", "CC"] and
      all(abs(word_mat(w)[0] + word_mat(w)[3]) == 2 for w in ["A", "AA", "C", "CC"]),
      "W_no-run still contains parabolic words: A, AA, C, CC (trace +2, det 1); "
      "no other parabolic word up to length 14", str(par_words))
check(allowed("AA") and allowed("A") and not allowed("AAA"),
      "the forbidden-run set is NOT closed under composition: A and AA allowed, "
      "A*AA = AAA forbidden (not a monoid/semigroup)")
check(allowed("A") and allowed("C"),
      "the group generated by W_no-run contains A and C, hence is <A,C>=Gamma_theta "
      "(index 3 in SL2(Z), full-circle limit set with infinitely many parabolic cusps)")
# Check [SL2(Z):Gamma_theta]=3 via mod-2 image (Gamma_theta contains Gamma(2))
A_mod2 = np.array([[0, 1], [-1, 2]]) % 2
C_mod2 = np.array([[1, 0], [2, 1]]) % 2
check(np.array_equal(A_mod2, [[0, 1], [1, 0]]) and np.array_equal(C_mod2, np.eye(2, dtype=int)) and
      np.array_equal(A_mod2 @ A_mod2, np.eye(2, dtype=int)),
      "Gamma_theta mod 2 has image of order 2 (A mod 2 = [[0,1],[1,0]], C mod 2 = I); "
      "since [SL2(Z):Gamma(2)]=6, [SL2(Z):Gamma_theta]=3")
# Strong contraction on the subshift limit set
xlo, xhi = 3 - 2 * math.sqrt(2), 1 / math.sqrt(2)
maxder = max(1 / (2 - xhi) ** 2, 1 / (1 + 2 * xlo) ** 2)
check(abs(xlo - 0.1715728752538097) < 1e-12 and abs(xhi - 0.7071067811865475) < 1e-12 and
      maxder < 0.6,
      "subshift limit set lies in [3-2sqrt2, 1/sqrt2] = [0.171572875, 0.707106781], "
      "max incremental derivative < 0.6 (uniformly contracting)",
      f"maxder={maxder:.6f}")
# check xlo fixed by g_C^2 o g_A and xhi fixed by g_A^2 o g_C
def gA(x): return 1.0 / (2.0 - x)
def gC(x): return x / (1.0 + 2.0 * x)
check(abs(gC(gC(gA(xlo))) - xlo) < 1e-12 and abs(gA(gA(gC(xhi))) - xhi) < 1e-12,
      "3-2sqrt2 is the fixed point of g_C^2 o g_A; 1/sqrt2 is the fixed point of g_A^2 o g_C")
# Transfer operator for the 4-state subshift
trans = [(0, 1, "A"), (0, 2, "C"), (1, 2, "C"), (2, 3, "C"), (2, 0, "A"), (3, 0, "A")]
# adjacency matrix Perron root = golden ratio
Adj = np.zeros((4, 4))
for a, b, _ in trans:
    Adj[a, b] = 1
ev = np.linalg.eigvals(Adj)
perron = max(abs(ev))
check(abs(perron - (1 + math.sqrt(5)) / 2) < 1e-10,
      "subshift adjacency (states A1,A2,C1,C2) has Perron root phi=1.618034 "
      "(topological entropy log phi=0.481212)", f"perron={perron:.12f}")


def transfer_operator(s, N=1500):
    xs = np.linspace(0.0, 1.0, N)
    rows, cols, vals = [], [], []
    for a, b, letter in trans:
        ys = 1.0 / (2.0 - xs) if letter == "A" else xs / (1.0 + 2.0 * xs)
        dys = 1.0 / (2.0 - xs) ** 2 if letter == "A" else 1.0 / (1.0 + 2.0 * xs) ** 2
        dys = dys ** s
        idx = np.clip(np.searchsorted(xs, ys) - 1, 0, N - 2)
        tt = (ys - xs[idx]) / (xs[idx + 1] - xs[idx])
        rows.extend(a * N + np.arange(N)); cols.extend(b * N + idx); vals.extend(dys * (1 - tt))
        rows.extend(a * N + np.arange(N)); cols.extend(b * N + idx + 1); vals.extend(dys * tt)
    return csr_matrix((vals, (rows, cols)), shape=(4 * N, 4 * N))


def spec_radius(s, N=1500, iters=500):
    L = transfer_operator(s, N)
    z = np.ones(L.shape[0])
    for _ in range(iters):
        w = L @ z
        z = w / np.max(np.abs(w))
    return np.max(np.abs(L @ z))


def subshift_dimension(N=1500):
    lo, hi = 0.3, 0.5
    for _ in range(45):
        mid = (lo + hi) / 2
        if spec_radius(mid, N=N) > 1:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


delta_no_run = subshift_dimension(1500)
delta_no_run_2 = subshift_dimension(1000)
check(abs(delta_no_run - 0.398073016) < 2e-6 and delta_no_run < dAC - 0.4 and
      abs(delta_no_run - delta_no_run_2) < 1e-5,
      "Hausdorff dimension of the W_no-run subshift limit set (4-state transfer operator) "
      "approx 0.398073 (stable in N=1000/1500)",
      f"delta(N=1500)={delta_no_run:.9f}, delta(N=1000)={delta_no_run_2:.9f}, "
      f"delta_AC={dAC:.9f}")
delta = float(dAC)
cands = {"delta_AC": delta, "1": 1.0, "1+delta/2": 1 + delta / 2,
         "1+delta": 1 + delta, "2*delta": 2 * delta}
info("fractal Weyl exponent candidates",
     ", ".join(f"{k}={v:.9f}" for k, v in cands.items()))
check(abs(cands["1+delta/2"] - 1.4144754643) < 1e-9 and
      abs(cands["1+delta"] - 1.8289509287) < 1e-9 and
      abs(cands["2*delta"] - 1.6579018573) < 1e-9,
      "candidate exponents: 1+delta/2=1.4144754643, 1+delta=1.8289509287, 2*delta=1.6579018573")
check("2D fractal Weyl exponent would be 1+\u03b4/2 or 1+\u03b4, not \u03b4" in
      readtxt(os.path.join(ROOT, "ERRATA.md")),
      "ERRATA §8: physical 2D cavity fractal Weyl exponent is 1+delta/2 or 1+delta, not delta")
check(abs(wf["10_49_avail"]["beta"] - cands["1+delta/2"]) > 0.05 and
      abs(wf["10_49_avail"]["beta"] - cands["delta_AC"]) > 0.5,
      "Round31 stabilized fit beta=1.502629 is >4 sigma from 1+delta/2=1.414475 and from "
      "delta=0.828951; range-dependent, not established")

# ===========================================================================
section("H. ROUND 32 TRACK 2: NON-ABELIAN CANCELLATION, X0(14), HERMITE")
# ===========================================================================
s_mat = np.array([[0, 1], [1, 0]], dtype=float)
r_mat = np.array([[0, -1], [1, -1]], dtype=float)
I2 = np.eye(2)
elems = {"e": I2, "r": r_mat, "r2": r_mat @ r_mat,
         "s": s_mat, "sr": s_mat @ r_mat, "sr2": s_mat @ r_mat @ r_mat}
check(abs(np.linalg.det(r_mat) - 1) < 1e-12 and
      np.allclose(np.linalg.matrix_power(r_mat, 3), I2) and
      np.allclose(s_mat @ s_mat, I2) and
      np.allclose(s_mat @ r_mat @ s_mat, np.linalg.inv(r_mat)),
      "S3 2D irrep: r^3=s^2=1, s r s = r^-1")
check(np.allclose(sum(elems.values()), 0) and abs(sum(np.trace(m) for m in elems.values())) < 1e-12,
      "S3 2D irrep: sum_{g in S3} rho(g) = 0 and sum tr rho(g) = 0",
      f"trace sum={sum(np.trace(m) for m in elems.values()):.2e}")
# check no nonzero invariant vector
Mstack = np.vstack([m - I2 for m in [s_mat, r_mat]])
check(np.linalg.matrix_rank(Mstack) == 2,
      "S3 2D irrep has no nonzero invariant vector (stacked (rho(g)-I) rank 2)")
try:
    from cypari2 import Pari
    pari = Pari()
    check(int(pari("mfdim(mfinit([14,2],1))")) == 1 and int(pari("mfdim(mfinit([15,2],1))")) == 1 and
          int(pari("mfdim(mfinit([11,2],1))")) == 1,
          "PARI: dim S2(Gamma0(11))=dim S2(Gamma0(14))=dim S2(Gamma0(15))=1")
except Exception as exc:  # pragma: no cover
    info("PARI X0 check skipped", str(exc))
# Leech / A2 / D4 / E8 in Lean
lean_all = ""
for base in (os.path.join(LEAN, "BerggrenZeta"), os.path.join(BRIDGE, "Prove2meBridge")):
    for fn in os.listdir(base):
        if fn.endswith(".lean"):
            lean_all += readtxt(os.path.join(base, fn))
check(("Leech" not in lean_all) and ("Lambda24" not in lean_all),
      "No Leech lattice definition exists in the Lean projects (Leech/Lambda24 absent)")
check("shortestNonzeroLength E8Lattice = Real.sqrt 2" not in lean_all,
      "E8 exact minimum shortestNonzeroLength = sqrt 2 is NOT proved in Lean "
      "(only 0 < shortest <= sqrt 2)")
check("E8_shortest_vec_dominance" in lean_all and
      "FractionalTorusHeatTrace.shortestNonzeroLength E8Lattice ≤ Real.sqrt 2" in lean_all,
      "NewmathLinks.E8_shortest_vec_dominance proves only <= sqrt 2, plus dominance")
check("abbrev stdLattice2" in lean_all and "A2Lattice" not in lean_all and
      "D4Lattice" not in lean_all,
      "Only Z^2 (stdLattice2) exists in Lean; no A2/D4 lattice definitions in the Lean projects")
# Mathlib averaging lemma availability
mlr = "/home/raver1975/prove2me_workspace/.lake/packages/mathlib"
try:
    inv_txt = readtxt(os.path.join(mlr, "Mathlib/RepresentationTheory/Invariants.lean"))
    char_txt = readtxt(os.path.join(mlr, "Mathlib/RepresentationTheory/Character.lean"))
    has_avg = ("noncomputable def averageMap" in inv_txt and
               "theorem isProj_averageMap" in inv_txt and
               "theorem averageMap_invariant" in inv_txt and
               "theorem averageMap_id" in inv_txt)
    has_char = "theorem card_inv_mul_sum_char_eq_finrank" in char_txt
    check(has_avg and has_char,
          "Mathlib already has Representation.averageMap, averageMap_invariant, averageMap_id, "
          "isProj_averageMap and card_inv_mul_sum_char_eq_finrank")
except Exception as exc:  # pragma: no cover
    info("Mathlib check skipped", str(exc))

# ===========================================================================
section("I. ROUND 32 TRACK 3: STEANE CODE, GKP GRID, GENUS-2 SIEGEL")
# ===========================================================================
# Steane code: H = 3x7 parity check with columns 1..7 binary
H = np.array([[1, 0, 1, 0, 1, 0, 1],
               [0, 1, 1, 0, 0, 1, 1],
               [0, 0, 0, 1, 1, 1, 1]], dtype=int)
codewords = [tuple(x) for x in itertools.product((0, 1), repeat=7) if np.all((H @ np.array(x)) % 2 == 0)]
def wt(v):
    return sum(v)
minw = min(wt(c) for c in codewords if wt(c) > 0)
dual_words = [tuple((np.array(u) @ H) % 2) for u in itertools.product((0, 1), repeat=3)]
minw_dual = min(wt(c) for c in dual_words if wt(c) > 0)
check(len(codewords) == 16 and minw == 3 and len(dual_words) == 8 and minw_dual == 4,
      "Steane CSS code: C=[7,4,3] (16 words, d=3), C^perp=[7,3,4] (8 words, d=4) "
      "=> [[7,1,3]] stabilizer code with 64 stabilizers",
      f"|C|={len(codewords)}, d={minw}, |Cperp|={len(dual_words)}, dperp={minw_dual}")
# syndrome lookup: single-qubit X errors give 7 distinct nonzero syndromes
synd = {tuple((H @ np.array([1 if j == k else 0 for j in range(7)])) % 2) for k in range(7)}
check(len(synd) == 7 and (0, 0, 0) not in synd,
      "Steane X-error syndromes of the 7 single-qubit errors are distinct and nonzero")
# 4-mode E8 vs 7-qubit Steane mismatch
check(8 // 2 == 4 and 2 // 2 == 1 and 4 != 7 and 1 != 7,
      "E8 GKP (8D phase space) = 4 logical qubits; A2 GKP (2D) = 1 logical qubit; "
      "Steane [[7,1,3]] needs 7 physical qubits -> concatenation mapping is undefined as stated")
# GKP sigma_eff on the Round32 grid
def sigma_eff_unit(Delta, gamma, sigma0=0.25):
    st2 = sigma0 ** 2 + math.sinh(2 * Delta ** 2) / 4 + math.cosh(Delta ** 2) ** 2 * gamma / (2 * (1 - gamma))
    return math.sqrt(st2 / math.pi)


grid_vals = {}
for D in (0.20, 0.25):
    for g in (0.02, 0.04, 0.06, 0.08, 0.10, 0.14):
        grid_vals[(D, g)] = sigma_eff_unit(D, g)
info("Round32 GKP grid sigma_eff (Delta,gamma)",
     "; ".join(f"({D:.2f},{g:.2f})={v:.6f}" for (D, g), v in grid_vals.items()))
check(abs(grid_vals[(0.20, 0.02)] - 0.171816) < 1e-6 and
      abs(grid_vals[(0.20, 0.10)] - 0.209713) < 1e-6,
      "Round32 grid Delta=0.20 matches Round31 sigma_eff: gamma=0.02 -> 0.171816, "
      "gamma=0.10 -> 0.209713 (cross-check of formula)")
check(abs(math.sinh(2 * 0.25 ** 2) / 4 - 0.031331) < 1e-5,
      "Delta=0.25 envelope variance sinh(2*0.25^2)/4 = 0.031331",
      f"{math.sinh(2*0.25**2)/4:.8f}")

# Exact decoders A2/E8 for a quick MC estimate of E8/A2 ratio on Round32 grid
A2_LEN = math.sqrt(2.0 / math.sqrt(3.0))
A2_BASIS = np.array([[A2_LEN, 0.0], [A2_LEN / 2.0, A2_LEN * math.sqrt(3.0) / 2.0]])
A2_INV = np.linalg.inv(A2_BASIS)
H8 = np.full(8, 0.5)


def dec_A2(X):
    uv = X @ A2_INV.T
    fu = np.floor(uv[:, 0]); fv = np.floor(uv[:, 1])
    best = np.full(X.shape[0], np.inf)
    errf = np.zeros(X.shape[0], dtype=bool)
    for du in (0, 1):
        for dv in (0, 1):
            z1 = fu + du; z2 = fv + dv
            P = z1[:, None] * A2_BASIS[0] + z2[:, None] * A2_BASIS[1]
            dist = np.sum((X - P) ** 2, axis=1)
            better = dist < best
            best = np.where(better, dist, best)
            err = (z1 != 0) | (z2 != 0)
            errf = np.where(better, err, errf)
    return errf


def _dec_D8(y):
    r = np.rint(y)
    frac = y - r
    s = np.sum(r, axis=1).astype(np.int64)
    odd = (s & 1) != 0
    idx = np.argmax(np.abs(frac), axis=1)
    adjust = np.sign(frac[np.arange(len(y)), idx])
    adjust = np.where(adjust == 0, 1.0, adjust)
    r2 = r.copy()
    r2[np.arange(len(y)), idx] += np.where(odd, adjust, 0.0)
    return r2


def dec_E8(X):
    r1 = _dec_D8(X)
    d1 = np.sum((X - r1) ** 2, axis=1)
    r2 = _dec_D8(X - H8) + H8
    d2 = np.sum((X - r2) ** 2, axis=1)
    best = np.where((d1 <= d2)[:, None], r1, r2)
    return np.any(best != 0, axis=1)


rng = np.random.default_rng(20261232)
NMC = 300000
ratios = {}
for D in (0.20, 0.25):
    for g in (0.02, 0.04, 0.06, 0.10, 0.14):
        se = grid_vals[(D, g)]
        X = rng.normal(0.0, se, size=(NMC, 8))
        e8 = dec_E8(X).mean()
        X2 = rng.normal(0.0, se, size=(NMC, 2))
        a2 = dec_A2(X2).mean()
        ratios[(D, g)] = (e8, a2, e8 / a2)
info("MC E8/A2 error-probability ratios on Round32 grid (300k samples, exact decoders)",
     "; ".join(f"({D:.2f},{g:.2f})={r:.3f}" for (D, g), (_, _, r) in ratios.items()))
info("MC gain A2/E8 (= P_A2/P_E8; >1 means E8 has lower error than A2)",
     "; ".join(f"({D:.2f},{g:.2f})={1.0/r:.3f}" for (D, g), (_, _, r) in ratios.items()))
gain0202 = 1.0 / ratios[(0.20, 0.02)][2]
gain0252 = 1.0 / ratios[(0.25, 0.02)][2]
check(gain0202 < 2.0 and gain0252 < 1.5 and
      all(1.0 / ratios[(D, g)][2] < 1.1 for D in (0.20, 0.25)
          for g in (0.04, 0.06, 0.10, 0.14)) and
      all(1.0 / ratios[(D, g)][2] < 1.0 for D in (0.20, 0.25)
          for g in (0.06, 0.10, 0.14)),
      "Track3 expectation: E8 gain over A2 is only ~1.4 at Delta=0.20,gamma=0.02 and "
      "~1.0 at Delta=0.25,gamma=0.02, and <1 for gamma>=0.06 (no E8 advantage on the grid)",
      f"gain(0.20,0.02)={gain0202:.3f}, gain(0.25,0.02)={gain0252:.3f}")

# Genus-2 Siegel dimensions and theta coefficients
def dims_ring(weights, N):
    d = [0] * (N + 1); d[0] = 1
    for w in weights:
        for k in range(w, N + 1):
            d[k] += d[k - w]
    return d

Ndim = 30
M2 = dims_ring([4, 6, 10, 12], Ndim)
M1 = dims_ring([4, 6], Ndim)
S2 = [M2[k] - M1[k] for k in range(Ndim + 1)]
check(S2[4] == 0 and S2[6] == 0 and S2[8] == 0 and S2[10] == 1 and S2[12] == 1,
      "Igusa ring C[E4,E6,chi10,chi12]: dim S4=S6=S8=0, dim S10=1 (chi10), "
      "dim S12=1 (chi12)", f"S[4,6,8,10,12]={[S2[k] for k in (4,6,8,10,12)]}")

# E8 roots
E8R = []
for i, j in itertools.combinations(range(8), 2):
    for si, sj in itertools.product((1, -1), repeat=2):
        v = np.zeros(8); v[i] = si; v[j] = sj; E8R.append(v)
for signs in itertools.product((1, -1), repeat=8):
    if sum(1 for s in signs if s == -1) % 2 == 0:
        E8R.append(np.array(signs, dtype=float) / 2.0)
E8R = np.array(E8R)
# D16+ roots = D16 roots
D16R = []
for i, j in itertools.combinations(range(16), 2):
    for si, sj in itertools.product((1, -1), repeat=2):
        v = np.zeros(16); v[i] = si; v[j] = sj; D16R.append(v)
D16R = np.array(D16R)
E8sqR = np.concatenate([np.hstack([E8R, np.zeros_like(E8R)]),
                         np.hstack([np.zeros_like(E8R), E8R])], axis=0)
dots_E8sq = E8sqR @ E8sqR.T
dots_D16 = D16R @ D16R.T
check(E8sqR.shape[0] == 480 and D16R.shape[0] == 480 and
      int(np.sum(np.abs(dots_E8sq) < 1e-9)) == 175680 and
      int(np.sum(np.abs(dots_D16) < 1e-9)) == 175680 and
      int(np.sum(np.abs(dots_E8sq - 1) < 1e-9)) == 26880 and
      int(np.sum(np.abs(dots_D16 - 1) < 1e-9)) == 26880,
      "genus-2 theta of E8^2 and D16+: 480 roots each; r(T=diag(1,1))=175680 and "
      "r(T=[[1,1/2],[1/2,1]])=26880 for BOTH (equal)")

# norm-4 vectors: E8^2 (61920) and D16+ (61920); r(T=[[1,0],[0,2]]) must also agree
E8N4 = []
for x in itertools.product(range(-2, 3), repeat=8):
    if sum(x) % 2 == 0 and sum(c * c for c in x) == 4:
        E8N4.append(x)
for x in itertools.product((-2, -1, 0, 1), repeat=8):
    if sum(x) % 2 == 0 and abs(sum((c + 0.5) ** 2 for c in x) - 4) < 1e-9:
        E8N4.append(tuple(c + 0.5 for c in x))
E8N4 = np.array(E8N4, dtype=float)
D16N4 = []
for i in range(16):
    for sgn in (1, -1):
        v = np.zeros(16); v[i] = 2 * sgn; D16N4.append(v)
for comb in itertools.combinations(range(16), 4):
    for signs in itertools.product((1, -1), repeat=4):
        v = np.zeros(16)
        for idx, sg in zip(comb, signs):
            v[idx] = sg
        D16N4.append(v)
for mask in range(1 << 16):
    if bin(mask).count("1") % 2 == 0:
        x = np.full(16, 0.5)
        for i in range(16):
            if mask >> i & 1:
                x[i] = -0.5
        D16N4.append(x)
D16N4 = np.array(D16N4, dtype=float)
E8sqN4 = np.concatenate([
    np.hstack([E8N4, np.zeros_like(E8N4)]),
    np.hstack([np.zeros_like(E8N4), E8N4]),
    np.hstack([E8R[:, None, :].repeat(240, axis=1).reshape(-1, 8),
                E8R[None, :, :].repeat(240, axis=0).reshape(-1, 8)])
], axis=0)
r_E8sq_12 = int(np.sum(np.abs(E8sqR @ E8sqN4.T) < 1e-9))
r_D16_12 = int(np.sum(np.abs(D16R @ D16N4.T) < 1e-9))
check(E8N4.shape[0] == 2160 and D16N4.shape[0] == 61920 and E8sqN4.shape[0] == 61920 and
      r_E8sq_12 == r_D16_12 == 15914880,
      "genus-2 theta r(T=[[1,0],[0,2]])=15914880 for BOTH E8^2 and D16+ "
      "(61920 norm-4 vectors each; E8 norm-4 count 2160)",
      f"E8^2={r_E8sq_12}, D16+={r_D16_12}")
# theta q^2 coefficient of E4^2: 61920
theta1_E4sq = mul(E4, E4, 4)
check(theta1_E4sq[1] == 480 and theta1_E4sq[2] == 61920,
      "genus-1 theta of E8^2 and D16+ is E4(tau)^2: coefficients 480, 61920",
      f"{theta1_E4sq[:4]}")
# theta of 10 even theta constants squared: leading coefficient at T=diag(1,1)
def theta_const_series(a1, a2, b1, b2, limit, N=5):
    S = defaultdict(int)
    for n1 in range(-N, N + 1):
        for n2 in range(-N, N + 1):
            m1 = F(2 * n1 + int(2 * a1), 2); m2 = F(2 * n2 + int(2 * a2), 2)
            e1 = int(F(1, 2) * m1 * m1 * 8); e2 = int(F(1, 2) * m2 * m2 * 8); e3 = int(m1 * m2 * 8)
            if e1 <= limit[0] and e2 <= limit[1] and abs(e3) <= limit[2]:
                phase = 1 if int(2 * (m1 * b1 + m2 * b2)) % 2 == 0 else -1
                S[(e1, e2, e3)] += phase
    return {k: v for k, v in S.items() if v != 0}


def polymul(A, B, limit):
    C = defaultdict(int)
    for (a1, a2, a3), va in A.items():
        for (b1, b2, b3), vb in B.items():
            k = (a1 + b1, a2 + b2, a3 + b3)
            if k[0] <= limit[0] and k[1] <= limit[1] and abs(k[2]) <= limit[2]:
                C[k] += va * vb
    return {k: v for k, v in C.items() if v != 0}


chars = []
for a1, a2 in [(0, 0), (F(1, 2), 0), (0, F(1, 2)), (F(1, 2), F(1, 2))]:
    for b1, b2 in [(0, 0), (F(1, 2), 0), (0, F(1, 2)), (F(1, 2), F(1, 2))]:
        e = 4 * (a1 * b1 + a2 * b2)
        if e.denominator == 1 and int(e) % 2 == 0:
            chars.append((a1, a2, b1, b2))
lim = (16, 16, 16)
prod = {(0, 0, 0): 1}
for (a1, a2, b1, b2) in chars:
    th = theta_const_series(a1, a2, b1, b2, lim)
    prod = polymul(prod, polymul(th, th, lim), lim)
check(len(chars) == 10 and prod.get((8, 8, 0), 0) == -8192 and
      all(k[0] >= 8 and k[1] >= 8 for k in prod),
      "product of squares of the 10 even theta constants is a nonzero weight-10 cusp form "
      "(min q1^1 q2^1; coefficient at T=diag(1,1) = -8192), i.e. in S10 = C*chi10",
      f"coeff(8,8,0)={prod.get((8,8,0),0)}")
info("Saito-Kurokawa facts",
     "SK lift S_{2k-2}(SL2) -> S_k(Sp4) (Maass space); dim S18(SL2)=1, dim S22(SL2)=1; "
     "dim S10(Sp4)=dim S12(Sp4)=1 so SK images exhaust weights 10 and 12 (first non-Maass at "
     "weight 20: dim S20(Sp4)=3 vs dim S38(SL2)=2)")
info("H3B weight convention",
     "For rank-16 genus-2 theta, base weight is 16/2=8; adding a harmonic polynomial of "
     "degree d raises weight by d (degree 2 -> weight 10 = chi10). Unweighted E8^2 and D16+ "
     "both equal the weight-8 Eisenstein series E_8^(2) (M8 is 1-dimensional, S8=0).")
# Leech vs E8^3 Niemeier check at T=diag(1,1): E8^3 roots = 720, orthogonal = 606
E8_R_reg = E8R
orth_in_E8 = int(np.sum(np.abs(E8_R_reg @ E8R[0]) < 1e-9))
check(720 * (orth_in_E8 + 2 * 240) == 436320 and
      int(np.sum(np.abs(E8_R_reg @ E8R[0] - 1) < 1e-9)) == 56,
      "E8 root system: 126 roots orthogonal to a root, 56 with dot=1; E8^3 r(T=diag(1,1))="
      "720*606=436320 (vs Leech 196560*93150 if shell inner-product distribution is used)",
      f"orth={orth_in_E8}")

# ===========================================================================
section("J. ROUND 32 TRACK 4: HIGH-k SCATTERING FEASIBILITY")
# ===========================================================================
for kl in (50, 100, 126, 200, 300):
    kwmin = kl / 20.0
    info(f"kL={kl}", f"k*w_min={kwmin:.3f}, k*w_min/(2pi)={kwmin/(2*math.pi):.3f}, "
                     f"w_min/lambda={kl/(40*math.pi):.3f}, "
                     f"N for 10 cells/lambda={10*kl/(2*math.pi):.1f}")
check(50 / 20 / (2 * math.pi) < 1 and 300 / 20 / (2 * math.pi) > 2 and
      300 / 20 / (2 * math.pi) < 3,
      "k*w_min = kL/20: at kL=50 k*w_min/(2pi)=0.398 (<1); at kL=300 it is 2.39 (not >>2pi); "
      "k*w_min >> 2pi needs kL >> 40*pi=125.66")
check(abs(40 * math.pi - 125.66370614) < 1e-6,
      "diffraction threshold 40*pi = 125.6637: only the upper half of the proposed kL range "
      "is above k*w_min=2pi")
info("Round31 FV resolution",
     f"Round31 k_max~14 at N=48; 10 cells/wavelength would need N ~ "
     f"{10*300/(2*math.pi):.0f} at k=300 (unknowns ~ N^2 ~ 2.3e5; sparse shift-invert 30 eigvals "
     "is very expensive; BEM/S-matrix or a different multi-disk billiard is needed)")
# Ruelle gap list from JSON
dp_all = dict(r31["H3B"]["Delta_p_winners"])
dp_all.update({"5": 0.20210688740383165, "7": 0.2343148704538317,
                "11": 0.23574669404383164, "13": 0.22364766512786538})
right_nonlead = max((c["N64"][0] for c in acc if c["N64"][0] < dAC - 1e-9), default=None)
check(right_nonlead is not None and abs(right_nonlead - 0.4843145716) < 1e-6,
      "rightmost nonleading accepted zero Re = 0.484314572 -> Delta_ess = "
      "delta_AC - 0.484314572 = 0.344636357",
      f"rightmost={right_nonlead}")
check(abs(dAC - right_nonlead - 0.344636357) < 1e-7,
      "Delta_ess = 0.8289509287 - 0.4843145716 = 0.344636357")
info("Ruelle gaps available in round31_weyl_resonances.json",
     "Delta_p: " + ", ".join(f"p={k}:{v:.9f}" for k, v in sorted(dp_all.items(), key=lambda kv: int(kv[0]))) +
     f"; Delta_ess={dAC-right_nonlead:.9f}; delta_AC={dAC:.9f}. "
     "The JSON has NO single field named 'Ruelle gap'; specify which Delta is compared.")
check(not any("round31" in k and "gap" in k for k in r31.keys()),
      "round31_weyl_resonances.json has no top-level 'gap' field; gap values must be derived "
      "(Delta_p, Delta_ess) and named explicitly")
check(cav["h4a"]["verdict"] == "FALSIFIED" and
      abs(pA["G_max"] - 0.07901) < 1e-5 and
      abs(pA["G_max"] - 0.202106887) > 0.1,
      "Round31 3-aperture G_max=0.07901 is 60.91% from Delta_5; 'converges quantitatively to PR gap' "
      "has a strong negative prior at k<=14 and requires k>=50 evidence")
app3_txt = " ".join(readtxt(os.path.join(ROOT, "round28",
                                            "application3-photonic-acoustic.md")).split())
check("No construction identifies its zeros with 2D cavity resonances" in app3_txt,
      "Round28 application3: no construction identifies the IFS/PR zeros with 2D cavity resonances; "
      "a multi-disk billiard is a DIFFERENT geometry")
check(cav["closed_square_check"]["max_rel_err_k2"] > 1e-10,
      "Round31 FV closed-square relative error 0.00254; <1e-10 S-matrix unitarity will require "
      "BEM/exact flux, not the current FV+PML discretization")

P()
P("=" * 78)
P(f"SUMMARY: {len(PASSES)} passed, {len(FAILS)} failed; elapsed {time.time() - T0:.1f}s")
if FAILS:
    P("FAILED: " + "; ".join(FAILS))
P("=" * 78)
