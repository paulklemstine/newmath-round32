#!/usr/bin/env python3
"""Round 32 mandatory audit: Track 1 stability, Track 3 GKP/Siegel, Track 4 scattering, Lean."""
import json, math, re, subprocess, sys
from pathlib import Path

ROOT = Path('/home/raver1975/newmath')
EXP = ROOT/'experiments'
L = ROOT/'lean'
checks = []
def check(name, cond, detail=''):
    checks.append((name, bool(cond), detail))
    print(('PASS' if cond else 'FAIL'), '-', name, (': '+str(detail) if detail else ''), flush=True)

# 0. required artifacts
req = [
 'round32/baseline-audit.md','round32/track1-phase-weyl.md','round32/lean-track2.md',
 'round32/track3-gkp-siegel.md','round32/track4-semiclassical.md',
 'experiments/pythagorean_zeta_round32_phase_weyl.py','experiments/output_round32_phase_weyl.txt',
 'experiments/round32_phase_weyl.json','experiments/pythagorean_zeta_round32_gkp_siegel.py',
 'experiments/output_round32_gkp_siegel.txt','experiments/round32_semiclassical_scattering.py',
 'experiments/output_round32_semiclassical_scattering.txt','experiments/round32_semiclassical_poles.json',
 'lean/prove2me-bridge/Prove2meBridge/NonAbelianTraceCancellation.lean',
 'lean/berggren-zeta/BerggrenZeta/QuaternionX014.lean',
 'lean/berggren-zeta/BerggrenZeta/SymplecticHermiteLadder.lean',
]
for f in req:
    check('exists '+f, (ROOT/f).exists())

# 1. Track 1 phase/Weyl
print('\n=== TRACK 1: phase Weyl / cusp-free BGS ===')
d = json.loads((EXP/'round32_phase_weyl.json').read_text())
deltas = d['delta']['adopted']
check('delta_AC = 0.828950928653832', abs(deltas['W_AC']-0.8289509286538317)<1e-12, deltas['W_AC'])
check('delta_AB = 0.719498024836644', abs(deltas['W_AB']-0.719498024836644)<1e-12, deltas['W_AB'])
check('delta_no_run = 0.398073004662983', abs(deltas['W_no_run']-0.398073004662983)<1e-12, deltas['W_no_run'])
expect_counts={'W_AC':50,'W_AB':94,'W_no_run':17}
for w in ['W_AC','W_AB','W_no_run']:
    h=d['H1A'][w]
    check(f'{w}: accepted unique count {expect_counts[w]}', h['n_accepted_unique']==expect_counts[w], h['n_accepted_unique'])
    if 'accepted_roots' in h:
        acc=h['accepted_roots']
        check(f'{w}: all accepted candidate dicts have |s48-s64|<1e-6',
              all(r.get('d48_64',0.0)<1e-6 for r in acc), len(acc))
    else:
        acc=[r for r in d['resonances'][w] if r.get('accepted') and r.get('inside')]
        check(f'{w}: all accepted resonance dicts have |s48-s64|<1e-6',
              all(r.get('d48_64',0.0)<1e-6 for r in acc), len(acc))
    fails=h.get('stability_failures',[])
    if fails:
        check(f'{w}: stability failures all excluded with |s48-s64|>=1e-6',
              all((r.get('d48_64',1e9)>=1e-6 and not r.get('accepted',False)) for r in fails) and len(fails)==h['n_stability_failures'],
              len(fails))
    else:
        check(f'{w}: stability failure count recorded', h['n_stability_failures']==90, h['n_stability_failures'])
    check(f'{w}: Weyl fits dict nonempty', bool(h.get('weyl_fits')))
# H1 BGS gaps for no_run p=5..17
h1b=d['H1B']['W_no_run']
expected_gaps={5:0.126680966,7:0.099447425,11:0.073074301,13:0.082270579,17:0.113342675}
for p,gap in expected_gaps.items():
    rec=h1b[str(p)]
    rows=[r for r in rec.get('refined_rows',[]) if r.get('accepted')]
    check(f'W_no_run BGS p={p} accepted refined rows all stable',
          len(rows)>0 and all(r.get('d48_64',0)<1e-6 for r in rows),
          f"{len(rows)} rows, max d48_64={max(r.get('d48_64',0) for r in rows) if rows else None}")
    got=deltas['W_no_run']-max(r['sigma1_re'] for r in rows)
    check(f'W_no_run BGS p={p} gap ~{gap}', abs(got-gap)<2e-8, got)
check('H1A W_no_run beta 0.825752 reported',
      abs(d['H1A']['W_no_run']['weyl_fits']['0.25']['10_100']['beta']-0.825752)<5e-5,
      d['H1A']['W_no_run']['weyl_fits']['0.25']['10_100']['beta'])
check('H1A W_AB beta 1.742969 reported',
      abs(d['H1A']['W_AB']['weyl_fits']['0.25']['10_100']['beta']-1.742969)<5e-5,
      d['H1A']['W_AB']['weyl_fits']['0.25']['10_100']['beta'])
out1=(EXP/'output_round32_phase_weyl.txt').read_text()
check('Track1 output reports H1A falsified', 'FALSIF' in out1 or 'falsif' in out1)

# 2. Track 3 GKP + Steane / genus-2 Siegel
print('\n=== TRACK 3: GKP+Steane / Siegel ===')
out3=(EXP/'output_round32_gkp_siegel.txt').read_text()
# Parse both MC tables: lines with Delta | gamma | E8/A2 | fields
hard_sec = out3.split('(ii) Hard-decision null control')[1].split('(iii) Soft-syndrome')[0]
soft_sec = out3.split('(iii) Soft-syndrome')[1].split('(iv)')[0]
hard_rows = [l for l in hard_sec.splitlines() if re.match(r'^\s+0\.\d\d \| 0\.\d\d \| (E8|A2) \|', l)]
soft_rows = [l for l in soft_sec.splitlines() if re.match(r'^\s+0\.\d\d \| 0\.\d\d \| (E8|A2) \|', l)]
check('56 hard+soft GKP rows parsed (28+28)', len(hard_rows)==28 and len(soft_rows)==28, (len(hard_rows),len(soft_rows)))
def parse_triples(l):
    return re.findall(r'(\d+)\s+([0-9.]+e[+-]\d+)\s+\[([0-9.]+e[+-]\d+),([0-9.]+e[+-]\d+)\]', l)
ok=True; bad=[]
for l in hard_rows+soft_rows:
    tr=parse_triples(l)
    if len(tr)!=3: ok=False; bad.append(l[:80]); continue
    for ev,ps,lo,hi in tr:
        ev=int(ev); ps=float(ps); lo=float(lo); hi=float(hi)
        if abs(ev/100000.0-ps)>1e-4 or not (lo<=ps+1e-15 and ps<=hi+1e-15):
            ok=False; bad.append((ev,ps,lo,hi))
check('all hard/soft GKP MC probabilities match events/100000 and lie in CIs', ok, str(bad[:2]))
check('H3A output reports constant-LLR control equals hard decoding', 'constant-LLR soft failure equals hard failure exactly in all 28 cells' in out3)
shifts=[float(x) for x in re.findall(r'shift = ([-+]?[0-9.]+)', out3)]
check('H3A all numeric threshold shifts are negative', len(shifts)>=7 and all(x<0 for x in shifts), str(shifts))
check('H3B weight-8 vanishing mismatches = 0', 'mismatches over all 76 matrices: 0' in out3)
check('H3B weight-10 Theta = -80640 chi10', 'Theta_{E8+E8, P}^{(2)} = -80640 * chi10' in out3)
check('H3B weight-12 Niemeier combination = 529920 chi12', '529920 * chi12' in out3 and 'Ratio set over all T with a,c<=2' in out3)
check('H3B chi10/chi12 Hecke p=2,3 values present',
      'T(2) eigenvalue = 240, T(3) eigenvalue = 21960' in out3 and 'T(2) eigenvalue = 2784, T(3) eigenvalue = 107352' in out3)

# 3. Track 4 semiclassical scattering
print('\n=== TRACK 4: scattering ===')
dj=json.loads((EXP/'round32_semiclassical_poles.json').read_text())
check('max kL reached = 300', abs(dj['verdict']['max_kL_reached']-300.0)<1e-12)
check('unitarity pass <1e-10', dj['unitarity_pass_1e-10'] is True and dj['unitarity_max_norm']<1e-10,
      dj['unitarity_max_norm'])
check('all 44 unitarity audits pass', len(dj['unitarity_audit'])==44 and
      all(r.get('pass_1e-10') and r.get('unitarity_norm',1)<1e-10 for r in dj['unitarity_audit']))
check('convergence max relative diff reported 7.719e-5',
      abs(dj['convergence_max_rel_diff']-7.719374814974468e-5)<1e-12,
      dj['convergence_max_rel_diff'])
check('H4A verdict FALSIFIED and no stabilization/convergence',
      dj['verdict']['H4A']=='FALSIFIED' and dj['verdict']['gamma_min_stabilizes'] is False and
      dj['verdict']['converges_to_PR_gap'] is False)
out4=(EXP/'output_round32_semiclassical_scattering.txt').read_text()
check('Track4 output unitarity line present and <1e-10',
      'MAX ||S_norm^H S_norm - I|| over all 44 cases = 2.396e-14  PASS(<1e-10)=True' in out4)
check('Track4 output H4A does not stabilize/converge', 'does NOT stabilize' in out4 and 'does NOT converge' in out4)

# 4. Lean dual build/axiom and forbidden tokens
print('\n=== LEAN DUAL BUILD / AXIOMS ===')
for rel in ['lean/prove2me-bridge/Prove2meBridge/NonAbelianTraceCancellation.lean',
             'lean/berggren-zeta/BerggrenZeta/QuaternionX014.lean',
             'lean/berggren-zeta/BerggrenZeta/SymplecticHermiteLadder.lean']:
    txt=(ROOT/rel).read_text()
    bad=[pat for pat in ['sorry','admit','native_decide']
         if re.search(r'(?<![A-Za-z0-9_])'+pat+r'(?![A-Za-z0-9_])', txt)]
    check(rel+' no forbidden tokens', not bad, str(bad))
for proj in ['berggren-zeta','prove2me-bridge']:
    pdir=L/proj
    r=subprocess.run(['lake','build'], cwd=str(pdir), capture_output=True, text=True, timeout=900)
    last=(r.stdout or '').strip().splitlines()[-1] if (r.stdout or '').strip() else (r.stderr or '')[-200:]
    check(f'{proj} lake build exit0', r.returncode==0, last)
    r=subprocess.run(['lake','env','lean','scripts/check_axioms.lean'], cwd=str(pdir),
                      capture_output=True, text=True, timeout=900)
    out=(r.stdout or '')+'\n'+(r.stderr or '')
    check(f'{proj} check_axioms exit0', r.returncode==0,
          out.strip().splitlines()[-1] if out.strip() else '')
    check(f'{proj} check_axioms no sorryAx/trustCompiler',
          'sorryAx' not in out and 'trustCompiler' not in out)
    check(f'{proj} check_axioms standard axioms', 'propext' in out and 'Quot.sound' in out)

# 5. ~/lean clean
r=subprocess.run(['git','-C','/home/raver1975/lean','status','--short'],
                  capture_output=True, text=True, timeout=60)
check('~/lean git status clean', r.returncode==0 and r.stdout.strip()=='', r.stdout.strip()[:200])

fails=[c for c in checks if not c[1]]
print('\nSUMMARY:', len(checks)-len(fails), 'passed,', len(fails), 'failed')
if fails: print('FAILED:', fails)
sys.exit(0 if not fails else 1)
