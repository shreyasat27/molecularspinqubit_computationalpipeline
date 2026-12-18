"""Write and execute notebooks 01-06 (default 01-03).  Run from the project root with the venv python:

    .venv/bin/python scripts/make_notebooks.py
"""
from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
NB = ROOT / "notebooks"


def md(s):
    return nbf.v4.new_markdown_cell(s.strip())


def code(s):
    return nbf.v4.new_code_cell(s.strip())


SETUP = code("""
import numpy as np, matplotlib.pyplot as plt
from pathlib import Path
from msq import units as u, plotstyle
from msq.params import Parameter, ParameterSet
plotstyle.apply()
ROOT = Path.cwd().parent
FIG = ROOT / 'figures'; FIG.mkdir(exist_ok=True)
RES = ROOT / 'results'; RES.mkdir(exist_ok=True)
""")

# --------------------------------------------------------------------------
nb1 = [md("""
# 01: Units, conventions and the energy scale of diradical 1(c)

Convention: $H = -2J\\,\\mathbf S_1\\cdot\\mathbf S_2$, so $E(S)-E(T) = 2J$. This is the same as Shil's group and Eqs. 1–3 of IJQC 2015.

This notebook checks three things:
1. Every literature J for 1(c), converted to GHz and K.
2. That the Yamaguchi formula reproduces the SI tables from their printed energies.
3. The size of the v1 J/2J error.
"""), SETUP, code("""
from msq import literature as lit
rows = []
for f, b, J, s2t, s2bs, src in lit.J_1C:
    rows.append((f, b, J, u.convert(J,'cm-1','GHz'), u.st_gap(J,'cm-1','GHz'), u.st_gap(J,'cm-1','K')))
print(f"{'functional':10s} {'basis':14s} {'J/cm-1':>7s} {'J/GHz':>8s} {'2J/GHz':>8s} {'2J/K':>6s}")
for r in rows:
    print(f"{r[0]:10s} {r[1]:14s} {r[2]:7.2f} {r[3]:8.1f} {r[4]:8.1f} {r[5]:6.2f}")
"""), md("""
## The v1 J/2J error

The v1 report quotes 84 GHz as the singlet–triplet gap for J = 2.81 cm⁻¹. That figure is J; the gap is 2J.
"""), code("""
J = lit.J_1C_V1_REPORT.value
print(f"J  = {J} cm-1 = {u.convert(J,'cm-1','GHz'):.2f} GHz   <- the number v1 called the gap")
print(f"2J = {u.st_gap(J):.2f} cm-1 = {u.st_gap(J,'cm-1','GHz'):.1f} GHz = {u.st_gap(J,'cm-1','K'):.2f} K   <- the actual gap")
print('source of 2.81:', lit.J_1C_V1_REPORT.source)
"""), md("""
## Yamaguchi check against the printed SI energies

The SI prints energies to 10⁻⁵ Eh. Recomputing each J from those energies shows the resulting quantisation, and one inconsistency in Table S7.
"""), code("""
si = {  # (E_T, E_BS, <S2>_T, <S2>_BS, J printed) for 1(c); IJQC 2015 SI (signs restored)
  'S1 M05':    (-1600.20209, -1600.20208, 2.047, 1.048, 2.20),
  'S3 M06-L':  (-1601.10010, -1601.10007, 2.030, 1.031, 6.59),
  'S4 M06':    (-1600.20565, -1600.20559, 2.039, 1.038, 13.16),
  'S5 M06-2X': (-1600.58770, -1600.58765, 2.038, 1.037, 10.96),
  'S6 M06-HF': (-1600.76793, -1600.76792, 2.036, 1.036, 2.20),
  'S7 B3LYP':  (-1601.25020, -1601.25017, 2.037, 1.036, 6.16),
  'S8 PBE0':   (-1599.33907, -1599.33901, 2.015, 1.013, 13.14),
  'S9 BP86':   (-1601.26324, -1601.26302, 2.015, 1.012, 48.33),
}
print(f"{'table':10s} {'J printed':>9s} {'J from E':>9s} {'floor':>6s}")
for k,(et,ebs,s2t,s2b,Jp) in si.items():
    Jc = u.yamaguchi_J(ebs, et, s2t, s2b)
    fl = u.yamaguchi_rounding_uncertainty(1e-5, s2t, s2b)
    flag = '' if abs(Jc-Jp) < 0.05 else '  <-- mismatch'
    print(f"{k:10s} {Jp:9.2f} {Jc:9.2f} {fl:6.2f}{flag}")
"""), md("""
Table S7 (B3LYP) prints 6.16 cm⁻¹, but its printed energies give 6.58. The J values were probably computed from unrounded energies; this is question 2 for the co-authors.

## Figure 1: literature J(1c) by level of theory
"""), code("""
labels = [f"{f} / {b}" for f,b,*_ in lit.J_1C]
J = np.array([r[2] for r in lit.J_1C])
y = np.arange(len(J))[::-1]
fig, ax = plt.subplots(figsize=(6.4, 4.2))
is_big = np.array(['311' in b for _,b,*_ in lit.J_1C])
ax.errorbar(J[~is_big], y[~is_big], xerr=lit.FLOOR, fmt='o', color=plotstyle.SERIES[0], capsize=3, label='6-31G(d,p) (SI Tables S1–S9)')
ax.errorbar(J[is_big], y[is_big], xerr=lit.FLOOR, fmt='s', color=plotstyle.SERIES[1], capsize=3, label='6-311++G(d,p) (main-text Table 2)')
ax.axvline(lit.J_1C_V1_REPORT.value, color=plotstyle.TEXT2, ls='--', lw=1)
ax.annotate('v1 value 2.81 cm$^{-1}$\\n(primary source not identified)', (lit.J_1C_V1_REPORT.value, 2.5), xytext=(20, 2.0), fontsize=8, color=plotstyle.TEXT2, arrowprops=dict(arrowstyle='-', color=plotstyle.TEXT2, lw=0.8))
ax.set_yticks(y, labels, fontsize=8)
ax.set_xlabel('J (cm$^{-1}$),  H = −2J S$_1$·S$_2$')
ax.set_title('Diradical 1(c): published BS-DFT J (bars: ±2.2 cm$^{-1}$ rounding floor)', fontsize=9, pad=36)
ax.legend(fontsize=8, loc='lower right')
sec = ax.secondary_xaxis('top', functions=(lambda x: u.st_gap(x,'cm-1','GHz'), lambda g: u.J_from_gap(g,'GHz','cm-1')))
sec.set_xlabel('singlet–triplet gap 2J (GHz)', color=plotstyle.TEXT2)
fig.savefig(FIG/'fig1_J_literature_1c.png'); fig.savefig(FIG/'fig1_J_literature_1c.pdf')
plt.show()
""")]

# --------------------------------------------------------------------------
nb2 = [md("""
# 02: Spectrum, selection rules and qubit encoding for 1(c)

**Inputs, each with a source:**
- **J.** Literature, IJQC 2015. Central case: B3LYP/6-31G(d,p), 6.16 ± 2.2 cm⁻¹. Envelope: all 6-31G(d,p) hybrids except BP86.
- **D.** Point-dipole estimate between the two N–O midpoints of the SI geometry, *computed here*, with a factor-of-2 interval for spin delocalisation. The DFT spin–spin ZFS will replace it (notebook 05).
- **g.** No DFT g is available yet, so the free-electron value g_e is used and stated as a condition. Nitroxide g shifts are about 10⁻³ and move X-band lines by about 0.05 %; they do not change any conclusion here.
"""), SETUP, code("""
from msq import literature as lit
from msq.supplement import get_geometry, no_spin_centres
from msq.hamiltonian import TwoSpinModel, dipolar_tensor, zfs_from_tensor
from msq.spectrum import levels_vs_field, transitions, levels, boltzmann, st_mixing_intensity
from msq.encoding import choose_encoding

SI = ROOT/'sources/papers/qua24981-sup-0001-suppinfo.doc'
Ds = {}
for lvl in ['UM06-2X','UM06','UM06-L','UPBEPBE']:
    g = get_geometry(SI, '1(c)', lvl)
    (n1,o1),(n2,o2) = no_spin_centres(g)
    r = (g.coords[n2]+g.coords[o2])/2 - (g.coords[n1]+g.coords[o1])/2
    D, E, R = zfs_from_tensor(dipolar_tensor(r/10)/2)
    Ds[lvl] = (np.linalg.norm(r), D)
    print(f"{lvl:8s} r(NO..NO) = {np.linalg.norm(r):.3f} A   point-dipole D = {D*1e3:7.1f} MHz")
Dc = Ds['UM06-2X'][1]
D_par = Parameter('D', Dc, 'GHz', source='computed: point dipole between N–O midpoints, UM06-2X SI geometry (notebook 02)',
                  kind='computed', lo=2*Dc, hi=Dc/2, note='factor-2 interval for spin delocalisation; replace with DFT ZFS')
J_par = lit.J_1c('B3LYP')
g_par = Parameter('g', u.G_E, '', source='condition: free-electron g (CODATA 2018) until DFT g is computed', kind='condition')
for p in (J_par, D_par, g_par): print(p)
"""), md("""
## Figure 2: energy levels versus field

Panel (a) shows the singlet sitting 2J above the triplet. Panel (b) zooms into the triplet, where the qubit lives.
"""), code("""
Jg = u.convert(J_par.value, 'cm-1', 'GHz')
m = TwoSpinModel(J_ghz=Jg, D_ghz=D_par.value)
B = np.linspace(0, 0.5, 201)
E = levels_vs_field(m, B)
Ec = E - (-Jg/2)          # relative to the zero-field triplet centre
fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.4))
for k in range(4):
    a.plot(B, Ec[:, k], color=plotstyle.SERIES[0] if k < 3 else plotstyle.SERIES[1])
a.set_xlabel('B (T)'); a.set_ylabel('E/h − E$_T$(0)/h (GHz)'); a.set_title('(a) triplet and singlet')
a.annotate(f'singlet, 2J = {2*Jg:.0f} GHz', (0.25, Ec[100,3]), xytext=(0.03, Ec[100,3]*0.75), fontsize=8,
           arrowprops=dict(arrowstyle='-', color=plotstyle.TEXT2))
a.text(0.3, 20, 'triplet (3 levels)', fontsize=8)
for k in range(3):
    b.plot(B, Ec[:, k], color=plotstyle.SERIES[0])
b.set_xlabel('B (T)'); b.set_title(f'(b) triplet, D = {D_par.value*1e3:.0f} MHz (point dipole)')
B0 = 0.34
f_lines = [t for t in transitions(m, (0,0,B0))]
for t in f_lines:
    e0 = np.interp(B0, B, Ec[:, t.i]); e1 = np.interp(B0, B, Ec[:, t.j])
    b.annotate('', (B0, e1), (B0, e0), arrowprops=dict(arrowstyle='<->', color=plotstyle.SERIES[2], lw=1.5))
b.text(B0+0.02, -7, 'X-band (0.34 T)\\nΔM$_S$ = ±1 lines', fontsize=8, color=plotstyle.TEXT2)
fig.tight_layout(); fig.savefig(FIG/'fig2_levels_1c.png'); fig.savefig(FIG/'fig2_levels_1c.pdf'); plt.show()
"""), md("""
## Allowed transitions at X-band (0.34 T)

The singlet↔triplet line, the transition v1 wanted to drive, carries essentially no intensity, because Δg is about 0 and J is much larger than the hyperfine coupling.
"""), code("""
for t in transitions(m, (0,0,0.34), min_rel_intensity=1e-8):
    lv = levels(m, (0,0,0.34))
    print(f"{t.i}->{t.j}  f = {t.freq_ghz:8.4f} GHz  rel. intensity = {t.rel_intensity:.3g}  "
          f"triplet weights {lv[t.i].triplet_weight:.3f}/{lv[t.j].triplet_weight:.3f}")
print('max S<->T intensity (relative to free spin):', st_mixing_intensity(m, (0,0,0.34)))
# With an organic-radical-scale Delta g the S-T line stays negligible; the 0.004 here is a test value only
m_dg = TwoSpinModel(J_ghz=Jg, D_ghz=D_par.value, g1=u.G_E, g2=u.G_E+0.004)
print('with Delta g = 0.004 (test value):', st_mixing_intensity(m_dg, (0,0,0.34)))
"""), md("## Encoding decision over the J envelope"), code("""
env = lit.J_1c_envelope(functionals=['M05','M05-2X','M06-L','M06','M06-2X','M06-HF','B3LYP','PBE0'])
print(env)
for Jv in env.samples(5):
    for Dv in (D_par.interval[0], D_par.value, D_par.interval[1]):
        enc = choose_encoding(TwoSpinModel(J_ghz=u.convert(Jv,'cm-1','GHz'), D_ghz=Dv), (0,0,0.34))
        print(f"J = {Jv:6.2f} cm-1  D = {Dv*1e3:7.1f} MHz  ->  {enc.name:9s} C/Xd = {enc.ratio:8.3g}  {enc.warnings}")
print()
print(enc.rationale)
"""), md("""
C/Xd comes out infinite here only because g₁ = g₂ = g_e and no nuclei are in the model yet, so Xd = 0. The conclusion does not hinge on that. Over the whole envelope except its J ≈ 0 corner, C ≥ |2J| ≥ 230 GHz. Even a distinguishing scale of 1 GHz, far above any organic-radical Δg Zeeman term at X-band, would leave C/Xd ≥ 200. The DFT g and hyperfine values (notebook 05) will replace this bound.
"""), md("""
## Figure 3: thermal populations

Initialisation means polarising the triplet at low temperature.
- The singlet is thermally excluded only when kT is well below 2J (about 18 K here).
- The qubit pair (two sublevels split by about 9.5 GHz) is polarised only below about 1 K.
"""), code("""
T = np.logspace(-1.3, 2.5, 300)
w = np.linalg.eigvalsh(m.H((0,0,0.34)))
lv = levels(m, (0,0,0.34))
iS = int(np.argmax([l.triplet_weight < 0.5 for l in lv]))
q = transitions(m, (0,0,0.34))[0]
pT = []; pol = []
for t in T:
    p = boltzmann(w, t)
    pT.append(1 - p[iS]); pol.append((p[q.i]-p[q.j])/(p[q.i]+p[q.j]))
fig, ax = plt.subplots(figsize=(5.2, 3.4))
ax.semilogx(T, pT, label='triplet population (vs singlet)')
ax.semilogx(T, pol, label=f'qubit-pair polarisation ({q.freq_ghz:.2f} GHz line)')
ax.axvline(298, color=plotstyle.TEXT2, lw=1, ls=':'); ax.text(180, 0.5, '298 K\\n(v1)', fontsize=8, color=plotstyle.TEXT2, ha='right')
ax.set_xlabel('T (K)'); ax.set_ylabel('population / polarisation'); ax.set_ylim(0, 1.02)
ax.set_title(f'1(c), J = {J_par.value} cm$^{{-1}}$ (B3LYP), B = 0.34 T', fontsize=9)
ax.legend(fontsize=8, loc='center left')
fig.savefig(FIG/'fig3_populations_1c.png'); fig.savefig(FIG/'fig3_populations_1c.pdf'); plt.show()
print('T for 90% qubit-pair polarisation:', T[np.argmin(np.abs(np.array(pol)-0.9))].round(3), 'K')
""")]

# --------------------------------------------------------------------------
nb3 = [md("""
# 03: Driven dynamics and DiVincenzo scorecard for 1(c)

T₂ and T₁ are not known yet; they come from the PyCCE and T₁ steps. So the dynamics here are a **scan over T₂** and are labelled as such. The scorecard reports criteria 3 and 4 as **uncertain** rather than filling in a proxy.

The operating condition B1 is chosen so that a free S = 1/2 has a 16 ns π pulse, a common X-band setting.
"""), SETUP, code("""
from msq import literature as lit, scorecard
from msq.hamiltonian import TwoSpinModel
from msq.spectrum import transitions
from msq.dynamics import rabi, pi_pulse
Jg = u.convert(lit.J_1c('B3LYP').value, 'cm-1', 'GHz')
from msq.supplement import get_geometry, no_spin_centres
from msq.hamiltonian import dipolar_tensor, zfs_from_tensor
g = get_geometry(ROOT/'sources/papers/qua24981-sup-0001-suppinfo.doc', '1(c)', 'UM06-2X')
(n1,o1),(n2,o2) = no_spin_centres(g)
Dc = zfs_from_tensor(dipolar_tensor(((g.coords[n2]+g.coords[o2])/2 - (g.coords[n1]+g.coords[o1])/2)/10)/2)[0]
print(f'point-dipole D (as in notebook 02) = {Dc*1e3:.1f} MHz')
B1 = 0.5 / 16.0 / (u.G_E*u.MU_B/(2*u.H_PLANCK)*1e-9)    # T: 16 ns pi pulse for a free S=1/2
print(f'B1 = {B1*1e3:.3f} mT')
m = TwoSpinModel(J_ghz=Jg, D_ghz=Dc)
q = transitions(m, (0,0,0.34))[0]
f_free = u.G_E*u.MU_B/(2*u.H_PLANCK)*1e-9 * B1
print(f'qubit line {q.freq_ghz:.3f} GHz; Rabi {q.rabi_ghz(B1)*1e3:.2f} MHz vs free spin {f_free*1e3:.2f} MHz (ratio {q.rabi_ghz(B1)/f_free:.3f} = sqrt(2))')
"""), md("## Figure 4: Rabi oscillation on the triplet line (T₂ scan, not a prediction)"), code("""
t = np.linspace(0, 400, 801)
fig, ax = plt.subplots(figsize=(5.6, 3.2))
for T2, c in zip((50, 200, 1000), plotstyle.SERIES):
    ax.plot(t, rabi(q.rabi_ghz(B1), t, T1_ns=None, T2_ns=T2), color=c, label=f'T$_2$ = {T2/1000:g} µs (scan)')
ax.set_xlabel('pulse length (ns)'); ax.set_ylabel('upper-level population')
ax.set_title(f'1(c) triplet ΔM$_S$=±1 line, {q.freq_ghz:.2f} GHz, B$_1$ = {B1*1e3:.2f} mT', fontsize=9)
ax.legend(fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=3)
fig.savefig(FIG/'fig4_rabi_scan_1c.png'); fig.savefig(FIG/'fig4_rabi_scan_1c.pdf'); plt.show()
"""), md("## Figure 5: π-pulse fidelity versus T₂"), code("""
T2s = np.logspace(1, 6, 40)
F = [pi_pulse(q.rabi_ghz(B1), T2_ns=x)['F_avg'] for x in T2s]
fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.semilogx(T2s/1000, 1-np.array(F))
ax.set_yscale('log'); ax.set_xlabel('T$_2$ (µs)'); ax.set_ylabel('1 − F$_{avg}$ (π pulse)')
ax.axhline(1e-3, color=plotstyle.TEXT2, lw=1, ls=':'); ax.text(T2s[0]/1000*1.2, 1.2e-3, 'F = 0.999', fontsize=8, color=plotstyle.TEXT2)
ax.set_title(f't$_\\\\pi$ = {0.5/q.rabi_ghz(B1):.1f} ns; dephasing-limited (T$_1$ ≫ T$_2$)', fontsize=9)
fig.savefig(FIG/'fig5_pi_fidelity_vs_T2.png'); fig.savefig(FIG/'fig5_pi_fidelity_vs_T2.pdf'); plt.show()
T2_needed = T2s[np.argmax(1-np.array(F) < 1e-3)]
print(f'T2 needed for F >= 0.999: {T2_needed/1000:.2f} us')
"""), md("## Scorecard (criteria 3 and 4 stay *uncertain* until T₂ is computed)"), code("""
ps = ParameterSet('diradical 1(c)')
ps.add(lit.J_1c_envelope(functionals=['M05','M05-2X','M06-L','M06','M06-2X','M06-HF','B3LYP','PBE0']))
for n in ('g1','g2'):
    ps.add(Parameter(n, u.G_E, '', 'condition: free-electron g until DFT g', kind='condition'))
ps.add(Parameter('D', Dc, 'GHz', 'computed: point dipole, UM06-2X SI geometry (nb 02)', kind='computed', lo=2*Dc, hi=Dc/2))
ps.add(Parameter('E', 0.0, 'GHz', 'computed: point dipole gives E=0; delocalisation can give E <= |D|/3', kind='computed', hi=abs(Dc)/3))
ps.add(Parameter('B', 0.34, 'T', 'condition: X-band', kind='condition'))
ps.add(Parameter('T', 4.0, 'K', 'condition: liquid-helium pulsed EPR', kind='condition'))
ps.add(Parameter('B1', B1, 'T', 'condition: 16 ns free-spin pi pulse', kind='condition'))
th = [('f_min', 1.0, 'v1 report window 1–100 GHz (kept for continuity)'), ('f_max', 100.0, 'v1 report window'),
      ('isolation_factor', 10.0, 'line separation >= 10x Rabi frequency to limit leakage (heuristic)'),
      ('polarisation_min', 0.5, 'majority thermal polarisation (heuristic)'),
      ('coherence_ratio_min', 1e4, 'DiVincenzo 2000: decoherence/gate time ~1e4–1e5 for fault tolerance'),
      ('fidelity_min', 0.999, 'single-qubit gate target (heuristic)')]
for n, v, s in th:
    ps.add(Parameter(n, v, '', s, kind='threshold'))
print(ps.table()); print()
res = scorecard.evaluate(ps)
tbl = scorecard.markdown_table(res)
print(tbl)
for v in res['verdicts']:
    print(v.number, v.criterion, '->', '; '.join(v.notes))
(RES/'scorecard_1c_literatureJ.md').write_text('# Scorecard, diradical 1(c), literature J (no T2 yet)\\n\\n' + tbl + '\\n\\n## Parameters\\n\\n```\\n' + ps.table() + '\\n```\\n')
""")]

# --------------------------------------------------------------------------
nb4 = [md("""
# 04: Validation of broken-symmetry J for 1(c)

This notebook reads the results of `scripts/run_bs_1c.py` from `results/bs_dft/*.json` and compares them with IJQC 2015.

- **Our setup.** PySCF UKS with Cartesian 6-31G(d,p), the same choice as Gaussian 09. B3LYP is the VWN(III) variant (`B3LYPG`). Density fitting uses def2-universal-JKFIT. Geometries are the SI geometries, not re-optimised.
- **Like-for-like check.** M06 at the UM06 geometry against SI Table S4 (13.16 cm⁻¹), the same functional, basis and geometry.
"""), SETUP, code("""
import json
from msq import literature as lit
rows = []
for f in sorted((ROOT/'results/bs_dft').glob('*.json')):
    d = json.loads(f.read_text())
    geo = d['job'].split('_')[1]; xc = d['xc']
    try:
        ref = lit.J_1c(xc).value; ref_src = 'SI ' + [r[5] for r in lit.J_1C if r[0]==xc and r[1]=='6-31G(d,p)'][0].split('SI ')[-1]
    except KeyError:
        ref, ref_src = float('nan'), ''
    fl = u.yamaguchi_rounding_uncertainty(1e-5, d['hs']['s2'], d['bs']['s2'])
    rows.append(dict(geometry=geo, xc=xc, J=d['J_cm'], E_T=d['hs']['energy'], gap_GHz=d['gap_2J_ghz'], s2_hs=d['hs']['s2'], s2_bs=d['bs']['s2'],
                     spins_bs=d['bs']['site_spins'], ref=ref, ref_src=ref_src, floor=fl,
                     conv=d['hs']['converged'] and d['bs']['converged'], minutes=d['wall_seconds']/60, notes=d['notes']))
print(f"{'geometry':9s} {'xc':6s} {'J this work':>11s} {'J IJQC SI':>9s} {'diff':>6s} {'<S2>HS':>7s} {'<S2>BS':>7s}  conv  min")
for r in rows:
    print(f"{r['geometry']:9s} {r['xc']:6s} {r['J']:11.2f} {r['ref']:9.2f} {r['J']-r['ref']:6.2f} {r['s2_hs']:7.3f} {r['s2_bs']:7.3f}  {r['conv']!s:5s} {r['minutes']:.0f}")
    print('           BS site spins (Mulliken, N+O of each nitroxide):', {k: round(v,3) for k,v in r['spins_bs'].items()})
"""), md("""
## Validation table

The table goes to `results/validation_J_1c.md`. "Within floor" means |ΔJ| ≤ 2.2 cm⁻¹, the rounding floor of the published values.
"""), code("""
SI_ET = {'B3LYP': -1601.25020, 'PBE0': -1599.33907, 'M06': -1600.20565}   # 1(c) triplet energies, SI Tables S7, S8, S4
lines = ['| Geometry (SI) | Functional | J this work (cm⁻¹) | J IJQC 2015 (cm⁻¹) | Source | ΔJ | Within 2.2 cm⁻¹ floor | E_T − E_T(SI) (mEh) | Like-for-like? | ⟨S²⟩ HS / BS |',
         '|---|---|---|---|---|---|---|---|---|---|']
for r in rows:
    within = 'yes' if abs(r['J']-r['ref']) <= lit.FLOOR else 'no'
    dE = 1000*(r['E_T'] - SI_ET[r['xc']])
    lff = 'yes' if abs(dE) < 1.0 else 'no (geometry/setup differs)'
    lines.append(f"| {r['geometry']} | {r['xc']} | {r['J']:.2f} | {r['ref']:.2f} | {r['ref_src']} | {r['J']-r['ref']:+.2f} | {within} | {dE:+.1f} | {lff} | {r['s2_hs']:.3f} / {r['s2_bs']:.3f} |")
lines.append(''); lines.append('v1 report value 2.81 cm⁻¹: primary source not identified (excluded from the comparison).')
tbl = '\\n'.join(lines); print(tbl)
(RES/'validation_J_1c.md').write_text('# Validation: broken-symmetry J of diradical 1(c)\\n\\n' + tbl + '\\n')
"""), md("""
## Reading the table

- **Like-for-like: M06 at the UM06 geometry.** Same functional, basis and geometry as SI Table S4. The triplet energy agrees to 0.1 mEh, and J agrees to −0.24 cm⁻¹, inside the rounding floor. This validates the PySCF broken-symmetry workflow against the published Gaussian 09 numbers.
- **B3LYP.** The SI triplet energy is 3–4 mEh *below* ours at both supplied geometries. That fits a B3LYP-optimised geometry, which the SI does not include. J moves from 4.9 to 9.5 cm⁻¹ between the two SI geometries, so the 6.16 cm⁻¹ of Table S7 cannot be reproduced without that geometry.
- **PBE0.** The SI energy is about 100 mEh *above* ours, far too much for a geometry change. The SI ⟨S²⟩ (2.015 / 1.013) is also lower than PBE0 gives here (2.049–2.060) and looks like a pure GGA. Table S8 may not be PBE0/6-31G(d,p) as labelled; this is a question for the authors.
- **Geometry sensitivity.** With the functional fixed, J changes by 4.6 (B3LYP) and 7.7 cm⁻¹ (PBE0) between the UM06 and UPBEPBE geometries. That is larger than the rounding floor and comparable to the spread between functionals. Any J for 1(c) must therefore quote its geometry, and the scorecard envelope should include it.
- **v1 value.** 2.81 cm⁻¹ lies inside the computed range (2.2–12.9 cm⁻¹) but matches no single published or computed entry.
"""), md("## Figure 6: computed vs published J"), code("""
fig, ax = plt.subplots(figsize=(4.6, 4.2))
mk = {'UM06': 'o', 'UPBEPBE': 's'}
for r in rows:
    c = plotstyle.SERIES[['M06','B3LYP','PBE0'].index(r['xc'])] if r['xc'] in ('M06','B3LYP','PBE0') else plotstyle.TEXT2
    ax.errorbar(r['ref'], r['J'], xerr=lit.FLOOR, fmt=mk.get(r['geometry'],'^'), color=c, capsize=3,
                label=f"{r['xc']} @ {r['geometry']}")
lim = [0, max([r['J'] for r in rows] + [r['ref'] for r in rows]) * 1.25]
ax.plot(lim, lim, color=plotstyle.TEXT2, lw=1, ls='--'); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel('J, IJQC 2015 SI (cm$^{-1}$)'); ax.set_ylabel('J, this work (cm$^{-1}$)')
ax.set_title('1(c): broken-symmetry J, PySCF vs Gaussian 09', fontsize=9)
ax.legend(fontsize=8, loc='upper left')
fig.savefig(FIG/'fig6_validation_J_1c.png'); fig.savefig(FIG/'fig6_validation_J_1c.pdf'); plt.show()
""")]

# --------------------------------------------------------------------------
nb5 = [md("""
# 05: T₂ from the nuclear-spin bath (CCE), with the TEMPO benchmark first, then 1(c)

**Method.** Hahn-echo coherence from the cluster-correlation expansion (PyCCE 1.1.1, CCE-2). Solvent protons are placed at random at the measured proton concentration of 1:1 water:glycerol, 111.4 M (Jahn 2022). There is no MD, so the result depends on how close the solvent may approach the radical; that exclusion radius is scanned.

**Benchmark.** d18-TEMPO at 20 K and Q band, measured T_M = 4.23 µs (Canarie 2020), and the law T_M = 93 µs·([¹H]/M)^−0.65 (Jahn 2022).

**1(c).**
- The triplet qubit line is m = −1 ↔ 0 at X band.
- Hyperfine of the molecule's protons comes from DFT: Fermi contact plus distributed point dipoles; solvent hyperfine is from point dipoles.
- The hyperfine is applied in the secular approximation, so the result is the decoherence envelope without ESEEM.
- ¹⁴N is excluded from the bath; it gives coherent ESEEM, discussed below.
"""), SETUP, code("""
import json
from msq import literature as lit
B = lit.BENCHMARKS
r1 = json.loads((RES/'cce/tempo_benchmark.json').read_text())
r2 = json.loads((RES/'cce/tempo_benchmark_part2.json').read_text())
print('d18-TEMPO model, natural-abundance solvent (111.4 M 1H):')
for r in r1[:5] + r2[:3]:
    print(f"  r_min={r['r_min']:.1f} A  r_bath={r['r_max']:.0f} A  r_dip={r['r_dipole']:.1f} A  CCE-{r['order']}  "
          f"N={r['n_protons']:5d}  " + (f"T2={r['T2_us']:.2f} us  n={r['stretch']:.2f}" if r['T2_us'] else
          "no fit: CCE-3 diverges for one random bath (see results/cce/tempo_order3_check.json)"))
print(f"  experiment: {B['d18TEMPO_TM'].value} us (x = 2.81), TEMPO {B['TEMPO_TM'].value} us; {B['d18TEMPO_TM'].source}")
"""), md("## Figure 7: T_M versus solvent proton concentration (benchmark)"), code("""
c = np.logspace(0, np.log10(150), 50)
law = B['d18TEMPO_TM_1M'].value * c ** -B['d18TEMPO_TM_p'].value
(a_lo, a_hi), (p_lo, p_hi) = B['d18TEMPO_TM_1M'].interval, B['d18TEMPO_TM_p'].interval
lo = a_lo * c ** -p_hi; hi = a_hi * c ** -p_lo
fig, ax = plt.subplots(figsize=(5.0, 3.6))
ax.fill_between(c, lo, hi, color=plotstyle.SERIES[0], alpha=0.15, lw=0)
ax.plot(c, law, color=plotstyle.SERIES[0], label='experiment, Jahn 2022 fit')
ax.plot([111.4], [B['d18TEMPO_TM'].value], 'o', color=plotstyle.SERIES[0], mfc='white', label='experiment, Canarie 2020')
base = [r for r in r1 if r['r_min'] == 4.0 and r['r_max'] == 20 and r['r_dipole'] == 6]
pts_H = [(r['c_M'], r['T2_us']) for r in (base[:1] + [r for r in r1 if r['c_M'] < 111])]
pts_D = [(r['c_M'], r['T2_us']) for r in base[:1]] + [(r['c_M'], r['T2_us']) for r in r2 if r.get('c_D_M', 0) > 0]
ax.plot(*zip(*sorted(pts_D)), 's-', color=plotstyle.SERIES[1], label='CCE, ¹H replaced by ²H')
ax.plot(*zip(*sorted(pts_H)), '^--', color=plotstyle.SERIES[2], label='CCE, ¹H removed')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('[¹H] in 1:1 water:glycerol (M)'); ax.set_ylabel('T$_M$ (µs)')
ax.set_title('d18-TEMPO, 20 K, Q band: CCE vs experiment', fontsize=9)
ax.legend(fontsize=7.5, loc='upper right')
fig.savefig(FIG/'fig7_tempo_cce_benchmark.png'); fig.savefig(FIG/'fig7_tempo_cce_benchmark.pdf'); plt.show()
sel = sorted(pts_D)
p_fit = -np.polyfit(np.log([x for x, _ in sel]), np.log([y for _, y in sel]), 1)[0]
print(f'CCE power-law exponent (2H replacement): p = {p_fit:.2f}; experiment 0.65 +- 0.05')
"""), md("## 1(c): T₂ from CCE"), code("""
r3 = json.loads((RES/'cce/cce_1c.json').read_text())
lab = {'none': 'molecule ¹H only (no solvent nuclei)', 'D': 'perdeuterated solvent', 'H': 'protonated solvent'}
for r in r3:
    print(f"{lab[r['solvent']]:38s} r_excl={r['r_excl']:.1f} A r_dip={r['r_dipole']:.0f} A  orient={r['n_orient']} seeds={r['n_seeds']}  "
          f"T2={r['T2_us']:.2f} us  n={r['stretch']:.2f}")
"""), md("## Figure 8: Hahn-echo decay of the 1(c) triplet qubit"), code("""
fig, ax = plt.subplots(figsize=(5.2, 3.4))
picks = [(r, c) for r, c in zip([x for x in r3 if (x['solvent'], x['r_excl'], x['r_dipole']) in
         (('H', 2.5, 6.0), ('D', 2.5, 6.0), ('none', 2.5, 6.0))], plotstyle.SERIES)]
for r, c in picks:
    ax.plot(r['t_us'], r['L'], color=c, label=f"{lab[r['solvent']]}: T$_2$ = {r['T2_us']:.1f} µs")
ax.set_xlabel('2τ (µs)'); ax.set_ylabel('echo |L(2τ)|'); ax.set_ylim(0, 1.05)
ax.set_title('1(c), m$_S$ = −1 ↔ 0, 0.34 T: CCE-2, secular hyperfine', fontsize=9)
ax.legend(fontsize=7.5, loc='upper right')
fig.savefig(FIG/'fig8_echo_1c.png'); fig.savefig(FIG/'fig8_echo_1c.pdf'); plt.show()
""")]

nb5 += [md("""
## Scorecard for 1(c) with the computed T₂

- **T₂.** CCE value for the protonated water:glycerol glass. The interval spans the exclusion-radius (2.0–3.0 Å) and cutoff checks.
- **T₁.** Not supplied: there is no first-principles value; see the limitations.
- **A_max.** 14N Fermi contact plus the point-dipole tensor from DFT. It is a lower bound, because the on-site ¹⁴N anisotropy is missing.
- **Everything else.** As in notebook 03.
"""), code(nb3[2].source), code(nb3[-1].source.replace(
    "print(ps.table()); print()",
    "H = [r for r in r3 if r['solvent'] == 'H']\n"
    "T2c = [r for r in H if r['r_excl'] == 2.5 and r['r_dipole'] == 6.0][0]['T2_us']\n"
    "ps.add(Parameter('T2', T2c*1e3, 'ns', 'computed: CCE-2 (PyCCE), 1(c) 1H with DFT hyperfine + random 1:1 water:glycerol 1H glass, secular, X band (nb 05)', kind='computed', lo=min(r['T2_us'] for r in H)*1e3, hi=max(r['T2_us'] for r in H)*1e3))\n"
    "hfj = json.loads((RES/'hyperfine_1c.json').read_text())\n"
    "Amax = max(r['A_max_abs'] for r in hfj['nuclei'])\n"
    "ps.add(Parameter('A_max', Amax, 'MHz', 'computed: UB3LYP/6-31G(d,p) triplet, Fermi contact + distributed point dipole (lower bound: on-site 14N anisotropy missing)', kind='computed'))\n"
    "print(ps.table()); print()").replace(
    "(RES/'scorecard_1c_literatureJ.md').write_text('# Scorecard, diradical 1(c), literature J (no T2 yet)",
    "(RES/'scorecard_1c_computedT2.md').write_text('# Scorecard, diradical 1(c), literature J envelope + CCE T2"))]


# --------------------------------------------------------------------------
nb6 = [md("""
# 06: Scope, accuracy and the screening driver

What this notebook shows:
1. **Method accuracy** from our own benchmarks (`msq.accuracy`). These intervals are applied to every computed value in a scorecard.
2. **g and hyperfine of TEMPO** against experiment (`scripts/gtensor.py tempo`).
3. **D of the biverdazyl** against experiment, at three ring twists (`scripts/zfs_benchmark.py`), Fig. 9.
4. **The driver** (`scripts/screen.py`): scope checks for three kinds of molecule, then the TEMPO and 1(c) reports.
"""), SETUP, code("""
from msq import accuracy
from IPython.display import Markdown
Markdown(accuracy.table())
"""), md("## g and ¹⁴N hyperfine of TEMPO"), code("""
import json
d = json.loads((RES/'gtensor/tempo.json').read_text())
gexp = d['meta']['g_exp']; Aexp = d['meta']['A_exp_N']
print('experiment (Gurgenidze et al., JPCL 2025):', gexp)
for r in d['runs']:
    dg = [1e3*(a-b) for a, b in zip(r['principal'], gexp)]
    print(f"{r['mode']:7s} g = {np.round(r['principal'],5)}   error (ppt) = {np.round(dg,2)}")
A = sorted(d['runs'][0]['A_N'][0]['principal'])
print(f"14N A (MHz): computed {np.round(A,1)}  vs experiment {Aexp}")
"""), md("""
Koseki effective charges reproduce every component within 0.5 ppt. The spin–orbit mean field overshoots; the package's bare-charge SSO+SOO option is far off and is not used. The hyperfine is about 14 % low (no core-polarisation functions in 6-31G(d,p)), so the pipeline treats it as a lower bound.
"""), md("## D of the biverdazyl: distributed vs single point dipole"), code("""
from msq import plotstyle as ps
z = json.loads((RES/'zfs/zfs_benchmark.json').read_text())
tw = [r['twist'] for r in z['biverdazyl']]
dist = [abs(r['distributed']['D_cm']) for r in z['biverdazyl']]
point = [abs(r['point']['D_cm']) for r in z['biverdazyl']]
Dexp = z['experiment']['D_cm']
fig, ax = plt.subplots(figsize=(4.6, 3.2))
ax.axhline(Dexp, color=ps.TEXT2, lw=1, ls='--')
ax.text(61, Dexp, ' measured\\n (frozen CHCl$_3$)', va='center', fontsize=8, color=ps.TEXT2)
ax.plot(tw, dist, 'o-', label='distributed dipoles (DFT spin density)')
ax.plot(tw, point, 's-', label='single point dipole')
ax.set_xlabel('inter-ring twist (degrees)'); ax.set_ylabel('|D| (cm$^{-1}$)')
ax.set_xticks(tw); ax.set_ylim(0.025, 0.055); ax.set_xlim(-5, 80)
ax.legend(loc='lower left', fontsize=8)
fig.savefig(FIG/'fig9_D_biverdazyl.png'); fig.savefig(FIG/'fig9_D_biverdazyl.pdf'); plt.show()
for r in z['biverdazyl']:
    print(f"twist {r['twist']:2d}: |D| distributed {abs(r['distributed']['D_cm']):.4f}, point {abs(r['point']['D_cm']):.4f}, "
          f"E {r['distributed']['E_cm']:.4f} cm-1")
print('experiment', Dexp, 'E', z['experiment']['E_cm'], '-', z['experiment']['source'])
c = z['one_c']
print(f"1(c): D distributed {c['distributed']['D_ghz']:.3f} GHz, single N-O dipole {c['point_NO']['D_ghz']:.3f} GHz")
"""), md("""
The single point dipole cannot see the rotation of the spin density, so it gives the same |D| at every twist. The distributed model falls with twist and brackets the solution value, where the molecule is probably twisted (Brook 1996). For 1(c) the two models agree, because each nitroxide spin is compact compared with the 5.2 Å separation.

## Scope checks

The driver first classifies a molecule and lists, for each observable, whether it is computed, approximated or out of reach, and what would do better. A transition-metal example is included with an idealised skeleton (no calculation is run on it; it only shows the scope check).
"""), code("""
from msq.applicability import Profile, report
from msq.pipeline import MoleculeSpec
tempo = MoleculeSpec.from_xyz('TEMPO', RES/'gtensor/tempo_opt_B3LYP.xyz', 2)
print(report(Profile(tempo.symbols, tempo.xyz, 2), 'TEMPO'))
print()
cu = Profile(['Cu', 'N', 'N', 'N', 'N'], np.array([[0,0,0],[2,0,0],[-2,0,0],[0,2,0],[0,-2,0]], float), 2)
print(report(cu, 'Cu(II) with four N donors (idealised skeleton, scope check only)'))
"""), md("""
## Coherent ¹⁴N modulation (ESEEM)

Not part of T₂: the nitrogen nuclei modulate the echo instead of decaying it. Full hyperfine tensors plus DFT quadrupole tensors, no secular approximation. For the 1(c) triplet qubit one level is m_S = 0, where the nitrogens feel no hyperfine field, so the modulation is nearly complete. TEMPO (S = ½) is shown for comparison.
"""), code("""
for name in ('tempo_Qband', '1c_UM06'):
    e = json.loads((RES/'screen'/name/'eseem.json').read_text())
    for r in e['runs']:
        print(f"{name:12s} {r['band']} band: depth per orientation {np.round(r['depth'], 3)}")
"""), md("## Reports from the driver"), code("""
for name in ('tempo_Qband', '1c_UM06'):
    txt = (RES/'screen'/name/'report.md').read_text()
    sc = txt[txt.index('## Scorecard'):txt.index('## Method accuracy')]
    print(f'===== {name} =====')
    print(sc)
"""), md("""
## Planning sheet for the experimentalist

The last section of every report: fields and widths per band, spin state, T₂ for each deuteration variant with regime-specific error bars, the largest usable spin concentration, and what to measure for everything the pipeline cannot compute. Shown here for 1(c).
"""), code("""
from IPython.display import Markdown
txt = (RES/'screen'/'1c_UM06'/'report.md').read_text()
Markdown(txt[txt.index('## Before you go to the spectrometer'):])
"""), md("""
## T₂ prediction test against three published series

`scripts/ranking_test.py` runs the pipeline under the conditions of Canarie 2020, Jahn 2022 (fitted law) and Bahrenberg 2021 (PROXYL from SMILES). The error bars in the T₂ rows of the accuracy table come from this test.
"""), code("""
from IPython.display import Image
display(Markdown((RES/'ranking'/'ranking.md').read_text()))
Image(filename=str(RES.parent/'figures'/'fig10_t2_prediction.png'), width=420)
""")]


def build(name, cells):
    nb = nbf.v4.new_notebook()
    nb.cells = cells
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3 (msq venv)", "language": "python"}
    NotebookClient(nb, timeout=600, kernel_name="python3", resources={"metadata": {"path": str(NB)}}).execute()
    nbf.write(nb, NB / name)
    print("wrote", name)


if __name__ == "__main__":
    NB.mkdir(exist_ok=True)
    import sys
    todo = {"01": ("01_units_conventions.ipynb", nb1), "02": ("02_spectrum_encoding_1c.ipynb", nb2),
            "03": ("03_dynamics_scorecard_1c.ipynb", nb3), "04": ("04_validation_J_1c.ipynb", nb4),
            "05": ("05_T2_cce.ipynb", nb5), "06": ("06_scope_accuracy_driver.ipynb", nb6)}
    for key in (sys.argv[1:] or ["01", "02", "03"]):
        build(*todo[key])
