# Screening report: tempo_Qband

Conditions: B = 1.2 T, T = 20.0 K, 16 ns pi pulse, solvent 'H'.

## Applicability: tempo_Qband

- Class: **monoradical**, 29 atoms, multiplicity 2, elements ['C', 'H', 'N', 'O']
- Size: 255 basis functions (6-31G(d,p)); ~0.07 h per SCF on this Mac
- Radical centres (atom indices): [[9, 10]]

| Observable | Needed for | Status | Method | Notes | Better with |
|---|---|---|---|---|---|
| exchange J | — | **n/a** | one spin: no exchange | — | — |
| g tensor | qubit frequency; Δg addressability | **computed** | UKS B3LYP, Koseki SOC, CPKS | — | SOMF(1X) or CASSCF g (ORCA) for heavy-atom or metal radicals |
| zero-field splitting D | — | **n/a** | zero for S = 1/2 | — | — |
| hyperfine tensors | linewidth; encoding; T2 bath | **computed** | UKS B3LYP Fermi contact + spin dipolar | lower bound on the size of A (6-31G(d,p)) | EPR-II/EPR-III or IGLO basis; PSO/SOC correction for heavy atoms |
| T2 (Hahn echo) | criterion 3 and gate fidelity | **computed** | PyCCE CCE-2, nuclear bath | 4 methyl group(s): valid only at low T (methyl rotation not modelled) | MD-sampled solvation shell; electron spin bath (PyCCE or MolForge) for crystals |
| T1 | T2 ceiling; repetition rate; initialisation | **not_computed** | toy model only | the report states the T1 needed instead | ab initio spin-phonon relaxation (MolForge; Lunghi, Sci. Adv. 2022): needs a crystal structure, periodic phonons and spin-Hamiltonian derivatives (HPC) |
| readout channel | criterion 5 | **not_computed** | — | optical or spin-dependent chemistry: not a spin-Hamiltonian property | excited-state calculation (TD-DFT) for an optical readout route |

## Parameters

```
g1 = 2.006 [2.002, 2.011]   (computed: results/screen/tempo_Qband/g.json (orientation spread of principal values + benchmark error))
A_max = 84.35 [84.35, 105.4] MHz  (computed: results/screen/tempo_Qband/hyperfine.json (1H, 14N; 13C at 1.1 % ignored))
T2 = 3269 [1961, 4904] ns  (computed: results/screen/tempo_Qband/t2_H.json)
eseem_depth = 0.3473 [0.002879, 0.7694]   (computed: results/screen/tempo_Qband/eseem.json (Q band, mean over orientations))
B = 1.2 T  (condition: operating field)
T = 20 K  (condition: operating temperature)
B1 = 0.00223 T  (condition: 16 ns free-spin pi pulse)
f_min = 1   (threshold: window 1-100 GHz (v1 report))
f_max = 100   (threshold: window 1-100 GHz)
isolation_factor = 10   (threshold: line separation >= 10x Rabi frequency (heuristic))
polarisation_min = 0.5   (threshold: majority thermal polarisation (heuristic))
coherence_ratio_min = 1e+04   (threshold: DiVincenzo 2000: decoherence/gate time ~1e4)
fidelity_min = 0.999   (threshold: single-qubit gate target (heuristic))
```

## Scorecard

| # | Criterion | Observable | Value (bounds) | Threshold | Verdict |
|---|---|---|---|---|---|
| 1 | Well-characterised qubit | qubit line frequency | 33.6 – 33.8 GHz | 1–100 GHz and isolated ≥ 10× Rabi | **pass** |
| 2 | Initialisation | thermal polarisation of qubit pair at 20 K | 0.0403 – 0.0405  | ≥ 0.5 | **fail** |
| 3 | Long decoherence time | T2 / t_pi | 123 – 308  | ≥ 10000 | **fail** |
| 4 | Universal gates | pi-pulse F_avg; 2-qubit mechanism | 0.997 – 0.999  | F ≥ 0.999; CZ available | **uncertain** |
| 5 | Qubit-specific measurement | single-molecule readout channel | n/a  | readout channel identified | **uncertain** |

- **1. Well-characterised qubit**: encoding(s) over the parameter box: ['single_spin']; isolation/Rabi range: (inf, inf); hyperfine (A_max) splits the line: a hard pulse must exceed A_max, or one hyperfine line is selected with a soft pulse; scalability not assessed (single molecule)
- **2. Initialisation**: thermal initialisation only; optical/chemical routes not modelled
- **3. Long decoherence time**: 
- **4. Universal gates**: single spin: a 2-qubit gate needs a coupled partner spin (nuclear or second radical)
- **5. Qubit-specific measurement**: not computable from the spin Hamiltonian; ensemble pulsed EPR is not qubit-specific

## Coherent 14N modulation (ESEEM, not included in T2)

- X band (0.34 T): modulation depth 0.20 (orientations 0.00, 0.40, 0.18)
- Q band (1.2 T): modulation depth 0.35 (orientations 0.00, 0.77, 0.27)

T1 needed so that T1 does not limit T2 (toy relation, TOY MODEL (free prefactors; not a T1 prediction)): T1 >= 16.3 us. T1 itself is not computed.

## Before you go to the spectrometer

Derived from the computed parameters above; error bars from our benchmarks. Where the pipeline has no number, the last table says what to measure.

### Where the signal is

| Band | ν (GHz) | Field at g_iso (mT) | g-anisotropy spread (MHz) | Hyperfine extent (MHz) | Fine-structure extent 2|D| (MHz) | Total width (MHz) | Thermal polarisation at 20 K |
|---|---|---|---|---|---|---|---|
| X | 9.5 | 338.3 | 38 | 233 | 0 | 271 | 0.011 |
| Q | 34 | 1210.9 | 135 | 233 | 0 | 369 | 0.041 |
| W | 94 | 3347.7 | 374 | 233 | 0 | 607 | 0.112 |

- A 16 ns π pulse excites roughly 62 MHz: about 23 % of the X-band spectrum.
- g anisotropy resolves from the hyperfine when the g spread exceeds the hyperfine extent: X no, Q no, W yes.
- Nuclear Larmor frequencies at X band (ESEEM/ENDOR positions): 14N 1.0 MHz, 1H 14.4 MHz.

### Coherence: what deuteration buys

Hahn-echo T2 from the nuclear-spin bath (low-temperature limit). Each interval comes from the benchmark for that regime: protonated glass, deuterated glass, or deuterated glass with protonated methyls on the molecule (Accuracy table).

| Solvent | Molecule | T2 (µs) | interval (µs) | Max. spin concentration (µM) for T_ID ≥ 5·T2 |
|---|---|---|---|---|
| water:glycerol 1:1 (w/w) (111.4 M 1H) | protonated | 3.27 | 1.96–4.90 | 82 |
| water:glycerol 1:1 (w/w) (111.4 M 1H) | deuterated | 3.28 | 1.97–4.92 | 81 |
| deuterated water:glycerol 1:1 (w/w) (111.4 M 2H) | protonated | 30.44 | 4.57–18.27 | 22 |
| deuterated water:glycerol 1:1 (w/w) (111.4 M 2H) | deuterated | 32.18 | 27.36–96.55 | 4 |

- Deuterating the solvent alone: ×9.3 from CCE; ×0.9–9.3 allowing for the benchmark errors. Deuterating the molecule as well: a further ×1.1 from CCE, ×1.5–21.1 allowing for the benchmark errors: uncertain: worth testing if a deuterated batch is cheap. The benchmarks put the real gain above the CCE value because CCE misses what the protonated methyls do in a deuterated glass.
- Above the concentration in the last column, instantaneous diffusion shortens the measured echo decay (Salikhov et al. 1981, full excitation: an upper bound on the effect). Measure T2 at two concentrations to check.
- 4 methyl group(s): methyl dynamics are not modelled. In a deuterated glass the measured T2 of a methyl-bearing nitroxide was 2–6× shorter than predicted (Bahrenberg 2021 benchmark), so expect the solvent-deuteration gain to be much smaller than the table says unless the methyls are deuterated too. Measure T2 vs temperature; replacing methyls (e.g. spirocyclohexyl) or deuterating them is the usual cure.
- ¹⁴N echo modulation depth: X 0.20, Q 0.35. Prefer X band for clean echo decays.

### What to measure to confirm or replace each prediction

Not-computed and approximate entries first: those are where a measurement saves the most guessing.

| Quantity | Status | Why it matters | How to get it |
|---|---|---|---|
| T1 | not_computed | T2 ceiling; repetition rate; initialisation | inversion recovery or saturation recovery vs temperature, first: it sets the shot repetition time (≥ 5·T1) for every other pulse experiment |
| readout channel | not_computed | criterion 5 | UV-vis absorption and fluorescence first; optically detected magnetic resonance if the radical fluoresces |
| g tensor | computed | qubit frequency; Δg addressability | frozen-solution cw EPR at X and Q band, simulated (e.g. EasySpin); high-field EPR for small Δg |
| hyperfine tensors | computed | linewidth; encoding; T2 bath | cw EPR line pattern (large couplings); ENDOR or HYSCORE (small couplings) |
| T2 (Hahn echo) | computed | criterion 3 and gate fidelity | two-pulse echo decay at the operating temperature, at two spin concentrations (removes instantaneous diffusion); vs temperature if the molecule has methyl groups |

## Method accuracy used for the intervals

| Observable | Method | Error model | Benchmarks | Not valid for | Upgrade |
|---|---|---|---|---|---|
| exchange J | BS-DFT B3LYP(VWN3)/6-31G(d,p), Yamaguchi | × 0.25 – 1.1 | biverdazyl (planar, crystal): -568.8 vs -380 cm-1; 1,4-phenylene bis(verdazyl) (X-ray): -44.25 vs -14.9 cm-1; 1,3-phenylene bis(verdazyl) (X-ray): 35.97 vs 9.65 cm-1 | strongly multireference diradicals (<S2>_BS far from 1), >2 spin centres, metals | CASSCF/NEVPT2 or DDCI on the two magnetic orbitals (ORCA); a range-separated or higher-exact-exchange functional benchmarked on the same three molecules |
| exchange J | BS-DFT M06/6-31G(d,p), Yamaguchi | × 0.9 – 1.1 | 1(c), like-for-like reproduction of published M06: 12.92 vs 13.16 cm-1 | as for B3LYP | as for B3LYP |
| g shift (each principal value) | UKS B3LYP/6-31G(d,p), 1e SOC with Koseki charges, CPKS | -0.0006 … +0.0006 | TEMPO g_x: 2.01008 vs 2.00955 ; TEMPO g_y: 2.00637 vs 2.00632 ; TEMPO g_z: 2.0021 vs 2.0024  | Z > 10 (S, Cl, Br, metals): Koseki charges exist up to Z = 18 in pyscf but are untested here; heavier atoms need a full two-electron or relativistic treatment | SOMF(1X) or CASSCF g (ORCA) for heavy-atom or metal radicals |
| hyperfine principal values | UKS B3LYP/6-31G(d,p), Fermi contact + spin dipolar | × 1 – 1.2 | TEMPO 14N A_zz: 84.35 vs 98.1 MHz; TEMPO 14N A_xx: 17.03 vs 19.2 MHz | heavy nuclei (relativistic contact term); 13C/1H with near-zero spin density (sign uncertain) | EPR-II/EPR-III or IGLO basis; PSO/SOC correction for heavy atoms |
| Hahn-echo T2, protonated glass (solvent 1H >= 80 M) | PyCCE CCE-2, DFT hyperfine, random solvent protons | × 0.6 – 1.5 | d18-TEMPO, 1:1 H2O:glycerol, Q band (solvent-only bath): 2.92 vs 4.23 us; TEMPO, 1:1 H2O:glycerol, Q band (full pipeline): 3.27 vs 4.33 us; d18-TEMPO, 1:1 H2O:glycerol, Q band (full pipeline): 3.28 vs 4.23 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 100 % 1H: 3.37 vs 2.14 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 75 % 1H: 4.2 vs 2.72 us | deuterated glasses (see the two deuterated entries), concentrated solids (electron-electron dipolar bath), T above ~50-80 K (methyl rotation, T1 limit), molecules where T1 < T2 | MD-sampled solvation shell; electron spin bath (PyCCE or MolForge) for crystals |
| Hahn-echo T2, deuterated glass (solvent 1H < 80 M), molecule without protonated methyls | PyCCE CCE-2, DFT hyperfine, random solvent 1H/2H | × 0.85 – 3 | d18-TEMPO, 1:1 H2O:glycerol, 30 M 1H: 10.88 vs 10.19 us; d18-TEMPO, 1:1 H2O:glycerol, 10 M 1H: 23.68 vs 20.82 us; d18-TEMPO, 1:1 H2O:glycerol, 3 M 1H: 32.01 vs 45.54 us; d18-TEMPO, 1:1 H2O:glycerol, 1 M 1H: 32.19 vs 93 us | molecules with protonated methyl groups (separate entry) | 2H nuclear quadrupole in the bath (suppresses deuteron flip-flops); measured values at <10 M 1H |
| Hahn-echo T2, deuterated glass (solvent 1H < 80 M), molecule with protonated methyls | PyCCE CCE-2, DFT hyperfine, random solvent 1H/2H, static methyl protons | × 0.15 – 0.6 | 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 50 % 1H: 6.18 vs 3.31 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 25 % 1H: 11.19 vs 4.29 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 0 % 1H: 36.48 vs 6.4 us | quantitative T2 once the solvent is deuterated | methyl rotation/tunnelling in the bath dynamics; deuterated methyls in the experiment |
| zero-field splitting D | distributed point dipoles over the DFT spin density (two centres) | × 0.7 – 1.3 | biverdazyl |D|, planar geometry: 0.0485 vs 0.038 cm-1 | spin-orbit D (heavy atoms, metals); centres sharing atoms | full McWeeny-Mizuno spin-spin D with density fitting (needs a DF implementation); CASSCF for metals |
| T1 | phenomenological direct + Raman + Orbach toy | × 1 – 1 | none yet | any prediction | ab initio spin-phonon relaxation (MolForge; Lunghi, Sci. Adv. 2022): needs a crystal structure, periodic phonons and spin-Hamiltonian derivatives (HPC) |
