# Screening report: 1c_UM06

Conditions: B = 0.34 T, T = 4.0 K, 16 ns pi pulse, solvent 'H'.

## Applicability: 1c_UM06

- Class: **biradical**, 67 atoms, multiplicity 3, elements ['C', 'H', 'N', 'O']
- Size: 685 basis functions (6-31G(d,p)); ~1 h per SCF on this Mac
- Radical centres (atom indices): [[26, 30], [24, 31]], separation 5.24 Å

| Observable | Needed for | Status | Method | Notes | Better with |
|---|---|---|---|---|---|
| exchange J | encoding; S-T gap; 2-qubit gate | **computed** | CASSCF/NEVPT2 on the radical π orbitals (BS-DFT B3LYP for comparison) | — | CASSCF/NEVPT2 on the radical pi orbitals: built in (Pipeline(nevpt2=True), msq screen --nevpt2), see 'J/CASSCF-NEVPT2'; a range-separated or higher-exact-exchange functional benchmarked on the same three molecules |
| g tensor | qubit frequency; Δg addressability | **computed** | UKS B3LYP, Koseki SOC, CPKS | one g tensor for the whole triplet, so Δg between the two centres is taken as 0; two tilted but identical centres do differ in g along the field (the encoding check handles this when each centre's tensor is given). Site g: compute each half with the other radical reduced (e.g. N–O• → N–OH), or measure by multifrequency EPR | SOMF(1X) or CASSCF g (ORCA) for heavy-atom or metal radicals |
| zero-field splitting D | resolves the two triplet lines | **approximate** | distributed point dipoles over the spin density | one benchmark (biverdazyl, ×1.28 planar); ±30 % used | full McWeeny-Mizuno spin-spin D with density fitting (needs a DF implementation); CASSCF for metals |
| hyperfine tensors | linewidth; encoding; T2 bath | **computed** | UKS B3LYP Fermi contact + spin dipolar | lower bound on the size of A (6-31G(d,p)) | EPR-II/EPR-III or IGLO basis; PSO/SOC correction for heavy atoms |
| 14N / strongly coupled nuclei | clean two-level qubit line | **computed** | CCE with full hyperfine + DFT quadrupole (ESEEM step) | triplet lines involve m_S = 0, where nuclei feel no hyperfine field: expect deep ESEEM from nuclei whose coupling A greatly exceeds their Larmor frequency | EPR/ENDOR-quality hyperfine and quadrupole (larger basis); explicit electron-nuclear gate design |
| T2 (Hahn echo) | criterion 3 and gate fidelity | **computed** | PyCCE CCE-2, nuclear bath | 9 methyl group(s): valid only at low T (methyl rotation not modelled) | MD-sampled solvation shell; electron spin bath (PyCCE or MolForge) for crystals |
| T1 | T2 ceiling; repetition rate; initialisation | **not_computed** | toy model only | the report states the T1 needed instead | ab initio spin-phonon relaxation (MolForge; Lunghi, Sci. Adv. 2022): needs a crystal structure, periodic phonons and spin-Hamiltonian derivatives (HPC) |
| readout channel | criterion 5 | **not_computed** | — | optical or spin-dependent chemistry: not a spin-Hamiltonian property | excited-state calculation (TD-DFT) for an optical readout route |

## Parameters

```
g1 = 2.006 [2.004, 2.009]   (computed: results/screen/1c_UM06/g.json (orientation spread of principal values + benchmark error))
g2 = 2.006   (computed: triplet g; site-resolved g not computed, Δg = 0 assumed)
J = 1.873 [1.405, 5.873] cm-1  (computed: results/screen/1c_UM06/exchange_nevpt2.json)
D = -0.5448 [-0.7083, -0.3814] GHz  (computed: results/screen/1c_UM06/zfs.json)
E = 0.03516 [0, 0.04571] GHz  (computed: results/screen/1c_UM06/zfs.json)
A_max = 54.53 [54.53, 68.16] MHz  (computed: results/screen/1c_UM06/hyperfine.json (1H, 14N; 13C at 1.1 % ignored; twice the triplet value = coupling to one radical))
T2 = 4324 [2595, 6486] ns  (computed: results/screen/1c_UM06/t2_H.json)
eseem_depth = 0.998 [0.9945, 1]   (computed: results/screen/1c_UM06/eseem.json (X band, mean over orientations))
B = 0.34 T  (condition: operating field)
T = 4 K  (condition: operating temperature)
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
| 1 | Well-characterised qubit | qubit line frequency | 8.83 – 9.17 GHz | 1–100 GHz and isolated ≥ 10× Rabi | **uncertain** |
| 2 | Initialisation | thermal polarisation of qubit pair at 4 K | 0.0529 – 0.055  | ≥ 0.5 | **fail** |
| 3 | Long decoherence time | T2 / t_pi | 230 – 576  | ≥ 10000 | **fail** |
| 4 | Universal gates | pi-pulse F_avg; 2-qubit mechanism | 0.999 – 0.999  | F ≥ 0.999; CZ available | **uncertain** |
| 5 | Qubit-specific measurement | single-molecule readout channel | n/a  | readout channel identified | **uncertain** |

- **1. Well-characterised qubit**: encoding(s) over the parameter box: ['triplet']; isolation/Rabi range: (17.176052083633262, 32.01381572509817); nuclear ESEEM depth 1.00: the line is not a clean two-level transition (electron flips also flip nuclei); scalability not assessed (single molecule)
- **2. Initialisation**: thermal initialisation only; optical/chemical routes not modelled
- **3. Long decoherence time**: 
- **4. Universal gates**: triplet encoding: intramolecular 2-qubit gate not available; needs intermolecular coupling
- **5. Qubit-specific measurement**: not computable from the spin Hamiltonian; ensemble pulsed EPR is not qubit-specific

## Coherent 14N modulation (ESEEM, not included in T2)

- X band (0.34 T): modulation depth 1.00 (orientations 1.00, 1.00, 0.99)
- Q band (1.2 T): modulation depth 1.00 (orientations 0.99, 1.00, 1.00)
- Deep modulation: the qubit line is not a clean two-level transition; define the qubit on a hyperfine-resolved line with selective pulses, or include the nitrogens in the register.

T1 needed so that T1 does not limit T2 (toy relation, TOY MODEL (free prefactors; not a T1 prediction)): T1 >= 21.6 us. T1 itself is not computed.

## Before you go to the spectrometer

Derived from the computed parameters above; error bars from our benchmarks. Where the pipeline has no number, the last table says what to measure.

### Where the signal is

| Band | ν (GHz) | Field at g_iso (mT) | g-anisotropy spread (MHz) | Hyperfine extent (MHz) | Fine-structure extent 2|D| (MHz) | Total width (MHz) | Thermal polarisation at 4 K |
|---|---|---|---|---|---|---|---|
| X | 9.5 | 338.4 | 18 | 197 | 1090 | 1304 | 0.057 |
| Q | 34 | 1211.0 | 63 | 197 | 1090 | 1350 | 0.201 |
| W | 94 | 3348.1 | 174 | 197 | 1090 | 1461 | 0.511 |

- A 16 ns π pulse excites roughly 62 MHz: about 5 % of the X-band spectrum.
- g anisotropy resolves from the hyperfine when the g spread exceeds the hyperfine extent: X no, Q no, W no.
- Nuclear Larmor frequencies at X band (ESEEM/ENDOR positions): 14N 1.0 MHz, 1H 14.4 MHz.

### Spin state

- J = 1.87 cm⁻¹ (H = −2J S1·S2; benchmark interval 1.40 to 5.87). Singlet–triplet gap 2|J| = 3.75 cm⁻¹ = 5.4 K (interval 4.0–16.9 K); triplet ground state. Method: CASSCF/NEVPT2 on the radical π orbitals; on three benchmarks the measured J was 0–4 cm⁻¹ (×0.79–1.5) more positive than computed. BS-DFT B3LYP gave 9.47 cm⁻¹.
- At 4 K the triplet holds 92 % of the molecules (89–100 % over the J interval).
- D = -545 MHz (0.0182 cm⁻¹): look for the outer triplet turning points 2|D| apart and the weak half-field (Δm_s = 2) line near 169 mT at X band. Its intensity vs T tracks the triplet population and so checks the sign and size of J.

### Coherence: what deuteration buys

Hahn-echo T2 from the nuclear-spin bath (low-temperature limit). Each interval comes from the benchmark for that regime: protonated glass, deuterated glass, or deuterated glass with protonated methyls on the molecule (Accuracy table).

| Solvent | Molecule | T2 (µs) | interval (µs) | Max. spin concentration (µM) for T_ID ≥ 5·T2 |
|---|---|---|---|---|
| water:glycerol 1:1 (w/w) (111.4 M 1H) | protonated | 4.32 | 2.59–6.49 | 62 |
| water:glycerol 1:1 (w/w) (111.4 M 1H) | deuterated | 4.45 | 2.67–6.67 | 60 |
| deuterated water:glycerol 1:1 (w/w) (111.4 M 2H) | protonated | 16.51 | 2.48–9.91 | 40 |
| deuterated water:glycerol 1:1 (w/w) (111.4 M 2H) | deuterated | 42.39 | 36.03–127.16 | 3 |

- Deuterating the solvent alone: ×3.8 from CCE; ×0.4–3.8 allowing for the benchmark errors. Deuterating the molecule as well: a further ×2.6 from CCE, ×3.6–51.3 allowing for the benchmark errors: worth a deuterated synthesis. The benchmarks put the real gain above the CCE value because CCE misses what the protonated methyls do in a deuterated glass.
- Above the concentration in the last column, instantaneous diffusion shortens the measured echo decay (Salikhov et al. 1981, full excitation: an upper bound on the effect). Measure T2 at two concentrations to check.
- 9 methyl group(s): methyl dynamics are not modelled. In a deuterated glass the measured T2 of a methyl-bearing nitroxide was 2–6× shorter than predicted (Bahrenberg 2021 benchmark), so expect the solvent-deuteration gain to be much smaller than the table says unless the methyls are deuterated too. Measure T2 vs temperature; replacing methyls (e.g. spirocyclohexyl) or deuterating them is the usual cure.
- ¹⁴N echo modulation depth: X 1.00, Q 1.00. Prefer Q band for clean echo decays — but every band is deeply modulated: use hyperfine-selective pulses.

### What to measure to confirm or replace each prediction

Not-computed and approximate entries first: those are where a measurement saves the most guessing.

| Quantity | Status | Why it matters | How to get it |
|---|---|---|---|
| T1 | not_computed | T2 ceiling; repetition rate; initialisation | inversion recovery or saturation recovery vs temperature, first: it sets the shot repetition time (≥ 5·T1) for every other pulse experiment |
| readout channel | not_computed | criterion 5 | UV-vis absorption and fluorescence first; optically detected magnetic resonance if the radical fluoresces |
| zero-field splitting D | approximate | resolves the two triplet lines | frozen-solution triplet cw EPR: outer turning points are 2|D| apart; the half-field line confirms the triplet |
| exchange J | computed | encoding; S-T gap; 2-qubit gate | half-field (Δm_s = 2) EPR intensity vs temperature, or SQUID χT vs T (Bleaney–Bowers fit); fluid-solution EPR line pattern when |J| is comparable to the hyperfine |
| g tensor | computed | qubit frequency; Δg addressability | frozen-solution cw EPR at X and Q band, simulated (e.g. EasySpin); high-field EPR for small Δg |
| hyperfine tensors | computed | linewidth; encoding; T2 bath | cw EPR line pattern (large couplings); ENDOR or HYSCORE (small couplings) |
| 14N / strongly coupled nuclei | computed | clean two-level qubit line | three-pulse ESEEM or HYSCORE at two bands; compare Hahn-echo decays at X and Q band |
| T2 (Hahn echo) | computed | criterion 3 and gate fidelity | two-pulse echo decay at the operating temperature, at two spin concentrations (removes instantaneous diffusion); vs temperature if the molecule has methyl groups |

## Method accuracy used for the intervals

| Observable | Method | Error model | Benchmarks | Not valid for | Upgrade |
|---|---|---|---|---|---|
| exchange J | BS-DFT B3LYP(VWN3)/6-31G(d,p), Yamaguchi | × 0.25 – 1.1 | biverdazyl (planar, crystal): -568.8 vs -380 cm-1; 1,4-phenylene bis(verdazyl) (X-ray): -44.25 vs -14.9 cm-1; 1,3-phenylene bis(verdazyl) (X-ray): 35.97 vs 9.65 cm-1 | strongly multireference diradicals (<S2>_BS far from 1), >2 spin centres, metals | CASSCF/NEVPT2 on the radical pi orbitals: built in (Pipeline(nevpt2=True), msq screen --nevpt2), see 'J/CASSCF-NEVPT2'; a range-separated or higher-exact-exchange functional benchmarked on the same three molecules |
| exchange J | SA-CASSCF + SC-NEVPT2, pi active space chosen by natural occupation (0.02-1.98), 6-31G(d,p) cart, DF | × 0.75 – 1.6 | biverdazyl (planar, crystal): -481.43 vs -380 cm-1; 1,4-phenylene bis(verdazyl) (X-ray): -18.74 vs -14.9 cm-1; 1,3-phenylene bis(verdazyl) (X-ray): 6.43 vs 9.65 cm-1 | radicals with sigma spin, metals, more than two spin centres; bridges that carry spin of their own | bridge pi orbitals in the active space (DMRG-NEVPT2 or larger CAS), QD-NEVPT2, a larger basis |
| exchange J | BS-DFT M06/6-31G(d,p), Yamaguchi | × 0.9 – 1.1 | 1(c), like-for-like reproduction of published M06: 12.92 vs 13.16 cm-1 | as for B3LYP | as for B3LYP |
| g shift (each principal value) | UKS B3LYP/6-31G(d,p), 1e SOC with Koseki charges, CPKS | -0.0006 … +0.0006 | TEMPO g_x: 2.01008 vs 2.00955 ; TEMPO g_y: 2.00637 vs 2.00632 ; TEMPO g_z: 2.0021 vs 2.0024  | Z > 10 (S, Cl, Br, metals): Koseki charges exist up to Z = 18 in pyscf but are untested here; heavier atoms need a full two-electron or relativistic treatment | SOMF(1X) or CASSCF g (ORCA) for heavy-atom or metal radicals |
| hyperfine principal values | UKS B3LYP/6-31G(d,p), Fermi contact + spin dipolar | × 1 – 1.2 | TEMPO 14N A_zz: 84.35 vs 98.1 MHz; TEMPO 14N A_xx: 17.03 vs 19.2 MHz | heavy nuclei (relativistic contact term); 13C/1H with near-zero spin density (sign uncertain) | EPR-II/EPR-III or IGLO basis; PSO/SOC correction for heavy atoms |
| Hahn-echo T2, protonated glass (solvent 1H >= 80 M) | PyCCE CCE-2, DFT hyperfine, random solvent protons | × 0.6 – 1.5 | d18-TEMPO, 1:1 H2O:glycerol, Q band (solvent-only bath): 2.92 vs 4.23 us; TEMPO, 1:1 H2O:glycerol, Q band (full pipeline): 3.27 vs 4.33 us; d18-TEMPO, 1:1 H2O:glycerol, Q band (full pipeline): 3.28 vs 4.23 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 100 % 1H: 3.37 vs 2.14 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 75 % 1H: 4.2 vs 2.72 us | deuterated glasses (see the two deuterated entries), concentrated solids (electron-electron dipolar bath), T above ~50-80 K (methyl rotation, T1 limit), molecules where T1 < T2 | MD-sampled solvation shell; electron spin bath (PyCCE or MolForge) for crystals |
| Hahn-echo T2, deuterated glass (solvent 1H < 80 M), molecule without protonated methyls | PyCCE CCE-2, DFT hyperfine, random solvent 1H/2H | × 0.85 – 3 | d18-TEMPO, 1:1 H2O:glycerol, 30 M 1H: 10.88 vs 10.19 us; d18-TEMPO, 1:1 H2O:glycerol, 10 M 1H: 23.68 vs 20.82 us; d18-TEMPO, 1:1 H2O:glycerol, 3 M 1H: 32.01 vs 45.54 us; d18-TEMPO, 1:1 H2O:glycerol, 1 M 1H: 32.19 vs 93 us | molecules with protonated methyl groups (separate entry) | 2H nuclear quadrupole in the bath (suppresses deuteron flip-flops); measured values at <10 M 1H |
| Hahn-echo T2, deuterated glass (solvent 1H < 80 M), molecule with protonated methyls | PyCCE CCE-2, DFT hyperfine, random solvent 1H/2H, static methyl protons | × 0.15 – 0.6 | 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 50 % 1H: 6.18 vs 3.31 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 25 % 1H: 11.19 vs 4.29 us; 3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 0 % 1H: 36.48 vs 6.4 us | quantitative T2 once the solvent is deuterated | methyl rotation/tunnelling in the bath dynamics; deuterated methyls in the experiment |
| zero-field splitting D | distributed point dipoles over the DFT spin density (two centres) | × 0.7 – 1.3 | biverdazyl |D|, planar geometry: 0.0485 vs 0.038 cm-1; BTurea |D| (spins 11.8 A apart): 48.3 vs 52.8 MHz | spin-orbit D (heavy atoms, metals); centres sharing atoms | full McWeeny-Mizuno spin-spin D with density fitting (needs a DF implementation); CASSCF for metals |
| T1 | phenomenological direct + Raman + Orbach toy | × 1 – 1 | none yet | any prediction | ab initio spin-phonon relaxation (MolForge; Lunghi, Sci. Adv. 2022): needs a crystal structure, periodic phonons and spin-Hamiltonian derivatives (HPC) |
