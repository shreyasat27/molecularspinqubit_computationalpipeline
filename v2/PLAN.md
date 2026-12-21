# Molecular-spin-qubit pipeline v2: plan and corrections

Draft, 12 Dec 2026. Nothing has been coded or installed yet. Nothing goes to GitHub, arXiv or the co-authors without Shreya's OK.


---

## 0. Two things found while reading that change the plan

### 0a. The 1(c) citation mixes up two papers (checked on Crossref)

| | Paper A | Paper B |
|---|---|---|
| Reference | Bhattacharya, Panda, Shil, Goswami & Misra, *Phys. Chem. Chem. Phys.* **14**, 6905 (2012), doi:10.1039/c2cp00053a | Bhattacharya, Shil, Misra, Bytautas & Klein, *Int. J. Quantum Chem.* **115**, 1561–1572 (2015), doi:10.1002/qua.24981 |
| Notes | B3LYP BS-DFT; cis is ferromagnetic, trans is antiferromagnetic | The supplement `qua24981-sup-0001-suppinfo.doc` belongs to this paper. Its Table S10 cites the UB3LYP results as "ref. [59]", probably Paper A. |

The author list we have been using belongs to Paper A, but the volume and pages belong to Paper B.

### 0b. No table in the supplement gives J = 2.81 cm⁻¹ for 1(c)

Values read from the .doc, all with the 6-31G(d,p) basis. Row order is my best reading of the binary file and still has to be checked against the PDF.

| Table | Functional | J(1c) (cm⁻¹) | ⟨S²⟩ T / BS | Check |
|---|---|---|---|---|
| S1 | M05 | 2.20 | 2.047 / 1.048 | Agrees with the printed energies |
| S2 | M05-2X | 6.58 | — | The BS ⟨S²⟩ is printed as 2.045, which looks like a typo |
| S3 | M06-L | 6.59 | 2.030 / 1.031 | |
| S4 | M06 | 13.16 | 2.039 / 1.038 | |
| S5 | **M06-2X** | **10.96** | 2.038 / 1.037 | Agrees with the 1(c) energy in Table S10 |
| S6 | M06-HF | 2.20 | 2.036 / 1.036 | |
| S7 | B3LYP (by caption position) | 6.16 | 2.037 / 1.036 | The printed energies give 6.58, not 6.16 |
| S8 | PBE0 | 13.14 | 2.015 / 1.013 | Agrees with the printed energies |
| S9 | BP86 | 48.33 | 2.015 / 1.012 | Agrees with the printed energies |

Consequences:

- The note we were working from had **M06-2X = 6.16**. The supplement gives **10.96** for M06-2X, and 6.16 sits in the B3LYP table.
- The energies are printed to 10⁻⁵ Eh, which is **2.2 cm⁻¹**. Many J values in these tables are therefore quantised at about 2.2 cm⁻¹ (2.20, 4.39, 6.58 …). The literature J itself has an uncertainty of **±2 cm⁻¹ or more** from rounding alone, before any spread between functionals (2–48 cm⁻¹).

### 0c. The Paper B main text (`Jvalue_bhattacharya2015.pdf`, added 12 Dec) still does not give 2.81 cm⁻¹

In the PDF text, a "2" in front of a number is a lost minus sign.

| Source in Paper B | Level | J(1c) (cm⁻¹) | J(1t) (cm⁻¹) |
|---|---|---|---|
| Table 2 | UM06/6-311++G(d,p) | **13.1** | −8.8 |
| Table 2, from Paper A (ref. 59) | UB3LYP/6-311++G(d,p) | **2.2** | −8.8 |
| Table 5 | UM06/6-31G(d,p) | 13.2 | −11.0 |
| Table 5 | UB3LYP/6-31G(d,p) | **6.2** (= Table S7's 6.16) | −8.0 |
| Table 3 (ΔJ = J_cis − J_trans) | 6-31G(d,p), all 9 functionals | — | — |

Other facts from the main text:

- Paper B uses H = −2J S1·S2 (its Eq. 1) and Yamaguchi's J = (E_BS − E_T)/(⟨S²⟩_T − ⟨S²⟩_BS) (its Eq. 3). Both match our convention.
- Calculations were run in Gaussian 09. Geometries were optimised separately with each Minnesota functional, gas phase, 6-31G(d,p).
- Paper B proposes **M06-L and M06** as its benchmark functionals.
- The B3LYP geometry is **not** in the supplement.

So the B3LYP literature value for 1(c) is **2.2 cm⁻¹**, which is exactly one 10⁻⁵ Eh rounding step: J is at the precision floor of the reported energies. **2.81 cm⁻¹ appears in neither paper's tables that we have.** Paper A reports BS-DFT in gas phase, water and blood plasma, so 2.81 may be a solvent-model value from Paper A. **We still need the Paper A PDF**, or Dr Shil can say where 2.81 comes from.

Revised plan for the reference values: the validation table will list every literature J(1c) above with its level of theory. It will not single out 2.81 until its source is confirmed. Our own runs (B3LYP, PBE0, and M06 if PySCF's M06 is reliable) will use 6-31G(d,p), at the supplement's M06 and PBE geometries.

---

## 1. Corrections to the v1 work (report + `Final_ver.ipynb`)

**Physics**

1. **J vs 2J.** The report writes ΔE_ST = 2J and then quotes 84 GHz. 84.2 GHz is J. The gap is 2J = 5.62 cm⁻¹ = **168.5 GHz = 8.09 K**. The code has the same error: `singlet_triplet_gap_ev = 0.000348` is J, not 2J. The cryptochrome numbers repeat it: 149 THz is J, and 2J is about 299 THz.
2. **"Pure doublet ground state" is wrong.** With H = −2J S1·S2 and J > 0, 1(c) has a **triplet (S = 1) ground state** and the singlet lies 2J above it. The code also sets `ground_state_spin = 0.5`. A two-radical molecule with an even electron count (C₂₅H₃₂N₆O₄, 256 electrons) cannot have a doublet ground state.
3. **"Satisfies all criteria" fails by v1's own rule.** v1 asks for 1–100 GHz, and 168 GHz is outside that window.
4. **The S↔T transition is not an allowed microwave transition.** It is spin-forbidden for magnetic-dipole driving. It is reached only through Δg·μ_B·B or hyperfine mixing, which are about 10⁻³ of J here. So "microwave-addressable transitions enable gates" does not hold for an S–T qubit in 1(c). The allowed EPR lines are the ΔM_S = ±1 lines *inside* the triplet, split by the zero-field splitting D. v2 must choose the encoding explicitly (§3).
5. **Thermal criterion.** v1 tests against 298 K, where kT = 207 cm⁻¹ ≫ 2J. Initialisation and the "ΔE ≫ kT" test only make sense at cryogenic T. v2 scans T and reports the T at which each criterion passes.
6. **v1 DFT gap is not broken-symmetry.** `run_electronic_structure` takes E(UKS, spin = 0) − E(UKS, spin = 2) with no BS guess and no Yamaguchi correction, so the "singlet" is likely closed-shell. A closed-shell vs triplet gap of about 0.6 eV would match the **cryptochrome J = −4984 cm⁻¹ (0.62 eV)** being an artefact. Real FAD•⁻/Trp• pairs have |J| in the MHz range. Cryptochrome stays rejected, but v2 will not reuse that number.

**Numerics and code**

7. **Placeholders presented as computed values:** hyperfine 45.2/38.7/32.1 MHz, RMS 18.5 MHz, g = 2.008/2.005/2.002, dipolar 42.3 MHz, Rabi 12.5 MHz, CASPT2 0.26 eV, HOMO–LUMO 2.3 eV, optical transitions, spin–phonon modes 150/280/450 cm⁻¹, 298 K, 0.35 T. Also the solvent T_m table (toluene 1.0/7.0 μs …), whose source is not given. **All will be removed.** Each v2 parameter carries a `source` field: a DOI with a table number, or a computed-file hash.
8. **T₂ "estimates" are not physical.** `T2 = 1e3/hyperfine_rms` ns has no dimensional basis. Fitting an exponential to *closed-system* (unitary) evolution of a few spins yields a beat period, not a T₂.
9. **Unit mixing.** In `calculate_coherence_times`, γ_e is in rad s⁻¹ T⁻¹ while J and D are in Hz, with no factor of 2π. `Paper_hamiltonian` uses Pauli σ in place of S = σ/2 (a factor of 2 on Zeeman and hyperfine, 4 on exchange) and arbitrary units (μ_B = 12). The Zeeman "splitting" in criterion 2 uses 2gμ_B B.
10. **Score/percentage radar.** The weights are arbitrary and the criteria are renumbered relative to DiVincenzo (2000). v2 replaces this with pass / fail / uncertain per criterion, plus intervals.
11. **No benchmarks and no tests.** Colab-only, with `!pip install` in cells.

**Minor**

12. The report spells the supervisor "Shill"; the correct name is Shil.
13. Citation placeholders "cite crypto, mani" are left in the report text.
14. The 1(c) citation should be split into Papers A and B (§0a).

---

## 2. Proposed folder and environment

- Folder: `~/Desktop/Research Work/Molecular_Qubit/spinqubit-v2/`. The folder `Molecular_Qubit` exists and is empty. This needs Shreya's OK. A local git repository only, with no remote.
- A `.venv` with Python 3.13. Packages: numpy, scipy, matplotlib, pytest, jupyter, **qutip 5**, **pyscf** and **pyscf-properties** (g-tensor, hyperfine, ZFS), and **pycce**. Expected size: about 0.6–1 GB. **This needs her OK before installing.**

```
spinqubit-v2/
  src/msq/
    units.py         # H = −2J S1·S2; cm⁻¹ ↔ GHz ↔ eV ↔ K ↔ mT; ΔE_ST = 2J
    params.py        # Parameter(value, unc, unit, source) — no bare numbers
    hamiltonian.py   # two-spin H: exchange, Zeeman (g1, g2 tensors), hyperfine (selected nuclei), dipolar D/E
    spectrum.py      # levels vs B, allowed transitions + |<i|S_x|j>|², Boltzmann populations vs T
    encoding.py      # S–T0 | triplet sublevels | two weakly coupled S=1/2 — chosen and justified explicitly
    dynamics.py      # QuTiP Lindblad: Rabi, π/2, CZ/CNOT-type gate fidelity (T1, T2 as inputs with sources)
    scorecard.py     # DiVincenzo 1–5 → pass/fail/uncertain + interval + the parameters it used
    dft/bs_dft.py    # PySCF UKS: high-spin + BS (spin-flip guess), Yamaguchi J, ⟨S²⟩
    dft/epr.py       # g, hyperfine (A tensors), ZFS where pyscf-properties is adequate
    decoherence/cce.py   # PyCCE T2 from nuclear bath (DFT hyperfine for near nuclei)
    decoherence/t1_toy.py # clearly labelled toy model
  tests/             # units, Hamiltonian limits, Yamaguchi on H2-stretch/toy, scorecard logic
  data/1c/           # coordinates parsed from the supplement + provenance
  notebooks/         # 01_units_hamiltonian, 02_spectrum_encoding, 03_dynamics, 04_bsdft_1c, 05_benchmarks, 06_cce_T2, 07_t1_toy
  paper/             # arXiv-style LaTeX + figures
```

## 3. Physics choices (for checking with Shil and Chumuiria)

- **Convention.** H_ex = −2J S1·S2, so E_T − E_S = −2J and J > 0 is ferromagnetic. Yamaguchi: J = (E_BS − E_HS)/(⟨S²⟩_HS − ⟨S²⟩_BS). This is the formula in Paper B's tables.
- **Encoding chosen by regime.** It is computed, not assumed:
  - |J| ≫ |Δg μ_B B|, hyperfine and D: **triplet-sublevel encoding.** M_S = 0, ±1, with a qubit on one ΔM_S = ±1 line resolved by D. This is the expected case for 1(c), since J ≈ 84 GHz ≫ D.
  - |J| ≈ |Δg μ_B B| or hyperfine: **S–T0 encoding**, as in radical pairs.
  - |J| ≪ those terms: **two weakly coupled S = 1/2 qubits**, with a CPHASE gate from J.

  For 1(c), D comes from DFT spin–spin ZFS (pyscf-properties) and is cross-checked against a point-dipole estimate between the two nitroxide spin-density centroids.
- **Scorecard.** For each criterion: the observable, the threshold (with a reference), the value ± uncertainty, and the verdict.
  - **pass** if the whole interval passes, **fail** if the whole interval fails, and **uncertain** otherwise.
  - The uncertainty on J is the larger of the spread between functionals and the energy rounding.
  - Thresholds are T-dependent and reported as functions of T and B.

## 4. Validation on 1(c)

- Coordinates: the supplement's 1(c) blocks, parsed as 67 atoms, C₂₅H₃₂N₆O₄. Two geometries: UM06-2X and the UPBEPBE triplet.
- BS-DFT in PySCF with UKS/6-31G(d,p). Functionals: **B3LYP and PBE0**, with M06-2X if time allows. That is 2 geometries × 2–3 functionals × (HS + BS), about 8–12 SCFs. A 6-31G(d,p) basis gives about 650 functions; on this Mac (8 cores, 8 GB) the estimate is **15–40 min per SCF, about 3–6 h in total** in the background. **This needs her OK before it runs.**
- Output: a validation table with computed J ± numerical uncertainty, the supplement value (by table) and every literature J(1c) from §0c (2.81 only once its source is confirmed).
- g and hyperfine: pyscf-properties UKS, with a larger basis (EPR-II or pcJ-1 style) for A. Adequacy is checked on **TEMPO first** before trusting it on 1(c). If it is not adequate, the note says so and uses literature values with citations.
- Benchmarks:
  1. **TEMPO:** g and A(¹⁴N) measured, T_m measured in a deuterated glass. Checks the epr.py and CCE workflows.
  2. **A trityl, e.g. OX063:** small hyperfine; long T₂ measured.
  3. **A nitroxide or nitronyl-nitroxide biradical with measured J:** to ask Shil, as his group will know a clean one.

  Every literature value is checked against the original paper before use.

## 5. T₂ and T₁

- **T₂ (PyCCE).** Bath = intramolecular ¹H/¹⁴N with DFT A tensors, plus methyl protons, plus an optional solvent-proton bath on a lattice at stated density. Hahn-echo coherence with CCE-2, converged in r_bath, r_dipole and order. Stated limitations: no methyl rotation dynamics and no instantaneous diffusion. Values are reported per bath scenario.
- **T₁: a toy model only, labelled as such.** Either a one-phonon/Raman phenomenological form with the scaling written out and no fitted "prediction", or a finite-difference spin–phonon sketch: the ∂D/∂Q or ∂g/∂Q coupling on 3–5 gas-phase normal modes. The second option needs a DFT Hessian, which is **many hours**; ask first, or use the toy model by default. The proper methods to cite are Lunghi, *Sci. Adv.* 8, eabn7880 (2022), and Nabi *et al.*, *JACS* (2023), doi:10.1021/jacs.3c06015. Limitations to state: gas phase vs crystal phonons, no anharmonicity, and the Redfield validity range.

## 6. Order of work

| Step | What | Needs Shreya? |
|---|---|---|
| A | Folder, venv, `units`, `params`, `hamiltonian`, `spectrum`, `encoding`, `dynamics`, `scorecard` + tests + notebooks 01–03 | OK for folder + install |
| B | Parse coordinates; BS-DFT on 1(c) in the background; validation table | OK before the 3–6 h run; Paper A PDF |
| C | TEMPO/trityl EPR tests; 1(c) g/A/D; benchmarks | OK before each long run |
| D | PyCCE T₂ | — |
| E | T₁ toy model; LaTeX draft (Satsangi, Debbarma, Shil; order to confirm); question list | Review after 18 Jan |

## 7. Questions for Shil and Chumuiria (draft — not to be sent without her OK)

Updated and merged into a ready-to-send message on 18 Dec 2026: `notes/coauthor_message_draft.md` (she sends it herself).

1. Where does **J = 2.81 cm⁻¹** for 1(c) come from? It is not in the IJQC 2015 tables, where B3LYP/6-311++G(d,p) gives 2.2 and M06 gives 13.1. Is it a solvent-model (water/plasma) value from PCCP 2012?
2. Table S7 (B3LYP/6-31G(d,p)) prints energies that give 6.58 cm⁻¹ but lists 6.16. Were J values computed from unrounded energies? Could we have the Gaussian output files?
3. Which geometry should be the reference? The supplement has M05/M06-family and BP86/PBE geometries but no B3LYP one. Can you share the 2012 B3LYP geometry?
4. We used the biverdazyl of Brook et al. (1996; J = −380 cm⁻¹) as the J benchmark; B3LYP gives −569 cm⁻¹ at the planar geometry. Is there a weakly coupled nitroxide biradical (|J| of a few cm⁻¹, closer to 1(c)) with a reliable experimental J that you would rather we use?
5. For readout and initialisation, what is the relevant experiment for this family: X/Q-band pulsed EPR on the triplet at low T, or optical (GFP-chromophore) readout?
6. ~~Author order~~ fixed by Shreya on 18 Dec 2026 (Satsangi, Debbarma, Shil). Still ask: affiliations, arXiv, public code.
7. SI Table S8 ("PBE0") prints a 1(c) triplet energy about 100 mEh above PBE0/6-31G(d,p) at either SI geometry, with GGA-like ⟨S²⟩ (2.015). Was it PBE (PBEPBE), or a different basis or geometry?
8. Which geometry was used for the B3LYP Table S7? Our energies suggest a B3LYP-optimised one. Could you share it?

---

## Progress log

**13 Dec 2026, step A done**
- `.venv` created with QuTiP 5, PySCF 2.15.0 and PyCCE. PyCCE needs a SciPy/pandas compatibility shim.
- `msq` package written, covering units, params, hamiltonian, spectrum, encoding, dynamics, scorecard, supplement and literature. **49 tests pass.**
- Notebooks 01–03 run end to end; figures 1–5 and `results/scorecard_1c_literatureJ.md` written.

First results for 1(c), from literature J and the point-dipole D:
- **Encoding.** The triplet-sublevel encoding holds over the whole J envelope. The qubit line sits at about 8.3–9.2 GHz at 0.34 T. D ≈ −0.6 GHz (point dipole at the N–O midpoints, 4.9–5.3 Å apart).
- **No S↔T line.** Its intensity is about 10⁻³⁴ relative to a free spin, so v1's 84/168 GHz "transition" is not drivable.
- **Initialisation fails at 4 K and X-band.** The qubit pair is polarised by only about 5 %. 90 % needs about 0.14 K, or a higher field.
- **T₂ requirement.** A 16 ns-class π pulse (11.3 ns on the triplet line) needs T₂ ≳ 5 µs for F ≥ 0.999.
- **Scorecard.** Criterion 1 passes; criterion 2 fails at 4 K; criteria 3, 4 and 5 are uncertain (T₂ not yet computed; readout not computable).
- **Fixed during the work.** The encoding rule wrongly counted D as a term that distinguishes the spins; a regression test now covers it.

**Next (needs Shreya's OK): step B, the BS-DFT on 1(c)**
- B3LYP and PBE0, 6-31G(d,p), at the UM06 and UPBEPBE geometries; M06 if PySCF's M06 behaves.
- About 8–12 SCFs at about 650 basis functions each, roughly 3–6 h in the background.


**14–15 Dec 2026: step B running.** Shreya gave the go-ahead on 14 Dec.
- `scripts/run_bs_1c.py` was started 14 Dec at 19:26 and runs 5 jobs in sequence.
- PySCF's macOS wheel is single-threaded, and density fitting writes a 7 GB tensor to disk.
- The Mac slept overnight: 15 h of wall time gave only 49 CPU min. About 2.5 min per SCF iteration.
- The first M06 triplet energy, −1600.205763 Eh, is within 0.11 mEh of SI Table S4 (−1600.20565).
- The BS orbital-localisation bug is fixed (the symmetric SOMO pair is a stationary point of the Boys functional). A test on stretched H₂ now passes.
- PyCCE runs through `msq.decoherence.pycce_compat`, which covers NumPy 2, SciPy and pandas. Upstream master d74d3cb has the same issues.
- `t1_toy.py` is written and labelled as a toy.
- `paper/main.tex` and `refs.bib` are drafted. Entries marked VERIFY need checking.
- **First validation result (15 Dec, 11:31).** M06/6-31G(d,p) at the SI UM06 geometry gives **J = 12.92 cm⁻¹** against SI Table S4's 13.16, so ΔJ = −0.24 cm⁻¹, well inside the 2.2 cm⁻¹ rounding floor.
  - ⟨S²⟩: HS 2.0388 / BS 1.0378 (SI: 2.039 / 1.038).
  - BS N–O site spins are −0.823 / +0.821 (both +0.82 in HS).
  - Took about 1.1 h of CPU per state.
- **B3LYP (VWN3)/6-31G(d,p) at the UM06 geometry (15 Dec, 12:10): J = 9.47 cm⁻¹** against SI Table S7's 6.16, so ΔJ = +3.3 cm⁻¹, outside the 2.2 cm⁻¹ floor.
  - Not like-for-like: the SI gives no B3LYP geometry, and its S7 energies are 4 mEh lower than ours at the UM06 geometry, which points to a different geometry.
  - ⟨S²⟩: HS 2.0370 / BS 1.0363. BS site spins −0.815 / +0.812.
  - Remaining jobs (PBE0 at UM06, PBE0 and B3LYP at UPBEPBE) are running in the background. Then run `scripts/make_notebooks.py 04` to build the validation table.

**15 Dec 2026, 14:10: step B done.** All 5 BS-DFT jobs converged. Results are in `results/validation_J_1c.md`, `notebooks/04_validation_J_1c.ipynb` and Fig. 6.
- **Like-for-like** (M06 at UM06): 12.92 vs 13.16 cm⁻¹, and E_T agrees to 0.1 mEh. **Validated.**
- **B3LYP:** 9.47 (UM06 geometry) and 4.92 (UPBEPBE) vs 6.16 in the SI. The SI E_T is 3–4 mEh lower than ours, which points to its own B3LYP geometry; that geometry is not in the SI.
- **PBE0:** 9.90 / 2.22 vs 13.14. The SI E_T is about 100 mEh higher than ours, and its ⟨S²⟩ of 2.015 looks like a GGA. Table S8 is probably not PBE0/6-31G(d,p) as labelled.
- **Geometry sensitivity:** 4.6–7.7 cm⁻¹ at fixed functional, larger than the rounding floor.

**16 Dec 2026: biverdazyl J benchmark done** (`results/biverdazyl/summary.md`).
- UB3LYP/6-31G(d,p) triplet optimisation with the inter-ring dihedral held planar (crystal is planar): 1467 s.
- J (B3LYP, Yamaguchi): **−569 cm⁻¹ planar**, −282 at 30°, −178 at 60°; experiment −380 cm⁻¹ (Brook 1996). B3LYP overestimates |J| by ×1.5 at the crystal-like geometry; |J| depends strongly on twist.
- The first 30° and 60° runs converged to an excited BS state 37 mEh above the triplet (J ≈ +7900 cm⁻¹). `run_bs` now follows SCF instabilities (`stability=True`) and warns when E_BS > E_HS + 10 mEh. All three reruns are stable and below the triplet.
- Paper: the biverdazyl subsection and Table `tab:biv` are written.

**16 Dec 2026: T₂ for 1(c) done (step 5).** CCE-2, X band, secular hyperfine, 14N excluded (flagged as a gate-error source through ZFS-induced ESEEM):
- molecule ¹H only 17.0 µs; perdeuterated glass 16.5 µs; protonated glass 4.3 µs (3.65–4.98 µs over the exclusion radius).
- TEMPO benchmark: CCE 2.9 µs vs measured 4.23 µs; H→D scaling exponent 0.73 vs 0.65 ± 0.05.
- Scorecard with computed T₂: criterion 3 fails (T₂/t_π ≈ 320–450 vs 10⁴ needed) in a protonated glass.

**16 Dec 2026: g tensor started; MolForge assessed.**
- pyscf-properties installed into `.venv` at commit 4eee5a4 (Shreya approved). Its open-shell CPKS response fails with PySCF 2.15 (alpha/beta blocks stacked unflattened); `scripts/gtensor.py` passes a fixed response function. 3 tests in `tests/test_gtensor.py`.
- On H₂NO the SSO+SOO 2e term cancels 67 % of the 1e SOC (SSO alone 23 %, SOMF 20 %, Koseki charges 31 %), so its SOO part looks over-weighted. TEMPO benchmark (expt g = 2.00955, 2.00632, 2.00240; Gurgenidze et al. JPCL 2025) running to decide which treatment to use for 1(c).
- MolForge (Lunghi group, GPL-3, Fortran/MPI/ScaLAPACK; manual v1.0.0-beta read): Spiral does Redfield + PT2-Raman spin-phonon T1 and unitary electron spin-spin dipolar dynamics. Inputs: harmonic force constants of a periodic crystal (finite differences in a supercell, forces from any periodic DFT code) and Cartesian derivatives of g / D / exchange-anisotropy tensors per atomic displacement. No nuclear spins in its spin Hamiltonian, so the nuclear-bath T2 stays with PyCCE. For 1(c): no crystal structure exists, so a full T1 needs a hypothetical crystal plus HPC; a molecule-in-a-box version is possible on this Mac but would be semi-quantitative.

**16 Dec 2026 (evening): scope-aware driver, g and D benchmarks.** Shreya asked to build the pipeline for what this Mac can compute, while making it state, for any radical qubit, which features it needs, what it can compute, the limits, and the best available approximation.
- `msq.applicability`: classifies the molecule (monoradical / biradical / polyradical / metal / lanthanide), lists per observable computed / approximate / not computed / n/a, warnings (heavy atoms, close centres, methyl groups, size) and the method that would do better; cost estimate from our timings.
- `msq.accuracy`: error intervals from our own benchmarks; every computed value enters the scorecard as an interval. Test: every interval contains its benchmark's measured value.
- `msq.pipeline` + `scripts/screen.py NAME xyz MULT [--plan]`: cached steps scf → exchange → g → hyperfine → zfs → t2 → score; report in `results/screen/NAME/report.md`.
- Monoradical support: `OneSpinModel`, `single_spin` encoding, scorecard without J/g2.
- g (Koseki/B3LYP) on TEMPO: (2.01008, 2.00637, 2.00210) vs measured (2.00955, 2.00632, 2.00240) [Gurgenidze 2025]. SOMF +24 % on Δg_x; bare-charge SSO+SOO −45 % (not used).
- D from distributed point dipoles (`msq.zfs`): biverdazyl 0.0485 / 0.0433 / 0.0341 cm⁻¹ at 0 / 30 / 60° vs 0.038 measured in solution; single dipole 0.049–0.051 at all twists. 1(c): −0.545 GHz (single dipole −0.541).
- TEMPO end to end (Q band, protonated glass): T₂ 3.27 µs vs 4.33 measured.
- 75 tests pass. README has a "Scope and limits" section; paper has the g, D and end-to-end benchmark subsections and Table `tab:accuracy`.
- Still running: 1(c) g tensor (Koseki, DF CPKS, 685 bf).
- **1(c) g tensor (16 Dec 22:59):** (2.00803, 2.00556, 2.00432), g_iso 2.00597 (Koseki/B3LYP, DF CPKS, 53 min). `results/gtensor/g_1c.json`.
- **1(c) through the driver** (`scripts/screen_1c.py`, reusing the existing DFT): D −0.545 GHz, T₂ 4.32 µs, scorecard 1 pass / 2 fail / 3 fail (T₂/t_π 383–615) / 4, 5 uncertain. Report: `results/screen/1c_UM06/report.md`. Paper Table `tab:score` now shows literature-J and fully-computed scorecards side by side; abstract and Outlook updated.

**17 Dec 2026: checks and cleanup.**
- Notebooks 01–05 re-executed after the scorecard/encoding changes: result tables identical.
- Notebook 06 (`06_scope_accuracy_driver.ipynb`): accuracy table, TEMPO g/A, biverdazyl D vs twist (Fig. 9), scope checks (TEMPO, 1(c), idealised Cu(II) skeleton), ESEEM, driver reports.
- References: all 5 VERIFY entries checked on Crossref (Nabi 2023 has no volume/pages in Crossref, cited by DOI; QuTiP 5 now Phys. Rep. 1153, 1 (2026); Koseki 1992 DOI added). SOURCES.md has Gurgenidze 2025, Koseki 1992, pyscf-properties, MolForge. Gurgenidze's "experimental" TEMPO values have no named primary source on the page: trace before submission.
- **¹⁴N ESEEM of 1(c)** (`scripts/eseem_1c.py`, driver step `eseem`): four N with A_zz 19.5–27.3 MHz (triplet) and DFT e²qQ/h 2.7–3.7 MHz; modulation depth ≈ 1.00 at X and 0.997 at Q band. Cause: the m_S = 0 level has no hyperfine field. TEMPO (S = ½) with the same code: 0–40 % at X band. The scorecard now downgrades criterion 1 to uncertain when the depth exceeds 0.5, so fully computed 1(c) is 1 uncertain / 2 fail / 3 fail / 4–5 uncertain. Paper updated (abstract, results, Table tab:score, Fig. 9). 76 tests pass.
- Open: second (weakly coupled) J benchmark; author order/affiliations and code link; LaTeX install for a PDF (needs OK); questions to co-authors (needs OK).

**17 Dec 2026 (midday): weak-J benchmark started; pipeline made flexible for experimentalists.**
- Goal set by Shreya: save experimentalists wasted synthesis/spectrometer time; whatever cannot be computed is reported as a limitation with the measurement that gets it, plus the best approximation.
- Weak-coupling J benchmark: benzene-bridged bis(1,5-diisopropyl-6-oxoverdazyl)s (Gilroy 2007), para J = −14.9 cm⁻¹, meta +9.65 cm⁻¹ (H = −2J), X-ray geometries from COD (ASE mis-built the para molecule; rebuilt from the asymmetric unit + inversion centre; twists match the paper). UB3LYP BS running (`scripts/run_bisverdazyl.py`, logs in `results/bisverdazyl/`).
- New input: SMILES (RDKit conformers + UFF → DFT `opt` step, conformer-flexibility note), .mol/.sdf, automatic multiplicity/charge.
- New nuclei in the bath: ¹⁹F, ³¹P, ¹¹B (natural abundance ≥ 80 %); deuterated-molecule option.
- Solvents: water:glycerol 1:1 (w/w) and 80:20 (v/v), toluene, ethanol, 2-MeTHF, THF, o-terphenyl, DCM; protonated, deuterated or any 1H fraction (`key@f`).
- `--level screen` (no g, no ESEEM). Step `t2_variants`: T2 for H/D molecule × H/D solvent.
- Report section "Before you go to the spectrometer" (`src/msq/experiment.py`): fields and widths at X/Q/W, π-pulse coverage, polarisation, triplet population, half-field line, deuteration gains, max spin concentration from instantaneous diffusion (Salikhov 1981), ¹⁴N ESEEM by band, and a "what to measure" table for every quantity not computed or approximate.
- TEMPO: deuterating the solvent ×9.3, the molecule only ×1.1 more. 1(c): solvent ×3.8, molecule a further ×2.6.
- T2 prediction test queued after the J runs (`scripts/ranking_test.py`): Canarie 2020 (TEMPO, d18-TEMPO), Jahn 2022 (d18-TEMPO vs [¹H], p = 0.65), Bahrenberg 2021 (3-maleimido-PROXYL, 5 protonation levels, W band). Clean molecule-vs-molecule data are scarce in open sources: the best pair (OX063 vs OX071 trityls) is 145 atoms with 12 S (~17 h per SCF here) and its data are a 300 MB Zenodo download (needs Shreya's OK).
- 81 tests pass (85 since 17 Dec evening).

### 17 Dec 2026, afternoon: weak-coupling J benchmark, para result
- 1,4-phenylene bis(verdazyl), X-ray geometry (COD 4023007), B3LYP/6-31G(d,p) cart, DF, Yamaguchi, stability-checked:
  HS ⟨S²⟩ 2.041, BS ⟨S²⟩ 1.047, **J = −44.3 cm⁻¹ vs −14.9 measured (×3.0 too large)**. Right sign.
- So the ×1.5 seen on the strongly coupled biverdazyl does not carry over to weak, through-π coupling: B3LYP's error grows when |J| is small. The J/BS-B3LYP interval must widen once meta is in.
- Methods paragraph on SMILES input and the planning sheet added to the paper; RDKit, ETKDG and geomeTRIC references (Crossref-checked) added.
- Meta running (started 14:17, ~3 h); T2 prediction test queued after it.

### 17 Dec 2026, evening: weak-coupling J benchmark done
- meta: HS ⟨S²⟩ 2.048, BS 1.043, **J = +36.0 cm⁻¹ vs +9.65 (×3.7)**; para −44.3 vs −14.9 (×3.0). Signs right.
- `accuracy.py` J/BS-B3LYP now ×0.25–1.1 with all three benchmarks. 1(c) J interval 2.37–10.42 cm⁻¹, gap 6.8–30 K; encoding and scorecard unchanged; ≥94 % triplet at 4 K.
- The experiment sheet now gives the gap and triplet population across the J interval and says B3LYP overestimates weak J.
- Paper: new subsection "Benchmark: weak J of two bis(verdazyl)s" (Table weakJ), accuracy table and encoding sentence updated. README accuracy row and layout updated.
- Next upgrade worth asking Shil about: a range-separated / higher-HF functional on the same three molecules (each run ~3–5 h here).

### 17 Dec 2026, 20:30: T2 prediction test done
- `scripts/ranking_test.py` → `results/ranking/ranking.md`, Fig. 10. Order right within each series (Spearman 1.0 for Jahn and Bahrenberg; Canarie pair equal in both).
- Protonated glass: pred/meas 0.75–1.57 (TEMPO short, PROXYL long). Deuterated glass, no CH3 (d18-TEMPO vs Jahn law): within 15 % to 10 M ¹H, then plateau ~32 µs (likely missing ²H quadrupole; our hypothesis). Deuterated glass with protonated CH3 (PROXYL): measured gain ×3 vs predicted ×10.8.
- `accuracy.py`: T2 split into 3 regimes + `t2_key()`; `solvents.proton_conc()`. Scorecard and planning sheet pick the regime per variant; sheet gives deuteration gains with benchmark ranges and a methyl warning. 1(c): verdicts unchanged, T2 2.6–6.5 µs protonated; deuterating the molecule is the step most likely to pay off (9 methyls).
- Paper: Sec. "Prediction test: T2 against three published series" (Table t2test, Fig. 10), accuracy table 3 T2 rows, 1(c) T2 text. README, notebook 06 updated. 85 tests pass.

### 18 Dec 2026
- Shreya: author order final (Satsangi, Debbarma, Shil); tectonic approved and installed (Homebrew; brew also cleaned old versions of libxrender, pcre2, xorgproto); co-author message drafted (`notes/coauthor_message_draft.md`, not sent); M06-2X J run approved.
- `paper/main.pdf` builds with `cd paper && tectonic -X compile main.tex`: 15 pages, no errors, no undefined refs, no overfull boxes. Fixes: \ket macro, encoding rule as display math, scorecard table (B) T2/tπ updated to 230–576 with caption note, CNOT braces, link colours.
- M06-2X J (grid level 4) on biverdazyl (planar), para, meta: `scripts/run_J_functional.py`, started ~10:20, log in results/biverdazyl/run.log and results/bisverdazyl/run_*.log, nohup in results/functional_test/. IJQC SI gives M06-2X J(1c) = 10.96 cm⁻¹, so an M06-2X factor would apply to a published 1(c) value directly.
- Pushed with Shreya's OK (18 Dec 2026): branch `v2` of github.com/shreyasat27/molecularspinqubit_computationalpipeline, folder `v2/` (commits 9944e25, 0e54534). main untouched. Not pushed: paper/, notes/, PLAN.md, sources/ (copyrighted papers), *.chk, results/functional_test/. Working clone in the session scratchpad (temporary); to update later, re-clone, rsync with the same excludes, commit, push.
- Merged with her OK (18 Dec 2026): main fast-forwarded to v2 (now 38ef4a3), so v2/ is on the front page; branch v2 kept, same commit. Links in paper, README and co-author message point to /tree/main/v2.
- 18 Dec 2026: plain-language notes for Chumuiria (her request; she sends them herself): `paper/notes_for_Chumuiria.tex` → `paper/notes_for_Chumuiria.pdf` (5 pages, two figures, 6 questions asking whether this is the right way forward). Not in the public repo.

### 18 Dec 2026, midday: BTurea as the measured biradical test (Shreya: "Yes, use BTurea")
- Literature search: no organic biradical has J, D, g, A, Tm and T1 all measured. BTurea (Hu et al. JCP 2008) has R, d (D_T = 52.8 MHz) and J = −20.5 MHz measured, same convention; verified in the paper (copy in sources/papers/). g/A fixed at TEMPO values there; no Tm/T1.
- New: `accuracy.J_FLOOR_CM` (1e-8 Eh ≈ 66 MHz) and `j_parameter()`: below it J is reported as an upper bound with unknown sign; planning sheet says so and suggests how to measure J. 86 tests pass.
- `results/bturea/preliminary.md`: UFF conformers R 11.7–11.9 Å vs 11.4 measured; encoding with measured values is intermediate (S–T0) at X band; the isotropic-g Δg in encoding.py is a gap (relative g-tensor orientation ignored).
- `scripts/screen_bturea.py` queued (pid 5815) to start when the M06-2X chain ends; estimated 6–10 h with 4 threads; writes results/bturea/comparison.md.
- Still to read: Sato et al. JPCB 112, 2818 (2008), PMC2731549 (Rajca/Eaton diradical T1/Tm) — needs Shreya to download (CAPTCHA).
- 18 Dec afternoon: encoding.py now uses g along the field per centre (+ `delta_g_powder`, orientation warning); applicability notes the triplet-g / Δg = 0 limitation and how to get site g. BTurea with measured tensors: S–T0 at 0.34–5 T (results/bturea/preliminary.md). 87 tests pass.
- 18 Dec ~12:00: M06-2X biverdazyl J = −579.5 cm⁻¹ (B3LYP −568.8, expt −380): no better. Para/meta M06-2X continuing.
- 18 Dec: `scripts/fig0_structures.py` → figures/fig0_structures.{pdf,png} (1(c), BTurea, para/meta bis(verdazyl), biverdazyl, TEMPO, maleimido-PROXYL; SMILES checked against geometry files). Added to main.tex (Validation intro, fig:mols). New `paper/notes_for_Dr_Shil.{tex,pdf}` (6 pp): Chumuiria's notes + figure + answers to her comments (T2 method, run time, other molecules, CASSCF) + questions for Dr Shil incl. affiliations. Shreya sends it herself.

- 18 Dec 17:10 — Laptop to be shut down at ~18:00, which kills the M06-2X chain (para BS stability step running since 12:41) and the BTurea queue. Added `restart=True` to `run_bs` (reloads hs/bs checkpoints after checking same atoms, basis, spin and coordinates; test added, 88 pass) and `scripts/resume_queue.sh` to restart everything. Para M06-2X J from the saved checkpoints, before the stability check: −43.5 cm⁻¹ (B3LYP −44.25, measured −14.9).

- 19 Dec 13:40 — By Shreya's choice: stopped the para M06-2X run during its BS stability check (~7 h CPU), recorded the converged pre-stability J = −43.51 cm⁻¹ in `results/bisverdazyl/J_para_M06-2X_prestability.json` (B3LYP −44.25, expt −14.9), skipped meta M06-2X. Conclusion: M06-2X does not fix BS-DFT J (biverdazyl −579.5 vs −380; para −43.5 vs −14.9) → CASSCF/NEVPT2 next. BTurea screen started 13:40 (pid 19041, `results/bturea/nohup.out`), geometry optimisation first.

- 20 Dec 11:10 — BTurea: optimisation finished 19 Dec 18:09 (30 steps, 4.5 h). Exchange was looping in the BS stability check: for uncoupled radicals the "instability" is a flat mode, so following it gains nothing (E_BS = E_HS = −1190.35109593 Eh) and it was re-checked at ~2 h per pass. `run_bs` now stops once following gains < 10× the SCF tolerance; new `Pipeline.bs_stability` flag (False for BTurea, recorded in exchange.json). Restarted from saved geometry/SCF with `scripts/resume_bturea.sh` (exchange and hyperfine/ZFS/g side by side). 88 tests pass.

- 20 Dec 11:25 — With Shreya's OK ("now push it to github, also make a website"): pushed e4247df to main. Added the `msq` command (check / values / plan / screen / compare), `HANDBOOK.md`, and a website at https://shreyasat27.github.io/molecularspinqubit_computationalpipeline/ (GitHub Pages from `docs/`, built by `scripts/build_site.py <repo>/docs` from `site/`; runs `msq.quick` in the browser with Pyodide, sends no data). Result folders now refuse a different molecule and recompute T2 at a new field. Scorecard core needs numpy only. 107 tests pass here and in a clean environment; the published pip command was tested on this Mac. Not pushed: paper/, notes/, PLAN.md, sources/, *.chk, results/bturea (still running). No licence chosen yet.

- 20 Dec 11:30 — MIT licence chosen by Shreya; added for v2 and the website and pushed. gen_vind credited to pyscf-properties (Apache 2.0). Co-authors still to be told.

- 20 Dec 12:40 — CORRECTION to the 11:10 entry. The BTurea "instability" was not a flat mode. The 11:01 restart (stability check off) converged to an excited state (E_BS 67.4 mEh above the triplet, no net spin on either nitroxide, J = +14684 cm⁻¹: meaningless, kept in results/bturea/wrong_state_20Dec). Cause: `bs_guess_from_hs` always mixed the two SOMOs by 45° before Boys localisation, which delocalises a pair that is already localised (separated radicals), and took the two highest alpha orbitals as the SOMOs. Yesterday's stability check had repaired this, reaching −1190.35109593 Eh. Fixed: magnetic pair from corresponding orbitals, rotation scanned for the largest separation; a J flagged unreliable is no longer used in the scorecard or the report; checkpoint restart rejects excited states. 112 tests pass. Earlier J results (1(c), verdazyls) had opposite ring/site spins and are not affected by this failure. BTurea exchange rerunning. The fix is NOT on GitHub yet.

- 20 Dec 12:35 — Second fix (local, not on GitHub): for biradicals DFT gives the hyperfine for total spin S = 1, half the one-radical coupling. The scorecard used it as the one-radical value (encoding scale 2× too small) and the report halved it again (hyperfine extent 2× too small). Both corrected; 1(c) report regenerated: A_max 27.3 → 54.5 MHz, hyperfine extent 99 → 197 MHz, all five verdicts unchanged; T2 and ESEEM used the S = 1 tensor correctly and do not change. BTurea: 42.1 → 84.1 MHz per nitroxide (TEMPO 84.4). Website 1(c) example updated in scripts/build_site.py. 113 tests pass.

- 20 Dec 12:40 — BTurea complete (results/bturea/comparison.md). R 11.79 Å vs 11.4 ± 0.2; |D_T| 48.3 vs 52.8 ± 2.9 MHz; T2 3.5 µs (2.1–5.3) in protonated glass, no measured value. J: E_BS − E_HS = −3.3e-9 Eh, i.e. −21.9 MHz nominally, next to −20.5 measured, but this is ~3× the SCF threshold and below our 1e-8 Eh floor: report ONLY |J| < 66 MHz, never as agreement. Final BS state has ∓0.98 spin per nitroxide, ⟨S²⟩ 1.007, same energy as the state reached by stability following on 19 Dec; stability not rechecked. Added to the D accuracy entry, README, handbook, paper (new subsection). Not on GitHub: these results, the J-guess fix and the hyperfine fix.

- 20 Dec — With Shreya's OK: pushed 6ff022c (J guess fix, biradical hyperfine fix, BTurea results); live site verified identical to the build. Paper draft, notes, PLAN, sources still private.

- 20 Dec 16:30 — CASSCF/NEVPT2 started (src/msq/dft/multiref.py, scripts/run_multiref_J.py, results/multiref). Biverdazyl, planar geometry, measured −380 cm⁻¹, B3LYP −569, M06-2X −579:
  - CAS(2,2): CASSCF −179, NEVPT2 −713.
  - CAS(14,8) and CAS(14,10): CASSCF did NOT converge (active orbitals with occupation > 1.999 rotate freely into the core). No usable J; the +120 cm⁻¹ from (14,8) is meaningless.
  - CAS(6,6), chosen by natural occupations 0.02–1.98 of the (14,10) space, not by agreement with experiment: converged in 3 min; CASSCF −582, NEVPT2 −481.
  - PySCF singlet solver returns an ionic state when S and T are degenerate (small CI spaces); fixed with davidson_only, plus a lowest-root check.
  - 16:32: automatic orbital choice (`auto`: pi projection → CASCI(14,10) occupations → CAS(6,6)) gives the same J, −481.43, in 4.5 min. Error ×1.27 vs ×1.50 for B3LYP. One molecule only, bridge orbitals not active, (14,10) not converged: not yet an accuracy claim. Para/meta need about 5–6 GB RAM (Mac has 8) and 6 GB disk; rough 1.5–3 h each. Needs Shreya's OK. Not on GitHub.
- 20 Dec 18:45 — First para CASSCF run (17:43) stopped at 18:37 with the disk full: PySCF's CASSCF writes 11.6 GB of (Q|pq) on top of the 5.8 GB factor file. New `src/msq/dft/fastdf.py` builds the same integrals in one pass without the extra file and on all cores; matches PySCF to 1e-8 (test), biverdazyl J identical (−481.43) in 88 s instead of 263 s. ROHF checkpoint now saved. Deleted four temp files (19.5 GB) left by my own stopped runs of 18 Dec (para M06-2X) and 19 Dec (BTurea). Para restarted 18:40.
- 20 Dec 19:35 — **Para (X-ray geometry, measured −14.9 cm⁻¹): CAS(6,6) CASSCF −16.52, NEVPT2 −18.74 cm⁻¹** (×1.26; B3LYP −44.25 = ×3.0, M06-2X −43.5 = ×2.9). Same automatic orbital rule as biverdazyl, converged, 21 min after the ROHF, 2.7 GB peak. Biverdazyl ×1.27. Two molecules, both antiferromagnetic: the ferromagnetic case (meta, +9.65) is the next test, then 1(c). Phenylene pi orbitals are not active; strongly contracted NEVPT2, 6-31G(d,p). ROHF: target loosened to 1e-6 (DIIS stalled near 1e-7 and fell back to the slow second-order solver). SIGTERM now cleans the temp file. Not on GitHub.
- 20 Dec 20:42 — **Meta (X-ray geometry, measured +9.65): CAS(6,6) CASSCF +7.17, NEVPT2 +6.43 cm⁻¹** (×0.67; B3LYP +35.97 = ×3.7). Sign right. Summary of CASSCF(6,6)/NEVPT2 on the three verdazyls: ×1.27, ×1.26, ×0.67, against ×1.5, ×3.0, ×3.7 for B3LYP. Two AF values too large, the FM one too small: shift of −3 to −4 cm⁻¹ on para and meta, possibly the missing bridge pi orbitals (not tested). Next: 1(c), nitroxide pi space (N–O pi and pi* per radical), needs her OK. Not on GitHub.
- 20 Dec 21:55 — **1(c) (UM06 geometry, no measured J): CAS(6,6) CASSCF +2.26, NEVPT2 +1.87 cm⁻¹**; B3LYP +9.47 at the same geometry. Same automatic rule: pi set O–N–C=N of each imino nitroxide, CASCI(10,8) → CAS(6,6); converged; 33 min. On para and meta the method was 3.2–3.8 cm⁻¹ too negative, so the true J could be up to about +6; a small positive J is the best reading, sign likely but not proven. Two methods agree on triplet ground state. v1's 2.81 cm⁻¹ is close by coincidence: it still has no source. 2J = 112 GHz (5.4 K) instead of 568 GHz (27 K). Scorecard, paper, README not yet changed. Not on GitHub.
- 21 Dec — NEVPT2 added to the pipeline and paper (local only): `Pipeline(nevpt2=True)` / `msq screen --nevpt2` runs step `exchange_nevpt2` (spin_sites → pi weights > 0.5 → CASCI natural occupations 0.02–1.98 → SA-CASSCF + SC-NEVPT2) and the scorecard then uses it with accuracy 'J/CASSCF-NEVPT2' (×0.75–1.6, +0–4 cm⁻¹). 1(c) report regenerated: J 1.87 (1.40–5.87), gap 5.4 K, triplet 92 % at 4 K, verdicts and bounds unchanged. Website 1(c) example J 3.6 ± 2.2. Paper: abstract sentence, new subsection + Table (tab:nevpt2), accuracy row, Angeli 2001 citation, outlook. README/HANDBOOK updated. 124 tests.
- 21 Dec — With Shreya's OK: pushed 27b8d90 (NEVPT2 option, benchmarks, 1(c) report, docs, website 1(c) J 3.6 ± 2.2). Paper draft and notes still private.
