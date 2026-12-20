# Sources and resources

This list says where each file in this folder came from. Any number used in v2 must cite one of these sources by table or page.

## Papers on diradical 1(c)

| Key | Reference | File here | Status |
|---|---|---|---|
| **IJQC2015** | D. Bhattacharya, S. Shil, A. Misra, L. Bytautas, D. J. Klein, *Int. J. Quantum Chem.* **115**, 1561–1572 (2015). doi:10.1002/qua.24981 | `Jvalue_bhattacharya2015.pdf` (main text, added by Shreya) | Have it |
| **IJQC2015-SI** | Supporting information for IJQC2015 | `sources/papers/qua24981-sup-0001-suppinfo.doc` (copy of `~/Downloads/…`) | Have it. Text extracted to `sources/extracted/` |
| **PCCP2012** | D. Bhattacharya, A. Panda, S. Shil, T. Goswami, A. Misra, *Phys. Chem. Chem. Phys.* **14**, 6905 (2012). doi:10.1039/c2cp00053a | — | **Missing.** This is the probable source of the B3LYP values and maybe of J = 2.81 cm⁻¹ |
| JPPA2011 | D. Bhattacharya, S. Shil, A. Misra, *J. Photochem. Photobiol. A* **217**, 402 (2011) | — | Related; optional |

What IJQC2015 contains:

- **Hamiltonian and J.** Eq. 1 is H = −2J S1·S2, Eq. 2 is E(S=1) − E(S=0) = −2J, and Eq. 3 is Yamaguchi's J.
- **Table 2.** M06 and B3LYP (ref. 59 = PCCP2012) at 6-311++G(d,p).
- **Table 3.** ΔJ for 9 functionals.
- **Table 5.** M06 and B3LYP J at 6-31G(d,p).
- **SI.**
  - Tables S1–S9 list energies, ⟨S²⟩ and J for each functional.
  - Table S10 lists total energies.
  - The XYZ geometries are given for 6 Minnesota functionals plus BP86 and PBE (triplet).

The SI tables S1–S7 are stored as UTF-16 text inside the .doc, so `strings` alone misses them. Use `sources/extracted/supplement_utf16_text.txt`.

## Shreya's v1 internship work (MAHE, Aug–Nov 2025)

- `sources/v1_pipeline_repo/`: a clone of https://github.com/shreyasat27/molecularspinqubit_computationalpipeline (commit 9c1056c, cloned 12 Dec 2026). It contains:
  - `Report.pdf` (11 Nov 2025) and `References.pdf`;
  - the notebooks (`Final_ver.ipynb` is the main one);
  - the MATLAB T1/T2 scripts.
- Treat these as the *v1 being corrected*, not as a source of parameters.

## Methods to cite (not yet downloaded)

- **Yamaguchi BS-DFT formula:** K. Yamaguchi *et al.*, original papers to be pinned down when writing.
- **T1 (proper methods), cited only as such:**
  - A. Lunghi, *Sci. Adv.* **8**, eabn7880 (2022), doi:10.1126/sciadv.abn7880.
  - R. Nabi *et al.*, *JACS* (2023), doi:10.1021/jacs.3c06015.
  - S. Mondal & A. Lunghi, *JACS* **144**, 22965 (2022), doi:10.1021/jacs.2c08876.
- **DiVincenzo criteria:** D. P. DiVincenzo, *Fortschr. Phys.* **48**, 771 (2000).
- **Codes:** PySCF, pyscf-properties, QuTiP 5 and PyCCE. Their citation papers will be added once installed.
- **Functional choice for J:** D. Cho *et al.*, *J. Chem. Phys.* **142**, 024318 (2015). This is IJQC2015's ref. 45, showing that low-HF-exchange functionals best reproduce experimental J in nitroxide diradicals. It may also give us an **experimental-J benchmark set**.

## Benchmarks: measured values (in `msq.literature.BENCHMARKS`; checked against the source text on 15 Dec 2026)

| Key | Reference | File here | Values used |
|---|---|---|---|
| **Brook1996** | D. J. R. Brook, H. H. Fox, V. Lynch, M. A. Fox, *J. Phys. Chem.* **100**, 2066 (1996). doi:10.1021/jp951573e | `sources/papers/benchmarks/Brook1996_JPC_biverdazyl.pdf` | Tetramethyl-dioxo-biverdazyl (30 atoms): singlet ground state with the triplet 760 cm⁻¹ above, so J = −380 cm⁻¹ in our convention; \|D\| = 0.038 cm⁻¹, E = 0.0016 cm⁻¹ (frozen CHCl₃). The X-ray structure is planar, while the paper suggests the molecule is twisted in solution. |
| **Canarie2020** | E. R. Canarie, S. M. Jahn, S. Stoll, *J. Phys. Chem. Lett.* **11**, 3396 (2020). doi:10.1021/acs.jpclett.0c00768 | `…/Canarie2020_JPCL_Tm.pdf` | Hahn-echo T_M at 20 K, ~33 GHz, 1:1 H₂O:glycerol: TEMPO 4.33 µs (x = 2.77); d18-TEMPO 4.23 µs; perdeuterated trityl 5.37 µs. The paper itself uses CCE. |
| **Jahn2022** | S. M. Jahn, E. R. Canarie, S. Stoll, *J. Phys. Chem. Lett.* **13**, 5474 (2022). doi:10.1021/acs.jpclett.2c00939 | `…/Jahn2022_JPCL_Tm_protons.pdf` | d18-TEMPO: T_M = 93 ± 10 µs × ([¹H]/M)^(−0.65 ± 0.05); [¹H] = 111.4 M in natural-abundance 1:1 water:glycerol |
| **Gurgenidze2025** | A. Gurgenidze, A. I. Krylov, S. Takahashi, *J. Phys. Chem. Lett.* **16**, 5906 (2025). doi:10.1021/acs.jpclett.5c00677 (open access, PMC12183725) | not downloaded; values read from the PMC article page on 16 Dec 2026 | Table 1, TEMPO "experimental values under ambient conditions": g = 2.00955, 2.00632, 2.00240; ¹⁴N A = 19.2, 19.2, 98.1 MHz. The page does not name the primary measurement; trace it before submission. Their CCSD g: 2.01020, 2.00643, 2.00229. Used for the g and hyperfine benchmark (`results/gtensor/tempo.json`). |
| **Gilroy2007** | J. B. Gilroy, S. D. J. McKinnon, P. Kennepohl, M. S. Zsombor, M. J. Ferguson, L. K. Thompson, R. G. Hicks, *J. Org. Chem.* **72**, 8062 (2007). doi:10.1021/jo7014449 (paywalled) | Crystal structures `results/bisverdazyl/cif/4023007.cif` (para), `4023008.cif` (meta), downloaded from COD on 17 Dec 2026 | J values read from Gilroy's open PhD thesis (U. Victoria 2008, ch. 4, dspace.library.uvic.ca/items/761a1ddf-7531-4b88-9807-27dd936334ef) and confirmed by Bodzioch et al., *J. Org. Chem.* **89**, 6306 (2024), doi:10.1021/acs.joc.4c00303 (open, PMC11077500). Printed with H = −J S1·S2. para: −29.73(3) cm⁻¹ (SQUID, crystal) and −30.0(14) cm⁻¹ (half-field EPR, frozen toluene) → J = −14.9 cm⁻¹ in H = −2J S1·S2. meta: +19.3(17) cm⁻¹ (SQUID, 10 wt% in PVC, mean-field zJ′ = −1.0 cm⁻¹) → +9.65 cm⁻¹. Cross-check: the introduction of Bodzioch 2024 quotes J = −43.3(20) and +27.6(25) cal mol⁻¹ for these two compounds (their IVa/IVb, ref. 42) = −15.1 and +9.65 cm⁻¹, matching our H = −2J values. Bodzioch gives no computed J for them; a lead for published B3LYP values is Bhattacharya & Misra, J. Phys. Chem. A 113, 5470 (2009), not read. The journal article itself was not read (paywall): check before submission. Weak-coupling J benchmark (`scripts/run_bisverdazyl.py`). |

Still missing:
- TEMPO frozen-solution g and A principal values from a primary source. A lead is J. Phys. Chem. Lett. 16, 5906 (2025), Table 1, which cites one; it is not yet read.
- The nine Cho et al. 2015 molecules (paywalled).
- An OX063 T_M.

## Methods and software added 16–17 Dec 2026

| Key | Reference | Use |
|---|---|---|
| **Koseki1992** | S. Koseki, M. W. Schmidt, M. S. Gordon, *J. Phys. Chem.* **96**, 10768 (1992). doi:10.1021/j100205a033 | Effective nuclear charges for one-electron spin–orbit coupling (Z ≤ 10), as implemented in pyscf-properties |
| **pyscf-properties** | github.com/pyscf/properties, commit 4eee5a430fb47eca5962f36fdcaf75c2b87e7ede (installed 16 Dec 2026 with Shreya's approval) | g tensor and hyperfine; open-shell response patched in `msq.dft.properties` |
| **MolForge** | github.com/LunghiGroup/MolForge (GPL-3, manual v1.0.0-beta read 16 Dec 2026); Lunghi, *Sci. Adv.* **8**, eabn7889 (2022) | Assessed for T₁ (spin–phonon Redfield + Raman) and electron spin–spin decoherence; not installed. Needs a crystal structure, periodic phonons and spin-Hamiltonian derivatives. |

## Benchmarks: earlier candidate list

- TEMPO: g, A(¹⁴N), T_m.
- A trityl (e.g. OX063): g, T₂.
- A nitroxide or nitronyl-nitroxide biradical with measured J. Candidates are in Cho *et al.* 2015, or ask Dr Shil.

## Working notes

The plan, the list of v1 corrections, the notes on what the SI does and doesn't contain, and the questions for the co-authors are kept in the authors' working folder (`PLAN.md`, `notes/`) and are not part of the public repository.

## Added 17 Dec 2026: experiment planning and the T2 prediction test

| Key | Reference | Use |
|---|---|---|
| **Bahrenberg2021** | T. Bahrenberg, S. M. Jahn, A. Feintuch, S. Stoll, D. Goldfarb, *Magn. Reson.* **2**, 161 (2021). doi:10.5194/mr-2-161-2021 (open) | Table 2: 3-maleimido-PROXYL Tm 2.14, 2.72, 3.31, 4.29, 6.4 µs at 100/75/50/25/0 % solvent protonation, 80:20 (v/v) water:glycerol, 94.9 GHz, 25 K, 100 µM. Table 2 values checked in the journal's own xlsx of the table on 17 Dec 2026 (stretch exponents 2.01, 2.11, 1.99, 1.91, 0.65). `scripts/ranking_test.py` |
| **Canarie2020** (already cited) | Fig. 3: TEMPO 4.33 µs, d18-TEMPO 4.23 µs, Q band, 20 K | `scripts/ranking_test.py` |
| **Jahn2022** (already cited) | Fig. 3 caption: d18-TEMPO Tm ∝ [¹H]^−p, p = 0.65 ± 0.05 (their CCE 0.639); fit value Tm,1M = 93 ± 10 µs (text: decay timescale ~70 µs at 1 M, ~5 µs at 111.4 M); 5 µM, 1.2 T / 33.8 GHz, 20 K, 1:1 w/w. Checked on PMC9503049 on 17 Dec 2026 | `scripts/ranking_test.py` |
| **Salikhov1981** | K. M. Salikhov, S. A. Dzuba, A. M. Raitsimring, *J. Magn. Reson.* **42**, 255 (1981). doi:10.1016/0022-2364(81)90216-x | Instantaneous diffusion, 1/T_ID = (π μ0 g² μB² / 9√3 ħ) C; recommended maximum spin concentration (`src/msq/experiment.py`) |
| **Meija2016** | J. Meija et al., *Pure Appl. Chem.* **88**, 293 (2016). doi:10.1515/pac-2015-0503 | Natural abundances used to choose bath isotopes (¹H, ¹⁴N, ¹⁹F, ³¹P, ¹¹B) |
| PubChem densities | CIDs 1140, 702, 7301, 8028, 6766, 6344, 962, 753 (CRC / Merck / NIOSH values as quoted there), read 17 Dec 2026 | Solvent ¹H concentrations (`src/msq/solvents.py`); 2-MeTHF and o-terphenyl densities have no primary source on PubChem |
| **Gilroy2007**, **Bodzioch2024** | see the benchmarks table above | weak-coupling J benchmark |

| **RDKit**, **Riniker2015ETKDG**, **Wang2020ETKDGv3** | RDKit 2026.09.3 (rdkit.org); S. Riniker, G. A. Landrum, *J. Chem. Inf. Model.* **55**, 2562 (2015), doi:10.1021/acs.jcim.5b00654; S. Wang, J. Witek, G. A. Landrum, S. Riniker, *J. Chem. Inf. Model.* **60**, 2044 (2020), doi:10.1021/acs.jcim.0c00025. Checked on Crossref 17 Dec 2026 | SMILES → 3D conformers (`MoleculeSpec.from_smiles`) |
| **Wang2016geomeTRIC** | L.-P. Wang, C. Song, *J. Chem. Phys.* **144**, 214108 (2016), doi:10.1063/1.4952956. Checked on Crossref 17 Dec 2026 | Geometry optimisation (`Pipeline.opt`) |

## Added 18 Dec 2026: BTurea, the measured biradical test case

| Key | Reference | Use |
|---|---|---|
| **Hu2008** | K.-N. Hu, C. Song, H.-h. Yu, T. M. Swager, R. G. Griffin, *J. Chem. Phys.* **128**, 052302 (2008). doi:10.1063/1.2816783 (Crossref-checked). Read in the copy hosted by the Swager group (web.mit.edu/tswager/.../229-biradicalDNP-linshape.pdf), kept locally in `sources/papers/` (not redistributed) | BTurea = N,N′-bis(TEMPO-4-yl)urea, C19H36N4O3, 62 atoms. Eq. 2: H = … + D(3S1zS2z − S1·S2) − 2J S1·S2, i.e. our convention. Table I: R = 11.4 ± 0.2 Å; g/A relative Euler angles 128°, 29°, 120°; dipole orientation 85°, 175° (±10°); **J = −7.3 ± 0.5 G** (= −20.5 ± 1.4 MHz at 2.807 MHz/G, footnote c; antiferromagnetic); Γ = 2.5 G. Table II: **d = 35.2 ± 1.9 MHz** with d = 52 160/R³ (MHz, Å). For a pair, D(3S1zS2z − S1·S2) = (D/2)(3Sz² − S²), so the triplet ZFS is D_T = 1.5 d ≈ 52.8 MHz. Solution spectrum (Fig. 4): \|J\| = 7.7 G. Powder spectra: ¹⁵N,²H-labelled biradicals, 0.5 mM in d6-DMSO/D2O 60:40 w/w, 9 GHz at 77 K and 140 GHz at 20 K. g and A were fixed at TEMPO values (¹⁵N: Azz 51.39 G), not fitted, so they do not test our g/A. No Tm or T1. |
