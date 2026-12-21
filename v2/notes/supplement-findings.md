# Spin-qubit v2: findings from the planning step (12 Dec 2026)

The full plan is PLAN.md in the v2 session's folder. These are the facts other sessions should know.

## 1. The citation for 1(c) mixes up two papers

Checked on Crossref:

- **Paper A:** Bhattacharya, Panda, Shil, Goswami & Misra, PCCP 14, 6905 (2012), doi:10.1039/c2cp00053a. This uses B3LYP.
- **Paper B:** Bhattacharya, Shil, Misra, Bytautas & Klein, IJQC 115, 1561–1572 (2015), doi:10.1002/qua.24981. The supplement `qua24981-sup-0001-suppinfo.doc` belongs to this paper.

## 2. The supplement's tables do not contain J = 2.81 cm⁻¹ for 1(c)

All values use the 6-31G(d,p) basis.

| Table | Functional | J(1c), cm⁻¹ |
|---|---|---|
| S1 | M05 | 2.20 |
| S2 | M05-2X | 6.58 |
| S3 | M06-L | 6.59 |
| S4 | M06 | 13.16 |
| S5 | M06-2X | **10.96** |
| S6 | M06-HF | 2.20 |
| S7 | B3LYP? | 6.16 |
| S8 | PBE0 | 13.14 |
| S9 | BP86 | 48.33 |

- The earlier note said "M06-2X 6.16". That is wrong: 6.16 is in Table S7, which is probably B3LYP.
- The energies are printed to 1e-5 Eh, which is 2.2 cm⁻¹. That gives the literature J values an uncertainty of roughly ±2 cm⁻¹.
- J = 2.81 probably comes from Paper A. We need that PDF.
- Tables S1–S7 are stored as UTF-16 text in the .doc, so `strings` alone misses them. Decode the runs as UTF-16LE.

## 3. Composition of 1(c)

- 67 atoms, C25H32N6O4, 256 electrons.
- Geometry blocks are given at the M05, M05-2X, M06-L, M06, M06-2X and M06-HF levels, plus triplet-optimised geometries at BP86 and PBE.

## 4. Errors found in v1

- 84 GHz is J, not 2J; the gap 2J is 168.5 GHz (8.09 K).
- The ground state is a triplet, not a doublet.
- 168 GHz is outside v1's own 1–100 GHz window.
- S↔T is not an allowed microwave transition.
- v1's DFT gap is closed-shell vs triplet, with no broken symmetry and no Yamaguchi correction. That probably explains the cryptochrome value of −4984 cm⁻¹.

## Update 12 Dec 2026: the IJQC 2015 main text (Jvalue_bhattacharya2015.pdf)

- Table 2:
  - UM06/6-311++G(d,p) gives J(1c) = 13.1 cm⁻¹.
  - UB3LYP/6-311++G(d,p), taken from PCCP 2012 (ref. 59), gives J(1c) = **2.2 cm⁻¹**.
- Table 5 at 6-31G(d,p): M06 gives J(1c) = 13.2 and B3LYP gives 6.2. This confirms that SI Table S7 is B3LYP.
- 2.81 cm⁻¹ is in neither paper's tables that we have. It may be a solvent-model value from PCCP 2012, which we still need.
- The paper proposes M06-L and M06 as its benchmark functionals. Calculations were run in Gaussian 09.
- The B3LYP geometry is not in the SI.
- Files are now in ~/Desktop/Molecular_Qubit (PLAN.md, SOURCES.md, sources/, notes/).
