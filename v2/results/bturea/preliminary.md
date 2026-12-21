# BTurea: preliminary checks (18 Dec 2026, before DFT)

Source of measured values: Hu et al., J. Chem. Phys. 128, 052302 (2008); see SOURCES.md.

- SMILES O=C(NC1CC(C)(C)N([O])C(C)(C)C1)NC1CC(C)(C)N([O])C(C)(C)C1 → C19H36N4O3, 62 atoms, 2 radical electrons (multiplicity 3 assigned).
- 200 ETKDGv3 conformers, UFF: N–O midpoint distance 5.7–11.9 Å over all conformers (most 9–11.9 Å); the 3 conformers within 3 kcal/mol have 11.7–11.9 Å (lowest 11.73 Å). Measured R = 11.4 ± 0.2 Å. Point-dipole d = 52040/R³ = 31–32 MHz vs 35.2 ± 1.9 MHz measured. UFF only: the DFT geometry and distributed-dipole D come from `scripts/screen_bturea.py`.
- J: measured −20.5 ± 1.4 MHz is below the BS-DFT resolution floor set today (1e-8 Eh ≈ 0.0022 cm⁻¹ ≈ 66 MHz), so the pipeline can only report |J| < 66 MHz. That is consistent with experiment, but it is not a test of the J value itself.
- Encoding with the measured values: C = max(|2J|, |D_T|) = max(41, 52.8) MHz = 52.8 MHz; X_d = A_max ≈ 98 MHz (¹⁴N, TEMPO-like) or 144 MHz (¹⁵N label used in the experiment) → C/X_d ≈ 0.54 or 0.37: intermediate ("S–T0") regime, not a triplet and not two independent qubits at X band.
- Gap found: the encoding module uses isotropic g, so Δg = 0 for two identical TEMPOs. The orientation-dependent Δg of two non-parallel nitroxides (up to ≈0.007 × 14 GHz/T × B; ≈0.5 GHz at 5 T / 140 GHz) is ignored. At high field it would dominate X_d and move BTurea to the two-qubit regime. To fix: use per-centre g tensors and their relative orientation (Table I gives the measured Euler angles 128°, 29°, 120°).

## Update, 18 Dec afternoon: orientation-dependent Δg (fixed in encoding.py)

`encoding.distinguishing_scale` now takes each centre's g tensor along the field (|g·n|) instead of its isotropic mean, and `delta_g_powder` gives the spread over orientations; `choose_encoding` warns if the frozen-solution spread crosses an encoding boundary. Test with the measured TEMPO g (2.0090, 2.0061, 2.0021) and Hu's relative Euler angles (128°, 29°, 120°; ZYZ assumed, ZXZ gives the same within 10 %), J = −20.5 MHz, D_T = 52.8 MHz, ¹⁴N A (scaled from the ¹⁵N values):

| Field | Δg over orientations (MHz) | Encoding |
|---|---|---|
| 0.34 T (X) | 0–17 | S–T0 (C/X_d = 0.51) |
| 1.2 T (Q) | 0–61 | S–T0 |
| 3.4 T (W) | 1–172 | S–T0 |
| 5.0 T (140 GHz) | 1–253 | S–T0 (worst orientation C/X_d ≈ 0.21) |

BTurea is an intermediate S–T0 pair at every field: the hyperfine (~100 MHz) and the coupling (~53 MHz) are of the same size. The pipeline's own DFT run will still use one triplet g (Δg = 0), so it reports this from the hyperfine alone; the applicability table now says so.
