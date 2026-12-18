# Biverdazyl J benchmark (B3LYP/6-31G(d,p) cart, Yamaguchi, density fitting)

Molecule: 1,1',5,5'-tetramethyl-6,6'-dioxo-3,3'-biverdazyl (C8H12N8O2).
Geometry: UB3LYP/6-31G(d,p) triplet optimisation, inter-ring dihedral fixed at 180° (`opt_triplet_B3LYP.xyz`); twisted geometries rotate one ring rigidly.
Experiment: J = −380 cm⁻¹ (S–T gap 760 cm⁻¹, crystal, half-field EPR vs T; Brook et al., J. Phys. Chem. 100, 2066 (1996)). The crystal is planar.

| Twist | E_HS (Eh) | ⟨S²⟩_HS | E_BS (Eh) | ⟨S²⟩_BS | J (cm⁻¹) |
|---|---|---|---|---|---|
| 0°  | −900.438161 | 2.033 | −900.440779 | 1.023 | −568.8 |
| 30° | −900.438830 | 2.035 | −900.440102 | 1.046 | −282.5 |
| 60° | −900.437817 | 2.038 | −900.438631 | 1.036 | −178.2 |

All BS solutions are stability-checked (`stability=True`) and lie below the triplet.
At the planar (crystal-like) geometry B3LYP overestimates |J| by ×1.5.
Superseded runs without stability following (twist 30 and 60 converged to an excited BS state above the triplet) are in `superseded/`.
