# Scorecard, diradical 1(c), literature J (no T2 yet)

| # | Criterion | Observable | Value (bounds) | Threshold | Verdict |
|---|---|---|---|---|---|
| 1 | Well-characterised qubit | qubit line frequency | 8.33 – 9.23 GHz | 1–100 GHz and isolated ≥ 10× Rabi | **pass** |
| 2 | Initialisation | thermal polarisation of qubit pair at 4 K | 0.0499 – 0.0553  | ≥ 0.5 | **fail** |
| 3 | Long decoherence time | T2 / t_pi | n/a  | ≥ 10000 | **uncertain** |
| 4 | Universal gates | pi-pulse F_avg; 2-qubit mechanism | n/a  | F ≥ 0.999; CZ available | **uncertain** |
| 5 | Qubit-specific measurement | single-molecule readout channel | n/a  | readout channel identified | **uncertain** |

## Parameters

```
J = 6.59 [0, 15.36] cm-1  (literature: Bhattacharya, Shil, Misra, Bytautas & Klein, IJQC 115, 1561 (2015), doi:10.1002/qua.24981: envelope over M05, M05-2X, M06-L, M06, M06-2X, M06-HF, B3LYP, PBE0 (6-31G(d,p)))
g1 = 2.002   (condition: free-electron g until DFT g)
g2 = 2.002   (condition: free-electron g until DFT g)
D = -0.5992 [-1.198, -0.2996] GHz  (computed: point dipole, UM06-2X SI geometry (nb 02))
E = 0 [0, 0.1997] GHz  (computed: point dipole gives E=0; delocalisation can give E <= |D|/3)
B = 0.34 T  (condition: X-band)
T = 4 K  (condition: liquid-helium pulsed EPR)
B1 = 0.00223 T  (condition: 16 ns free-spin pi pulse)
f_min = 1   (threshold: v1 report window 1–100 GHz (kept for continuity))
f_max = 100   (threshold: v1 report window)
isolation_factor = 10   (threshold: line separation >= 10x Rabi frequency to limit leakage (heuristic))
polarisation_min = 0.5   (threshold: majority thermal polarisation (heuristic))
coherence_ratio_min = 1e+04   (threshold: DiVincenzo 2000: decoherence/gate time ~1e4–1e5 for fault tolerance)
fidelity_min = 0.999   (threshold: single-qubit gate target (heuristic))
```
