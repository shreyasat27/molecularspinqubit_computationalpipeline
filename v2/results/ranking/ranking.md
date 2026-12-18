# T2 prediction test against open measurements

| Set | Case | Field (T) | T2 predicted (µs) | T2 measured (µs) | pred/meas |
|---|---|---|---|---|---|
| Canarie 2020 | canarie_TEMPO | 1.18 | 3.27 | 4.33 | 0.75 |
| Canarie 2020 | canarie_d18TEMPO | 1.18 | 3.28 | 4.23 | 0.78 |
| Jahn 2022 | d18-TEMPO [1H]=111.4 M | 1.20 | 3.28 | 4.35 | 0.75 |
| Jahn 2022 | d18-TEMPO [1H]=30 M | 1.20 | 10.88 | 10.19 | 1.07 |
| Jahn 2022 | d18-TEMPO [1H]=10 M | 1.20 | 23.68 | 20.82 | 1.14 |
| Jahn 2022 | d18-TEMPO [1H]=3 M | 1.20 | 32.01 | 45.54 | 0.70 |
| Jahn 2022 | d18-TEMPO [1H]=1 M | 1.20 | 32.19 | 93.0 | 0.35 |
| Bahrenberg 2021 | PROXYL 100 % protonated | 3.38 | 3.37 | 2.14 | 1.57 |
| Bahrenberg 2021 | PROXYL 75 % protonated | 3.38 | 4.20 | 2.72 | 1.55 |
| Bahrenberg 2021 | PROXYL 50 % protonated | 3.38 | 6.18 | 3.31 | 1.87 |
| Bahrenberg 2021 | PROXYL 25 % protonated | 3.38 | 11.19 | 4.29 | 2.61 |
| Bahrenberg 2021 | PROXYL 0 % protonated | 3.38 | 36.48 | 6.4 | 5.70 |

- Within-series Spearman ρ (the meaningful ranking test): Jahn 2022 1.00, Bahrenberg 2021 1.00. The two Canarie points are equal within error in both prediction and measurement.
- Pooled over all 12 points: ρ = 0.62 (p = 0.033); not meaningful on its own, because field, temperature and solvent differ between series.
- Predicted/measured: median 1.10, range 0.35–5.70.
- Jahn 2022 power law T2 ∝ [1H]^p: predicted p = -0.49, measured −0.65 ± 0.05 (their own CCE −0.639).
- Jahn 'measured' values are their fitted law 93 µs·[1H/M]^−0.65 (93 ± 10 µs at 1 M; the text gives ~70 µs there), not single points.
- Regimes (see src/msq/accuracy.py): protonated glass ≥ 80 M 1H, pred/meas 0.75–1.57; deuterated glass, no protonated methyls, 0.35–1.14; deuterated glass with protonated methyls, 1.87–5.70.
