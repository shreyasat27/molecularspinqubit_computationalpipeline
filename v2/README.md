# msq: is this organic radical worth trying as a spin qubit?

**[Open the website](https://shreyasat27.github.io/molecularspinqubit_computationalpipeline/)** to enter values you know and get a verdict, or read the **[handbook](HANDBOOK.md)** to compute them from a structure.

Shreya Satsangi, Chumuiria Debbarma, Suranjan Shil

```bash
pip install "msq[all] @ git+https://github.com/shreyasat27/molecularspinqubit_computationalpipeline#subdirectory=v2"
msq check                                                    # is everything installed?
msq values --g 2.0061 --A 98.1 --T2 4.33 --B 1.2 --T 20      # verdict from known values, in seconds
msq screen tempo 'CC1(C)CCCC(C)(C)N1[O]'                     # compute everything from a SMILES string
msq compare                                                  # one table of all finished molecules
```

This is version 2 of the MAHE internship pipeline (Aug–Nov 2025), rebuilt with tests, stated conventions and no placeholder numbers. [`SOURCES.md`](SOURCES.md) says where every number comes from.

**Convention:** H = −2J S₁·S₂, so the singlet–triplet gap is E(S) − E(T) = 2J.

## What you get

`msq screen` writes `results/screen/NAME/report.md` (and `summary.json` for scripts). The report always contains:
1. **Applicability:** the class of molecule, which observables it needs, which this pipeline computes, approximates or cannot compute, and what method would do better.
2. **Parameters:** every value with its source and an interval taken from our own benchmarks (`src/msq/accuracy.py`).
3. **Scorecard:** DiVincenzo criteria, pass / fail / uncertain over the whole parameter box.
4. **Before you go to the spectrometer:** resonance fields and spectral width at X/Q/W band, how much of the
   spectrum a π pulse covers, thermal polarisation, triplet population for biradicals, ¹⁴N echo modulation by
   band, T2 for protonated/deuterated molecule and solvent (is a deuterated synthesis worth it?), the highest
   spin concentration before instantaneous diffusion matters, and, for every quantity the pipeline cannot
   compute (T1, readout) or only approximates, the measurement that gets it.

## Scope and limits

**Computed (benchmarked):** organic radicals made of H, B, C, N, O, F, with one S = ½ centre (monoradical qubit) or two (biradical: triplet, S–T₀ or two-qubit encoding), up to about 100 atoms on this Mac. Dilute in a frozen glass at low temperature.

| Observable | Method | Accuracy on our benchmarks |
|---|---|---|
| Exchange J | BS-DFT B3LYP, Yamaguchi, stability-checked | biverdazyl −569 vs −380 cm⁻¹ (×1.5); weakly coupled bis(verdazyl)s −44.3 vs −14.9 and +36.0 vs +9.65 cm⁻¹ (×3–3.7), so interval ×0.25–1.1, sign right on all three; below 0.0022 cm⁻¹ (66 MHz) only an upper limit, as for BTurea (−20.5 MHz measured); M06 reproduces the published 1(c) value to 2 %. M06-2X is no better than B3LYP: −580 (biverdazyl) and −43.5 cm⁻¹ (para, before the stability check) |
| Exchange J, optional (`--nevpt2`) | SA-CASSCF + SC-NEVPT2 on the radical π orbitals, chosen automatically by natural occupation | biverdazyl −481 vs −380, para −18.7 vs −14.9, meta +6.4 vs +9.65 cm⁻¹: sign right on all three, measured value always 0–4 cm⁻¹ (×0.79–1.5) more positive, so interval ×0.75–1.6 widened upward by 4 cm⁻¹. 1(c): +1.9 cm⁻¹ (B3LYP +9.5). About 20–35 min for 65 atoms here; needs 8 GB RAM and ~10 GB free disk. Not yet tested on nitroxides |
| g tensor | B3LYP, Koseki one-electron SOC, CPKS | TEMPO: within 0.5 ppt on every component |
| Hyperfine | B3LYP Fermi contact + spin dipolar | TEMPO ¹⁴N: about 14 % too small (lower bound) |
| D (biradical) | distributed point dipoles over the DFT spin density | biverdazyl magnitude of D: 0.049 (planar), 0.043–0.034 (30–60° twist) vs 0.038 cm⁻¹ measured in solution; BTurea: 48.3 vs 52.8 ± 2.9 MHz (spin–spin distance 11.8 vs 11.4 ± 0.2 Å) |
| ¹⁴N ESEEM | CCE, full hyperfine + DFT quadrupole, no secular approximation | TEMPO: 0–40 % depth at X band (orientation-dependent); reported apart from T₂ |
| T₂ | PyCCE CCE-2 nuclear-spin bath, random solvent | Prediction test against 3 published series (`scripts/ranking_test.py`, Fig. 10): order right within every series. Protonated glass ×0.6–1.5 (TEMPO, d18-TEMPO, PROXYL); deuterated glass ×0.85–3 (d18-TEMPO, plateau below 10 M ¹H); deuterated glass with protonated methyls ×0.15–0.6 (PROXYL: real deuteration gains far smaller than predicted) |

**Approximate (computed, wider error, flagged):** second-row atoms (Si, P, S, Cl); radical centres closer than about 5 Å; molecules with methyl groups above about 50 K.

**Not computed (the report says what is needed):**
- Transition-metal and lanthanide qubits: g, D and hyperfine need multireference methods (CASSCF/NEVPT2, e.g. ORCA). You get a plan that says so, not numbers.
- Three or more radical centres.
- T₁: only a labelled toy model. Ab initio T₁ needs a crystal structure, phonons and spin–phonon couplings (e.g. MolForge, Lunghi group), which needs HPC.
- Readout: not a spin-Hamiltonian property.
- Electron-spin baths in concentrated crystals.

## Layout

| Path | What |
|---|---|
| `HANDBOOK.md` | Install, use, read the result, how far to trust it |
| `src/msq/cli.py` | The `msq` command |
| `src/msq/quick.py` | Known values in, verdict out (numpy only); the website runs this file |
| `site/`, `scripts/build_site.py` | The website and its build script |
| `src/msq/pipeline.py` | Driver: plan, cached DFT / g / hyperfine / D / CCE steps, report |
| `src/msq/applicability.py` | Molecule class, what it needs, what can be computed, cost estimate |
| `src/msq/accuracy.py` | Method accuracy from our benchmarks; turns computed values into intervals |
| `src/msq/solvents.py` | Solvents by proton concentration (with sources), deuteration levels such as `toluene-d` or `water_glycerol@0.25` |
| `src/msq/experiment.py` | "Before you go to the spectrometer" sheet: fields, widths, pulse coverage, spin state, deuteration gains, max concentration, what to measure |
| `src/msq/units.py` | Conversions (cm⁻¹, GHz, eV, K, Eh …), exchange conventions, Yamaguchi J and its rounding floor |
| `src/msq/params.py` | `Parameter`: value, interval, unit and source. A parameter without a source cannot be created. |
| `src/msq/hamiltonian.py` | Two-spin and one-spin Hamiltonians: exchange, Zeeman, ZFS, hyperfine, nuclear Zeeman, point-dipole D |
| `src/msq/zfs.py` | Spin–spin D from distributed point dipoles over the DFT spin density |
| `src/msq/spectrum.py` | Levels vs field, allowed transitions with matrix elements, Boltzmann populations |
| `src/msq/encoding.py` | Encoding choice: triplet sublevels, S–T₀, two weakly coupled S = ½, or single spin |
| `src/msq/dynamics.py` | Lindblad Rabi dynamics, π-pulse average gate fidelity (checked against QuTiP), CZ time |
| `src/msq/scorecard.py` | DiVincenzo criteria → pass / fail / uncertain, with bounds over all parameter-interval corners |
| `src/msq/dft/bs_dft.py` | Broken-symmetry DFT and Yamaguchi J |
| `src/msq/dft/multiref.py`, `fastdf.py` | CASSCF/NEVPT2 J: automatic π active space, state-averaged orbitals, NEVPT2 without the large disk files |
| `src/msq/dft/properties.py` | g tensor and hyperfine (pyscf-properties, with a fixed open-shell response) |
| `src/msq/decoherence/` | PyCCE wrapper and compatibility shim, solvent model, DFT hyperfine, T₁ toy model |
| `src/msq/supplement.py`, `literature.py` | IJQC 2015 SI geometries and literature values with citations |
| `scripts/` | BS-DFT, CCE, g-tensor and ZFS benchmarks, `run_bisverdazyl.py` (weak-J benchmark), `run_multiref_J.py` (CASSCF/NEVPT2 J benchmarks and 1(c)), `ranking_test.py` (T₂ predictions vs three published series), notebook builder |
| `tests/` | 124 tests |
| `notebooks/01–06` | Units; spectrum and encoding of 1(c); dynamics and scorecard; J validation; T₂; scope, accuracy and the driver |
| `results/`, `figures/` | Outputs of the scripts and notebooks |

## Work on the code, or reproduce the benchmarks

```bash
git clone https://github.com/shreyasat27/molecularspinqubit_computationalpipeline
cd molecularspinqubit_computationalpipeline/v2
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[all,test]" nbformat nbclient ipykernel
python -m pytest                             # about a minute
python scripts/build_site.py ../docs         # rebuild the website after changing site/ or src/msq
python scripts/extract_geometries.py         # needs the IJQC 2015 SI, see below
python scripts/make_notebooks.py 01 02 03 04 05
```

The IJQC 2015 supporting information (Bhattacharya et al., doi:10.1002/qua.24981) is not redistributed here. Scripts that read it expect it at `sources/papers/qua24981-sup-0001-suppinfo.doc` (download it from the journal page). The geometries extracted from it are already in `data/`, so the package, the tests and the screening driver run without it.

## Known environment issues

- PyCCE 1.1.1 needs NumPy 2 / SciPy / pandas shims; `msq.decoherence.pycce_compat` supplies them and site-packages stays unedited.
- pyscf-properties' open-shell CPKS response stacks unflattened alpha/beta blocks and fails with PySCF 2.15; `msq.dft.properties.gen_vind` replaces it.
- pyscf-properties' bare-charge SSO+SOO g option is wrong by about 45 % on TEMPO and its direct spin–spin D needs nao⁴ memory; neither is used.

## Licence

[MIT](LICENSE) for this version 2 code and the website: use it, change it and share it, keeping the copyright notice. Two exceptions:

- `gen_vind` in `src/msq/dft/properties.py` is adapted from [pyscf-properties](https://github.com/pyscf/properties), [Apache 2.0](licenses/Apache-2.0.txt).
- The geometries in `data/` come from the supporting information of Bhattacharya et al. (2015), doi:10.1002/qua.24981. Cite that paper if you use them.
