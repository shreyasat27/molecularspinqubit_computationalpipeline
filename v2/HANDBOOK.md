# Handbook

How to find out whether an organic radical is worth trying as a spin qubit, in about five minutes of reading.

There are two ways in:

| You have | Use | Time |
|---|---|---|
| Measured or published values (g, hyperfine, T2, J …) | [The website](https://shreyasat27.github.io/molecularspinqubit_computationalpipeline/), or `msq values` | seconds |
| Only a structure | `msq screen` on your own computer | minutes for ~10 atoms, hours for ~30–60 |

## 1. The website

1. Pick **One radical** or **Two radicals**, or start from an example.
2. Fill in what you know and leave the rest blank. Add an error in the ± box if you have one.
3. Press **Check this molecule**. The first check loads Python into the page, so it takes longer.
4. Read the verdicts, then **Download report** if you want to keep them.

The page runs the same code as this package. Your values stay in your browser.

**For two radicals, check the definition of J.** Papers use at least four. Here H = −2J S₁·S₂, so the singlet–triplet gap is 2J and a positive J puts the triplet lowest. Choose your paper's form from the list and the page converts it.

## 2. Install

Needs macOS or Linux, Python 3.10 or newer, and git. PySCF has no Windows version, so on Windows use WSL.

```bash
python3 -m venv msq-env
source msq-env/bin/activate
pip install "msq[all] @ git+https://github.com/shreyasat27/molecularspinqubit_computationalpipeline#subdirectory=v2"
msq check
```

`msq check` should say "ok" on six lines. If one says MISSING, it names the fix, and the other parts still work.
Only want `msq values`? Leave out `[all]`; that needs nothing but numpy.

Tested with Python 3.13 on an Apple-silicon Mac. Linux should work but has not been tried.

## 3. Use it

**Check values you already have**

```bash
msq values --g 2.0061 --A 98.1 --T2 4.33 --B 1.2 --T 20          # one radical
msq values --g 2.0057 --J -20.5 --J-unit MHz --R 11.4 --T 77     # two radicals, 11.4 Å apart
```

**Compute a molecule from its structure**

```bash
msq plan   tempo 'CC1(C)CCCC(C)(C)N1[O]'          # what can be computed and how long it takes; computes nothing
msq screen tempo 'CC1(C)CCCC(C)(C)N1[O]' --solvent toluene --B 1.2 --T 20
msq screen mybiradical geometry.xyz --mult 3      # from a geometry you trust
```

Write the SMILES in single quotes, with each nitroxide oxygen as `[O]`. The results go to `results/screen/NAME/` in the folder you are in. If the run is interrupted, give the same command again: finished steps are kept.

**Compare the molecules you have run**

```bash
msq compare --csv candidates.csv
```

**From Python**

```python
import msq
msq.evaluate({"kind": "one", "g": 2.0061, "T2_us": 4.33, "T_K": 20})
report = msq.screen("tempo", "CC1(C)CCCC(C)(C)N1[O]", T_K=20, solvent="toluene")
```

| Option | Meaning | Default |
|---|---|---|
| `--B`, `--T` | field (T), temperature (K) | 0.34, 4 |
| `--solvent` | `H` or `D` (water:glycerol), `toluene`, `ethanol`, `2-MeTHF`, `THF`, `o-terphenyl`, `DCM`, `none`; add `-d` for deuterated | `H` |
| `--mult` | 2 for one radical, 3 for two | worked out from a SMILES |
| `--level screen` | skip g and ¹⁴N echo modulation, to save time | `full` |
| `--opt` | optimise a file geometry first (a SMILES always is) | off |
| `--nevpt2` | two radicals: also compute J with CASSCF/NEVPT2 and use it in the verdicts. Much closer to experiment than DFT, but 20–40 min for 60 atoms, 8 GB RAM and about 10 GB free disk | off |

## 4. Read the result

| Verdict | Meaning |
|---|---|
| **pass** | meets the target everywhere inside the error range |
| **fail** | misses the target everywhere inside the error range |
| **uncertain** | the answer depends on where in the range the true value lies, or a value is missing |

The targets are those of a working quantum computer (10,000 gates within T2, 99.9 % fidelity), so most known radicals fail some. A fail shows what to improve; it does not mean the molecule is useless. Use the results to compare candidates and to decide what to measure first.

`report.md` has the verdicts and a "Before you go to the spectrometer" section: fields, spectral width, whether deuteration is worth it, and the highest useful concentration. `summary.json` has the same numbers for a script.

## 5. How far to trust it

| Quantity | What we found against experiment |
|---|---|
| g | TEMPO: each component within 0.0006 |
| ¹⁴N hyperfine | TEMPO: 11–14 % too small |
| T2 in ordinary (protonated) glass | within a factor 0.6–1.5 |
| T2 in deuterated glass | much less certain, and up to about 6 times too long if the molecule keeps its CH₃ groups |
| J (DFT, default) | right sign, but 1.5–4 times too large. Treat it as an upper estimate. Below about 66 MHz it cannot be resolved at all |
| J (`--nevpt2`) | right sign on all three tests; the measured value was 0–4 cm⁻¹ higher (×0.79–1.5). Tested on verdazyls only |
| D | biverdazyl: 28 % too large in the flat geometry. BTurea: 9 % too small, 1.6 times the measurement error |

Not covered: metal complexes, three or more unpaired electrons, concentrated solids, T1, and single-molecule readout. The report says what to measure instead.

## 6. If something goes wrong

| Message | What to do |
|---|---|
| `already holds results for a different input` | Use a new name, or delete that folder |
| `even number of electrons: give the multiplicity` | Add `--mult 3` for a biradical |
| `RDKit cannot parse SMILES` | Check the SMILES and its quotes |
| `A biradical needs D, or the distance…` | Add `--D` (MHz) or `--R` (Å) |
| The run seems stuck | Look at `run.log` in the results folder. The biradical J step is the slow one. A laptop that sleeps pauses the run |
