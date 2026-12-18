## Applicability: tempo_Qband

- Class: **monoradical**, 29 atoms, multiplicity 2, elements ['C', 'H', 'N', 'O']
- Size: 255 basis functions (6-31G(d,p)); ~0.07 h per SCF on this Mac

| Observable | Needed for | Status | Method | Notes | Better with |
|---|---|---|---|---|---|
| exchange J | — | **n/a** | one spin: no exchange | — | — |
| g tensor | qubit frequency; Δg addressability | **computed** | UKS B3LYP, Koseki SOC, CPKS | — | SOMF(1X) or CASSCF g (ORCA) for heavy-atom or metal radicals |
| zero-field splitting D | — | **n/a** | zero for S = 1/2 | — | — |
| hyperfine tensors | linewidth; encoding; T2 bath | **computed** | UKS B3LYP Fermi contact + spin dipolar | lower bound on |A| (6-31G(d,p)) | EPR-II/EPR-III or IGLO basis; PSO/SOC correction for heavy atoms |
| T2 (Hahn echo) | criterion 3 and gate fidelity | **computed** | PyCCE CCE-2, nuclear bath | 4 methyl group(s): valid only at low T (methyl rotation not modelled above ~50 K) | MD-sampled solvation shell; electron spin bath (PyCCE or MolForge) for crystals |
| T1 | T2 ceiling; initialisation rate | **not_computed** | toy model only | the report states the T1 needed instead | ab initio spin-phonon relaxation (MolForge; Lunghi, Sci. Adv. 2022): needs a crystal structure, periodic phonons and spin-Hamiltonian derivatives (HPC) |
| readout channel | criterion 5 | **not_computed** | — | optical or spin-dependent chemistry: not a spin-Hamiltonian property | excited-state calculation (TD-DFT) for an optical readout route |

### Steps and estimated wall time (this Mac, single thread)

- scf: ~0.069 h
- g: ~0.1 h
- hyperfine: ~0.05 h
- t2: ~0.5 h
- score: ~0 h
