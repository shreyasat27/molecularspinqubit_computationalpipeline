## Applicability: 1c_UM06

- Class: **biradical**, 67 atoms, multiplicity 3, elements ['C', 'H', 'N', 'O']
- Size: 685 basis functions (6-31G(d,p)); ~1 h per SCF on this Mac
- Radical centres (atom indices): [[26, 30], [24, 31]], separation 5.24 Å

| Observable | Needed for | Status | Method | Notes | Better with |
|---|---|---|---|---|---|
| exchange J | encoding; S-T gap; 2-qubit gate | **computed** | BS-DFT B3LYP, Yamaguchi | — | CASSCF/NEVPT2 on the radical pi orbitals: built in (Pipeline(nevpt2=True), msq screen --nevpt2), see 'J/CASSCF-NEVPT2'; a range-separated or higher-exact-exchange functional benchmarked on the same three molecules |
| g tensor | qubit frequency; Δg addressability | **computed** | UKS B3LYP, Koseki SOC, CPKS | one g tensor for the whole triplet, so Δg between the two centres is taken as 0; two tilted but identical centres do differ in g along the field (the encoding check handles this when each centre's tensor is given). Site g: compute each half with the other radical reduced (e.g. N–O• → N–OH), or measure by multifrequency EPR | SOMF(1X) or CASSCF g (ORCA) for heavy-atom or metal radicals |
| zero-field splitting D | resolves the two triplet lines | **approximate** | distributed point dipoles over the spin density | one benchmark (biverdazyl, ×1.28 planar); ±30 % used | full McWeeny-Mizuno spin-spin D with density fitting (needs a DF implementation); CASSCF for metals |
| hyperfine tensors | linewidth; encoding; T2 bath | **computed** | UKS B3LYP Fermi contact + spin dipolar | lower bound on the size of A (6-31G(d,p)) | EPR-II/EPR-III or IGLO basis; PSO/SOC correction for heavy atoms |
| 14N / strongly coupled nuclei | clean two-level qubit line | **computed** | CCE with full hyperfine + DFT quadrupole (ESEEM step) | triplet lines involve m_S = 0, where nuclei feel no hyperfine field: expect deep ESEEM from nuclei whose coupling A greatly exceeds their Larmor frequency | EPR/ENDOR-quality hyperfine and quadrupole (larger basis); explicit electron-nuclear gate design |
| T2 (Hahn echo) | criterion 3 and gate fidelity | **computed** | PyCCE CCE-2, nuclear bath | 9 methyl group(s): valid only at low T (methyl rotation not modelled) | MD-sampled solvation shell; electron spin bath (PyCCE or MolForge) for crystals |
| T1 | T2 ceiling; repetition rate; initialisation | **not_computed** | toy model only | the report states the T1 needed instead | ab initio spin-phonon relaxation (MolForge; Lunghi, Sci. Adv. 2022): needs a crystal structure, periodic phonons and spin-Hamiltonian derivatives (HPC) |
| readout channel | criterion 5 | **not_computed** | — | optical or spin-dependent chemistry: not a spin-Hamiltonian property | excited-state calculation (TD-DFT) for an optical readout route |

### Steps and estimated wall time (this Mac, single thread)

- scf: ~1.3 h
- exchange: ~4 h
- g: ~2 h
- hyperfine: ~0.05 h
- zfs: ~0.01 h
- t2: ~0.1 h
- t2_variants: ~0.3 h
- eseem: ~0.1 h
- score: ~0 h
