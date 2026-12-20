"""msq: molecular spin-qubit screening pipeline, version 2.

    import msq
    msq.evaluate({"kind": "one", "g": 2.0061, "T2_us": 4.33})          # verdict from known values
    msq.screen("tempo", "CC1(C)CCCC(C)(C)N1[O]", T_K=20)               # compute everything, return the report

Convention: H_ex = -2J S1.S2, singlet-triplet gap E(S) - E(T) = 2J.
"""
from . import units, params, hamiltonian, spectrum, encoding  # noqa: F401
from .quick import evaluate  # noqa: F401

__version__ = "0.3.0"


def screen(name, molecule, multiplicity=None, charge=None, outdir=None, level="full", nevpt2=False, **conditions) -> str:
    """Run the whole pipeline on a SMILES string or an .xyz/.mol/.sdf file and return the report (Markdown).

    conditions: B_T, T_K, t_pi_ns, solvent (see msq.pipeline.Conditions)."""
    from pathlib import Path
    from .pipeline import Conditions, MoleculeSpec, Pipeline
    make = MoleculeSpec.from_file if Path(str(molecule)).is_file() else MoleculeSpec.from_smiles
    return Pipeline(make(name, molecule, multiplicity, charge), Conditions(**conditions), outdir=outdir, level=level,
                    nevpt2=nevpt2).run()
