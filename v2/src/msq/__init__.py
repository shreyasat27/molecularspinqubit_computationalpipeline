"""msq: molecular spin-qubit screening pipeline, version 2.

Convention: H_ex = -2J S1.S2, singlet-triplet gap E(S) - E(T) = 2J.
"""
from . import units, params, hamiltonian, spectrum, encoding  # noqa: F401

__version__ = "0.2.0.dev0"
