"""Hyperfine from core PySCF: H-atom Fermi contact and the point-dipole limit."""
import numpy as np
import pytest

pytest.importorskip("pyscf")
from msq.decoherence import hyperfine as hf  # noqa: E402

A_H_EXACT_MHZ = 1422.7   # (2mu0/3) g_e mu_B g_p mu_N / (pi a0^3 h), nonrelativistic, infinite mass


def test_fermi_contact_formula_reproduces_hydrogen_constant():
    rho0 = 1 / np.pi                                    # |psi_1s(0)|^2 in bohr^-3
    assert hf.fermi_contact_mhz(rho0, 5.585694, 0.5) == pytest.approx(A_H_EXACT_MHZ, rel=2e-3)


def test_hydrogen_atom_uhf_large_basis():
    from pyscf import gto, scf
    mol = gto.M(atom="H 0 0 0", basis="unc-aug-cc-pv5z", spin=1, verbose=0)
    mf = scf.UHF(mol).run()
    out = hf.molecule_hyperfine(mol, mf.make_rdm1(), S=0.5)
    assert out[0]["A_iso"] == pytest.approx(A_H_EXACT_MHZ, rel=0.03)   # Gaussian basis: no exact cusp


def test_point_dipole_limit_and_triplet_normalisation():
    T = hf.dipolar_point_mhz([0, 0, 10.0], 5.585694, 0.5)       # proton 10 A along z from S=1/2
    d = 79.0e-3 * 1000 / 1000                                   # ~0.079 MHz at 10 A (79 kHz nm^3)
    assert T[2, 2] == pytest.approx(2 * T[0, 0] * -1, rel=1e-9)
    assert -T[0, 0] == pytest.approx(d, rel=0.02)
    # two half spins at one point in a triplet (pops sum to 2, divided by 2S = 2) = one S=1/2 spin
    A = hf.bath_point_dipolar([[0, 0, 10.0]], ["1H"], [[0, 0, 0], [0, 0, 0]], [1.0, 1.0], S=1.0)
    assert np.allclose(A[0], T)
