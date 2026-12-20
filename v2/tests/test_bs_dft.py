"""Broken-symmetry workflow on a stretched H2 (fast; a textbook antiferromagnetic case)."""
import pytest

pyscf = pytest.importorskip("pyscf")

from msq.dft.bs_dft import run_bs  # noqa: E402


def test_stretched_h2_is_antiferromagnetic_and_broken_symmetry():
    r = run_bs("H 0 0 0; H 0 0 2.5", "pbe0", system="H2@2.5A", basis="6-31g", density_fit=False,
               sites={"HA": [0], "HB": [1]}, log=lambda *a: None)
    assert r.hs.converged and r.bs.converged
    assert r.hs.s2 == pytest.approx(2.0, abs=0.02)
    assert 0.8 < r.bs.s2 < 1.05                      # genuinely broken symmetry, not closed shell
    assert r.J_cm < 0                                 # singlet below triplet
    assert r.bs.site_spins["HA"] * r.bs.site_spins["HB"] < 0   # opposite site spins
    assert abs(r.bs.site_spins["HA"]) > 0.8


def test_gaussian_b3lyp_mapping():
    r = run_bs("H 0 0 0; H 0 0 3.0", "B3LYP", basis="sto-3g", density_fit=False, log=lambda *a: None)
    assert r.xc_pyscf == "b3lypg"


def test_stability_following_keeps_ground_bs_solution():
    r = run_bs("H 0 0 0; H 0 0 2.5", "pbe0", basis="6-31g", density_fit=False, stability=True,
               log=lambda *a: None)
    assert r.J_cm < 0 and r.bs.energy < r.hs.energy
    assert not any("ABOVE" in n for n in r.notes)


@pytest.mark.parametrize("mix_deg", [0, 20, 45, 70])
def test_guess_localises_the_pair_however_the_triplet_mixes_it(mix_deg):
    """The triplet energy does not depend on how its two open-shell orbitals are mixed; the guess must not either."""
    import numpy as np
    from pyscf import dft, gto
    from msq.dft.bs_dft import bs_guess_from_hs
    mol = gto.M(atom="H 0 0 0; He 0 0 4; H 0 0 8", basis="6-31g", spin=2, verbose=0)
    mf = dft.UKS(mol, xc="pbe0").run()
    # make the two radical orbitals the LOWEST alpha ones as well, and mix them by an arbitrary angle
    o = mf.mo_coeff[0][:, :3].copy()
    s = mol.intor("int1e_ovlp")
    w = np.linalg.norm(mf.mo_coeff[1][:, :1].T @ s @ o, axis=0)
    o = o[:, np.argsort(w)]
    c, q = np.cos(np.radians(mix_deg)), np.sin(np.radians(mix_deg))
    o[:, :2] = o[:, :2] @ np.array([[c, -q], [q, c]])
    mo = np.array(mf.mo_coeff); mo[0][:, :3] = o; mf.mo_coeff = mo
    dm, _ = bs_guess_from_hs(mf)
    pop = np.einsum("ij,ji->i", dm[0] - dm[1], s)
    spin = [pop[a0:a1].sum() for a0, a1 in mol.aoslice_by_atom()[:, 2:]]
    assert abs(spin[0]) > 0.95 and abs(spin[2]) > 0.95 and spin[0] * spin[2] < 0 and abs(spin[1]) < 0.05
