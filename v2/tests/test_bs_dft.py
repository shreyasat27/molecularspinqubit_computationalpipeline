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
