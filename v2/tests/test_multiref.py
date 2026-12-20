"""CASSCF/NEVPT2 exchange against PySCF's own NEVPT2 and an exact limit."""
import numpy as np
import pytest

pytest.importorskip("pyscf")
from msq.dft import multiref as mr

QUIET = dict(log=lambda m: None)
# two CH2 groups of a 90-degree twisted ethylene: a small biradical with a pi-type pair
TWISTED = "C 0 0 0; C 0 0 1.45; H 0 0.93 -0.55; H 0 -0.93 -0.55; H 0.93 0 2.0; H -0.93 0 2.0"


def test_nevpt2_matches_pyscf():
    from pyscf import mcscf, mrpt
    mf = mr.triplet_reference(TWISTED, basis="6-31g")
    for nel in ((2, 0), (1, 1)):
        mc = mcscf.CASCI(mf, 2, nel)
        mc.verbose = 0
        mc.kernel()
        ref = mrpt.NEVPT(mc)
        ref.verbose = 0
        assert sum(mr.sc_nevpt2(mc).values()) == pytest.approx(ref.kernel(), abs=1e-8)


def test_two_distant_radicals_do_not_couple():
    mf = mr.triplet_reference("H 0 0 0; H 0 0 12", basis="6-31g")
    r = mr.exchange(mf, **QUIET)
    assert abs(r["J_CASSCF_cm"]) < 0.01 and abs(r["J_NEVPT2_cm"]) < 0.01 and not r["notes"]


def test_h2_gap_is_exact_in_a_minimal_basis():
    """H2 in STO-3G with CAS(2,2) is full CI: J is half the exact singlet-triplet gap, and NEVPT2 adds nothing."""
    from pyscf import fci, gto, scf
    mol = gto.M(atom="H 0 0 0; H 0 0 2.0", basis="sto-3g", verbose=0)
    exact = {s: fci.FCI(scf.RHF(mol).run(), singlet=False) for s in (0, 2)}
    eS = exact[0].kernel(nelec=(1, 1))[0]
    eT = exact[2].kernel(nelec=(2, 0))[0]
    r = mr.exchange(mr.triplet_reference("H 0 0 0; H 0 0 2.0", basis="sto-3g"), nevpt2=False, **QUIET)
    assert r["J_CASSCF_cm"] == pytest.approx((eS - eT) / 2 * mr.HARTREE_CM, rel=2e-3)
    assert r["J_CASSCF_cm"] < 0


def test_pi_projection_follows_a_twisted_ring():
    xyz = np.array([[0, 0, 0], [1.4, 0, 0], [0.7, 1.2, 0]])
    assert abs(mr.ring_normal(xyz)[2]) == pytest.approx(1)
    mf = mr.triplet_reference(TWISTED, basis="6-31g")
    mo, ncas, nelec, _ = mr.active_space(mf)
    assert (ncas, nelec) == (2, 2)
    s = mf.get_ovlp()
    assert np.allclose(mo.T @ s @ mo, np.eye(mo.shape[1]), atol=1e-8)


def test_reduction_drops_full_orbitals():
    """Adding C-H sigma orbitals to the pi pair gives orbitals that stay full: they must be dropped."""
    mf = mr.triplet_reference(TWISTED, basis="6-31g")
    mo, ncas, nelec, occ = mr.reduce_active_space(mf, mf.mo_coeff, 4, 6)
    assert (ncas, nelec) == (2, 2) and occ[0] > 1.98
    a = mr.exchange(mf, nevpt2=False, **QUIET)["J_CASSCF_cm"]
    assert abs(a) < 5000


def test_fast_density_fitting_matches_pyscf():
    """Same J, K and CASSCF integrals as PySCF's own density fitting."""
    from pyscf import df, mcscf
    from pyscf.mcscf.df import _ERIS
    from msq.dft import fastdf
    mf = mr.triplet_reference(TWISTED, basis="6-31g(d,p)")
    ref = df.DF(mf.mol, "def2-universal-jkfit")
    rng = np.random.default_rng(1).random((2,) + mf.get_ovlp().shape)
    dm = rng + rng.transpose(0, 2, 1) - 1
    for a, b in zip(mf.with_df.get_jk(dm), ref.get_jk(dm)):
        assert np.allclose(a, b, atol=1e-8)
    assert np.allclose(mf.with_df.get_jk(dm[0], with_j=False)[1], ref.get_jk(dm[0])[1], atol=1e-8)
    mc = mcscf.CASSCF(mf, 4, 4)
    mine, theirs = fastdf.casscf_integrals(mc, mf.mo_coeff), _ERIS(mc, mf.mo_coeff, ref)
    for name in ("ppaa", "papa", "j_pc", "k_pc", "vhf_c"):
        assert np.allclose(getattr(mine, name)[:], getattr(theirs, name)[:], atol=1e-8), name


def test_spin_sites_split_two_pi_systems():
    sym = ["C", "C", "C", "H", "C", "C", "C", "C"]
    xyz = [[0, 0, 0], [1.4, 0, 0], [0.7, 1.2, 0], [0.7, 2.2, 0], [10, 0, 0], [11.4, 0, 0], [10.7, 1.2, 0], [5, 5, 5]]
    spin = [0.4, 0.3, 0.3, 0.2, 0.5, 0.3, -0.2, 0.01]
    assert sorted(mr.spin_sites(sym, xyz, spin).values()) == [[0, 1, 2], [4, 5, 6]]
    with pytest.raises(ValueError):
        mr.spin_sites(sym[:3] + sym[4:6], xyz[:3] + xyz[4:6], spin[:3] + spin[4:6])


def test_nevpt2_interval_allows_the_benchmark_shift():
    from msq import accuracy
    acc = accuracy.get("J/CASSCF-NEVPT2")
    assert acc.interval(1.87) == pytest.approx((1.87 * 0.75, 1.87 + 4.0))
    assert acc.interval(-481.43) == pytest.approx((-481.43 * 1.6, -481.43 * 0.75))
    for b in acc.benchmarks:
        lo, hi = acc.interval(b.computed)
        assert lo <= b.measured <= hi, b.system


def test_automatic_space_and_exchange_on_a_small_biradical():
    """Two allyl-like pi radicals: the pi weights pick the space, the occupations shrink it, J comes out."""
    ring = "C 0 0 0; C 1.39 0 0; C 0.69 1.2 0; H -0.9 -0.5 0; H 2.3 -0.5 0; H 0.69 2.28 0"
    far = "; ".join(f"{a} {float(x) + 4.5} {y} {z}" for a, x, y, z in (t.split() for t in ring.split("; ")))
    mf = mr.triplet_reference(ring + "; " + far, basis="sto-3g")
    from pyscf.scf import uhf
    sites = {"A": [0, 1, 2], "B": [6, 7, 8]}
    mo, ncas, nelec, w = mr.active_space(mf, sites, None, None)
    assert ncas == len(w["docc"]) - 2 + 2 + len(w["virt"]) - 2 and nelec % 2 == 0
    r = mr.automatic_exchange(mf, sites, **QUIET)
    assert r["converged"] and "J_NEVPT2_cm" in r and not [n for n in r["notes"] if "unreliable" in n]
