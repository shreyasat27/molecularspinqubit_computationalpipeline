"""PyCCE wrapper: synthetic bath (test geometry, not a molecule)."""
import numpy as np
import pytest

from msq.decoherence.pycce_compat import import_pycce

try:
    import_pycce()
except ImportError:  # pragma: no cover
    pytest.skip("pycce not installed", allow_module_level=True)

from msq.decoherence.cce import hahn_echo  # noqa: E402


def _bath(n=25, seed=3):
    rng = np.random.default_rng(seed)
    d = rng.normal(size=(n, 3)); d /= np.linalg.norm(d, axis=1)[:, None]
    return d * (4 + 6 * rng.random(n))[:, None]


def test_echo_starts_at_one_and_deuteration_slows_decay():
    xyz = _bath()
    t = np.linspace(0, 10, 11)   # total echo time 2*tau, us
    h = hahn_echo(xyz, ["1H"] * len(xyz), 0.34, t, r_bath=12, r_dipole=7)
    d = hahn_echo(xyz, ["2H"] * len(xyz), 0.34, t, r_bath=12, r_dipole=7)
    assert abs(h.coherence[0]) == pytest.approx(1.0, abs=1e-6)
    assert abs(d.coherence[-1]) > abs(h.coherence[-1])


def test_secular_option_removes_pseudosecular_terms_only():
    from msq.decoherence.cce import hahn_echo_center
    from msq.decoherence.hyperfine import bath_point_dipolar
    xyz = _bath(15)
    A = bath_point_dipolar(xyz, ["1H"] * len(xyz), [[0, 0, 0]], [1.0], S=0.5)
    t = np.linspace(0, 6, 7)
    full = hahn_echo_center(xyz, ["1H"] * len(xyz), A, 1.2, t, spin=0.5, r_bath=12, r_dipole=7)
    sec = hahn_echo_center(xyz, ["1H"] * len(xyz), A, 1.2, t, spin=0.5, r_bath=12, r_dipole=7, secular=True)
    assert abs(sec.coherence[0]) == pytest.approx(1.0, abs=1e-6)
    assert abs(sec.coherence[-1]) == pytest.approx(abs(full.coherence[-1]), abs=0.05)


def test_solvent_density_matches_concentration():
    from msq.decoherence.solvent import number_density, random_shell
    xyz = random_shell(111.4, 0.0, 30.0, seed=0)
    expect = number_density(111.4) * 4 / 3 * np.pi * 30.0**3
    assert len(xyz) == pytest.approx(expect, rel=0.03)
    assert number_density(111.4) == pytest.approx(0.0671, rel=1e-3)
