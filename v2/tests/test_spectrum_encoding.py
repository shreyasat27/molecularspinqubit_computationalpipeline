"""Selection rules, populations and encoding choice.  Synthetic inputs only."""
import numpy as np
import pytest

from msq import units as u
from msq.encoding import choose_encoding
from msq.hamiltonian import TwoSpinModel
from msq.spectrum import boltzmann, levels, levels_vs_field, st_mixing_intensity, transitions

B = (0, 0, 0.34)


def test_triplet_lines_and_intensity():
    m = TwoSpinModel(J_ghz=80.0, D_ghz=0.2)
    lines = transitions(m, B)
    f0 = u.zeeman_ghz(u.G_E, 0.34)
    assert len(lines) == 2
    assert lines[1].freq_ghz - lines[0].freq_ghz == pytest.approx(2 * 0.2, rel=1e-3)
    assert np.mean([t.freq_ghz for t in lines]) == pytest.approx(f0, rel=1e-4)
    # <1|S_x|0> = 1/sqrt(2) for S=1  ->  intensity 2 relative to a free S=1/2
    assert all(t.rel_intensity == pytest.approx(2.0, rel=1e-3) for t in lines)


def test_singlet_triplet_forbidden_without_dg():
    m = TwoSpinModel(J_ghz=80.0)
    assert st_mixing_intensity(m, B) < 1e-12


def test_dg_gives_st_intensity_scaling():
    weak = st_mixing_intensity(TwoSpinModel(J_ghz=80.0, g1=2.0023, g2=2.0063), B)
    strong = st_mixing_intensity(TwoSpinModel(J_ghz=0.08, g1=2.0023, g2=2.0063), B)
    assert 0 < weak < 1e-4 < strong


def test_boltzmann():
    E = np.array([0.0, 10.0])
    p = boltzmann(E, 1.0)
    assert p[1] / p[0] == pytest.approx(np.exp(-10.0 / u.thermal_energy(1.0)))
    assert np.allclose(boltzmann(E, 0.0), [1, 0])


def test_levels_vs_field_consistent():
    m = TwoSpinModel(J_ghz=3.0, D_ghz=0.1, E_ghz=0.01)
    Bs = np.linspace(0, 0.5, 4)
    arr = levels_vs_field(m, Bs)
    assert np.allclose(arr[-1], np.linalg.eigvalsh(m.H((0, 0, 0.5))))


def test_level_character():
    m = TwoSpinModel(J_ghz=5.0)
    lv = levels(m, B)
    assert lv[-1].triplet_weight == pytest.approx(0.0, abs=1e-12)
    assert sorted(round(l.ms) for l in lv[:3]) == [-1, 0, 1]


def test_encoding_triplet_for_strong_ferro():
    J = u.convert(2.81, "cm-1", "GHz")
    enc = choose_encoding(TwoSpinModel(J_ghz=J, D_ghz=0.1), B)
    assert enc.name == "triplet"
    assert len(enc.qubit_lines) == 2 and not any("J < 0" in w for w in enc.warnings)


def test_encoding_triplet_af_warns():
    enc = choose_encoding(TwoSpinModel(J_ghz=-50.0, D_ghz=0.1), B)
    assert enc.name == "triplet" and any("J < 0" in w for w in enc.warnings)


def test_encoding_two_qubits():
    m = TwoSpinModel(J_ghz=1e-4, g1=2.0023, g2=2.0063)
    assert choose_encoding(m, (0, 0, 1.2)).name == "two_qubits"


def test_encoding_st0():
    m = TwoSpinModel(J_ghz=0.01, g1=2.0023, g2=2.0063)
    assert choose_encoding(m, (0, 0, 1.2)).name == "S-T0"


def test_encoding_dipolar_only_identical_spins_is_triplet():
    # J = 0 exactly (python float), identical g, dipolar D: spins are not distinguishable,
    # S stays a good quantum number -> triplet encoding with a near-degenerate singlet warning
    enc = choose_encoding(TwoSpinModel(J_ghz=0.0, D_ghz=-0.6), B)
    assert enc.name == "triplet"
    assert any("|2J| < |D|" in w for w in enc.warnings)


def test_encoding_dipolar_with_dg_is_not_triplet():
    m = TwoSpinModel(J_ghz=0.0, D_ghz=-0.006, g1=2.0023, g2=2.0063)
    assert choose_encoding(m, (0, 0, 1.2)).name == "two_qubits"
