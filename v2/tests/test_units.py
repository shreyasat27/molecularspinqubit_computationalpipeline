import math

import numpy as np
import pytest

from msq import units as u


def test_wavenumber_frequency_exact():
    assert u.convert(1.0, "cm-1", "GHz") == pytest.approx(29.9792458, rel=1e-12)


@pytest.mark.parametrize("val,src,dst,expected,rel", [
    (1.0, "eV", "cm-1", 8065.543937, 1e-9),       # CODATA 2018
    (1.0, "K", "cm-1", 0.6950348004, 1e-9),
    (1.0, "Eh", "cm-1", 219474.6313632, 1e-10),
    (1.0, "K", "GHz", 20.83661912, 1e-8),
    (1.0, "Eh", "eV", 27.211386245988, 1e-11),
    (1.0, "meV", "GHz", 241.7989242, 1e-9),
])
def test_codata_conversions(val, src, dst, expected, rel):
    assert u.convert(val, src, dst) == pytest.approx(expected, rel=rel)


def test_roundtrip_all_units():
    for a in u.ENERGY_UNITS:
        for b in u.ENERGY_UNITS:
            assert u.convert(u.convert(3.7, a, b), b, a) == pytest.approx(3.7, rel=1e-12)


def test_arrays():
    x = np.array([1.0, 2.0])
    assert np.allclose(u.convert(x, "cm-1", "GHz"), 29.9792458 * x)


def test_unknown_unit():
    with pytest.raises(ValueError):
        u.convert(1.0, "cm^-1", "GHz")


def test_gap_is_2J_for_diradical_1c():
    # v1 error: 84 GHz quoted as the singlet-triplet gap.  84.24 GHz is J; the gap is 2J.
    J = 2.81
    assert u.convert(J, "cm-1", "GHz") == pytest.approx(84.24, abs=0.01)
    assert u.st_gap(J) == pytest.approx(5.62)
    assert u.st_gap(J, "cm-1", "GHz") == pytest.approx(168.48, abs=0.01)
    assert u.st_gap(J, "cm-1", "K") == pytest.approx(8.086, abs=0.001)
    assert u.J_from_gap(u.st_gap(J)) == pytest.approx(J)


def test_exchange_conventions():
    # same physical coupling c = -2J (package) = +J' (H = J' S1.S2)
    assert u.convert_exchange(1.0, "-2J", "+J") == pytest.approx(-2.0)
    assert u.convert_exchange(-2.0, "+J", "-2J") == pytest.approx(1.0)
    assert u.convert_exchange(1.0, "-J", "-2J") == pytest.approx(0.5)
    for c in ("-2J", "-J", "+J", "+2J"):
        assert u.convert_exchange(u.convert_exchange(0.3, "-2J", c), c, "-2J") == pytest.approx(0.3)


def test_yamaguchi_reproduces_ijqc2015_si():
    # IJQC 115, 1561 (2015) SI Table S5 (UM06-2X/6-31G(d,p)), diradical 1(c)
    J = u.yamaguchi_J(-1600.58765, -1600.58770, 2.038, 1.037)
    assert J == pytest.approx(10.96, abs=0.01)
    # SI Table S8 (PBE0/6-31G(d,p)), 1(c)
    J = u.yamaguchi_J(-1599.33901, -1599.33907, 2.015, 1.013)
    assert J == pytest.approx(13.14, abs=0.01)
    # sign: BS above HS => J > 0 (ferromagnetic)
    assert u.yamaguchi_J(-1.0, -1.0001, 2.0, 1.0) > 0


def test_yamaguchi_rejects_bad_s2():
    with pytest.raises(ValueError):
        u.yamaguchi_J(0.0, 0.0, 1.0, 1.0)


def test_rounding_floor_is_about_2p2_cm():
    assert u.yamaguchi_rounding_uncertainty(1e-5, 2.04, 1.04) == pytest.approx(2.195, abs=0.002)


def test_magnetic_helpers():
    assert u.zeeman_ghz(u.G_E, 1.0) == pytest.approx(28.02495, rel=1e-6)
    assert u.resonance_field(u.zeeman_ghz(2.006, 0.35), 2.006) == pytest.approx(0.35)
    assert u.dipolar_constant_mhz(1.0) == pytest.approx(52.04, abs=0.01)
    assert u.dipolar_constant_mhz(2.0) == pytest.approx(52.04 / 8, abs=0.01)
