"""Limits of the two-spin Hamiltonian.  Numbers here are synthetic test inputs."""
import numpy as np
import pytest

from msq import units as u
from msq.hamiltonian import (Nucleus, TwoSpinModel, dipolar_tensor, spin_matrices,
                             zfs_from_tensor, zfs_tensor)


@pytest.mark.parametrize("s", [0.5, 1.0, 1.5])
def test_spin_algebra(s):
    sx, sy, sz = spin_matrices(s)
    assert np.allclose(sx @ sy - sy @ sx, 1j * sz)
    assert np.allclose(sx @ sx + sy @ sy + sz @ sz, s * (s + 1) * np.eye(int(2 * s + 1)))


@pytest.mark.parametrize("J", [0.7, -1.3])
def test_exchange_only(J):
    m = TwoSpinModel(J_ghz=J)
    w = np.sort(np.linalg.eigvalsh(m.H()))
    # triplet at -J/2 (x3), singlet at +3J/2  ->  E(S) - E(T) = 2J
    trip, sing = -J / 2, 3 * J / 2
    assert np.allclose(sorted([trip] * 3 + [sing]), w)


def test_singlet_projector():
    m = TwoSpinModel(J_ghz=1.0)
    P = m.projector_singlet()
    assert np.trace(P).real == pytest.approx(1.0)
    assert np.allclose(P @ P, P)
    # singlet is the J>0 excited state
    w, v = np.linalg.eigh(m.H())
    assert (v[:, -1].conj() @ P @ v[:, -1]).real == pytest.approx(1.0)


def test_zfs_levels():
    D, E = 0.3, 0.04
    m = TwoSpinModel(J_ghz=0.0, D_ghz=D, E_ghz=E)
    w = np.sort(np.linalg.eigvalsh(m.H()))
    # S=1: -2D/3, D/3 - E, D/3 + E ; singlet 0
    assert np.allclose(w, sorted([-2 * D / 3, D / 3 - E, D / 3 + E, 0.0]))


def test_zfs_does_not_touch_singlet():
    m = TwoSpinModel(J_ghz=0.0, D_ghz=0.5, E_ghz=0.1)
    P = m.projector_singlet()
    assert np.allclose(P @ m.H_zfs() @ P, 0)


def test_zeeman_triplet_splitting():
    J, B = 50.0, 0.35
    m = TwoSpinModel(J_ghz=J)
    w = np.sort(np.linalg.eigvalsh(m.H((0, 0, B))))
    z = u.zeeman_ghz(u.G_E, B)
    assert np.allclose(w, sorted([-J / 2 - z, -J / 2, -J / 2 + z, 3 * J / 2]))


def test_zeeman_field_direction_isotropic():
    m = TwoSpinModel(J_ghz=5.0)
    a = np.linalg.eigvalsh(m.H((0, 0, 0.3)))
    b = np.linalg.eigvalsh(m.H((0.3 / np.sqrt(2), 0, 0.3 / np.sqrt(2))))
    assert np.allclose(a, b)


def test_point_dipole_to_zfs():
    T = dipolar_tensor((0, 0, 1.0))
    d = u.dipolar_constant_mhz(1.0) * 1e-3
    D, E, R = zfs_from_tensor(T / 2)
    assert D == pytest.approx(-1.5 * d, rel=1e-9)
    assert E == pytest.approx(0.0, abs=1e-12)
    assert np.allclose(zfs_tensor(D, E, R), T / 2)


def test_hyperfine_splits_electron_line():
    # J = 0: electron 1 carries a 1H with A = 30 MHz, electron 2 bare.
    A = 30.0
    m = TwoSpinModel(J_ghz=0.0, nuclei=[Nucleus("H", "1H", A, 0, "test")], nuclear_zeeman=False)
    from msq.spectrum import transitions
    lines = transitions(m, (0, 0, 0.35))
    f0 = u.zeeman_ghz(u.G_E, 0.35)
    freqs = np.array(sorted({round(t.freq_ghz, 6) for t in lines}))
    # e1 at f0 +- A/2, e2 at f0 (high-field limit; tolerance covers 2nd-order shifts)
    assert np.allclose(freqs, [f0 - A / 2e3, f0, f0 + A / 2e3], atol=1e-4)


def test_dims_with_nuclei():
    m = TwoSpinModel(J_ghz=1.0, nuclei=[Nucleus("N", "14N", [10, 10, 90], 0, "t"),
                                        Nucleus("H", "1H", 5.0, 1, "t")])
    assert m.dims == [2, 2, 3, 2]
    assert m.H((0, 0, 0.3)).shape == (24, 24)
    assert np.allclose(m.H((0, 0, 0.3)), m.H((0, 0, 0.3)).conj().T)
