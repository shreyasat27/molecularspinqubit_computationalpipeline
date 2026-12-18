"""Two-electron-spin Hamiltonian (all terms in GHz, i.e. energy / h).

    H = -2J S1.S2                                   exchange (package convention)
      + mu_B/h  B.g1.S1 + mu_B/h  B.g2.S2           electron Zeeman, separate g tensors
      + S.Dt.S,  S = S1 + S2                        triplet zero-field splitting (dipolar D, E)
      + sum_k  S_i(k).A_k.I_k                       hyperfine for selected nuclei
      - sum_k  g_N(k) mu_N/h  B.I_k                 nuclear Zeeman

Dt = R diag(-D/3 + E, -D/3 - E, 2D/3) R^T  (traceless).  Because S|singlet> = 0,
S.Dt.S acts only inside the triplet, so it is the usual D[Sz^2 - 2/3] + E(Sx^2 - Sy^2)
for S = 1.  For two point dipoles the interspin tensor S1.T.S2 equals
(1/2) S.T.S + const, i.e. Dt = T/2.

Hilbert-space order: electron 1, electron 2, nuclei in the order given.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from functools import cached_property

import numpy as np

from . import units

# Nuclear g factors g_N = mu / (mu_N I).
# Source: N. J. Stone, At. Data Nucl. Data Tables 90, 75 (2005).
NUCLEAR_G = {
    "1H": (0.5, 5.585694702),
    "2H": (1.0, 0.857438228),
    "13C": (0.5, 1.4048236),
    "14N": (1.0, 0.40376100),
    "15N": (0.5, -0.56637768),
}


def spin_matrices(s: float):
    """(Sx, Sy, Sz) for spin s in the |s, m> basis, m = s, s-1, ..., -s."""
    d = int(round(2 * s + 1))
    m = s - np.arange(d)
    sp = np.zeros((d, d), complex)
    for k in range(1, d):
        sp[k - 1, k] = np.sqrt(s * (s + 1) - m[k] * (m[k] + 1))
    sx = (sp + sp.conj().T) / 2
    sy = (sp - sp.conj().T) / (2j)
    sz = np.diag(m).astype(complex)
    return sx, sy, sz


def _as_tensor(x) -> np.ndarray:
    a = np.asarray(x, float)
    if a.ndim == 0:
        return a * np.eye(3)
    if a.shape == (3,):
        return np.diag(a)
    if a.shape == (3, 3):
        return a
    raise ValueError(f"expected scalar, 3-vector (principal values) or 3x3 tensor, got shape {a.shape}")


def zfs_tensor(D: float, E: float = 0.0, R: np.ndarray | None = None) -> np.ndarray:
    t = np.diag([-D / 3 + E, -D / 3 - E, 2 * D / 3])
    if R is not None:
        R = np.asarray(R, float)
        t = R @ t @ R.T
    return t


def dipolar_tensor(r_vec_nm, g1: float = units.G_E, g2: float = units.G_E) -> np.ndarray:
    """Point-dipole interspin tensor T (GHz) for H = S1.T.S2."""
    r = np.asarray(r_vec_nm, float)
    rn = np.linalg.norm(r)
    u = r / rn
    d = units.dipolar_constant_mhz(rn, g1, g2) * 1e-3
    return d * (np.eye(3) - 3 * np.outer(u, u))


def zfs_from_tensor(Dt: np.ndarray) -> tuple[float, float, np.ndarray]:
    """(D, E, R) from a traceless symmetric ZFS tensor, convention |D| >= 3|E|, E >= 0."""
    Dt = 0.5 * (Dt + Dt.T)
    w, v = np.linalg.eigh(Dt - np.trace(Dt) / 3 * np.eye(3))
    iz = int(np.argmax(np.abs(w)))
    rest = [i for i in range(3) if i != iz]
    Dzz = w[iz]
    D = 1.5 * Dzz
    E = 0.5 * abs(w[rest[0]] - w[rest[1]])
    # order x, y so that Dxx - Dyy = 2E >= 0
    ix, iy = (rest if w[rest[0]] >= w[rest[1]] else rest[::-1])
    R = v[:, [ix, iy, iz]]
    return float(D), float(E), R


@dataclass
class Nucleus:
    label: str            # e.g. "N1 (14N)"
    isotope: str          # key of NUCLEAR_G
    A_mhz: object         # scalar (isotropic), 3 principal values, or 3x3 tensor, in MHz
    electron: int         # 0 or 1: which electron spin it couples to
    source: str = ""

    @property
    def spin(self) -> float:
        return NUCLEAR_G[self.isotope][0]

    @property
    def gN(self) -> float:
        return NUCLEAR_G[self.isotope][1]


@dataclass
class TwoSpinModel:
    J_ghz: float                       # H = -2J S1.S2
    g1: object = units.G_E
    g2: object = units.G_E
    D_ghz: float = 0.0
    E_ghz: float = 0.0
    zfs_frame: np.ndarray | None = None
    nuclei: list[Nucleus] = field(default_factory=list)
    nuclear_zeeman: bool = True

    # ---- Hilbert space ---------------------------------------------------
    @cached_property
    def dims(self) -> list[int]:
        return [2, 2] + [int(round(2 * n.spin + 1)) for n in self.nuclei]

    @property
    def dim(self) -> int:
        return int(np.prod(self.dims))

    def _embed(self, op: np.ndarray, site: int) -> np.ndarray:
        mats = [np.eye(d, dtype=complex) for d in self.dims]
        mats[site] = op
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    @cached_property
    def S1(self) -> list[np.ndarray]:
        return [self._embed(o, 0) for o in spin_matrices(0.5)]

    @cached_property
    def S2(self) -> list[np.ndarray]:
        return [self._embed(o, 1) for o in spin_matrices(0.5)]

    @cached_property
    def I(self) -> list[list[np.ndarray]]:
        return [[self._embed(o, 2 + k) for o in spin_matrices(n.spin)] for k, n in enumerate(self.nuclei)]

    @property
    def S(self) -> list[np.ndarray]:
        return [a + b for a, b in zip(self.S1, self.S2)]

    # ---- terms -------------------------------------------------------------
    def H_exchange(self) -> np.ndarray:
        return -2.0 * self.J_ghz * sum(a @ b for a, b in zip(self.S1, self.S2))

    def H_zfs(self) -> np.ndarray:
        Dt = zfs_tensor(self.D_ghz, self.E_ghz, self.zfs_frame)
        S = self.S
        return sum(Dt[a, b] * S[a] @ S[b] for a in range(3) for b in range(3))

    def H_hyperfine(self) -> np.ndarray:
        H = np.zeros((self.dim, self.dim), complex)
        for k, n in enumerate(self.nuclei):
            A = _as_tensor(n.A_mhz) * 1e-3
            Se = self.S1 if n.electron == 0 else self.S2
            Ik = self.I[k]
            H += sum(A[a, b] * Se[a] @ Ik[b] for a in range(3) for b in range(3))
        return H

    def H_zeeman(self, B) -> np.ndarray:
        B = np.asarray(B, float)
        c = units.MU_B / units.H_PLANCK * 1e-9      # GHz / T
        H = np.zeros((self.dim, self.dim), complex)
        for g, Se in ((self.g1, self.S1), (self.g2, self.S2)):
            gB = B @ _as_tensor(g)
            H += c * sum(gB[a] * Se[a] for a in range(3))
        if self.nuclear_zeeman:
            cn = units.MU_N / units.H_PLANCK * 1e-9
            for k, n in enumerate(self.nuclei):
                H -= cn * n.gN * sum(B[a] * self.I[k][a] for a in range(3))
        return H

    def H0(self) -> np.ndarray:
        return self.H_exchange() + self.H_zfs() + self.H_hyperfine()

    def H(self, B=(0.0, 0.0, 0.0)) -> np.ndarray:
        return self.H0() + self.H_zeeman(B)

    def drive_operator(self, direction=(1.0, 0.0, 0.0)) -> np.ndarray:
        """Magnetic-dipole drive per tesla of B1: mu_B/h (n.g1.S1 + n.g2.S2), in GHz/T.

        The electron terms dominate; nuclear terms are omitted (factor ~1e-3).
        """
        n = np.asarray(direction, float)
        n = n / np.linalg.norm(n)
        c = units.MU_B / units.H_PLANCK * 1e-9
        out = np.zeros((self.dim, self.dim), complex)
        for g, Se in ((self.g1, self.S1), (self.g2, self.S2)):
            v = n @ _as_tensor(g)
            out += c * sum(v[a] * Se[a] for a in range(3))
        return out

    # ---- spin-state projectors ---------------------------------------------
    def projector_singlet(self) -> np.ndarray:
        S2tot = sum(s @ s for s in self.S)      # eigenvalues 0 (singlet) and 2 (triplet)
        return np.eye(self.dim) - S2tot / 2.0

    def projector_triplet(self) -> np.ndarray:
        return np.eye(self.dim) - self.projector_singlet()

    def eig(self, B=(0.0, 0.0, 0.0)):
        w, v = np.linalg.eigh(self.H(B))
        return w, v

    def to_qobj(self, M: np.ndarray):
        import qutip
        return qutip.Qobj(M, dims=[self.dims, self.dims])


@dataclass
class OneSpinModel:
    """Single S = 1/2 radical (monoradical qubit) with g tensor and hyperfine nuclei.

    Same interface as TwoSpinModel so spectrum, encoding and scorecard can use it:
    there is no exchange or zero-field term, and the triplet projector is zero.
    """
    g1: object = units.G_E
    nuclei: list[Nucleus] = field(default_factory=list)
    nuclear_zeeman: bool = True
    J_ghz: float = 0.0
    D_ghz: float = 0.0
    E_ghz: float = 0.0

    @cached_property
    def dims(self) -> list[int]:
        return [2] + [int(round(2 * n.spin + 1)) for n in self.nuclei]

    @property
    def dim(self) -> int:
        return int(np.prod(self.dims))

    def _embed(self, op: np.ndarray, site: int) -> np.ndarray:
        mats = [np.eye(d, dtype=complex) for d in self.dims]
        mats[site] = op
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    @cached_property
    def S1(self) -> list[np.ndarray]:
        return [self._embed(o, 0) for o in spin_matrices(0.5)]

    @property
    def S(self) -> list[np.ndarray]:
        return self.S1

    @cached_property
    def I(self) -> list[list[np.ndarray]]:
        return [[self._embed(o, 1 + k) for o in spin_matrices(n.spin)] for k, n in enumerate(self.nuclei)]

    def H_hyperfine(self) -> np.ndarray:
        H = np.zeros((self.dim, self.dim), complex)
        for k, n in enumerate(self.nuclei):
            A = _as_tensor(n.A_mhz) * 1e-3
            H += sum(A[a, b] * self.S1[a] @ self.I[k][b] for a in range(3) for b in range(3))
        return H

    def H_zeeman(self, B) -> np.ndarray:
        B = np.asarray(B, float)
        c = units.MU_B / units.H_PLANCK * 1e-9
        gB = B @ _as_tensor(self.g1)
        H = c * sum(gB[a] * self.S1[a] for a in range(3))
        if self.nuclear_zeeman:
            cn = units.MU_N / units.H_PLANCK * 1e-9
            for k, n in enumerate(self.nuclei):
                H = H - cn * n.gN * sum(B[a] * self.I[k][a] for a in range(3))
        return H

    def H0(self) -> np.ndarray:
        return self.H_hyperfine()

    def H(self, B=(0.0, 0.0, 0.0)) -> np.ndarray:
        return self.H0() + self.H_zeeman(B)

    def drive_operator(self, direction=(1.0, 0.0, 0.0)) -> np.ndarray:
        n = np.asarray(direction, float)
        n = n / np.linalg.norm(n)
        c = units.MU_B / units.H_PLANCK * 1e-9
        v = n @ _as_tensor(self.g1)
        return c * sum(v[a] * self.S1[a] for a in range(3))

    def projector_triplet(self) -> np.ndarray:
        return np.zeros((self.dim, self.dim))

    def projector_singlet(self) -> np.ndarray:
        return np.zeros((self.dim, self.dim))

    def eig(self, B=(0.0, 0.0, 0.0)):
        return np.linalg.eigh(self.H(B))

    def to_qobj(self, M: np.ndarray):
        import qutip
        return qutip.Qobj(M, dims=[self.dims, self.dims])
