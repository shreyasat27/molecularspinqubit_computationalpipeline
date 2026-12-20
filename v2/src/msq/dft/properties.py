"""Magnetic properties from a converged UKS wavefunction (pyscf-properties, pinned 4eee5a4).

g tensor: 1e spin-orbit with Koseki effective charges + CPKS, common gauge at the spin
centroid.  Benchmarked on TEMPO (results/gtensor/tempo.json; see msq.accuracy).
Hyperfine: Fermi contact + spin dipolar (no PSO/SOC term).

`gen_vind` replaces pyscf.prop.nmr.uhf.gen_vind, whose alpha/beta stacking fails
for open-shell systems with PySCF 2.15.
"""
from __future__ import annotations

import time
import warnings

import numpy as np

warnings.filterwarnings("ignore", message="Module .* is under testing")
warnings.filterwarnings("ignore", message="Module .* is not fully tested")
from pyscf.prop import gtensor, hfc  # noqa: E402


def spin_centroid(mol, dm):
    """Mulliken-spin-weighted centre (Bohr): common gauge origin."""
    s = mol.intor("int1e_ovlp")
    sd = dm[0] - dm[1]
    pop = np.zeros(mol.natm)
    for i, (a0, a1) in enumerate(mol.aoslice_by_atom()[:, 2:]):
        pop[i] = np.einsum("ij,ji", sd[a0:a1], s[:, a0:a1])
    w = np.abs(pop)
    return (mol.atom_coords() * w[:, None]).sum(0) / w.sum()


def g_principal(gt):
    g = 0.5 * (gt + gt.T)
    return np.sort(np.linalg.eigvalsh(g))[::-1]


def gen_vind(mf):
    """Induced potential for the imaginary (magnetic) CPKS response.

    Same as pyscf.prop.nmr.uhf.gen_vind, except that the alpha and beta blocks are
    flattened before stacking: upstream stacks (n, nmo, nocc_a) with (n, nmo, nocc_b),
    which fails for any open-shell system with the PySCF 2.15 ucphf solver.
    Adapted from pyscf-properties (The PySCF Developers, Apache License 2.0; licenses/Apache-2.0.txt).
    """
    from functools import reduce
    vresp = mf.gen_response(hermi=2)
    mo_coeff, mo_occ = mf.mo_coeff, mf.mo_occ
    orboa = mo_coeff[0][:, mo_occ[0] > 0]
    orbob = mo_coeff[1][:, mo_occ[1] > 0]
    nocca, noccb = orboa.shape[1], orbob.shape[1]
    nmo = mo_coeff[0].shape[1]

    def vind(mo1):
        mo1 = np.asarray(mo1).reshape(-1, nmo * (nocca + noccb))
        mo1a = mo1[:, :nocca * nmo].reshape(-1, nmo, nocca)
        mo1b = mo1[:, nocca * nmo:].reshape(-1, nmo, noccb)
        dm1a = [reduce(np.dot, (mo_coeff[0], x, orboa.T.conj())) for x in mo1a]
        dm1b = [reduce(np.dot, (mo_coeff[1], x, orbob.T.conj())) for x in mo1b]
        dm1 = np.asarray(([d - d.conj().T for d in dm1a], [d - d.conj().T for d in dm1b]))
        v1ao = vresp(dm1)
        v1a = np.asarray([reduce(np.dot, (mo_coeff[0].T.conj(), x, orboa)) for x in v1ao[0]])
        v1b = np.asarray([reduce(np.dot, (mo_coeff[1].T.conj(), x, orbob)) for x in v1ao[1]])
        n = v1a.shape[0]
        return np.hstack((v1a.reshape(n, -1), v1b.reshape(n, -1))).ravel()
    return vind


def run_g(mf, mode, verbose=0):
    g = gtensor.uks.GTensor(mf)
    g.verbose = verbose
    g.cphf = gen_vind(mf)
    g.gauge_orig = spin_centroid(mf.mol, mf.make_rdm1())
    if mode == "full":
        g.para_soc2e = "SSO+SOO"
        g.so_eff_charge = False
    elif mode == "somf":
        g.para_soc2e = "SOMF"
        g.so_eff_charge = False
    elif mode == "koseki":
        g.para_soc2e = False
        g.so_eff_charge = True
    else:
        raise ValueError(mode)
    t = time.time()
    gt = g.kernel()
    return dict(mode=mode, g=np.asarray(gt).tolist(), principal=g_principal(gt).tolist(),
                g_iso=float(np.trace(gt) / 3), seconds=time.time() - t)


def run_hfc(mf, atoms):
    h = hfc.uks.HyperfineCoupling(mf)
    h.verbose = 0
    h.hfc_nuc = atoms
    dm = mf.make_rdm1()
    A = h.make_fcdip(dm, atoms)       # Fermi contact + spin dipolar (no PSO/SOC term)
    return [dict(atom=int(a), element=mf.mol.atom_symbol(a), A=Ai.tolist(),
                 principal=np.sort(np.linalg.eigvalsh(0.5 * (Ai + Ai.T))).tolist())
            for a, Ai in zip(atoms, A)]
