"""Density fitting for 60-atom CASSCF on a laptop.

PySCF's own routines are correct but, for the CASSCF integrals, write every (Q|pq) factor
to disk (12 GB for 640 basis functions), and its macOS build runs on one core. Here the same
quantities are built in one pass over the AO factors with numpy's matrix products, which
use all cores, and nothing extra is written to disk.
"""
from __future__ import annotations

from functools import reduce
from types import SimpleNamespace

import numpy as np
from pyscf import df, lib


class FastDF(df.DF):
    """df.DF with multi-core Coulomb and exchange matrices for symmetric densities."""

    block = 64          # auxiliary functions per pass

    def get_jk(self, dm, hermi=1, with_j=True, with_k=True, direct_scf_tol=None, omega=None):
        dms = np.asarray(dm)
        n = dms.shape[-1]
        dms = dms.reshape(-1, n, n)
        if omega or np.iscomplexobj(dms) or abs(dms - dms.transpose(0, 2, 1)).max() > 1e-10:
            return super().get_jk(dm, hermi, with_j, with_k, direct_scf_tol or 1e-14, omega)
        if self._cderi is None:
            self.build()
        idx = np.tril_indices(n)
        w = np.where(idx[0] == idx[1], 1.0, 2.0)
        packed = np.array([d[idx] * w for d in dms])
        vj, vk = np.zeros_like(packed), np.zeros_like(dms)
        factors = []
        for d in dms if with_k else ():
            e, c = np.linalg.eigh(d)
            factors.append([(s, (c[:, m] * np.sqrt(abs(e[m]))).T) for s, m in ((1, e > 1e-13), (-1, e < -1e-13))
                            if m.any()])
        for eri in self.loop(self.block):
            if with_j:
                vj += (packed @ eri.T) @ eri
            if with_k:
                L = lib.unpack_tril(eri)
                for k, parts in enumerate(factors):
                    for sign, c in parts:
                        z = np.matmul(c, L).reshape(-1, n)
                        vk[k] += sign * (z.T @ z)
        vj = lib.unpack_tril(vj).reshape(np.shape(dm)) if with_j else None
        return vj, (vk.reshape(np.shape(dm)) if with_k else None)


def mo_factors(with_df, mo, ncore, ncas, core_virtual=False, coulomb=False):
    """One pass over (Q|mu nu).

    Returns Lpa (Q,p,a), ppaa (p,q,a,b) and, on request, Lcv (c,v,Q) and
    the pairs j_pc = (pp|cc), k_pc = (pc|pc).
    """
    nao, nmo = mo.shape
    nocc, naux = ncore + ncas, with_df.get_naoaux()
    occ, npair = mo[:, :nocc], nao * (nao + 1) // 2
    act = slice(ncore, nocc)
    ta = np.tril_indices(ncas)
    Lpa = np.empty((naux, nmo, ncas))
    Lcv = np.empty((ncore, nmo - nocc, naux)) if core_virtual else None
    aa_ao = np.zeros((len(ta[0]), npair))
    cc_ao = np.zeros((ncore, npair)) if coulomb else None
    k_cp = np.zeros((ncore, nmo))
    b0 = 0
    for eri in with_df.loop(64):
        b1 = b0 + len(eri)
        L = np.matmul(np.matmul(occ.T, lib.unpack_tril(eri)), mo)            # (Q, occ, p)
        Lpa[b0:b1] = L[:, act].transpose(0, 2, 1)
        aa_ao += L[:, act, act][:, ta[0], ta[1]].T @ eri
        if core_virtual:
            Lcv[:, :, b0:b1] = L[:, :ncore, nocc:].transpose(1, 2, 0)
        if coulomb:
            cc_ao += np.einsum("qcc->qc", L[:, :ncore, :ncore]).T @ eri
            k_cp += np.einsum("qcp,qcp->cp", L[:, :ncore], L[:, :ncore])
        b0 = b1
    ppaa = np.empty((nmo, nmo, ncas, ncas))
    for a, b, v in zip(*ta, aa_ao):
        ppaa[:, :, a, b] = ppaa[:, :, b, a] = mo.T @ lib.unpack_tril(v) @ mo
    j_pc = None
    if coulomb:
        j_pc = np.empty((nmo, ncore))
        for c in range(ncore):
            j_pc[:, c] = np.einsum("up,up->p", mo, lib.unpack_tril(cc_ao[c]) @ mo)
    return Lpa, ppaa, Lcv, j_pc, k_cp.T


def core_potential(jk, mo, ncore):
    vj, vk = jk(mo[:, :ncore] @ mo[:, :ncore].T)
    return reduce(np.dot, (mo.T, 2 * vj - vk, mo))


def papa_from(Lpa):
    naux, nmo, ncas = Lpa.shape
    x = Lpa.reshape(naux, -1)
    return (x.T @ x).reshape(nmo, ncas, nmo, ncas)


def casscf_integrals(mc, mo):
    """The integrals PySCF's CASSCF needs, as an object with the same attributes as its own."""
    Lpa, ppaa, _, j_pc, k_pc = mo_factors(mc.with_df, mo, mc.ncore, mc.ncas, coulomb=True)
    return SimpleNamespace(ppaa=ppaa, papa=papa_from(Lpa), j_pc=j_pc, k_pc=k_pc,
                           vhf_c=core_potential(mc.with_df.get_jk, mo, mc.ncore), feri=None)
