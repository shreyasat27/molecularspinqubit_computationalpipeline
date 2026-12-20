"""Exchange coupling of a biradical from CASSCF and strongly contracted NEVPT2.

Singlet and triplet are treated as proper spin states (no broken symmetry):

    H = -2J S1.S2,   E(S) - E(T) = 2J,   J = (E_S - E_T) / 2      (J > 0: triplet ground state)

1. ROHF triplet (density fitting).
2. Active space: the two singly occupied orbitals plus, if `pi_sites` is given, the
   doubly occupied and empty orbitals that overlap most with the local 2p(pi) functions
   of those atoms (AVAS-like projection, each site with its own ring normal, so it
   also works for twisted molecules).
3. CASSCF with orbitals averaged over the lowest singlet and triplet (equal weights).
   One common orbital set keeps the energy difference balanced when J is small.
4. CASCI + SC-NEVPT2 for each state.

The NEVPT2 driver reuses PySCF's perturber classes; the integrals are built from
density-fitting factors without storing (core,virtual|core,virtual), which would need
tens of GB for a 60-atom molecule.

Limits: correlation between the bridge and the spins enters only at second order unless
bridge orbitals are active; differences below ~1e-7 Eh (0.01 cm-1) are not resolved.
"""
from __future__ import annotations

import os
import time
from functools import reduce
from math import comb

import numpy as np

from .bs_dft import build_mol

HARTREE_CM = 219474.6313632


def ring_normal(xyz):
    """Unit normal of the best plane through a set of atoms."""
    x = np.asarray(xyz, float)
    return np.linalg.svd(x - x.mean(0))[2][2]


def pi_projection(mol, mo, sites):
    """<mo|P|mo> for the local 2p functions along each site's ring normal."""
    from pyscf import gto
    pmol = mol.copy()
    pmol.basis, pmol.spin, pmol.verbose = "minao", mol.spin, 0
    pmol.build(False, False)
    xyz = mol.atom_coords()
    labels = pmol.ao_labels(fmt=None)
    cols = []
    for atoms in sites.values():
        n = ring_normal(xyz[atoms])
        for a in atoms:
            v = np.zeros(pmol.nao_nr())
            for i, (ia, _, nl, m) in enumerate(labels):
                if ia == a and nl == "2p":
                    v[i] = n["xyz".index(m)]
            cols.append(v)
    C = np.array(cols).T
    s12 = gto.intor_cross("int1e_ovlp", mol, pmol) @ C
    s22 = C.T @ pmol.intor_symmetric("int1e_ovlp") @ C
    sa = mo.T @ s12
    return sa @ np.linalg.solve(s22, sa.T)


def spin_sites(symbols, xyz, spin_pop, threshold=0.05, bond=1.65):
    """The two radical pi systems: heavy atoms with |spin| >= threshold, split into bonded groups.

    Returns {"A": [...], "B": [...]} with at least three atoms each (needed for a plane), else raises.
    """
    xyz = np.asarray(xyz, float)
    atoms = [i for i, (s, p) in enumerate(zip(symbols, spin_pop)) if s not in ("H", "D") and abs(p) >= threshold]
    groups = []
    for i in atoms:
        joined = [g for g in groups if any(np.linalg.norm(xyz[i] - xyz[j]) < bond for j in g)]
        merged = sorted({i, *[j for g in joined for j in g]})
        groups = [g for g in groups if g not in joined] + [merged]
    groups.sort(key=lambda g: -sum(abs(spin_pop[j]) for j in g))
    if len(groups) < 2 or min(len(g) for g in groups[:2]) < 3:
        raise ValueError(f"could not find two radical pi systems of >= 3 atoms (groups {groups}); pass sites")
    return {"A": groups[0], "B": groups[1]}


def active_space(mf, sites=None, ndocc=0, nvirt=0, min_weight=0.5):
    """Reorder ROHF triplet orbitals to [core | active | virtual]. Returns mo, ncas, nelec, weights.

    ndocc / nvirt = None: take every orbital whose pi weight on the sites exceeds `min_weight`.
    """
    mo, occ = mf.mo_coeff, mf.mo_occ
    d, s, v = (mo[:, occ == k] for k in (2, 1, 0))
    if s.shape[1] != 2:
        raise ValueError("expected a triplet ROHF reference with two singly occupied orbitals")
    if not sites:
        ndocc = nvirt = 0
    weights = {}
    if ndocc != 0:
        w, u = np.linalg.eigh(pi_projection(mf.mol, d, sites))      # ascending: most pi-like last
        ndocc = int((w > min_weight).sum()) if ndocc is None else ndocc
        d, weights["docc"] = d @ u, w[::-1][:ndocc + 2].tolist()
    if nvirt != 0:
        w, u = np.linalg.eigh(-pi_projection(mf.mol, v, sites))     # most pi-like first
        nvirt = int((-w > min_weight).sum()) if nvirt is None else nvirt
        v, weights["virt"] = v @ u, (-w[:nvirt + 2]).tolist()
    return np.hstack([d, s, v]), ndocc + 2 + nvirt, 2 * ndocc + 2, weights


def _df_integrals(mc, mo, ncore, ncas):
    """NEVPT2 integrals from density-fitting factors, plus L_cv (c, v, Q) for the core-virtual class."""
    from . import fastdf
    nmo = mo.shape[1]
    Lpa, ppaa, Lcv, *_ = fastdf.mo_factors(mc._scf.with_df, mo, ncore, ncas, core_virtual=True)
    vhf = fastdf.core_potential(mc._scf.with_df.get_jk, mo, ncore)
    naux = len(Lpa)
    pacv = (Lpa.reshape(naux, -1).T @ Lcv.reshape(-1, naux).T).reshape(nmo, ncas, ncore, nmo - ncore - ncas)
    eris = dict(vhf_c=vhf, ppaa=ppaa, papa=fastdf.papa_from(Lpa), pacv=pacv, cvcv=None,
                h1eff=reduce(np.dot, (mo.T, mc.get_hcore(), mo)) + vhf)
    return eris, Lcv


def _sijrs(L, e_core, e_virt):
    """Two core electrons into two virtuals: spin-free MP2-like class, from L (c, v, Q)."""
    eia, e = e_core[:, None] - e_virt[None], 0.0
    for i in range(len(L)):
        for j in range(i + 1):
            g = L[i] @ L[j].T                                       # (a, b)
            t = g / (eia[i][:, None] + eia[j][None])
            e += (1 if i == j else 2) * (2 * np.vdot(t, g) - np.vdot(t, g.T))
    return float(e)


def sc_nevpt2(mc) -> dict:
    """SC-NEVPT2 correction of a converged single-root CASCI with a density-fitted reference."""
    from pyscf import fci
    from pyscf.mrpt import nevpt2 as nv
    pt = nv.NEVPT(mc)
    pt.verbose = 0
    pt.mo_coeff, pt.ci, pt.mo_energy = mc.canonicalize(mc.mo_coeff, ci=mc.ci, cas_natorb=True, verbose=0)
    ncore, ncas, nel = pt.ncore, pt.ncas, pt.nelecas
    nocc = ncore + ncas
    dm1, dm2, dm3 = fci.rdm.make_dm123("FCI3pdm_kern_sf", pt.ci, pt.ci, ncas, nel)
    dms = {"1": dm1, "2": dm2, "3": dm3, "4": None}
    eris, Lcv = _df_integrals(mc, pt.mo_coeff, ncore, ncas)
    link = tuple(fci.cistring.gen_linkstr_index(range(ncas), n) for n in nel)
    aaaa = eris["ppaa"][ncore:nocc, ncore:nocc].copy()
    dms["f3ca"] = nv._contract4pdm("NEVPTkern_cedf_aedf", aaaa, pt.ci, ncas, nel, link)
    dms["f3ac"] = nv._contract4pdm("NEVPTkern_aedf_ecdf", aaaa, pt.ci, ncas, nel, link)
    e = {"Sr": nv.Sr(pt, pt.ci, dms, eris)[1], "Si": nv.Si(pt, pt.ci, dms, eris)[1],
         "Sijrs": _sijrs(Lcv, pt.mo_energy[:ncore], pt.mo_energy[nocc:])}
    for name in ("Sijr", "Srsi", "Srs", "Sij", "Sir"):
        e[name] = getattr(nv, name)(pt, dms, eris)[1]
    return {k: float(v) for k, v in e.items()}


def triplet_reference(atom, basis="6-31g(d,p)", cart=True, auxbasis="def2-universal-jkfit",
                      max_memory=3000, chk=None):
    """Density-fitted ROHF triplet. Returns the mean-field object."""
    from pyscf import scf
    from .fastdf import FastDF
    mol = build_mol(atom, basis=basis, cart=cart, spin=2, max_memory=max_memory)
    with_df = FastDF(mol, auxbasis)
    with_df.max_memory = max_memory
    mf = scf.ROHF(mol).density_fit(auxbasis=auxbasis, with_df=with_df)
    # only a starting point: CASSCF re-optimises every orbital, so a tight threshold is wasted time
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.verbose = 1e-6, 2e-3, 150, 0
    if chk:
        mf.chkfile = chk
    mf.kernel(mf.from_chk(chk) if chk and os.path.exists(chk) else None)
    if not mf.converged:
        mf = mf.newton()
        mf.kernel()
        mf = mf.undo_newton()
    return mf


def _solver(mol, state):
    from pyscf import fci
    s = fci.direct_spin1.FCI(mol) if state == "T" else fci.direct_spin0.FCI(mol)
    s.spin, s.conv_tol, s.max_cycle, s.verbose = (2 if state == "T" else 0), 1e-12, 200, 0
    # Small CI matrices are otherwise diagonalised directly in determinants, where a singlet
    # degenerate with the M_S = 0 triplet mixes with it and PySCF discards both.
    s.davidson_only, s.pspace_size = True, 0
    return s


def reduce_active_space(mf, mo, ncas, nelec, occ_max=1.98, occ_min=0.02):
    """Keep only the orbitals that are really partly occupied.

    Takes the orbitals of a larger CAS, forms natural orbitals of the averaged singlet and triplet
    density, and moves those above `occ_max` to the core and below `occ_min` to the virtuals.
    Returns (mo, ncas, nelec, occupations of the larger space).
    """
    from pyscf import mcscf
    half, dm = nelec // 2, 0
    for state, n in (("T", (half + 1, half - 1)), ("S", (half, half))):
        ci = mcscf.CASCI(mf, ncas, n)
        ci.verbose, ci.canonicalization, ci.fcisolver = 0, False, _solver(mf.mol, state)
        ci.kernel(mo)
        dm = dm + 0.5 * ci.fcisolver.make_rdm1(ci.ci, ncas, n)
    occ, u = np.linalg.eigh(-dm)
    occ, ncore = -occ, mf.mol.nelectron // 2 - half
    mo = mo.copy()
    mo[:, ncore:ncore + ncas] = mo[:, ncore:ncore + ncas] @ u
    up, down = int((occ > occ_max).sum()), int((occ < occ_min).sum())
    return mo, ncas - up - down, nelec - 2 * up, occ.round(4).tolist()


def _lowest_energy(ci, solver, mo, nroots=3):
    """Lowest CASCI energy of this spin from several roots: guards against a wrong starting state."""
    from pyscf import mcscf
    dim = int(np.prod([comb(ci.ncas, n) for n in ci.nelecas]))
    other = mcscf.CASCI(ci._scf, ci.ncas, ci.nelecas)
    other.verbose, other.canonicalization, other.fcisolver = 0, False, solver
    solver.nroots = min(nroots, dim)
    other.kernel(mo)
    return float(np.min(other.e_tot))


def automatic_exchange(mf, sites, log=print, orbitals=None) -> dict:
    """The recipe benchmarked on three verdazyls: all pi orbitals of the two radicals, CASCI natural
    occupations, keep 0.02-1.98, then SA-CASSCF + SC-NEVPT2 in that space."""
    mo, ncas, nel, w = active_space(mf, sites, None, None)
    mo, ncas2, nel2, occ = reduce_active_space(mf, mo, ncas, nel)
    log(f"pi space CAS({nel},{ncas}), occupations {occ} -> CAS({nel2},{ncas2})")
    half = nel2 // 2
    if orbitals and not os.path.exists(orbitals):
        np.save(orbitals, mo)
    r = exchange(mf, sites, half - 1, ncas2 - half - 1, log=log, orbitals=orbitals or None)
    r["pi_space"] = dict(active=f"CAS({nel},{ncas})", weights=w, occupations=occ)
    return r


def exchange(mf, sites=None, ndocc=0, nvirt=0, nevpt2=True, log=print, orbitals=None) -> dict:
    """J (cm-1) from state-averaged CASSCF and, by default, SC-NEVPT2 on top of it.

    orbitals : .npy path; the orbitals are saved there after every macro iteration and read back on restart.
    NEVPT2 is skipped when the CASSCF has not converged: its result would depend on where the run stopped.
    """
    from pyscf import fci, mcscf
    from . import fastdf
    t0 = time.time()
    mo, ncas, nelec, w = active_space(mf, sites, ndocc, nvirt)
    half = nelec // 2
    na = dict(T=(half + 1, half - 1), S=(half, half))
    label = f"CAS({nelec},{ncas})"

    mc = mcscf.CASSCF(mf, ncas, nelec)
    mc.verbose, mc.conv_tol, mc.conv_tol_grad, mc.max_cycle_macro = 0, 1e-8, 1e-4, 40
    mcscf.state_average_mix_(mc, [_solver(mf.mol, "T"), _solver(mf.mol, "S")], [0.5, 0.5])
    if orbitals and os.path.exists(orbitals):
        saved = np.load(orbitals)
        if saved.shape == mo.shape and np.allclose(saved.T @ mf.get_ovlp() @ saved, np.eye(mo.shape[1]), atol=1e-6):
            mo = saved
            log(f"{label}: restart from {os.path.basename(orbitals)}")

    def callback(env):
        if "imacro" in env and "norm_gorb" in env:
            log(f"{label}: macro {env['imacro']} E={env['e_tot']:.8f} gradient={env['norm_gorb']:.1e} {time.time() - t0:.0f}s")
            if orbitals:
                np.save(orbitals, env["mo"])
    mc.callback = callback
    mc.ao2mo = lambda mo_coeff=None: fastdf.casscf_integrals(mc, mc.mo_coeff if mo_coeff is None else mo_coeff)
    mc.kernel(mo)
    nevpt2 = nevpt2 and bool(mc.converged)
    log(f"{label}: SA-CASSCF converged={mc.converged} {time.time() - t0:.0f}s")
    out = dict(active=label, converged=bool(mc.converged), pi_weights=w, states={}, notes=[])
    for state in ("T", "S"):
        ci = mcscf.CASCI(mf, ncas, na[state])
        ci.verbose, ci.canonicalization, ci.fcisolver = 0, False, _solver(mf.mol, state)
        ci.kernel(mc.mo_coeff, ci0=mc.ci["TS".index(state)])
        low = _lowest_energy(ci, _solver(mf.mol, state), mc.mo_coeff)
        if low < ci.e_tot - 1e-7:
            out["notes"].append(f"unreliable: {state} is not the lowest state of its spin ({low - ci.e_tot:.2e} Eh)")
        r = dict(e_cas=float(ci.e_tot), s2=float(fci.spin_op.spin_square(ci.ci, ncas, na[state])[0]))
        dm1 = ci.fcisolver.make_rdm1(ci.ci, ncas, na[state])
        r["natural_occupations"] = np.linalg.eigvalsh(dm1)[::-1].round(4).tolist()
        if max(r["natural_occupations"]) > 1.999:
            out["notes"].append(f"{state}: active orbital(s) with occupation > 1.999 are redundant; use a smaller space")
        if nevpt2:
            r["nevpt2"] = sc_nevpt2(ci)
            r["e_pt2"] = r["e_cas"] + sum(r["nevpt2"].values())
        out["states"][state] = r
        log(f"{label}: {state} E={r['e_cas']:.8f} <S2>={r['s2']:.4f}"
            + (f" NEVPT2 {r['e_pt2']:.8f}" if nevpt2 else "") + f" {time.time() - t0:.0f}s")
    T, S = out["states"]["T"], out["states"]["S"]
    out["J_CASSCF_cm"] = (S["e_cas"] - T["e_cas"]) / 2 * HARTREE_CM
    if nevpt2:
        out["J_NEVPT2_cm"] = (S["e_pt2"] - T["e_pt2"]) / 2 * HARTREE_CM
    if not mc.converged:
        out["notes"].append("unreliable: CASSCF not converged")
    if abs(T["s2"] - 2) > 1e-3 or abs(S["s2"]) > 1e-3:
        out["notes"].append("unreliable: wrong spin state")
    out["seconds"] = time.time() - t0
    log(f"{label}: J CASSCF {out['J_CASSCF_cm']:.2f}"
        + (f", NEVPT2 {out['J_NEVPT2_cm']:.2f}" if nevpt2 else "") + " cm-1")
    return out
