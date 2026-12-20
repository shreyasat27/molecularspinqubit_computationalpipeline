"""Screen a radical spin qubit end to end, with its scope and accuracy stated.

    from msq.pipeline import MoleculeSpec, Pipeline
    p = Pipeline(MoleculeSpec.from_xyz("tempo", "tempo.xyz", multiplicity=2))
    print(p.plan())            # what the molecule needs, what can be computed, cost
    p.run()                    # cached steps -> results/screen/<name>/report.md

Supported (computed): light-atom organic radicals with one or two S = 1/2 centres.
Anything else still gets a plan that names the missing features and the method that
would supply them (see msq.applicability); the scorecard then marks the dependent
criteria "uncertain" rather than inventing numbers.

Input: an xyz/mol/sdf file, xyz text, or a SMILES string (MoleculeSpec.from_smiles: RDKit
conformers + UFF, then the `opt` step optimises with DFT).  Multiplicity defaults to the
number of unpaired electrons + 1 (SMILES radicals) or a doublet for odd-electron xyz input.

Steps (each cached as JSON in the output folder):
  opt        only for SMILES/force-field geometries: UKS B3LYP/6-31G(d,p) optimisation (geomeTRIC)
  scf        UKS B3LYP(VWN3)/6-31G(d,p) cart, DF, high-spin state; Mulliken spins
  exchange   biradical only: broken-symmetry J (Yamaguchi), stability-checked
  exchange_nevpt2  optional (nevpt2=True): CASSCF/NEVPT2 J on the radical pi orbitals; used instead of BS-DFT
  g          g tensor, Koseki 1e SOC + CPKS
  hyperfine  Fermi contact + spin dipolar tensors on every atom
  zfs        biradical only: distributed point-dipole D from the spin density
  t2         PyCCE CCE-2 Hahn echo: molecule 1H/19F/31P/11B (DFT A) + glassy solvent, 3 orientations
  t2_variants  T2 for protonated/deuterated molecule x protonated/deuterated solvent (deuteration advice)
  eseem      coherent 14N echo modulation (full hyperfine + DFT quadrupole), reported apart from T2
  score      DiVincenzo scorecard with benchmark-based intervals (msq.accuracy)
"""
from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import accuracy, units
from .applicability import Profile, assess, kind, report
from .params import Parameter, ParameterSet



def results_dir() -> Path:
    """Where results go unless `outdir` is given: $MSQ_RESULTS, or results/screen in the current folder."""
    return Path(os.environ.get("MSQ_RESULTS") or Path.cwd() / "results/screen")


def _short(path: Path) -> Path:
    path, here = Path(path).resolve(), Path.cwd().resolve()
    return path.relative_to(here) if path.is_relative_to(here) else path


AUX = "def2-universal-jkfit"
# Magnetic isotopes with natural abundance >= 80 % (IUPAC 2013 isotopic compositions, Meija et al.,
# Pure Appl. Chem. 88, 293 (2016)): 1H 99.99 %, 14N 99.6 %, 19F 100 %, 31P 100 %, 11B 80 %.
# Rare isotopes (13C 1.1 %, 29Si 4.7 %, 33S 0.8 %, 17O 0.04 %) and Cl (small, quadrupolar) are left out.
# 14N is treated by the ESEEM step, not as a T2 bath; 11B is included without its quadrupole term.
MAGNETIC = {"H": "1H", "N": "14N", "F": "19F", "P": "31P", "B": "11B"}
G_RATIO_D_H = 0.857438228 / 5.585694702      # 2H / 1H nuclear g (A scales with g_N)


@dataclass
class Conditions:
    B_T: float = 0.34            # X band
    T_K: float = 4.0
    t_pi_ns: float = 16.0        # free-spin pi pulse that sets B1
    solvent: str = "H"           # "H"/"D" = 1:1 water:glycerol (1H/2H), "none", or a key of
                                 # msq.solvents.SOLVENTS, "-d" suffix for deuterated (e.g. "toluene-d")

    def B1_T(self) -> float:
        return 0.5 / self.t_pi_ns / (units.G_E * units.MU_B / (2 * units.H_PLANCK) * 1e-9)


@dataclass
class MoleculeSpec:
    name: str
    symbols: list[str]
    xyz: np.ndarray
    multiplicity: int
    charge: int = 0
    core_sites: list[list[int]] | None = None    # optional radical-centre cores (atom indices)
    geometry_source: str = ""
    needs_opt: bool = False                      # True for force-field geometries (SMILES input)
    smiles: str = ""
    notes: list[str] = field(default_factory=list)

    @staticmethod
    def _default_multiplicity(symbols, charge, multiplicity):
        if multiplicity is not None:
            return int(multiplicity)
        from pyscf.data.elements import charge as Z
        n_el = sum(Z(s) for s in symbols) - charge
        if n_el % 2:
            return 2
        raise ValueError("even number of electrons: give the multiplicity (1 closed shell, 3 triplet biradical)")

    @classmethod
    def from_xyz(cls, name, path_or_text, multiplicity=None, charge=0, core_sites=None, geometry_source=""):
        is_file = isinstance(path_or_text, Path) or ("\n" not in str(path_or_text) and Path(str(path_or_text)).is_file())
        txt = Path(path_or_text).read_text() if is_file else str(path_or_text)
        lines = [l for l in txt.strip().splitlines() if l.strip()]
        if lines[0].strip().isdigit():
            lines = lines[2:]
        sym = [l.split()[0] for l in lines]
        xyz = np.array([[float(v) for v in l.split()[1:4]] for l in lines])
        return cls(name, sym, xyz, cls._default_multiplicity(sym, charge, multiplicity), charge, core_sites,
                   geometry_source or (str(path_or_text) if is_file else "xyz text"))

    @classmethod
    def from_file(cls, name, path, multiplicity=None, charge=None, core_sites=None):
        """.xyz, or .mol/.sdf via RDKit (explicit hydrogens kept; radicals from the file's valences)."""
        path = Path(path)
        if path.suffix.lower() == ".xyz":
            return cls.from_xyz(name, path, multiplicity, charge or 0, core_sites)
        from rdkit import Chem
        m = Chem.MolFromMolFile(str(path), removeHs=False) if path.suffix.lower() == ".mol" else \
            next(Chem.SDMolSupplier(str(path), removeHs=False))
        return cls._from_rdkit(name, m, multiplicity, charge, core_sites, f"{path} (as given)", needs_opt=False)

    @classmethod
    def from_smiles(cls, name, smiles, multiplicity=None, charge=None, core_sites=None, n_conf=30, seed=7):
        """3D structure from SMILES: RDKit ETKDGv3 conformers, UFF-relaxed, lowest kept; DFT `opt` step follows.

        Radical centres are written as in RDKit SMILES, e.g. TEMPO 'CC1(C)CCCC(C)(C)N1[O]'.
        The spread of conformer energies is recorded as a flexibility note."""
        from rdkit import Chem
        from rdkit.Chem import AllChem
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            raise ValueError(f"RDKit cannot parse SMILES {smiles!r}")
        m = Chem.AddHs(m)
        ps = AllChem.ETKDGv3(); ps.randomSeed = seed
        ids = list(AllChem.EmbedMultipleConfs(m, numConfs=n_conf, params=ps))
        if not ids:
            raise RuntimeError("RDKit could not embed a 3D structure")
        res = AllChem.UFFOptimizeMoleculeConfs(m, maxIters=2000)
        E = np.array([e for _, e in res])
        best = int(np.argmin(E))
        conf_m = Chem.Mol(m, confId=ids[best])
        conf_m.RemoveAllConformers(); conf_m.AddConformer(m.GetConformer(ids[best]), assignId=True)
        spec = cls._from_rdkit(name, conf_m, multiplicity, charge, core_sites,
                               f"RDKit ETKDGv3 + UFF, lowest of {len(ids)} conformers (to be DFT-optimised)",
                               needs_opt=True)
        spec.smiles = smiles
        low = int(np.sum(E - E.min() < 3.0))         # kcal/mol (UFF)
        from rdkit.Chem import rdMolAlign
        rms = [rdMolAlign.GetBestRMS(Chem.RemoveHs(m), Chem.RemoveHs(m), ids[best], i) for i in ids
               if i != ids[best] and E[ids.index(i)] - E.min() < 3.0]
        distinct = sum(1 for r in rms if r > 0.5)
        if distinct:
            spec.notes.append(f"flexible: {distinct} other conformer(s) within 3 kcal/mol (UFF) differ by > 0.5 A "
                              "heavy-atom RMSD; hyperfine and J can differ between them. Only the lowest is computed.")
        return spec

    @classmethod
    def _from_rdkit(cls, name, m, multiplicity, charge, core_sites, source, needs_opt):
        from rdkit.Chem import Descriptors, rdmolops
        sym = [a.GetSymbol() for a in m.GetAtoms()]
        xyz = m.GetConformer().GetPositions()
        q = rdmolops.GetFormalCharge(m) if charge is None else charge
        n_rad = Descriptors.NumRadicalElectrons(m)
        mult = multiplicity if multiplicity is not None else (n_rad + 1 if n_rad else
                                                              cls._default_multiplicity(sym, q, None))
        return cls(name, sym, np.asarray(xyz), int(mult), int(q), core_sites, source, needs_opt=needs_opt)

    def atom(self) -> str:
        return "; ".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(self.symbols, self.xyz))


@dataclass
class Pipeline:
    spec: MoleculeSpec
    cond: Conditions = field(default_factory=Conditions)
    outdir: Path | None = None
    basis: str = "6-31g(d,p)"
    max_memory: int = 3000
    log_fn: object = print
    nevpt2: bool = False         # True: also compute J with CASSCF/NEVPT2 (tens of minutes for 60 atoms) and use it
    bs_stability: bool = True    # False: skip the (slow) stability check of the broken-symmetry solution
    level: str = "full"          # "full" | "screen" (skips g and ESEEM: faster, g set to the free-electron value)

    def __post_init__(self):
        self.outdir = Path(self.outdir or results_dir() / self.spec.name)
        self.outdir.mkdir(parents=True, exist_ok=True)
        self._check_same_molecule()
        opt = self.outdir / "opt.xyz"
        if opt.exists():                      # continue from a finished DFT optimisation
            lines = opt.read_text().splitlines()[2:]
            self.spec.xyz = np.array([[float(v) for v in l.split()[1:4]] for l in lines])
            self.spec.geometry_source = f"{_short(opt)} (DFT-optimised)"
            self.spec.needs_opt = False

    def _check_same_molecule(self):
        """Steps are cached by folder, so refuse a folder that holds another molecule's results."""
        s = self.spec
        new = dict(name=s.name, smiles=s.smiles, symbols=list(s.symbols), multiplicity=s.multiplicity, charge=s.charge,
                   basis=self.basis, core_sites=s.core_sites, xyz=np.round(s.xyz, 6).tolist())
        f = self.outdir / "inputs.json"
        started = any((self.outdir / n).exists() for n in ("opt.xyz", "hs.chk", "scf.json"))
        why = []
        if started and f.exists():
            old = json.loads(f.read_text())
            why = [k for k in ("symbols", "multiplicity", "charge", "basis", "core_sites") if old[k] != new[k]]
            if old["smiles"] or new["smiles"]:          # built 3D coordinates may differ between RDKit versions
                why += ["SMILES"] if old["smiles"] != new["smiles"] else []
            elif not why and np.abs(np.array(old["xyz"]) - s.xyz).max() > 1e-3:
                why.append("geometry")
        elif started and (c := self._cached("scf")) and len(c["spin_pop"]) != len(s.symbols):
            why = ["symbols"]                            # folder from before inputs.json existed
        if why:
            raise ValueError(f"{_short(self.outdir)} already holds results for a different input (changed: "
                             f"{', '.join(why)}). Use another name, or delete that folder to start again.")
        if not (started and f.exists()):
            f.write_text(json.dumps(new))

    def _cached_at_field(self, name):
        """Cached T2 result, unless it was computed at another field."""
        c = self._cached(name)
        if c is None or c.get("B_T") == self.cond.B_T:
            return c
        if c.get("B_T") is None:
            self.log(f"{name}: cached result does not record its field; using it as if B = {self.cond.B_T:g} T")
            return c
        self.log(f"{name}: cached result is for B = {c['B_T']:g} T, recomputing at {self.cond.B_T:g} T")
        return None

    # ---- helpers -------------------------------------------------------------
    def log(self, msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  [{self.spec.name}] {msg}"
        self.log_fn(line)
        with open(self.outdir / "run.log", "a") as f:
            f.write(line + "\n")

    def _cached(self, name):
        f = self.outdir / f"{name}.json"
        return json.loads(f.read_text()) if f.exists() else None

    def _save(self, name, data):
        tmp = self.outdir / f".{name}.tmp"                # write, then rename: a killed run leaves no half file
        tmp.write_text(json.dumps(data, indent=1, default=float))
        tmp.replace(self.outdir / f"{name}.json")
        return data

    @property
    def chk(self) -> Path:
        return self.outdir / "hs.chk"

    def profile(self) -> Profile:
        s = self._cached("scf")
        return Profile(self.spec.symbols, self.spec.xyz, self.spec.multiplicity, self.spec.charge,
                       spin_pop=None if s is None else np.array(s["spin_pop"]),
                       sites=self.spec.core_sites)

    def kind(self) -> str:
        return kind(self.profile())

    def centres(self) -> list[list[int]]:
        from .zfs import assign_centres
        p = self.profile()
        core = p.centres()
        if p.spin_pop is None or len(core) != 2:
            return core
        return assign_centres(p.xyz, p.spin_pop, core)

    def _mf(self):
        """UKS object carrying the saved high-spin wavefunction."""
        from pyscf import dft, lib
        mol = lib.chkfile.load_mol(str(self.chk))
        mol.max_memory = self.max_memory
        d = lib.chkfile.load(str(self.chk), "scf")
        mf = dft.UKS(mol, xc="b3lypg").density_fit(auxbasis=AUX)
        mf.mo_coeff, mf.mo_occ, mf.mo_energy, mf.e_tot = d["mo_coeff"], d["mo_occ"], d["mo_energy"], d["e_tot"]
        mf.converged = True
        return mf

    # ---- plan ----------------------------------------------------------------------
    def plan(self) -> str:
        p = self.profile()
        a = assess(p)
        steps = self.steps()
        hrs = p.scf_hours() or 0
        est = {"opt": 15 * hrs, "scf": hrs, "exchange": 3 * hrs, "exchange_nevpt2": 4 * hrs, "g": 1.5 * hrs, "hyperfine": 0.05, "zfs": 0.01,
               "t2": 0.1, "t2_variants": 0.3, "eseem": 0.1, "score": 0}
        txt = report(p, self.spec.name)
        txt += "\n\n### Steps and estimated wall time (this Mac, single thread)\n\n"
        txt += "\n".join(f"- {s}: ~{est[s]:.2g} h" for s in steps)
        for n in self.spec.notes:
            txt += f"\n\n- Note: {n}"
        if a["blockers"]:
            txt += ("\n\nSteps that are out of scope for this molecule are skipped; their scorecard "
                    "criteria stay 'uncertain' unless literature values are supplied.")
        (self.outdir / "plan.md").write_text(txt + "\n")
        return txt

    def steps(self) -> list[str]:
        k = self.kind()
        if k == "biradical":
            st = ["scf", "exchange"] + (["exchange_nevpt2"] if self.nevpt2 else []) + \
                 ["g", "hyperfine", "zfs", "t2", "t2_variants", "eseem", "score"]
        elif k == "monoradical":
            st = ["scf", "g", "hyperfine", "t2", "t2_variants", "eseem", "score"]
        else:
            return ["score"]
        if self.level == "screen":
            st = [x for x in st if x not in ("g", "eseem")]
        if self.spec.needs_opt:
            st.insert(0, "opt")
        return st

    def opt(self):
        """DFT geometry optimisation (needed after a SMILES/force-field start)."""
        f = self.outdir / "opt.xyz"
        if f.exists():
            return dict(file=str(f))
        from pyscf import dft, gto
        from pyscf.geomopt.geometric_solver import optimize
        mol = gto.M(atom=self.spec.atom(), basis=self.basis, cart=True, charge=self.spec.charge,
                    spin=self.spec.multiplicity - 1, verbose=0, max_memory=self.max_memory)
        mf = dft.UKS(mol, xc="b3lypg").density_fit(auxbasis=AUX)
        t = time.time()
        self.log(f"opt: UKS B3LYP/{self.basis} optimisation of {mol.natm} atoms (multiplicity {self.spec.multiplicity})")
        m2 = optimize(mf, maxsteps=100)
        X = m2.atom_coords(unit="Angstrom")
        f.write_text(f"{len(X)}\nUKS B3LYP(VWN3)/{self.basis} cart DF, multiplicity {self.spec.multiplicity}, "
                     f"from {self.spec.geometry_source}\n" +
                     "\n".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(self.spec.symbols, X)) + "\n")
        self.spec.xyz = X
        self.spec.geometry_source = f"{f.name} (DFT-optimised)"
        self.spec.needs_opt = False
        for c in ("scf", "hyperfine", "g", "exchange", "zfs"):    # anything computed on the old geometry is stale
            (self.outdir / f"{c}.json").unlink(missing_ok=True)
        self.log(f"opt: done in {time.time() - t:.0f} s")
        return dict(file=str(f), seconds=time.time() - t)

    # ---- steps -----------------------------------------------------------------------
    def scf(self):
        if (c := self._cached("scf")) is not None:
            return c
        from pyscf import dft, gto
        from .decoherence.hyperfine import mulliken_spins
        mol = gto.M(atom=self.spec.atom(), basis=self.basis, cart=True, charge=self.spec.charge,
                    spin=self.spec.multiplicity - 1, verbose=0, max_memory=self.max_memory)
        mf = dft.UKS(mol, xc="b3lypg").density_fit(auxbasis=AUX)
        mf.conv_tol = 1e-9
        mf.chkfile = str(self.chk)
        t = time.time()
        mf.kernel()
        if not mf.converged:
            mf = mf.newton(); mf.kernel(mf.mo_coeff, mf.mo_occ)
        s = mulliken_spins(mol, mf.make_rdm1())
        out = dict(energy=mf.e_tot, s2=float(mf.spin_square()[0]), converged=bool(mf.converged),
                   nbf=mol.nao_nr(), seconds=time.time() - t, spin_pop=s.tolist(),
                   method=f"UKS B3LYP(VWN3)/{self.basis} cart, DF {AUX}", geometry=self.spec.geometry_source)
        self.log(f"scf: E = {mf.e_tot:.8f}, <S2> = {out['s2']:.4f}, nbf = {out['nbf']}, {out['seconds']:.0f} s")
        return self._save("scf", out)

    def exchange(self):
        if (c := self._cached("exchange")) is not None:
            return c
        from .dft.bs_dft import run_bs
        cen = self.centres()
        if len(cen) != 2:
            raise RuntimeError(f"exchange needs two radical centres, found {len(cen)}: pass core_sites")
        r = run_bs(self.spec.atom(), "B3LYP", system=self.spec.name, basis=self.basis, cart=True, density_fit=True,
                   auxbasis=AUX, sites={"A": cen[0], "B": cen[1]}, max_memory=self.max_memory, stability=self.bs_stability,
                   chkfile=str(self.outdir / "exchange"), restart=True, log=self.log)
        d = json.loads(r.to_json())
        if not self.bs_stability:
            d.setdefault("notes", []).append("BS stability check skipped")
        self.log(f"exchange: J = {r.J_cm:.3f} cm-1; notes {r.notes}")
        return self._save("exchange", d)

    def exchange_nevpt2(self):
        """J from SA-CASSCF + SC-NEVPT2 on the pi orbitals of the two radicals (msq.dft.multiref)."""
        if (c := self._cached("exchange_nevpt2")) is not None:
            return c
        from .dft import multiref as mr
        sites = mr.spin_sites(self.spec.symbols, self.spec.xyz, self.scf()["spin_pop"])
        mf = mr.triplet_reference(self.spec.atom(), basis=self.basis, max_memory=self.max_memory,
                                  chk=str(self.outdir / "nevpt2_rohf.chk"))
        r = mr.automatic_exchange(mf, sites, log=self.log, orbitals=str(self.outdir / "nevpt2_orbitals.npy"))
        r["sites"] = sites
        self.log(f"exchange_nevpt2: J = {r.get('J_NEVPT2_cm', float('nan')):.3f} cm-1; notes {r['notes']}")
        return self._save("exchange_nevpt2", r)

    def usable_nevpt2(self):
        r = self._cached("exchange_nevpt2")
        if r and "J_NEVPT2_cm" in r and not any("unreliable" in n for n in r.get("notes", [])):
            return r
        return None

    def usable_exchange(self):
        """The exchange result, or None if it is missing or the calculation flagged it as unreliable."""
        ex = self._cached("exchange")
        return None if ex is None or any("unreliable" in n for n in ex.get("notes", [])) else ex

    def g(self):
        if (c := self._cached("g")) is not None:
            return c
        from .dft.properties import run_g
        r = run_g(self._mf(), "koseki")
        self.log(f"g: principal {np.round(r['principal'], 5)}, g_iso {r['g_iso']:.5f} ({r['seconds']:.0f} s)")
        return self._save("g", r)

    def hyperfine(self):
        if (c := self._cached("hyperfine")) is not None:
            return c
        from .dft.properties import run_hfc
        mf = self._mf()
        rows = run_hfc(mf, list(range(mf.mol.natm)))
        for r in rows:
            r["isotope"] = MAGNETIC.get(r["element"])
            r["A_max_abs"] = float(np.max(np.abs(r["principal"])))
        mag = [r for r in rows if r["isotope"]]
        self.log("hyperfine: largest |A| " + ", ".join(
            f"{el} {max((r['A_max_abs'] for r in mag if r['element'] == el), default=0):.2f} MHz" for el in MAGNETIC))
        return self._save("hyperfine", dict(nuclei=rows, method="Fermi contact + spin dipolar, UKS B3LYP"))

    def zfs(self):
        if (c := self._cached("zfs")) is not None:
            return c
        from .zfs import distributed_dipolar_zfs, point_dipole_zfs
        s = np.array(self._cached("scf")["spin_pop"])
        cen = self.centres()
        d = distributed_dipolar_zfs(self.spec.xyz, s, cen)
        pd = point_dipole_zfs(self.spec.xyz, s, cen)
        out = dict(D_ghz=d["D_ghz"], E_ghz=d["E_ghz"], tensor_ghz=d["tensor_ghz"].tolist(), centres=cen,
                   point_dipole_D_ghz=pd["D_ghz"], centre_separation=pd["r_angstrom"],
                   method="distributed point dipoles between the two centres (Mulliken spins)")
        self.log(f"zfs: D = {d['D_ghz']:.4f} GHz, E = {d['E_ghz']:.4f} GHz (single dipole {pd['D_ghz']:.4f})")
        return self._save("zfs", out)

    def t2(self, solvent: str | None = None, seeds=(0, 1, 2), r_excl: float = 2.5, r_bath: float = 20.0,
           mol_deuterated: bool = False):
        from . import solvents as solv
        solvent = solvent or self.cond.solvent
        skey, fH = solv.parse(solvent)
        key = f"t2_{solvent}" + ("_molD" if mol_deuterated else "")
        if (c := self._cached_at_field(key)) is not None:
            return c
        from scipy.spatial import cKDTree
        from scipy.spatial.transform import Rotation
        from .decoherence.cce import _fit, hahn_echo_center
        from .decoherence.hyperfine import bath_point_dipolar
        from .decoherence.solvent import random_shell
        s = np.array(self._cached("scf")["spin_pop"])
        hf = self._cached("hyperfine")["nuclei"]
        X = self.spec.xyz
        w = np.abs(s)
        centre = (X * w[:, None]).sum(0) / w.sum()
        S = 0.5 * (self.spec.multiplicity - 1)
        bi = S == 1.0
        zfs = np.array(self._cached("zfs")["tensor_ghz"]) if bi else None
        mol_nuc = [r for r in hf if r["isotope"] and r["isotope"] != "14N"]   # 14N: ESEEM step, not decay
        iso_m = [("2H" if mol_deuterated and r["isotope"] == "1H" else r["isotope"]) for r in mol_nuc]
        xyz_m = np.array([X[r["atom"]] for r in mol_nuc]).reshape(-1, 3) - centre
        A_m = np.array([np.array(r["A"]) * (G_RATIO_D_H if i == "2H" else 1.0)
                        for r, i in zip(mol_nuc, iso_m)]).reshape(-1, 3, 3)
        keep = np.abs(s) > 0.01
        spin_x, spin_p = X[keep] - centre, s[keep]
        orient = [np.zeros(3), np.array([np.pi / 2, 0, 0]), np.array([0, np.pi / 2, 0])]

        def echo(t, ors, sds):
            Ls = []
            for o in ors:
                R = Rotation.from_rotvec(o).as_matrix()
                for sd in sds:
                    parts_x, iso, parts_A = [xyz_m], list(iso_m), [A_m]
                    if skey is not None:
                        sol = random_shell(solv.SOLVENTS[skey].proton_molar, 0.0, r_bath, seed=sd)
                        sol = sol[cKDTree(X - centre).query(sol)[0] >= r_excl]
                        isH = np.random.default_rng(1000 + sd).random(len(sol)) < fH   # 1H / 2H at random sites
                        si = ["1H" if h else "2H" for h in isH]
                        parts_x.append(sol); iso += si
                        parts_A.append(bath_point_dipolar(sol, si, spin_x, spin_p, S=S))
                    Xb = np.vstack(parts_x) @ R.T
                    Ab = np.einsum("ij,njk,lk->nil", R, np.concatenate(parts_A), R)
                    zl = None if zfs is None else R @ zfs @ R.T
                    res = hahn_echo_center(Xb, iso, Ab, self.cond.B_T, t, spin=S, zfs_ghz=zl, alpha=0, beta=1,
                                           order=2, r_bath=r_bath, r_dipole=6.0, secular=True)
                    Ls.append(np.abs(res.coherence))
            return np.mean(Ls, axis=0), len(iso)

        t0 = time.time()
        tmax = 30.0
        for _ in range(6):                      # choose the time window on one orientation / seed
            t = np.linspace(0, tmax, 41)
            L, _n = echo(t, orient[:1], seeds[:1])
            if L[-1] > 0.2:
                tmax *= 3
            elif L[4] < 0.5:
                tmax /= 3
            else:
                break
        t = np.linspace(0, tmax, 61)
        L, nbath = echo(t, orient, seeds if skey is not None else seeds[:1])
        T2, n = _fit(t, L)
        out = dict(solvent=solvent, mol_deuterated=mol_deuterated, B_T=self.cond.B_T, T2_us=T2, stretch=n, t_us=t.tolist(),
                   L=L.tolist(), n_bath=nbath, r_excl=r_excl, r_bath=r_bath, seconds=time.time() - t0, S=S,
                   molecule_nuclei=sorted(set(iso_m)),
                   method="PyCCE 1.1.1 CCE-2, secular hyperfine, 3 orientations, random glass: "
                          + solv.describe(solvent)
                          + (", molecule fully deuterated" if mol_deuterated else ""))
        self.log(f"t2 ({solvent}{', molecule-d' if mol_deuterated else ''}): T2 = {T2 and round(T2, 2)} us, n = {n and round(n, 2)}, "
                 f"{nbath} bath spins, {out['seconds']:.0f} s")
        return self._save(key, out)

    def t2_variants(self):
        """T2 with molecule and solvent protonated / deuterated: which deuteration is worth making."""
        from . import solvents as solv
        skey, _ = solv.parse(self.cond.solvent)
        if (c := self._cached_at_field("t2_variants")) is not None and c.get("base", skey) == skey:
            return c
        if skey is None:
            return self._save("t2_variants", dict(rows=[], note="no solvent", B_T=self.cond.B_T, base=None))
        base = {"water_glycerol": ("H", "D")}.get(skey, (skey, skey + "-d"))
        has_H = "H" in self.spec.symbols
        rows = []
        for sv in base:
            for md in ((False, True) if has_H else (False,)):
                r = self.t2(sv, mol_deuterated=md)
                rows.append(dict(solvent=sv, mol_deuterated=md, T2_us=r["T2_us"], stretch=r["stretch"]))
        return self._save("t2_variants", dict(rows=rows, B_T=self.cond.B_T, base=skey))

    def eseem(self, bands=((0.34, "X"), (1.2, "Q"))):
        """Coherent 14N modulation of the echo (full hyperfine + DFT quadrupole, no secular approximation).

        Not a decay: reported separately from T2.  Depth k = 1 - min |L(t)| over 4 us."""
        if (c := self._cached("eseem")) is not None:
            return c
        from scipy.spatial.transform import Rotation
        from pyscf import lib, scf as pscf
        from pyscf.prop.efg import rhf as efg
        from .decoherence.cce import hahn_echo_center
        hf = self._cached("hyperfine")["nuclei"]
        N = [r for r in hf if r["isotope"] == "14N"]
        if not N:
            return self._save("eseem", dict(runs=[], note="no 14N"))
        idx = [r["atom"] for r in N]
        mol = lib.chkfile.load_mol(str(self.chk)); d = lib.chkfile.load(str(self.chk), "scf")
        dm = pscf.uhf.make_rdm1(d["mo_coeff"], d["mo_occ"])
        mf = pscf.UHF(mol); mf.verbose = 0
        V = np.asarray(efg.kernel(mf, efg_nuc=idx, dm=dm[0] + dm[1]))
        Q = 0.02044 * V * 234965.60186250674 / 2.0          # kHz; Q(14N) 20.44 mb; I = 1
        s = np.array(self._cached("scf")["spin_pop"]); w = np.abs(s)
        X = self.spec.xyz
        centre = (X * w[:, None]).sum(0) / w.sum()
        S = 0.5 * (self.spec.multiplicity - 1)
        zfs = np.array(self._cached("zfs")["tensor_ghz"]) if S == 1.0 else None
        A = np.array([r["A"] for r in N]).reshape(-1, 3, 3)
        tt = np.linspace(0, 4.0, 161)
        runs = []
        for B, band in bands:
            ks = []
            for o in ([0, 0, 0], [np.pi / 2, 0, 0], [0, np.pi / 2, 0]):
                R = Rotation.from_rotvec(o).as_matrix()
                r = hahn_echo_center((X[idx] - centre) @ R.T, ["14N"] * len(idx), np.einsum("ij,njk,lk->nil", R, A, R),
                                     B, tt, spin=S, zfs_ghz=None if zfs is None else R @ zfs @ R.T, alpha=0, beta=1,
                                     order=2, r_bath=30.0, r_dipole=12.0, secular=False,
                                     Q_khz=np.einsum("ij,njk,lk->nil", R, Q, R))
                ks.append(float(1 - np.abs(r.coherence).min()))
            runs.append(dict(band=band, B_T=B, depth=ks, depth_mean=float(np.mean(ks))))
            self.log(f"eseem ({band} band): 14N modulation depth {np.round(ks, 3)}")
        return self._save("eseem", dict(runs=runs, n_14N=len(idx),
                                        method="CCE-2, 14N only, full hyperfine + DFT EFG quadrupole, 3 orientations"))

    # ---- scorecard ---------------------------------------------------------------------
    def parameters(self) -> ParameterSet:
        ps = ParameterSet(self.spec.name)
        k = self.kind()
        out = _short(self.outdir)
        g = self._cached("g")
        if g:
            acc = accuracy.get("g/Koseki-B3LYP")
            pr = g["principal"]
            src = f"computed: {out}/g.json (orientation spread of principal values + benchmark error)"
            ps.add(Parameter("g1", g["g_iso"], "", src, kind="computed", lo=min(pr) + acc.lo, hi=max(pr) + acc.hi))
            if k == "biradical":
                ps.add(Parameter("g2", g["g_iso"], "", "computed: triplet g; site-resolved g not computed, "
                                 "Δg = 0 assumed", kind="computed"))
        else:
            ps.add(Parameter("g1", units.G_E, "", "condition: free-electron g (g not computed)", kind="condition"))
            if k == "biradical":
                ps.add(Parameter("g2", units.G_E, "", "condition: free-electron g", kind="condition"))
        if k == "biradical":
            ex, mr = self.usable_exchange(), self.usable_nevpt2()
            if mr:
                ps.add(accuracy.j_parameter(mr["J_NEVPT2_cm"], f"{out}/exchange_nevpt2.json", "J/CASSCF-NEVPT2"))
            elif ex:
                ps.add(accuracy.j_parameter(ex["J_cm"], f"{out}/exchange.json"))
            z = self._cached("zfs")
            if z:
                acc = accuracy.get("D/point-dipole")
                ps.add(acc.parameter("D", z["D_ghz"], "GHz", f"{out}/zfs.json"))
                ps.add(Parameter("E", z["E_ghz"], "GHz", f"computed: {out}/zfs.json", kind="computed",
                                 lo=0.0, hi=max(z["E_ghz"] * acc.hi, abs(z["D_ghz"]) / 3 * 0.1)))
        hf = self._cached("hyperfine")
        if hf:
            a = max(r["A_max_abs"] for r in hf["nuclei"] if r["isotope"])
            note = "1H, 14N; 13C at 1.1 % ignored"
            if k == "biradical":            # DFT gives A for the total spin S = 1, half of what one radical alone has
                a, note = 2 * a, note + "; twice the triplet value = coupling to one radical"
            ps.add(accuracy.get("A/FC+SD-B3LYP").parameter("A_max", a, "MHz", f"{out}/hyperfine.json ({note})"))
        t2 = self._cached(f"t2_{self.cond.solvent}")
        if t2 and t2["T2_us"]:
            from . import solvents as solv
            key = accuracy.t2_key(solv.proton_conc(self.cond.solvent), self.profile().methyl_groups() > 0)
            ps.add(accuracy.get(key).parameter("T2", t2["T2_us"] * 1e3, "ns", f"{out}/t2_{self.cond.solvent}.json"))
        es = self._cached("eseem")
        if es and es.get("runs"):
            band = min(es["runs"], key=lambda r: abs(r["B_T"] - self.cond.B_T))
            ps.add(Parameter("eseem_depth", band["depth_mean"], "", f"computed: {out}/eseem.json ({band['band']} band, "
                             "mean over orientations)", kind="computed", lo=min(band["depth"]), hi=max(band["depth"])))
        c = self.cond
        ps.add(Parameter("B", c.B_T, "T", "condition: operating field", kind="condition"))
        ps.add(Parameter("T", c.T_K, "K", "condition: operating temperature", kind="condition"))
        ps.add(Parameter("B1", c.B1_T(), "T", f"condition: {c.t_pi_ns:g} ns free-spin pi pulse", kind="condition"))
        for n, v, s in [("f_min", 1.0, "window 1-100 GHz (v1 report)"), ("f_max", 100.0, "window 1-100 GHz"),
                        ("isolation_factor", 10.0, "line separation >= 10x Rabi frequency (heuristic)"),
                        ("polarisation_min", 0.5, "majority thermal polarisation (heuristic)"),
                        ("coherence_ratio_min", 1e4, "DiVincenzo 2000: decoherence/gate time ~1e4"),
                        ("fidelity_min", 0.999, "single-qubit gate target (heuristic)")]:
            ps.add(Parameter(n, v, "", s, kind="threshold"))
        return ps

    def score(self) -> str:
        from . import scorecard
        from .decoherence import t1_toy
        ps = self.parameters()
        p = self.profile()
        k = kind(p)
        res = None
        parts = [f"# Screening report: {self.spec.name}", "",
                 f"Conditions: B = {self.cond.B_T} T, T = {self.cond.T_K} K, "
                 f"{self.cond.t_pi_ns:g} ns pi pulse, solvent '{self.cond.solvent}'.", "",
                 self._applicability(p), "", "## Parameters", "", "```", ps.table(), "```", ""]
        if k == "biradical" and "J" not in ps:
            why = "; ".join(n for n in (self._cached("exchange") or {}).get("notes", []) if "unreliable" in n)
            parts += ["## Scorecard", "", f"Not evaluated: no usable J{f' ({why})' if why else ''}. Measure J, or delete "
                      "exchange.json and run again with the stability check on."]
        elif k in ("monoradical", "biradical"):
            res = scorecard.evaluate(ps)
            parts += ["## Scorecard", "", scorecard.markdown_table(res), ""]
            for v in res["verdicts"]:
                parts.append(f"- **{v.number}. {v.criterion}**: " + "; ".join(v.notes))
        else:
            parts += ["## Scorecard", "", "Not evaluated: the spin model covers one or two S = 1/2 centres. "
                      "See the applicability section for what this molecule needs."]
        es = self._cached("eseem")
        if es and es.get("runs"):
            parts += ["", "## Coherent 14N modulation (ESEEM, not included in T2)", ""]
            for r in es["runs"]:
                parts.append(f"- {r['band']} band ({r['B_T']} T): modulation depth {r['depth_mean']:.2f} "
                             f"(orientations {', '.join(f'{x:.2f}' for x in r['depth'])})")
            if max(r["depth_mean"] for r in es["runs"]) > 0.5:
                parts.append("- Deep modulation: the qubit line is not a clean two-level transition; define the qubit "
                             "on a hyperfine-resolved line with selective pulses, or include the nitrogens in the register.")
        if "T2" in ps:
            T2s = ps["T2"].value * 1e-9
            parts += ["", f"T1 needed so that T1 does not limit T2 (toy relation, {t1_toy.LABEL}): "
                      f"T1 >= {t1_toy.required_T1(T2s) * 1e6:.3g} us. T1 itself is not computed."]
        if k in ("monoradical", "biradical"):
            from .experiment import sheet
            parts += ["", sheet(self)]
        parts += ["", "## Method accuracy used for the intervals", "", accuracy.table()]
        txt = "\n".join(parts) + "\n"
        (self.outdir / "report.md").write_text(txt)
        self._save("summary", dict(
            name=self.spec.name, smiles=self.spec.smiles, kind=k, multiplicity=self.spec.multiplicity,
            conditions=dict(B_T=self.cond.B_T, T_K=self.cond.T_K, t_pi_ns=self.cond.t_pi_ns, solvent=self.cond.solvent),
            parameters={q.name: dict(value=q.value, lo=q.interval[0], hi=q.interval[1], unit=q.unit, kind=q.kind,
                                     source=q.source) for q in ps.params.values()},
            encodings=res["encodings"] if res else [],
            verdicts=[dict(criterion=v.criterion, observable=v.observable, lo=v.lo, hi=v.hi, unit=v.unit,
                           threshold=v.threshold, verdict=v.verdict) for v in res["verdicts"]] if res else []))
        self.log(f"report written: {_short(self.outdir / 'report.md')}")
        return txt

    def _applicability(self, p) -> str:
        txt = report(p, self.spec.name)
        if self.kind() == "biradical" and self.usable_nevpt2():
            txt = txt.replace("| BS-DFT B3LYP, Yamaguchi | — |",
                              "| CASSCF/NEVPT2 on the radical π orbitals (BS-DFT B3LYP for comparison) | — |")
        return txt

    def run(self, steps: list[str] | None = None) -> str:
        """Run the computable steps for this molecule's class (cached), then write the report."""
        allowed = self.steps()
        if allowed == ["score"]:
            self.log(f"class '{self.kind()}' is outside the computed scope; writing the report only")
            return self.score()
        for s in (steps or allowed):
            if s not in allowed:
                self.log(f"step '{s}' does not apply to a {self.kind()}; skipped")
            elif s != "score":
                getattr(self, s)()
        return self.score()
