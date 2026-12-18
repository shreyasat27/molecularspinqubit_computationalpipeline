"""Benchmark: BS-DFT J of 1,1',5,5'-tetramethyl-6,6'-dioxo-3,3'-biverdazyl vs experiment.

    OMP_NUM_THREADS=1 .venv/bin/python scripts/run_biverdazyl.py

Experiment (Brook et al., J. Phys. Chem. 100, 2066 (1996)): singlet ground state,
triplet 760 cm-1 above -> J = -380 cm-1 for H = -2J S1.S2 (frozen CHCl3).
Crystal structure planar; molecule probably twisted in solution.

Steps: RDKit/UFF start -> UB3LYP/6-31G(d,p) triplet optimisation with the
inter-ring dihedral held at 0 (planar, as in the crystal) -> BS J at inter-ring
twists of 0, 30 and 60 degrees (rigid rotation of one ring about the C3-C3' bond).
"""
import json
import time
from pathlib import Path

import numpy as np

from msq.dft.bs_dft import run_bs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/biverdazyl"
OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "run.log"
SMILES = "CN1[N]C(=NN(C)C1=O)C1=NN(C)C(=O)N(C)[N]1"


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {msg}"
    print(line, flush=True)
    LOG.open("a").write(line + "\n")


def start_geometry():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(SMILES))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.UFFOptimizeMolecule(m, maxIters=2000)
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    xyz = m.GetConformer().GetPositions()
    # inter-ring bond: the two ring carbons bonded to each other, both with 2 ring-N neighbours
    cc = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()
          if b.GetBeginAtom().GetSymbol() == "C" and b.GetEndAtom().GetSymbol() == "C"
          and b.GetBeginAtom().IsInRing() and b.GetEndAtom().IsInRing()]
    assert len(cc) == 1, cc
    a, b = cc[0]
    na = [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors() if n.GetSymbol() == "N"][0]
    nb = [n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors() if n.GetSymbol() == "N"][0]
    return sym, xyz, (na, a, b, nb), m


def side_of(m, a, b):
    """Atom indices on b's side of the a-b bond."""
    seen, stack = {b}, [b]
    while stack:
        i = stack.pop()
        for n in m.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j not in seen and not (i == b and j == a):
                seen.add(j); stack.append(j)
    return sorted(seen)


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - b0 @ b1 * b1; w = b2 - b2 @ b1 * b1
    return np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w))


def set_dihedral(xyz, quad, side, target):
    i, j, k, l = quad
    cur = dihedral(*xyz[[i, j, k, l]])
    ang = np.radians(target - cur)
    axis = xyz[k] - xyz[j]; axis /= np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K
    new = xyz.copy()
    new[side] = (xyz[side] - xyz[k]) @ R.T + xyz[k]
    return new


def atom_str(sym, xyz):
    return "; ".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(sym, xyz))


def main():
    sym, xyz, quad, m = start_geometry()
    side = side_of(m, quad[1], quad[2])
    target0 = 180.0 if abs(dihedral(*xyz[list(quad)])) > 90 else 0.0
    xyz = set_dihedral(xyz, quad, side, target0)
    opt_file = OUT / "opt_triplet_B3LYP.xyz"
    if not opt_file.exists():
        from pyscf import dft, gto
        from pyscf.geomopt.geometric_solver import optimize
        mol = gto.M(atom=atom_str(sym, xyz), basis="6-31g(d,p)", cart=True, spin=2, verbose=3,
                    max_memory=3000)
        mf = dft.UKS(mol).density_fit(auxbasis="def2-universal-jkfit"); mf.xc = "b3lypg"
        cons = OUT / "constraints.txt"
        cons.write_text("$set\ndihedral %d %d %d %d %.1f\n" % (*[q + 1 for q in quad], target0))
        log(f"optimising triplet; start dihedral {dihedral(*xyz[list(quad)]):.1f}")
        t0 = time.time()
        mol_eq = optimize(mf, constraints=str(cons), maxsteps=80)
        xyz = mol_eq.atom_coords(unit="Angstrom")
        opt_file.write_text(f"{len(sym)}\nUB3LYP(VWN3)/6-31G(d,p) cart, triplet, inter-ring dihedral fixed at {target0}\n"
                            + "\n".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(sym, xyz)) + "\n")
        log(f"optimisation done in {time.time()-t0:.0f}s")
    else:
        lines = opt_file.read_text().splitlines()[2:]
        xyz = np.array([[float(v) for v in l.split()[1:]] for l in lines])
    rings = {"ringA": [i for i in range(len(sym)) if i not in side and sym[i] in "NO"],
             "ringB": [i for i in side if sym[i] in "NO"]}
    for twist in (0, 30, 60):
        f = OUT / f"J_twist{twist}.json"
        if f.exists():
            continue
        g = set_dihedral(xyz, quad, side, target0 + twist)
        r = run_bs(atom_str(sym, g), "B3LYP", system=f"biverdazyl twist {twist}", basis="6-31g(d,p)", cart=True,
                   density_fit=True, auxbasis="def2-universal-jkfit", sites=rings, max_memory=3000, stability=True, log=log)
        d = json.loads(r.to_json()); d.update(twist_deg=twist)
        f.write_text(json.dumps(d, indent=2))
        log(f"twist {twist}: J = {r.J_cm:.1f} cm-1 (expt -380)")
    log("all done")


if __name__ == "__main__":
    main()
