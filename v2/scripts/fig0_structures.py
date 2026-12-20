"""Figure 0: structures of the molecules used in this work, radical centres highlighted.

    .venv/bin/python scripts/fig0_structures.py

Writes figures/fig0_structures.{pdf,png}.  SMILES are written by hand in their radical form and
checked against the geometry files (same formula and connectivity) before drawing.
"""
import io
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from PIL import Image
from rdkit import Chem
from rdkit.Chem import Descriptors, rdDepictor, rdDetermineBonds, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

from msq import plotstyle

ROOT = Path(__file__).resolve().parents[1]
HL = (0.957, 0.447, 0.188, 0.28)      # plotstyle.SERIES[1] (orange), light tint: radical centres

# name, SMILES (radical form), atoms to highlight (SMARTS), title, what is measured / source
MOLS = [
    ("1c", "CN1C(=O)/C(=C/c2ccc(O)cc2C2=NC(C)(C)C(C)(C)N2[O])N=C1C1=NC(C)(C)C(C)(C)N1[O]", "[#8;X1]-[#7]",
     "(a) Diradical 1(c): the prediction",
     "GFP-type chromophore, two imino-nitroxides (cis).\n"
     "Not yet made or measured. IJQC 115, 1561 (2015)"),
    ("BTurea", "O=C(NC1CC(C)(C)N([O])C(C)(C)C1)NC1CC(C)(C)N([O])C(C)(C)C1", "[#8;X1]-[#7]",
     "(b) BTurea: measured biradical test",
     "Measured: R = 11.4 Å, D = 52.8 MHz, J = −20.5 MHz.\n"
     "Hu et al., J. Chem. Phys. 128, 052302 (2008)"),
    ("para", "CC(C)N1N=C(c2ccc(cc2)C2=NN(C(C)C)C(=O)N(C(C)C)[N]2)[N]N(C(C)C)C1=O", "[#7;X2;!$([#7]=*)]",
     "(c) para-bis(verdazyl)", "Weak-J benchmark: measured −14.9 cm⁻¹.\nGilroy et al., J. Org. Chem. 2007"),
    ("meta", "CC(C)N1N=C(c2cccc(c2)C2=NN(C(C)C)C(=O)N(C(C)C)[N]2)[N]N(C(C)C)C1=O", "[#7;X2;!$([#7]=*)]",
     "(d) meta-bis(verdazyl)", "Weak-J benchmark: measured +9.65 cm⁻¹.\nGilroy et al., J. Org. Chem. 2007"),
    ("biv", "CN1N=C(C2=NN(C)C(=O)N(C)[N]2)[N]N(C)C1=O", "[#7;X2;!$([#7]=*)]",
     "(e) Biverdazyl", "Strong-J benchmark: −380 cm⁻¹.\nBrook et al., J. Phys. Chem. 1996"),
    ("TEMPO", "CC1(C)CCCC(C)(C)N1[O]", "[#8;X1]-[#7]",
     "(f) TEMPO", "T2 benchmark.\nCanarie 2020; Jahn 2022"),
    ("PROXYL", "CC1(C)CC(N2C(=O)C=CC2=O)C(C)(C)N1[O]", "[#8;X1]-[#7]",
     "(g) 3-Maleimido-PROXYL", "T2 benchmark.\nBahrenberg 2021"),
]
CHECK = {"1c": "data/1c/UM06.xyz", "para": "results/bisverdazyl/para_xray.xyz",
         "meta": "results/bisverdazyl/meta_xray.xyz", "biv": "results/biverdazyl/opt_triplet_B3LYP.xyz"}


def check(name, mol):
    """Same formula, two radical electrons, and same heavy-atom connectivity as the geometry file."""
    assert Descriptors.NumRadicalElectrons(mol) == 2 or name in ("TEMPO", "PROXYL"), name
    if name not in CHECK:
        return
    ref = Chem.MolFromXYZFile(str(ROOT / CHECK[name]))
    rdDetermineBonds.DetermineConnectivity(ref)
    assert rdMolDescriptors.CalcMolFormula(ref) == rdMolDescriptors.CalcMolFormula(Chem.AddHs(mol)), name
    a = Chem.RemoveHs(ref, sanitize=False)
    for b in a.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
    q = Chem.RWMol(Chem.RemoveHs(mol))
    for b in q.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
    for at in q.GetAtoms():
        at.SetNumRadicalElectrons(0); at.SetNoImplicit(True); at.SetIsAromatic(False)
    for b in q.GetBonds():
        b.SetIsAromatic(False)
    assert a.GetNumAtoms() == q.GetNumAtoms() and a.GetNumBonds() == q.GetNumBonds() and a.HasSubstructMatch(q.GetMol(), useChirality=False), name


def draw(smiles, smarts, w, h):
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    hit = sorted({i for m in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)) for i in m})
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    o = d.drawOptions()
    o.bondLineWidth = 2
    o.minFontSize = 22
    o.highlightRadius = 0.45
    o.fixedBondLength = 60
    o.clearBackground = True
    o.padding = 0.08
    d.DrawMolecule(mol, highlightAtoms=hit, highlightAtomColors={i: HL for i in hit}, highlightBonds=[])
    d.FinishDrawing()
    im = Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB")
    box = Image.eval(im, lambda v: 255 - v).getbbox()                  # crop to the drawing
    return mol, np.asarray(im.crop((box[0] - 10, box[1] - 10, box[2] + 10, box[3] + 10)))


def main():
    plotstyle.apply()
    fig = plt.figure(figsize=(7.2, 9.0))
    gs = GridSpec(3, 6, figure=fig, height_ratios=[1.15, 1.0, 0.8], hspace=0.45, wspace=0.25)
    slots = [gs[0, :3], gs[0, 3:], gs[1, :3], gs[1, 3:], gs[2, :2], gs[2, 2:4], gs[2, 4:]]
    axes, imgs = [], []
    for (name, smi, sm, title, cap), slot in zip(MOLS, slots):
        mol, img = draw(smi, sm, 2400, 1800)
        check(name, mol)
        ax = fig.add_subplot(slot)
        ax.set_axis_off()
        ax.set_title(title, loc="left", fontsize=9.5, fontweight="bold", color=plotstyle.TEXT, pad=3)
        ax.text(0, -0.02, cap, transform=ax.transAxes, va="top", ha="left", fontsize=7.5, color=plotstyle.TEXT2)
        axes.append(ax); imgs.append(img)
    # one scale for every panel (same bond length on paper): pixels per inch set by the tightest fit
    W, H = fig.get_size_inches()
    dims = [(ax.get_position().width * W, ax.get_position().height * H) for ax in axes]
    P = max(max(im.shape[1] / w, im.shape[0] / h) for im, (w, h) in zip(imgs, dims))
    for ax, im, (w, h) in zip(axes, imgs, dims):
        x0, y0 = (w * P - im.shape[1]) / 2, (h * P - im.shape[0]) / 2
        ax.imshow(im, extent=(x0, x0 + im.shape[1], y0 + im.shape[0], y0))
        ax.set_xlim(0, w * P); ax.set_ylim(h * P, 0)
    out = ROOT / "figures/fig0_structures"
    fig.savefig(f"{out}.pdf")
    fig.savefig(f"{out}.png", dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    main()
