"""g tensor through pyscf-properties with the patched open-shell CPKS response."""
import importlib.util
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("pyscf.prop.gtensor")
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("gtensor_script", ROOT / "scripts/gtensor.py")
G = importlib.util.module_from_spec(spec)
sys.modules["gtensor_script"] = G
spec.loader.exec_module(G)


@pytest.fixture(scope="module")
def h2no():
    from pyscf import dft, gto
    mol = gto.M(atom="N 0 0 0; O 0 0 1.28; H 0.9 0 -0.4; H -0.9 0 -0.4",
                basis="6-31g(d,p)", cart=True, spin=1, verbose=0)
    mf = dft.UKS(mol, xc="b3lypg")
    mf.conv_tol = 1e-10
    mf.kernel()
    return mf


def test_nitroxide_g_pattern(h2no):
    g = np.array(G.run_g(h2no, "koseki")["principal"])
    shift = (g - 2.0023193) * 1e3
    # nitroxide pattern: large positive g_x shift, smaller g_y, g_z close to g_e
    assert 5 < shift[0] < 20 and 1 < shift[1] < shift[0] and abs(shift[2]) < 1


def test_density_fitting_matches(h2no):
    from pyscf import dft
    mfd = dft.UKS(h2no.mol, xc="b3lypg").density_fit()
    mfd.conv_tol = 1e-10
    mfd.kernel()
    a = np.array(G.run_g(h2no, "koseki")["principal"])
    b = np.array(G.run_g(mfd, "koseki")["principal"])
    assert np.allclose(a, b, atol=2e-5)


def test_hfc_matches_own_fermi_contact(h2no):
    """Isotropic part from pyscf-properties equals our Fermi-contact formula."""
    from msq.decoherence.hyperfine import molecule_hyperfine
    A = np.array(G.run_hfc(h2no, [0])[0]["A"])
    ours = [h for h in molecule_hyperfine(h2no.mol, h2no.make_rdm1(), S=0.5) if h["index"] == 0][0]
    assert np.trace(A) / 3 == pytest.approx(ours["A_iso"], rel=0.01)
