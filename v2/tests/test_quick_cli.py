"""Value checker, command line, result-folder safety and the website bundle."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from msq import units
from msq.cli import main
from msq.quick import InputError, evaluate, markdown

TEMPO = dict(kind="one", g=2.0061, A_MHz=98.1, T2_us=4.33, B_T=1.2, T_K=20)
BI = dict(kind="two", g=2.006, J=9.47, D_MHz=-545, E_MHz=35, A_MHz=27.3, T2_us=4.3)
ROOT = Path(__file__).resolve().parents[1]


def test_one_radical_against_textbook_formulas():
    r = evaluate(TEMPO)
    f = 2.0061 * units.MU_B * 1.2 / units.H_PLANCK * 1e-9
    assert r["qubit_GHz"] == pytest.approx([f, f])
    pol = np.tanh(units.H_PLANCK * f * 1e9 / (2 * units.K_B * 20))
    assert r["verdicts"][1]["lo"] == pytest.approx(pol, rel=1e-6)
    assert r["verdicts"][2]["lo"] == pytest.approx(4330 / 16 * 2.0061 / units.G_E, rel=1e-6)
    assert [v["verdict"] for v in r["verdicts"]] == ["pass", "fail", "fail", "uncertain", "uncertain"]
    json.dumps(r, allow_nan=False)
    assert "TEMPO" in markdown({**r, "name": "TEMPO"})


def test_uncertainty_is_carried_through():
    wide = evaluate({**TEMPO, "T_K": 0.4, "T2_us": 160, "T2_us_pm": 50})
    assert wide["verdicts"][2]["verdict"] == "uncertain"
    assert evaluate({**TEMPO, "T2_us": 400})["verdicts"][2]["verdict"] == "pass"


def test_biradical_units_conventions_and_distance():
    a = evaluate(BI)
    assert a["encodings"] == ["triplet"] and a["spin_state"]["ground"] == "triplet"
    b = evaluate({**BI, "J": -2 * units.convert(9.47, "cm-1", "GHz"), "J_unit": "GHz", "J_conv": "+J"})
    assert b["spin_state"]["J_cm"] == pytest.approx(9.47)
    c = evaluate({**{k: v for k, v in BI.items() if k not in ("D_MHz", "E_MHz")}, "R_A": 11.4})
    assert c["spin_state"]["D_MHz"] == pytest.approx(-1.5 * 52.04 / 1.14**3, rel=5e-3)


@pytest.mark.parametrize("bad, word", [
    ({**TEMPO, "g": "two"}, "number"), ({**TEMPO, "T_K": 0}, "greater than zero"), ({**TEMPO, "T2_us": "nan"}, "finite"),
    ({**TEMPO, "T1_us": 1}, "2 × T1"), ({**TEMPO, "g_pm": -1}, "negative"), ({"kind": "two", "J": 1}, "distance"),
    ({"kind": "two", "D_MHz": 1}, "needs J"), ({**BI, "E_MHz": 400}, "D|/3"), ({**BI, "J_unit": "eV"}, "J_unit")])
def test_bad_values_are_explained(bad, word):
    with pytest.raises(InputError, match=word.replace("|", r"\|")):
        evaluate(bad)


def test_missing_values_stay_uncertain():
    r = evaluate({"kind": "one"})
    assert [v["verdict"] for v in r["verdicts"]][2:4] == ["uncertain", "uncertain"]
    assert any("free-electron" in a for a in r["assumed"])


def test_pi_pulse_matches_qutip():
    qutip = pytest.importorskip("qutip")
    from msq import dynamics as d
    for f, T1, T2, de in [(.01, None, None, 0), (.03, 1e4, 3e3, 0), (.02, 50., 90., .005), (1e-4, 1e5, 1e4, 0)]:
        S = (qutip.liouvillian(d.H_rotating(f, de), d.collapse_ops(T1, T2)) * (0.5 / f)).expm()
        ref = d.average_gate_fidelity(S, (-1j * np.pi / 2 * qutip.sigmax()).expm())
        assert d.pi_pulse(f, T1, T2, de)["F_avg"] == pytest.approx(ref, abs=1e-10)


def test_core_needs_numpy_only():
    code = ("import sys\nclass B:\n def find_spec(s, n, *a):\n"
            "  if n.split('.')[0] in ('scipy','qutip','pyscf','pycce','rdkit','matplotlib','pandas'): raise ImportError(n)\n"
            "sys.meta_path.insert(0, B())\nimport msq\nprint(msq.evaluate({'kind':'one','T2_us':4})['encodings'])")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0 and "single_spin" in r.stdout, r.stderr


def test_cli(capsys, tmp_path):
    assert main(["values", "--g", "2.0061", "--T2", "4.33", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["kind"] == "one"
    assert main(["values", "--J", "1"]) == 2 and "distance" in capsys.readouterr().err
    assert main(["compare", str(tmp_path)]) == 1
    assert main(["plan", "x", str(tmp_path / "nothere.xyz")]) == 2 and "file not found" in capsys.readouterr().err


def _spec(xyz="N 0 0 0\nO 0 0 1.28\nH 0.9 0 -0.4\nH -0.9 0 -0.4\n", mult=2):
    from msq.pipeline import MoleculeSpec
    return MoleculeSpec.from_xyz("m", xyz, mult)


def test_folder_of_another_molecule_is_refused(tmp_path):
    from msq.pipeline import Pipeline
    Pipeline(_spec(), outdir=tmp_path)
    Pipeline(_spec("N 0 0 0\nO 0 0 1.20\nH 0.9 0 -0.4\nH -0.9 0 -0.4\n"), outdir=tmp_path)     # nothing computed yet: fine
    (tmp_path / "scf.json").write_text(json.dumps(dict(spin_pop=[.5, .5, 0, 0])))
    Pipeline(_spec("N 0 0 0\nO 0 0 1.20\nH 0.9 0 -0.4\nH -0.9 0 -0.4\n"), outdir=tmp_path)
    with pytest.raises(ValueError, match="geometry"):
        Pipeline(_spec(), outdir=tmp_path)
    with pytest.raises(ValueError, match="symbols"):
        Pipeline(_spec("O 0 0 0\nH 0 0 1\n"), outdir=tmp_path)


def test_t2_from_another_field_is_not_reused(tmp_path):
    from msq.pipeline import Conditions, Pipeline
    p = Pipeline(_spec(), Conditions(B_T=1.2), outdir=tmp_path, log_fn=lambda m: None)
    p._save("t2_H", dict(T2_us=3.0, B_T=0.34))
    assert p._cached_at_field("t2_H") is None
    p._save("t2_H", dict(T2_us=3.0, B_T=1.2))
    assert p._cached_at_field("t2_H")["T2_us"] == 3.0


def test_website_bundle(tmp_path):
    """The files the site ships run on their own and give the results shown on the page."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import build_site
    build_site.build(tmp_path)
    pkg = tmp_path / "run/msq"; pkg.mkdir(parents=True)
    for k, t in json.loads((tmp_path / "msq_core.json").read_text()).items():
        (pkg / k).write_text(t)
    code = f"import sys, json; sys.path.insert(0, {str(pkg.parent)!r}); from msq.quick import evaluate; " \
           f"import msq.quick; assert 'run' in msq.quick.__file__; print(json.dumps(evaluate({TEMPO!r})))"
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert json.loads(r.stdout)["qubit_GHz"] == pytest.approx(evaluate(TEMPO)["qubit_GHz"]), r.stderr


def test_unreliable_J_is_not_used(tmp_path):
    from msq.pipeline import Pipeline
    p = Pipeline(_spec(), outdir=tmp_path, log_fn=lambda m: None)
    p._save("exchange", dict(J_cm=14684.0, notes=["BS energy 67.4 mEh ABOVE the triplet: J unreliable"]))
    assert p.usable_exchange() is None
    p._save("exchange", dict(J_cm=9.5, notes=["density fitting"]))
    assert p.usable_exchange()["J_cm"] == 9.5


def test_biradical_hyperfine_is_per_radical(tmp_path):
    """Two nitroxides of 84 MHz each appear as 42 MHz in the S = 1 tensor; the encoding needs 84."""
    from msq.pipeline import Pipeline
    xyz = "N 0 0 0\nO 0 0 1.28\nN 0 0 12\nO 0 0 13.28\n"
    p = Pipeline(_spec(xyz, 3), outdir=tmp_path, log_fn=lambda m: None)
    p._save("hyperfine", dict(nuclei=[dict(element="N", isotope="14N", atom=i, A_max_abs=42.0) for i in (0, 2)]))
    assert p.kind() == "biradical"
    assert p.parameters()["A_max"].value == pytest.approx(84.0)


def test_nevpt2_J_replaces_dft_when_present(tmp_path):
    from msq.pipeline import Pipeline
    xyz = "N 0 0 0\nO 0 0 1.28\nN 0 0 12\nO 0 0 13.28\n"
    p = Pipeline(_spec(xyz, 3), outdir=tmp_path, log_fn=lambda m: None)
    p._save("exchange", dict(J_cm=9.47, notes=[]))
    assert p.parameters()["J"].value == pytest.approx(9.47)
    p._save("exchange_nevpt2", dict(J_NEVPT2_cm=1.87, notes=[]))
    J = p.parameters()["J"]
    assert J.value == pytest.approx(1.87) and (J.lo, J.hi) == pytest.approx((1.87 * 0.75, 5.87))
    p._save("exchange_nevpt2", dict(J_NEVPT2_cm=1.87, notes=["unreliable: CASSCF not converged"]))
    assert p.parameters()["J"].value == pytest.approx(9.47)
