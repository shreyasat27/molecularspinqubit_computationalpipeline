"""Scope checks, accuracy registry, single-spin model, distributed ZFS and the driver."""
import numpy as np
import pytest

from msq import accuracy, units
from msq.applicability import Profile, assess, kind
from msq.encoding import choose_encoding
from msq.hamiltonian import OneSpinModel, dipolar_tensor, zfs_from_tensor
from msq.spectrum import transitions
from msq.zfs import distributed_dipolar_zfs, point_dipole_zfs


@pytest.mark.parametrize("key", [k for k, m in accuracy.REGISTRY.items() if m.benchmarks])
def test_accuracy_interval_contains_benchmarks(key):
    m = accuracy.get(key)
    for b in m.benchmarks:
        lo, hi = m.interval(b.computed)
        assert lo <= b.measured <= hi, (key, b.system)


def _profile(symbols, mult, spin=None):
    xyz = np.array([[1.5 * i, 0, 0] for i in range(len(symbols))], float)
    return Profile(symbols, xyz, mult, spin_pop=spin)


def test_classes_and_blockers():
    assert kind(_profile(["N", "O", "H"], 2)) == "monoradical"
    assert kind(_profile(["N", "O", "N", "O"], 3)) == "biradical"
    assert kind(_profile(["C", "C", "C"], 4)) == "polyradical"
    a = assess(_profile(["Cu", "N", "N"], 2))
    assert a["kind"] == "metal" and any("multireference" in b for b in a["blockers"])
    a = assess(_profile(["C", "S", "N", "O"], 2))
    g = [c for c in a["checks"] if c.observable == "g tensor"][0]
    assert g.status == "approximate"
    a = assess(_profile(["C", "Br", "N", "O"], 2))
    assert any("heavy main-group" in b for b in a["blockers"])
    t1 = [c for c in assess(_profile(["N", "O"], 2))["checks"] if c.observable == "T1"][0]
    assert t1.status == "not_computed"


def test_methyl_count_and_centres():
    # CH3 group: C at origin, 3 H at 1.09 A
    sym = ["C", "H", "H", "H", "N", "O"]
    xyz = np.array([[0, 0, 0], [1.09, 0, 0], [-0.5, 0.94, 0], [-0.5, -0.94, 0], [0, 0, 1.47], [0, 0, 2.75]])
    p = Profile(sym, xyz, 2, spin_pop=np.array([0, 0, 0, 0, 0.45, 0.55]))
    assert p.methyl_groups() == 1
    assert p.centres() == [[4, 5]]


def test_one_spin_line_at_g_muB_B():
    m = OneSpinModel(g1=2.0060)
    t = transitions(m, (0, 0, 0.34))
    assert len(t) == 1
    f = 2.0060 * units.MU_B * 0.34 / units.H_PLANCK * 1e-9
    assert t[0].freq_ghz == pytest.approx(f, rel=1e-9)
    assert choose_encoding(m, (0, 0, 0.34)).name == "single_spin"


def test_distributed_zfs_reduces_to_point_dipole():
    xyz = np.array([[0, 0, 0], [0, 0, 6.0]])
    s = np.array([1.0, 1.0])
    d = distributed_dipolar_zfs(xyz, s, [[0], [1]])
    D, E, _ = zfs_from_tensor(dipolar_tensor(np.array([0, 0, 0.6])) / 2)
    assert d["D_ghz"] == pytest.approx(D) and d["E_ghz"] == pytest.approx(0, abs=1e-12)
    assert point_dipole_zfs(xyz, s, [[0], [1]])["D_ghz"] == pytest.approx(D)


def test_scorecard_monoradical():
    from msq import scorecard
    from msq.params import Parameter, ParameterSet
    ps = ParameterSet("mono")
    ps.add(Parameter("g1", 2.006, "", "computed: test", kind="computed", lo=2.002, hi=2.010))
    ps.add(Parameter("T2", 3000.0, "ns", "computed: test", kind="computed"))
    for n, v, u in (("B", 0.34, "T"), ("T", 4.0, "K"), ("B1", 2.2e-3, "T")):
        ps.add(Parameter(n, v, u, "condition: test", kind="condition"))
    for n, v in (("f_min", 1.0), ("f_max", 100.0), ("isolation_factor", 10.0), ("polarisation_min", 0.5),
                 ("coherence_ratio_min", 1e4), ("fidelity_min", 0.999)):
        ps.add(Parameter(n, v, "", "test threshold", kind="threshold"))
    res = scorecard.evaluate(ps)
    assert res["encodings"] == ["single_spin"]
    v = {x.number: x.verdict for x in res["verdicts"]}
    assert v[1] == "pass" and v[2] == "fail" and v[3] == "fail"


@pytest.mark.slow
def test_driver_end_to_end_h2no(tmp_path):
    pytest.importorskip("pyscf.prop.gtensor")
    from msq.pipeline import Conditions, MoleculeSpec, Pipeline
    xyz = "N 0 0 0\nO 0 0 1.28\nH 0.9 0 -0.4\nH -0.9 0 -0.4\n"
    p = Pipeline(MoleculeSpec.from_xyz("h2no", xyz, 2), Conditions(solvent="none"), outdir=tmp_path)
    assert "monoradical" in p.plan()
    rep = p.run()
    assert "## Scorecard" in rep and "single_spin" in rep
    assert (tmp_path / "report.md").exists() and (tmp_path / "t2_none.json").exists()
    g = p._cached("g")["principal"]
    assert g[0] > g[1] > g[2] - 1e-4


def test_deep_eseem_downgrades_criterion_1():
    from msq import scorecard
    from msq.params import Parameter, ParameterSet
    def base():
        ps = ParameterSet("mono")
        ps.add(Parameter("g1", 2.006, "", "computed: test", kind="computed"))
        for n, v, u in (("B", 0.34, "T"), ("T", 4.0, "K"), ("B1", 2.2e-3, "T")):
            ps.add(Parameter(n, v, u, "condition: test", kind="condition"))
        for n, v in (("f_min", 1.0), ("f_max", 100.0), ("isolation_factor", 10.0), ("polarisation_min", 0.5),
                     ("coherence_ratio_min", 1e4), ("fidelity_min", 0.999)):
            ps.add(Parameter(n, v, "", "test threshold", kind="threshold"))
        return ps
    assert scorecard.evaluate(base())["verdicts"][0].verdict == "pass"
    ps = base(); ps.add(Parameter("eseem_depth", 0.95, "", "computed: test", kind="computed"))
    v = scorecard.evaluate(ps)["verdicts"][0]
    assert v.verdict == "uncertain" and any("ESEEM" in n for n in v.notes)


# ---- flexibility for organic radicals (17 Dec 2026) ------------------------------------------

def test_solvent_proton_concentrations():
    from msq import solvents
    assert solvents.SOLVENTS["water_glycerol"].proton_molar == 111.4
    assert abs(solvents.SOLVENTS["toluene"].proton_molar - 8 * 0.8623 / 92.14 * 1000) < 1e-9
    assert solvents.parse("H") == ("water_glycerol", 1.0)
    assert solvents.parse("toluene-d") == ("toluene", 0.0)
    assert solvents.parse("water_glycerol@0.25") == ("water_glycerol", 0.25)
    assert solvents.parse("none") == (None, 1.0)
    assert abs(solvents.SOLVENTS["water_glycerol_80_20"].proton_molar - 110.3) < 0.1
    import pytest
    with pytest.raises(ValueError):
        solvents.parse("benzene")


def test_instantaneous_diffusion_constant():
    # textbook value 1/T_ID = 8.2e-13 cm^3/s x C (g = 2, full excitation)
    from msq.experiment import K_ID, max_concentration_uM
    assert abs(K_ID * 1e6 / 8.2e-13 - 1) < 0.02
    # at the returned concentration, T_ID = 5 T2
    c = max_concentration_uM(4.0)
    from msq import units
    T_id = 1 / (K_ID * c * 1e-6 * 1e3 * units.N_A)
    assert abs(T_id / 20e-6 - 1) < 1e-9


def test_smiles_input_sets_spin_and_flags_optimisation():
    from msq.pipeline import MoleculeSpec, Pipeline
    s = MoleculeSpec.from_smiles("t", "CC1(C)CCCC(C)(C)N1[O]")             # TEMPO
    assert (s.multiplicity, s.charge, len(s.symbols), s.needs_opt) == (2, 0, 29, True)
    b = MoleculeSpec.from_smiles("b", "[O]N1C(C)(C)CC(CC1(C)C)OCCOC1CC(C)(C)N([O])C(C)(C)C1")
    assert b.multiplicity == 3                                              # two radicals -> triplet
    import tempfile
    p = Pipeline(s, outdir=tempfile.mkdtemp(), log_fn=lambda m: None)
    assert p.steps()[0] == "opt" and "eseem" in p.steps()
    p.level = "screen"
    assert "g" not in p.steps() and "eseem" not in p.steps()


def test_xyz_multiplicity_default():
    import pytest
    from msq.pipeline import MoleculeSpec
    assert MoleculeSpec.from_xyz("no", "N 0 0 0\nO 0 0 1.2").multiplicity == 2      # NO: 15 electrons
    with pytest.raises(ValueError):
        MoleculeSpec.from_xyz("h2", "H 0 0 0\nH 0 0 0.74")


def test_fluorine_enters_bath_and_deuteration_scales_A():
    from msq.pipeline import G_RATIO_D_H, MAGNETIC
    assert MAGNETIC["F"] == "19F" and MAGNETIC["P"] == "31P"
    assert abs(G_RATIO_D_H - 0.15351) < 1e-4


def test_t2_accuracy_regimes():
    from msq import accuracy, solvents
    assert abs(solvents.proton_conc("H") - 111.4) < 1e-9
    assert solvents.proton_conc("D") == 0.0 and solvents.proton_conc("none") == 0.0
    assert abs(solvents.proton_conc("water_glycerol@0.25") - 27.85) < 1e-6
    assert accuracy.t2_key(111.4, True) == "T2/CCE2-random-solvent"
    assert accuracy.t2_key(30.0, False) == "T2/CCE2-deut-glass"
    assert accuracy.t2_key(0.0, True) == "T2/CCE2-deut-glass-CH3"
    # every benchmark ratio lies inside its own entry's interval
    for k in ("T2/CCE2-random-solvent", "T2/CCE2-deut-glass", "T2/CCE2-deut-glass-CH3"):
        m = accuracy.get(k)
        for b in m.benchmarks:
            assert m.lo <= b.ratio <= m.hi, (k, b.system, b.ratio)


def test_J_benchmarks_inside_interval():
    from msq import accuracy
    m = accuracy.get("J/BS-B3LYP")
    assert len(m.benchmarks) == 3
    for b in m.benchmarks:
        assert m.lo <= b.ratio <= m.hi and b.computed * b.measured > 0   # sign right on all


def test_J_floor():
    from msq import accuracy
    p = accuracy.j_parameter(0.0005, "test")
    assert p.lo == -accuracy.J_FLOOR_CM and p.hi == accuracy.J_FLOOR_CM
    q = accuracy.j_parameter(9.47, "test")
    assert q.lo > 0 and abs(q.lo - 9.47 * 0.25) < 1e-9


def test_delta_g_uses_tensor_orientation():
    import numpy as np
    from msq.encoding import delta_g_ghz, delta_g_powder, distinguishing_scale
    from msq.hamiltonian import TwoSpinModel
    g1 = np.diag([2.0090, 2.0061, 2.0021])
    R = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], float)       # 90 deg about y: swaps x and z
    m = TwoSpinModel(J_ghz=0.0, g1=g1, g2=R @ g1 @ R.T)
    # same principal values, so the old isotropic estimate gave 0; along z it is |2.0021 - 2.0090|
    expect = 0.0069 * 13.996245 * 3.4
    assert abs(delta_g_ghz(m, (0, 0, 3.4))[0] - expect) < 1e-3
    assert abs(distinguishing_scale(m, 3.4)["delta_g_zeeman"] - expect) < 1e-3
    pw = delta_g_powder(m, 3.4)
    assert pw["min"] < 0.01 and abs(pw["max"] - expect) < 0.01
    iso = TwoSpinModel(J_ghz=0.0, g1=2.003, g2=2.006)                # scalar case unchanged
    assert abs(distinguishing_scale(iso, 1.0)["delta_g_zeeman"] - 0.003 * 13.996245) < 1e-6


def test_bs_restart_from_chk(tmp_path):
    from msq.dft.bs_dft import run_bs
    atom = "H 0 0 0; H 0 0 3.0"
    msgs = []
    kw = dict(basis="sto-3g", cart=False, density_fit=False, chkfile=str(tmp_path / "h2"))
    r1 = run_bs(atom, "B3LYP", log=msgs.append, **kw)
    r2 = run_bs(atom, "B3LYP", restart=True, log=msgs.append, **kw)
    assert abs(r1.J_cm - r2.J_cm) < 1e-3
    assert sum("restart: initial density" in m for m in msgs) == 2
    # a checkpoint for another geometry is ignored, not reused
    msgs.clear()
    run_bs("H 0 0 0; H 0 0 3.2", "B3LYP", restart=True, log=msgs.append, **kw)
    assert any("different molecule" in m for m in msgs)
