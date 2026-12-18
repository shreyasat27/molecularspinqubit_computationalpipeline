import numpy as np
import pytest

from msq.dynamics import cz_time_ns, pi_pulse, rabi
from msq.params import Parameter, ParameterSet
from msq import scorecard


def test_rabi_closed():
    f = 0.01  # 10 MHz
    t = np.array([0.0, 0.25 / f, 0.5 / f, 1.0 / f])
    p = rabi(f, t)
    assert np.allclose(p, [0, 0.5, 1, 0], atol=1e-5)


def test_rabi_detuned_amplitude():
    f, d = 0.01, 0.01
    t = np.linspace(0, 200, 2001)
    assert rabi(f, t, detuning_ghz=d).max() == pytest.approx(f**2 / (f**2 + d**2), abs=2e-3)


def test_pi_pulse_ideal_and_dephased():
    ideal = pi_pulse(0.01)
    assert ideal["t_pi_ns"] == pytest.approx(50.0)
    assert ideal["F_avg"] == pytest.approx(1.0, abs=1e-6)
    f1 = pi_pulse(0.01, T1_ns=1e6, T2_ns=1e4)["F_avg"]
    f2 = pi_pulse(0.01, T1_ns=1e6, T2_ns=1e3)["F_avg"]
    assert 1 > f1 > f2 > 0.9


def test_unphysical_t2():
    with pytest.raises(ValueError):
        pi_pulse(0.01, T1_ns=10.0, T2_ns=100.0)


def test_cz_time():
    assert cz_time_ns(0.001) == pytest.approx(250.0)


def test_parameter_needs_source():
    with pytest.raises(ValueError):
        Parameter("J", 2.81, "cm-1", source="")
    p = Parameter("J", 6.2, "cm-1", source="IJQC 2015 Table 5", unc=2.2)
    assert p.interval == (4.0, 8.4)
    q = p.to("GHz")
    assert q.value == pytest.approx(6.2 * 29.9792458)


def _pset(J=6.2, Junc=2.2, T2=None):
    ps = ParameterSet("synthetic")
    ps.add(Parameter("J", J, "cm-1", "synthetic test", unc=Junc))
    for n, v in (("g1", 2.006), ("g2", 2.006)):
        ps.add(Parameter(n, v, "", "synthetic test"))
    ps.add(Parameter("D", 0.1, "GHz", "synthetic test")).add(Parameter("E", 0.0, "GHz", "synthetic test"))
    ps.add(Parameter("B", 0.34, "T", "X-band field", kind="condition"))
    ps.add(Parameter("T", 4.0, "K", "liquid-He", kind="condition"))
    ps.add(Parameter("B1", 1e-3, "T", "typical pulsed-EPR B1", kind="condition"))
    for n, v in (("f_min", 1.0), ("f_max", 100.0), ("isolation_factor", 10.0), ("polarisation_min", 0.0),
                 ("coherence_ratio_min", 1e4), ("fidelity_min", 0.999)):
        ps.add(Parameter(n, v, "", "threshold test", kind="threshold"))
    if T2:
        ps.add(Parameter("T2", T2, "ns", "synthetic test"))
    return ps


def test_scorecard_without_t2_is_uncertain():
    r = scorecard.evaluate(_pset())
    v = {x.number: x for x in r["verdicts"]}
    assert r["encodings"] == ["triplet"]
    assert v[3].verdict == "uncertain" and v[5].verdict == "uncertain"
    assert v[1].verdict in ("pass", "fail", "uncertain")
    assert "| 1 |" in scorecard.markdown_table(r)


def test_scorecard_corners_bound_values():
    r = scorecard.evaluate(_pset(T2=5e3))
    v = {x.number: x for x in r["verdicts"]}
    assert v[3].lo is not None and v[3].lo <= v[3].hi


def test_t1_toy_is_labelled_and_consistent():
    from msq.decoherence import t1_toy
    assert "TOY" in t1_toy.LABEL and "not" in t1_toy.LABEL
    assert t1_toy.required_T1(5e-6, margin=10) == pytest.approx(2.5e-5)
    assert t1_toy.orbach_gap_singlet(2.81) == pytest.approx(8.086, abs=1e-3)
    r = t1_toy.rate([2.0, 4.0], A_ram=1.0, n=9)
    assert r[1] / r[0] == pytest.approx(2**9)


def test_hyperfine_sublines_do_not_count_against_isolation():
    """Regression: an A_max of tens of MHz must not fail criterion 1 by splitting the qubit line."""
    base = {x.number: x.verdict for x in scorecard.evaluate(_pset())["verdicts"]}
    ps = _pset()
    ps.add(Parameter("A_max", 16.0, "MHz", "synthetic test"))
    with_hf = {x.number: x.verdict for x in scorecard.evaluate(ps)["verdicts"]}
    assert with_hf[1] == base[1]
