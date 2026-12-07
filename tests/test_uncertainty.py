"""Monte Carlo (spec 9.9), analytic Table VI and cross-checks (spec 9.10), determinism."""
import hashlib

import numpy as np
import pytest
from conftest import close

from desdensity import tables as T
from desdensity import uncertainty as U

MC_TOL = 0.5  # percentage points


@pytest.fixture(scope="module")
def mcs(mc_base):
    return U.mc_boundary_summary(mc_base[0]).set_index("label")


def test_mc_shape(mc_base):
    mc, single = mc_base
    assert len(mc) == 59
    assert list(mc.drop_duplicates("boundary").label) == [
        "ONYX 2.50->2.75", "ONYX 3.00->3.50", "ONYX 4.00->4.50", "SYNERGY 2.75->3.00",
        "SYNERGY 3.50->4.00", "ORSIRO 3.00->3.50", "XIENCE 3.25->3.50"]
    for _, g in mc.groupby("boundary"):
        assert list(g.length_mm) == sorted(g.length_mm)
    assert len(single.attrs["samples"]) == U.N_DRAWS


@pytest.mark.parametrize("label,pmin", [
    ("ONYX 2.50->2.75", 99.8), ("ONYX 3.00->3.50", 83.5), ("ONYX 4.00->4.50", 98.5),
    ("SYNERGY 2.75->3.00", 83.7), ("ORSIRO 3.00->3.50", 97.8), ("XIENCE 3.25->3.50", 99.4),
])
def test_mc_min_p(mcs, label, pmin):
    assert abs(mcs.loc[label, "P_min_pct"] - pmin) <= MC_TOL


def test_mc_min_p_synergy_large(mcs):
    assert mcs.loc["SYNERGY 3.50->4.00", "P_min_pct"] > 99.9


@pytest.mark.parametrize("label,lo,hi", [
    ("ONYX 2.50->2.75", 8.8, 39.5), ("ONYX 3.00->3.50", -9.0, 26.6),
    ("ONYX 4.00->4.50", 1.7, 30.3), ("SYNERGY 2.75->3.00", -9.1, 29.9),
    ("SYNERGY 3.50->4.00", 11.2, 41.6), ("ORSIRO 3.00->3.50", 0.4, 33.7),
    ("XIENCE 3.25->3.50", 4.5, 38.9),
])
def test_mc_envelope(mcs, label, lo, hi):
    assert abs(mcs.loc[label, "envelope_lo"] - lo) <= MC_TOL
    assert abs(mcs.loc[label, "envelope_hi"] - hi) <= MC_TOL


@pytest.mark.parametrize("label,lo,hi", [("ONYX 3.00->3.50", -9.0, 22.5),
                                         ("SYNERGY 2.75->3.00", -9.1, 23.2)])
def test_mc_worst_length_interval(mcs, label, lo, hi):
    assert abs(mcs.loc[label, "worst_p2_5"] - lo) <= MC_TOL
    assert abs(mcs.loc[label, "worst_p97_5"] - hi) <= MC_TOL


def test_single_stent(mc_base):
    s = mc_base[1].iloc[0]
    assert abs(s["median"] - 7.1) <= MC_TOL
    assert abs(s.p2_5 - 0.4) <= MC_TOL
    assert abs(s.p97_5 - 13.2) <= MC_TOL


def test_mc_reproducible(mc_base):
    again, single = U.run_monte_carlo(U.BASE)
    assert again.equals(mc_base[0])
    assert np.array_equal(single.attrs["samples"], mc_base[1].attrs["samples"])


# ---------------------------------------------------------------- Table VI (analytic)
TABLE6 = {  # indep low, base, high, common low, base, high
    "ONYX 2.50->2.75": (">99.9", "99.9", "93.1", ">99.9", ">99.9", "97.3"),
    "ONYX 3.00->3.50": ("97.4", "83.5", "68.7", "99.1", "88.3", "72.4"),
    "ONYX 4.00->4.50": (">99.9", "98.5", "86.2", ">99.9", "99.4", "89.8"),
    "SYNERGY 2.75->3.00": ("97.6", "83.8", "68.9", "99.4", "89.5", "73.4"),
    "SYNERGY 3.50->4.00": (">99.9", ">99.9", "95.5", ">99.9", ">99.9", "97.8"),
    "ORSIRO 3.00->3.50": (">99.9", "97.7", "84.1", ">99.9", "99.2", "88.8"),
    "XIENCE 3.25->3.50": (">99.9", "99.4", "89.5", ">99.9", "99.9", "93.7"),
}


@pytest.fixture(scope="module")
def t6():
    return U.table6_sensitivity().set_index(["label", "mode", "scenario"])["P_min_pct"]


@pytest.mark.parametrize("label", list(TABLE6))
def test_table6(t6, label):
    got = tuple(U.format_p(t6[(label, m, s)])
                for m in ("independent", "common") for s in ("low", "base", "high"))
    assert got == TABLE6[label]


def test_format_p():
    assert U.format_p(99.95) == ">99.9" and U.format_p(99.949) == "99.9"
    assert U.format_p(83.54) == "83.5"


def test_sigma_lnR():
    assert U.sigma_lnR(3.5, U.BASE, "common") == pytest.approx(np.sqrt(2) * 0.05)
    assert U.sigma_lnR(3.5, U.BASE) == pytest.approx(
        np.sqrt(2 * 0.05**2 + 2 * (0.1 / 3.5) ** 2 + 2 * 0.02**2))


def test_analytic_vs_mc_base(mc_base, mc_high):
    c = U.analytic_vs_mc(mc_base[0], mc_high)
    base = c[c.scenario == "base"]
    assert len(base) == 59
    assert base.abs_diff_P.max() <= 0.2
    assert base.abs_diff_lo.max() <= 0.3
    assert base.abs_diff_hi.max() <= 0.3


def test_analytic_vs_mc_high(mc_base, mc_high):
    c = U.analytic_vs_mc(mc_base[0], mc_high)
    high = c[c.scenario == "high"]
    assert len(high) == 59
    assert high.abs_diff_P.max() <= 0.5


def test_analytic_matches_mc_p_min(mcs, t6):
    for label in TABLE6:
        assert abs(t6[(label, "independent", "base")] - mcs.loc[label, "P_min_pct"]) <= 0.2


# ---------------------------------------------------------------- byte-identical outputs
def test_csv_outputs_byte_identical(tmp_path, mc_base):
    def digest(sub):
        mc, single = U.run_monte_carlo(U.BASE)
        d = tmp_path / sub
        T.write_csv(mc, "mc_base.csv", d)
        T.write_csv(single, "mc_single_stent.csv", d)
        return [hashlib.sha256((d / f).read_bytes()).hexdigest()
                for f in ("mc_base.csv", "mc_single_stent.csv")]

    assert digest("a") == digest("b")
