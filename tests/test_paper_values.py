"""Every deterministic number reported in the paper (spec 9.3-9.8)."""
import numpy as np
import pytest
from conftest import close

from desdensity import analyses as A
from desdensity import geometry as g


def nd(p, d):
    return A.mean_nominal_density(p, d)


# ---------------------------------------------------------------- 9.3 Results III-A
@pytest.mark.parametrize("p,d,expected", [
    ("XIENCE", 2.25, 67.5), ("XIENCE", 3.25, 46.7), ("XIENCE", 3.50, 58.0),
    ("ORSIRO", 3.00, 65.0), ("ORSIRO", 3.50, 67.8),
    ("ONYX", 2.00, 92.4), ("ONYX", 2.50, 72.9), ("ONYX", 2.75, 89.6),
    ("SYNERGY", 3.50, 51.3), ("SYNERGY", 4.00, 61.6),
])
def test_mean_nominal_density(p, d, expected):
    assert close(nd(p, d), expected)


def test_onyx_200_lengths():
    t = A.nominal_density()
    assert int(t[(t.platform == "ONYX") & np.isclose(t.diameter_mm, 2.0)].n_lengths.iloc[0]) == 7


@pytest.mark.parametrize("d0,d1,expected", [(2.25, 3.25, 30.8), (3.50, 4.00, 12.5),
                                            (2.25, 3.00, 25.0), (2.00, 3.50, 42.9)])
def test_family_dilution(d0, d1, expected):
    assert close(g.dilution(d0, d1), expected)
    # Eq. 3: within a family the mean density scales as Db/Da at every length
    assert g.family_density_ratio(d1, d0) == pytest.approx(d0 / d1)


def test_family_dilution_matches_density():
    assert close(100 * (1 - nd("XIENCE", 3.25) / nd("XIENCE", 2.25)), 30.8)
    assert close(100 * (1 - nd("ORSIRO", 3.00) / nd("ORSIRO", 2.25)), 25.0)


# ---------------------------------------------------------------- 9.4 Table II
TABLE2 = {
    "ONYX 2.50->2.75": (9, 31.4, 37.9, 23.9, 27.5, 9.1),
    "ONYX 3.00->3.50": (9, 8.8, 14.9, 8.1, 13.0, 14.3),
    "ONYX 4.00->4.50": (6, 19.7, 22.2, 16.5, 18.2, 11.1),
    "SYNERGY 2.75->3.00": (9, 9.2, 19.5, 8.5, 16.3, 8.3),
    "SYNERGY 3.50->4.00": (9, 32.8, 45.2, 24.7, 31.1, 12.5),
    "ORSIRO 3.00->3.50": (9, 18.8, 27.3, 15.8, 21.4, 14.3),
    "XIENCE 3.25->3.50": (8, 24.1, 38.2, 19.4, 27.6, 7.1),
}


@pytest.fixture(scope="module")
def t2():
    return A.table2_boundaries()


@pytest.mark.parametrize("label", list(TABLE2))
def test_table2(label):
    s = A.table2_summary().set_index("label").loc[label]
    n, jlo, jhi, dlo, dhi, own = TABLE2[label]
    assert int(s.n) == n
    assert close(s.J_min, jlo) and close(s.J_max, jhi)
    assert close(s.deficit_min, dlo) and close(s.deficit_max, dhi)
    assert close(s.own_dilution_pct, own)


def test_table2_order():
    assert list(A.table2_summary().label) == list(TABLE2)


@pytest.mark.parametrize("label,L,rho_s,rho_b,deficit", [
    ("ONYX 2.50->2.75", 15, 65.6, 90.3, 27.4),
    ("SYNERGY 3.50->4.00", 12, 44.0, 63.8, 31.1),
    ("SYNERGY 3.50->4.00", 28, None, None, 24.7),
    ("XIENCE 3.25->3.50", 28, 42.5, 58.8, 27.6),
    ("XIENCE 3.25->3.50", 12, None, None, 19.4),
    ("ORSIRO 3.00->3.50", 13, None, None, 15.8),
    ("ORSIRO 3.00->3.50", 9, None, None, 21.4),
])
def test_table2_spot_values(t2, label, L, rho_s, rho_b, deficit):
    row = t2[(t2.label == label) & (t2.length_mm == L)].iloc[0]
    assert close(row.deficit_pct, deficit)
    if rho_s is not None:
        assert close(row.rho_S_ug_cm2, rho_s) and close(row.rho_B_ug_cm2, rho_b)


# ---------------------------------------------------------------- 9.5 Table III
TABLE3 = [
    ("ONYX", "small", "", 3.50, 49.3, 58.0, 42.9),
    ("ONYX", "medium", "", 4.00, 59.5, 66.6, 31.2),
    ("ONYX", "large", "", 5.00, 52.8, 61.3, 30.0),
    ("ONYX", "xl", "", 6.00, 53.8, 58.4, 25.0),
    ("SYNERGY", "small", "", 3.50, 44.1, 45.9, 35.7),
    ("SYNERGY", "workhorse", "", 4.25, 41.3, 43.5, 29.4),
    ("SYNERGY", "large", "", 5.75, 41.4, 46.7, 30.4),
    ("ORSIRO", "small", "", 4.00, 48.2, 49.3, 43.8),
    ("ORSIRO", "medium", "", 5.00, 46.3, 49.5, 30.0),
    ("XIENCE", "small", "XIENCE Sierra/Skypoint", 3.75, 39.5, 41.4, 40.0),
    ("XIENCE", "medium", "XIENCE Skypoint", 5.75, 33.2, 36.7, 39.1),
    ("XIENCE", "medium", "XIENCE Sierra", 5.50, 34.7, 38.3, 36.4),
]


@pytest.mark.parametrize("p,f,system,dlim,lo,hi,dmax", TABLE3)
def test_table3(p, f, system, dlim, lo, hi, dmax):
    t3 = A.table3_limits()
    row = t3[(t3.platform == p) & (t3.family == f) & (t3.system == system)]
    assert len(row) == 1
    row = row.iloc[0]
    assert row.D_lim_mm == pytest.approx(dlim)
    assert close(row.rho_lim_min_ug_cm2, lo) and close(row.rho_lim_max_ug_cm2, hi)
    assert close(row.delta_max_pct, dmax)


def test_table3_row_count():
    assert len(A.table3_limits()) == 12


# ---------------------------------------------------------------- 9.6 Fig. 3
FIG3 = [
    # platform, target, family, mean density, deficit range vs reference (None = reference/unreported)
    ("XIENCE", 3.50, "small", 43.4, (19.4, 27.6)), ("XIENCE", 3.50, "medium", 58.0, None),
    ("XIENCE", 3.75, "small", 40.5, None), ("XIENCE", 3.75, "medium", 54.2, None),
    ("ONYX", 3.00, "small", 60.8, (23.9, 27.5)), ("ONYX", 3.00, "medium", 82.2, None),
    ("ONYX", 3.50, "small", 52.1, (31.7, 35.6)), ("ONYX", 3.50, "medium", 70.4, (8.1, 13.0)),
    ("ONYX", 3.50, "large", 78.9, None),
    ("ONYX", 4.00, "medium", 61.6, None), ("ONYX", 4.00, "large", 69.0, None),
    ("ONYX", 4.50, "large", 61.1, (16.5, 18.2)), ("ONYX", 4.50, "xl", 73.8, None),
    ("ONYX", 5.00, "large", 55.0, None), ("ONYX", 5.00, "xl", 66.4, None),
    ("SYNERGY", 3.00, "small", 52.3, (8.5, 16.3)), ("SYNERGY", 3.00, "workhorse", 59.8, None),
    ("SYNERGY", 3.50, "small", 44.9, None), ("SYNERGY", 3.50, "workhorse", 51.3, None),
    ("SYNERGY", 4.00, "workhorse", 44.9, (24.7, 31.1)), ("SYNERGY", 4.00, "large", 61.6, None),
    ("SYNERGY", 4.25, "workhorse", 42.2, None), ("SYNERGY", 4.25, "large", 58.0, None),
    ("ORSIRO", 3.50, "small", 55.7, (15.8, 21.4)), ("ORSIRO", 3.50, "medium", 67.8, None),
    ("ORSIRO", 4.00, "small", 48.7, None), ("ORSIRO", 4.00, "medium", 59.3, None),
]


@pytest.fixture(scope="module")
def f3():
    return A.fig3_families()


def test_fig3_complete(f3):
    assert len(f3) == len(FIG3)
    assert set(zip(f3.platform, f3.target_mm, f3.family)) == {(p, t, f) for p, t, f, *_ in FIG3}


@pytest.mark.parametrize("p,t,f,mean,rng", FIG3)
def test_fig3(f3, p, t, f, mean, rng):
    row = f3[(f3.platform == p) & np.isclose(f3.target_mm, t) & (f3.family == f)].iloc[0]
    assert close(row.mean_density_ug_cm2, mean)
    if rng is not None:
        assert close(row.deficit_vs_ref_min_pct, rng[0])
        assert close(row.deficit_vs_ref_max_pct, rng[1])


def test_fig3_reference_is_largest(f3):
    for (p, t), grp in f3.groupby(["platform", "target_mm"]):
        assert grp.is_reference.sum() == 1
        assert grp[grp.is_reference].family.iloc[0] == grp.family.iloc[-1]


# ---------------------------------------------------------------- 9.7 Table IV
TABLE4 = [
    ("XIENCE", "small", 8, 4.63, 2.4, 0.9993, 2.0, 1.05),
    ("XIENCE", "medium", 8, 6.22, 2.9, 0.9976, 5.5, 1.07),
    ("ONYX", "small", 9, 5.26, 8.5, 0.9989, 2.8, 1.18),
    ("ONYX", "medium", 9, 7.28, 8.4, 0.9997, 2.5, 1.12),
    ("ONYX", "large", 9, 7.98, 12.4, 0.9998, 1.9, 1.15),
    ("ONYX", "xl", 6, 9.61, 15.3, 0.9998, 1.5, 1.09),
    ("SYNERGY", "small", 9, 5.00, -1.2, 0.9995, 2.3, 0.98),
    ("SYNERGY", "workhorse", 9, 5.59, 0.7, 0.9994, 2.6, 1.03),
    ("SYNERGY", "large", 9, 7.38, 6.5, 0.9996, 3.1, 1.11),
    ("ORSIRO", "small", 9, 6.14, -0.4, 0.9997, 1.7, 0.99),
    ("ORSIRO", "medium", 9, 7.44, 0.0, 0.9994, 3.1, 1.04),
]


@pytest.mark.parametrize("p,f,n,b,a,r2,res,lam", TABLE4)
def test_table4(p, f, n, b, a, r2, res, lam):
    t4 = A.table4_linear()
    row = t4[(t4.platform == p) & (t4.family == f)].iloc[0]
    assert int(row.n) == n
    assert close(row.b_ug_per_mm, b, 2)
    assert close(row.a_ug, a) or (a == 0.0 and abs(row.a_ug) < 0.05)
    assert close(row.r2, r2, 4)
    assert close(row.max_abs_residual_ug, res)
    assert close(row.lambda_ratio, lam, 2)


def test_onyx_small_linear_loading():
    t4 = A.table4_linear()
    row = t4[(t4.platform == "ONYX") & (t4.family == "small")].iloc[0]
    assert close(row.lambda_short_ug_per_mm, 6.38, 2)
    assert close(row.lambda_long_ug_per_mm, 5.42, 2)
    assert close(100 * (row.lambda_ratio - 1), 17.6)


# ---------------------------------------------------------------- 9.8 Table V
TABLE5 = {
    "ONYX 2.50->2.75": (27.7, 3.61, 3.79, 4.00, ""),
    "ONYX 3.00->3.50": (8.8, 3.81, 4.02, 5.00, ""),
    "ONYX 4.00->4.50": (17.0, 5.39, 5.50, 6.00, ""),
    "SYNERGY 2.75->3.00": (10.6, 3.28, 3.59, 4.25, ""),
    "SYNERGY 3.50->4.00": (24.2, 5.31, 5.81, 5.75, "8 12"),
    "ORSIRO 3.00->3.50": (17.4, 4.16, 4.45, 5.00, ""),
    "XIENCE 3.25->3.50": (25.6, 4.34, 4.84, 5.75, ""),
}


@pytest.mark.parametrize("label", list(TABLE5))
def test_table5(label):
    s = A.table5_summary().set_index("label").loc[label]
    dinf, dlo, dhi, dlim, exceed = TABLE5[label]
    assert close(s.delta_inf_pct, dinf)
    assert close(s.D_iso_min_mm, dlo, 2) and close(s.D_iso_max_mm, dhi, 2)
    assert s.D_lim_B_mm == pytest.approx(dlim)
    assert s.diso_exceeds_limit_at_mm == exceed
    lo, hi = TABLE2[label][3:5]
    assert close(s.deficit_min, lo) and close(s.deficit_max, hi)


# ---------------------------------------------------------------- LaTeX snippets
def test_tex_snippets_match_paper(tmp_path):
    from desdensity import tables as T
    from desdensity import uncertainty as U

    t2 = T.table2_tex(A.table2_summary())
    for s in ["31.4--37.9", "23.9--27.5", "8.8--14.9", "24.1--38.2", "19.4--27.6", "& 7.1 \\\\"]:
        assert s in t2
    t3 = T.table3_tex(A.table3_limits())
    for s in ["49.3--58.0 & 42.9", "33.2--36.7 & 39.1", "34.7--38.3 & 36.4", "medium (Sierra)"]:
        assert s in t3
    t4 = T.table4_tex(A.table4_linear())
    assert "& 5.26 & 8.5 & 0.9989 & 2.8 & 1.18" in t4 and "$-$1.2" in t4
    t5 = T.table5_tex(A.table5_summary())
    assert "5.31--5.81$^\\dagger$" in t5 and "& 27.7 &" in t5
    t6 = T.table6_tex(U.table6_sensitivity())
    assert "97.4 & 83.5 & 68.7 & 99.1 & 88.3 & 72.4" in t6
    assert "$>$99.9 & $>$99.9 & 95.5 & $>$99.9 & $>$99.9 & 97.8" in t6
