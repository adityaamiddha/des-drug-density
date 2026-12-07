"""Equations 1-14 and the worked example of Section II-G (spec 9.2)."""
import math

import numpy as np
import pytest
from conftest import close

from desdensity import geometry as g


def test_worked_example_density():
    rho = g.density(100, 3.00, 20)
    assert round(float(rho), 3) == 0.531
    assert close(g.to_ug_cm2(rho), 53.1)


def test_worked_example_overexpansion():
    assert close(g.to_ug_cm2(g.density(100, 3.50, 20)), 45.5)
    assert close(g.dilution(3.00, 3.50), 14.3)


def test_worked_example_foreshortening():
    assert close(g.to_ug_cm2(g.density(100, 3.50, 17.6)), 51.7)
    assert close(g.dilution_general(3.00, 20, 3.50, 17.6), 2.6)


def test_worked_example_mass_deficit():
    assert close(g.deficit(100, 130), 23.1)
    assert close(g.extra_drug(100, 130), 30.0)
    assert close(g.deficit_from_J(30), 23.1)


def test_identities():
    assert g.area(1, 1) == pytest.approx(math.pi)
    assert g.linear_loading(100, 20) == 5
    assert g.density(100, 3, 20) == pytest.approx(g.linear_loading(100, 20) / (math.pi * 3))
    assert g.family_density_ratio(2.25, 3.25) == pytest.approx(
        g.density(50, 2.25, 10) / g.density(50, 3.25, 10))
    assert g.max_dilution(2.0, 3.5) == pytest.approx(g.dilution(2.0, 3.5))
    for MS, MB in [(51, 67), (171, 186), (46.5, 67.5)]:
        J = g.extra_drug(MS, MB)
        assert g.deficit_from_J(J) == pytest.approx(g.deficit(MS, MB))
        diso = g.iso_density_diameter(3.0, MS, MB)
        assert g.density(MB, diso, 20) == pytest.approx(g.density(MS, 3.0, 20))
        s = g.breakeven_foreshortening(MS, MB)
        assert g.density(MS, 3.0, 20 * (1 - s)) == pytest.approx(g.density(MB, 3.0, 20))
    assert g.long_stent_limit(5, 10) == 50
    assert g.exp_ratio(1.0, 0.0) == 1.0
    assert g.exp_ratio(3.5 / 3.0, 0.12) == pytest.approx(
        g.density(100, 3.5, 20 * 0.88) / g.density(100, 3.0, 20))
    assert g.frustum_area(1, 1, 2) == pytest.approx(2 * math.pi * 1 * 2)


def test_fit_linear_exact():
    L = np.array([8, 12, 20, 30])
    f = g.fit_linear(L, 3 + 2 * L)
    assert f.a == pytest.approx(3) and f.b == pytest.approx(2)
    assert f.r2 == pytest.approx(1) and f.max_residual == pytest.approx(0, abs=1e-9)
    assert f.n == 4


def test_eligible_families():
    assert g.eligible_families("ONYX", 3.50) == ["small", "medium", "large"]
    assert g.eligible_families("ONYX", 4.50) == ["large", "xl"]
    assert g.eligible_families("SYNERGY", 4.25) == ["workhorse", "large"]
    assert g.eligible_families("XIENCE", 3.75) == ["small", "medium"]
    assert g.eligible_families("ORSIRO", 4.00) == ["small", "medium"]
