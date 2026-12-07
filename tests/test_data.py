"""Spec 9.1: dataset structure, availability rules and provenance."""
import pandas as pd
import pytest

from desdensity import analyses as A
from desdensity import data


@pytest.fixture()
def df():
    return data.load_matrix()


def test_row_count(df):
    assert len(df) == 250


def test_rows_per_platform(df):
    assert df.platform.value_counts().to_dict() == {"XIENCE": 56, "ONYX": 73, "SYNERGY": 67,
                                                    "ORSIRO": 54}


def test_validate_passes(df):
    data.validate(df, data.load_limits())


def test_every_row_has_source(df):
    assert (df.source_id.str.strip() != "").all()
    assert (df.source_location.str.strip() != "").all()
    sources = open(data.DATA_DIR / "SOURCES.md", encoding="utf-8").read()
    for sid in set(df.source_id) | set(data.load_limits().source_id):
        assert f"`{sid}`" in sources


def test_sources_lists_todos():
    text = open(data.DATA_DIR / "SOURCES.md", encoding="utf-8").read()
    assert "TODO" in text and "4.50" in text and "Skypoint" in text


def test_matched_boundary_lengths():
    n = [len(A.matched_lengths(b)) for b in A.BOUNDARIES]
    assert n == [9, 9, 6, 9, 9, 9, 8]
    assert sum(n) == 59


def test_availability_rules():
    assert data.available("ONYX", 2.00, 30) and not data.available("ONYX", 2.00, 34)
    assert not data.available("ONYX", 4.50, 8) and not data.available("ONYX", 5.00, 34)
    assert data.available("ONYX", 4.50, 12) and data.available("ONYX", 5.00, 30)
    assert not data.available("SYNERGY", 2.25, 48) and data.available("SYNERGY", 2.50, 48)
    for d in (4.50, 5.00):
        assert not data.available("SYNERGY", d, 38) and not data.available("SYNERGY", d, 48)
    assert data.available("SYNERGY", 4.00, 48)
    assert data.available_lengths("ONYX", "small") == [8, 12, 15, 18, 22, 26, 30, 34, 38]
    assert data.available_lengths("ONYX", "xl") == [12, 15, 18, 22, 26, 30]


def test_family_helpers():
    assert data.families("ONYX") == ["small", "medium", "large", "xl"]
    assert data.families("SYNERGY") == ["small", "workhorse", "large"]
    assert data.family_diameters("XIENCE", "small") == [2.25, 2.50, 2.75, 3.00, 3.25]
    assert data.family_mass("XIENCE", "medium")[28] == 181
    assert data.family_limit("XIENCE", "medium") == 5.75
    assert data.family_limit("XIENCE", "medium", "XIENCE Sierra") == 5.50
    assert data.family_limit("XIENCE", "small", "XIENCE Sierra") == 3.75
    assert [data.family_limit("ONYX", f) for f in data.families("ONYX")] == [3.5, 4.0, 5.0, 6.0]


def test_validate_rejects_mass_mismatch(df):
    bad = df.copy()
    bad.loc[0, "drug_mass_ug"] += 1
    with pytest.raises(data.DataValidationError):
        data.validate(bad)


def test_validate_rejects_missing_source(df):
    bad = df.copy()
    bad.loc[5, "source_id"] = ""
    with pytest.raises(data.DataValidationError):
        data.validate(bad)


def test_validate_rejects_row_count(df):
    with pytest.raises(data.DataValidationError):
        data.validate(df.iloc[:-1])


def test_validate_rejects_availability(df):
    extra = df[(df.platform == "ONYX") & (df.diameter_mm == 2.25) & (df.length_mm == 34)].copy()
    extra["diameter_mm"] = 2.00
    bad = pd.concat([df.drop(df.index[0]), extra], ignore_index=True)
    with pytest.raises(data.DataValidationError):
        data.validate(bad)
