"""Loading and validation of the drug-mass matrix (spec Section 3-4).

Units: masses in ug, diameters and lengths in mm.
"""
from __future__ import annotations

import argparse
import sys
from functools import lru_cache

import pandas as pd

from .paths import DATA_DIR

PLATFORMS = ["XIENCE", "ONYX", "SYNERGY", "ORSIRO"]
FAMILY_ORDER = ["small", "medium", "workhorse", "large", "xl"]
EXPECTED_ROWS = 250
EXPECTED_PER_PLATFORM = {"XIENCE": 56, "ONYX": 73, "SYNERGY": 67, "ORSIRO": 54}
DEFAULT_SYSTEM = {"XIENCE": "XIENCE Skypoint"}

MATRIX_DTYPES = {
    "platform": str,
    "system_group": str,
    "design_family": str,
    "diameter_mm": float,
    "length_mm": int,
    "drug_mass_ug": float,
    "max_postdilation_mm": float,
    "source_id": str,
    "source_location": str,
}
LIMIT_DTYPES = {
    "platform": str,
    "system": str,
    "diameter_mm": float,
    "max_postdilation_mm": float,
    "source_id": str,
    "source_location": str,
}


class DataValidationError(ValueError):
    """Raised when the dataset violates a rule of spec Section 4."""


def load_matrix(path=None) -> pd.DataFrame:
    """Read ``drug_mass_matrix.csv`` with explicit dtypes."""
    path = path or DATA_DIR / "drug_mass_matrix.csv"
    return pd.read_csv(path, dtype=MATRIX_DTYPES, keep_default_na=False)


def load_limits(path=None) -> pd.DataFrame:
    """Read ``expansion_limits.csv`` with explicit dtypes."""
    path = path or DATA_DIR / "expansion_limits.csv"
    return pd.read_csv(path, dtype=LIMIT_DTYPES, keep_default_na=False)


def load_platforms(path=None) -> pd.DataFrame:
    """Read ``platforms.csv``."""
    path = path or DATA_DIR / "platforms.csv"
    return pd.read_csv(path, dtype={"nominal_loading_ug_per_mm2": float})


# Diameter-level availability rules (spec Section 3.2): (platform, diameter) -> allowed lengths.
def _rule_allows(platform: str, diameter: float, length: int) -> bool:
    d = round(diameter, 2)
    if platform == "ONYX" and d == 2.00:
        return length <= 30
    if platform == "ONYX" and d in (4.50, 5.00):
        return 12 <= length <= 30
    if platform == "SYNERGY" and d == 2.25:
        return length != 48
    if platform == "SYNERGY" and d in (4.50, 5.00):
        return length not in (38, 48)
    return True


def validate(df: pd.DataFrame, limits: pd.DataFrame | None = None) -> None:
    """Raise :class:`DataValidationError` if the matrix breaks any dataset rule."""
    errors = []
    if len(df) != EXPECTED_ROWS:
        errors.append(f"row count {len(df)} != {EXPECTED_ROWS}")
    counts = df["platform"].value_counts().to_dict()
    for p, n in EXPECTED_PER_PLATFORM.items():
        if counts.get(p, 0) != n:
            errors.append(f"{p}: {counts.get(p, 0)} rows, expected {n}")
    unknown = set(df["platform"]) - set(PLATFORMS)
    if unknown:
        errors.append(f"unknown platforms {sorted(unknown)}")
    for col in ("source_id", "source_location"):
        blank = df[col].astype(str).str.strip() == ""
        if blank.any():
            errors.append(f"{int(blank.sum())} rows with empty {col}")
    if df.duplicated(["platform", "diameter_mm", "length_mm"]).any():
        errors.append("duplicate platform/diameter/length rows")
    # identical masses within a family at a given length
    spread = df.groupby(["platform", "design_family", "length_mm"])["drug_mass_ug"].nunique()
    bad = spread[spread > 1]
    if len(bad):
        errors.append(f"masses differ within family at {list(bad.index)}")
    # a diameter belongs to one family only
    fam_per_d = df.groupby(["platform", "diameter_mm"])["design_family"].nunique()
    if (fam_per_d > 1).any():
        errors.append("diameter assigned to more than one family")
    # availability rules: every present row allowed, every allowed combination present
    for _, r in df.iterrows():
        if not _rule_allows(r.platform, r.diameter_mm, r.length_mm):
            errors.append(f"availability violation: {r.platform} {r.diameter_mm} x {r.length_mm}")
    for (p, fam), g in df.groupby(["platform", "design_family"]):
        fam_lengths = sorted(set(g["length_mm"]))
        for d in sorted(set(g["diameter_mm"])):
            have = set(g.loc[g["diameter_mm"] == d, "length_mm"])
            expect = {L for L in fam_lengths if _rule_allows(p, d, L)}
            if have != expect:
                errors.append(f"{p} {d}: lengths {sorted(have)} != expected {sorted(expect)}")
    if limits is not None:
        for col in ("source_id", "source_location"):
            if (limits[col].astype(str).str.strip() == "").any():
                errors.append(f"expansion_limits: empty {col}")
        for (p, d), _ in df.groupby(["platform", "diameter_mm"]):
            if not ((limits.platform == p) & (limits.diameter_mm == d)).any():
                errors.append(f"expansion_limits: missing {p} {d}")
    if errors:
        raise DataValidationError("; ".join(errors))


@lru_cache(maxsize=1)
def _matrix() -> pd.DataFrame:
    df = load_matrix()
    validate(df, load_limits())
    return df


@lru_cache(maxsize=1)
def _limits() -> pd.DataFrame:
    return load_limits()


def matrix() -> pd.DataFrame:
    """Validated drug-mass matrix (cached copy)."""
    return _matrix().copy()


def families(platform: str) -> list[str]:
    """Design families of a platform, ordered small -> largest."""
    present = set(_matrix().loc[lambda d: d.platform == platform, "design_family"])
    return [f for f in FAMILY_ORDER if f in present]


def family_diameters(platform: str, family: str) -> list[float]:
    """Nominal diameters (mm) of a family, ascending."""
    df = _matrix()
    sel = df[(df.platform == platform) & (df.design_family == family)]
    return sorted(set(sel["diameter_mm"].tolist()))


def family_mass(platform: str, family: str) -> dict[int, float]:
    """Labeled drug mass (ug) by length (mm) for a family."""
    df = _matrix()
    sel = df[(df.platform == platform) & (df.design_family == family)]
    g = sel.groupby("length_mm")["drug_mass_ug"].first()
    return {int(L): float(m) for L, m in g.sort_index().items()}


def available_lengths(platform: str, family: str) -> list[int]:
    """Lengths at which the family has a labeled mass (union over its diameters)."""
    return sorted(family_mass(platform, family))


def available(platform: str, diameter: float, length: int) -> bool:
    """True if this nominal diameter is labeled at this length."""
    df = _matrix()
    return bool(((df.platform == platform) & (abs(df.diameter_mm - diameter) < 1e-9)
                 & (df.length_mm == length)).any())


def diameter_limit(platform: str, diameter: float, system: str | None = None) -> float:
    """Maximum post-dilation diameter (mm) of one nominal size."""
    lim = _limits()
    system = system or DEFAULT_SYSTEM.get(platform)
    sel = lim[(lim.platform == platform) & (abs(lim.diameter_mm - diameter) < 1e-9)]
    if system is not None and (sel.system == system).any():
        sel = sel[sel.system == system]
    if sel.empty:
        raise KeyError(f"no expansion limit for {platform} {diameter}")
    return float(sel["max_postdilation_mm"].iloc[0])


def family_limit(platform: str, family: str, system: str | None = None) -> float:
    """Maximum post-dilation diameter of a family (XIENCE defaults to Skypoint)."""
    vals = {diameter_limit(platform, d, system) for d in family_diameters(platform, family)}
    if len(vals) != 1:
        raise DataValidationError(f"{platform} {family}: limits differ {vals}")
    return vals.pop()


def family_of(platform: str, diameter: float) -> str:
    """Design family that contains a nominal diameter."""
    for f in families(platform):
        if any(abs(d - diameter) < 1e-9 for d in family_diameters(platform, f)):
            return f
    raise KeyError(f"{platform} has no nominal {diameter} mm")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Load and validate the drug-mass dataset.")
    ap.add_argument("--validate", action="store_true", help="validate and print a summary")
    args = ap.parse_args(argv)
    df = load_matrix()
    try:
        validate(df, load_limits())
    except DataValidationError as e:
        print(f"INVALID: {e}", file=sys.stderr)
        return 1
    counts = df["platform"].value_counts()
    print(f"drug_mass_matrix.csv: {len(df)} rows OK "
          + ", ".join(f"{p} {counts[p]}" for p in PLATFORMS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
