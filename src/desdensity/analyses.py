"""Deterministic analyses: Fig. 2-3 data and Tables II-V (spec Section 6.1-6.6).

Densities are computed in ug/mm^2 and reported in ug/cm^2.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import data
from . import geometry as g


@dataclass(frozen=True)
class Boundary:
    """Step from the largest diameter of family S to the smallest diameter of family B."""

    number: int
    platform: str
    s_family: str
    b_family: str
    s_nominal: float
    b_nominal: float
    target: float

    @property
    def label(self) -> str:
        return f"{self.platform} {self.s_nominal:.2f}→{self.b_nominal:.2f}"

    @property
    def key(self) -> str:
        return f"{self.platform} {self.s_nominal:.2f}->{self.b_nominal:.2f}"


# Fixed order (spec Section 6.2): used everywhere, including the Monte Carlo draw order.
BOUNDARIES = [
    Boundary(1, "ONYX", "small", "medium", 2.50, 2.75, 2.75),
    Boundary(2, "ONYX", "medium", "large", 3.00, 3.50, 3.50),
    Boundary(3, "ONYX", "large", "xl", 4.00, 4.50, 4.50),
    Boundary(4, "SYNERGY", "small", "workhorse", 2.75, 3.00, 3.00),
    Boundary(5, "SYNERGY", "workhorse", "large", 3.50, 4.00, 4.00),
    Boundary(6, "ORSIRO", "small", "medium", 3.00, 3.50, 3.50),
    Boundary(7, "XIENCE", "small", "medium", 3.25, 3.50, 3.50),
]

FIG3_TARGETS = {
    "XIENCE": [3.50, 3.75],
    "ONYX": [3.00, 3.50, 4.00, 4.50, 5.00],
    "SYNERGY": [3.00, 3.50, 4.00, 4.25],
    "ORSIRO": [3.50, 4.00],
}


def rho_cm2(M, D, L):
    """Density in ug/cm^2."""
    return g.to_ug_cm2(g.density(M, D, L))


def matched_lengths(b: Boundary) -> list[int]:
    """Lengths at which both families of a boundary have a labeled mass (ascending)."""
    s = set(data.available_lengths(b.platform, b.s_family))
    t = set(data.available_lengths(b.platform, b.b_family))
    return sorted(s & t)


def boundary_masses(b: Boundary) -> pd.DataFrame:
    """Matched lengths with MS and MB."""
    ms = data.family_mass(b.platform, b.s_family)
    mb = data.family_mass(b.platform, b.b_family)
    Ls = matched_lengths(b)
    return pd.DataFrame({"length_mm": Ls, "MS_ug": [ms[L] for L in Ls], "MB_ug": [mb[L] for L in Ls]})


# ---------------------------------------------------------------- 6.1 nominal density
def nominal_density_by_length() -> pd.DataFrame:
    df = data.matrix()
    df["density_ug_cm2"] = rho_cm2(df.drug_mass_ug, df.diameter_mm, df.length_mm)
    return df[["platform", "design_family", "diameter_mm", "length_mm", "drug_mass_ug",
               "density_ug_cm2"]].reset_index(drop=True)


def nominal_density() -> pd.DataFrame:
    """Mean, min, max nominal density across available lengths, per nominal diameter."""
    d = nominal_density_by_length()
    out = (d.groupby(["platform", "design_family", "diameter_mm"], sort=False)["density_ug_cm2"]
             .agg(n_lengths="count", mean_ug_cm2="mean", min_ug_cm2="min", max_ug_cm2="max")
             .reset_index())
    order = {p: i for i, p in enumerate(data.PLATFORMS)}
    return (out.assign(_o=out.platform.map(order)).sort_values(["_o", "diameter_mm"])
               .drop(columns="_o").reset_index(drop=True))


def mean_nominal_density(platform: str, diameter: float) -> float:
    nd = nominal_density()
    sel = nd[(nd.platform == platform) & (np.isclose(nd.diameter_mm, diameter))]
    return float(sel["mean_ug_cm2"].iloc[0])


# ---------------------------------------------------------------- 6.2 Table II
def table2_boundaries() -> pd.DataFrame:
    rows = []
    for b in BOUNDARIES:
        bm = boundary_masses(b)
        for L, MS, MB in bm.itertuples(index=False):
            rows.append({
                "boundary": b.number, "platform": b.platform, "label": b.key,
                "s_family": b.s_family, "b_family": b.b_family,
                "s_nominal_mm": b.s_nominal, "b_nominal_mm": b.b_nominal, "target_mm": b.target,
                "length_mm": L, "MS_ug": MS, "MB_ug": MB,
                "rho_S_ug_cm2": float(rho_cm2(MS, b.target, L)),
                "rho_B_ug_cm2": float(rho_cm2(MB, b.target, L)),
                "extra_drug_J_pct": float(g.extra_drug(MS, MB)),
                "deficit_pct": float(g.deficit(MS, MB)),
                "own_dilution_pct": float(g.dilution(b.s_nominal, b.target)),
            })
    return pd.DataFrame(rows)


def table2_summary(t2: pd.DataFrame | None = None) -> pd.DataFrame:
    t2 = table2_boundaries() if t2 is None else t2
    rows = []
    for b in BOUNDARIES:
        s = t2[t2.boundary == b.number]
        rows.append({
            "boundary": b.number, "label": b.key, "target_mm": b.target, "n": len(s),
            "J_min": s.extra_drug_J_pct.min(), "J_max": s.extra_drug_J_pct.max(),
            "deficit_min": s.deficit_pct.min(), "deficit_max": s.deficit_pct.max(),
            "own_dilution_pct": s.own_dilution_pct.iloc[0],
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 6.3 Table III
def table3_limits() -> pd.DataFrame:
    rows = []
    specs = []
    for p in data.PLATFORMS:
        for f in data.families(p):
            sysname = "XIENCE Sierra/Skypoint" if (p == "XIENCE" and f == "small") else (
                "XIENCE Skypoint" if p == "XIENCE" else None)
            specs.append((p, f, sysname, data.family_limit(p, f)))
            if p == "XIENCE" and f == "medium":
                specs.append((p, f, "XIENCE Sierra", data.family_limit(p, f, "XIENCE Sierra")))
    for p, f, sysname, lim in specs:
        m = data.family_mass(p, f)
        Ls = np.array(list(m))
        Ms = np.array(list(m.values()))
        rho = rho_cm2(Ms, lim, Ls)
        dmin = min(data.family_diameters(p, f))
        rows.append({
            "platform": p, "family": f, "system": sysname or "", "D_min_mm": dmin,
            "D_lim_mm": lim, "n_lengths": len(Ls),
            "rho_lim_min_ug_cm2": float(rho.min()), "rho_lim_max_ug_cm2": float(rho.max()),
            "delta_max_pct": float(g.max_dilution(dmin, lim)),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 6.4 Fig. 3
def reference_family(platform: str, Dt: float, eligible: list[str]) -> str:
    """Eligible family whose nominal range includes Dt (the one with the highest mass)."""
    covering = [f for f in eligible
                if min(data.family_diameters(platform, f)) - 1e-9 <= Dt
                <= max(data.family_diameters(platform, f)) + 1e-9]
    pool = covering or eligible
    return pool[-1]  # families are ordered small -> large; larger carries more drug


def fig3_families() -> pd.DataFrame:
    rows = []
    for p in ["XIENCE", "ONYX", "SYNERGY", "ORSIRO"]:
        for Dt in FIG3_TARGETS[p]:
            elig = g.eligible_families(p, Dt)
            common = sorted(set.intersection(*[set(data.available_lengths(p, f)) for f in elig]))
            ref = reference_family(p, Dt, elig)
            mref = data.family_mass(p, ref)
            for f in elig:
                m = data.family_mass(p, f)
                Ms = np.array([m[L] for L in common])
                rho = rho_cm2(Ms, Dt, np.array(common))
                if f == ref:
                    dmin = dmax = np.nan
                else:
                    dfc = g.deficit(Ms, np.array([mref[L] for L in common]))
                    dmin, dmax = float(dfc.min()), float(dfc.max())
                rows.append({
                    "platform": p, "target_mm": Dt, "family": f, "reference_family": ref,
                    "is_reference": f == ref, "n_lengths": len(common),
                    "lengths": " ".join(map(str, common)),
                    "mean_density_ug_cm2": float(rho.mean()),
                    "deficit_vs_ref_min_pct": dmin, "deficit_vs_ref_max_pct": dmax,
                })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 6.5 Table IV
def family_fit(platform: str, family: str) -> g.LinearFit:
    m = data.family_mass(platform, family)
    return g.fit_linear(list(m), list(m.values()))


def table4_linear() -> pd.DataFrame:
    rows = []
    for p in data.PLATFORMS:
        for f in data.families(p):
            m = data.family_mass(p, f)
            Ls = sorted(m)
            fit = family_fit(p, f)
            lam_s = float(g.linear_loading(m[Ls[0]], Ls[0]))
            lam_l = float(g.linear_loading(m[Ls[-1]], Ls[-1]))
            rows.append({
                "platform": p, "family": f, "n": fit.n, "b_ug_per_mm": fit.b, "a_ug": fit.a,
                "r2": fit.r2, "max_abs_residual_ug": fit.max_residual,
                "L_short_mm": Ls[0], "L_long_mm": Ls[-1],
                "lambda_short_ug_per_mm": lam_s, "lambda_long_ug_per_mm": lam_l,
                "lambda_ratio": lam_s / lam_l,
            })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 6.6 Table V
def table5_derived() -> pd.DataFrame:
    rows = []
    for b in BOUNDARIES:
        bm = boundary_masses(b)
        fs, fb = family_fit(b.platform, b.s_family), family_fit(b.platform, b.b_family)
        lim_b = data.family_limit(b.platform, b.b_family)
        for L, MS, MB in bm.itertuples(index=False):
            diso = float(g.iso_density_diameter(b.target, MS, MB))
            rows.append({
                "boundary": b.number, "label": b.key, "length_mm": L,
                "deficit_pct": float(g.deficit(MS, MB)),
                "delta_inf_pct": float(g.long_stent_limit(fs.b, fb.b)),
                "D_iso_mm": diso, "D_lim_B_mm": lim_b,
                "diso_exceeds_limit": bool(diso > lim_b),
                "breakeven_foreshortening": float(g.breakeven_foreshortening(MS, MB)),
            })
    return pd.DataFrame(rows)


def table5_summary(t5: pd.DataFrame | None = None) -> pd.DataFrame:
    t5 = table5_derived() if t5 is None else t5
    rows = []
    for b in BOUNDARIES:
        s = t5[t5.boundary == b.number]
        exceed = s.loc[s.diso_exceeds_limit, "length_mm"].tolist()
        rows.append({
            "boundary": b.number, "label": b.key,
            "deficit_min": s.deficit_pct.min(), "deficit_max": s.deficit_pct.max(),
            "delta_inf_pct": s.delta_inf_pct.iloc[0],
            "D_iso_min_mm": s.D_iso_mm.min(), "D_iso_max_mm": s.D_iso_mm.max(),
            "D_lim_B_mm": s.D_lim_B_mm.iloc[0],
            "diso_exceeds_limit_at_mm": " ".join(map(str, exceed)),
        })
    return pd.DataFrame(rows)
