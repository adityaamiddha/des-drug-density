"""Monte Carlo and analytic uncertainty analysis (Eq. 15-19; spec Section 6.7-6.8).

Each stent is perturbed independently:
    M~ = M (1 + eps_M),  D~ = Dt + eps_D,  L~ = L (1 + eps_L),  eps ~ Normal(0, sigma^2)
and the deficit is
    Delta~ = 100 (1 - (M~_S D~_B L~_B) / (M~_B D~_S L~_S)).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import norm

from .analyses import BOUNDARIES, boundary_masses

SEED = 2026
N_DRAWS = 100_000
Z975 = 1.96


@dataclass(frozen=True)
class Scenario:
    name: str
    sigma_M: float  # relative
    sigma_D: float  # mm
    sigma_L: float  # relative


SCENARIOS = {
    "low": Scenario("low", 0.025, 0.05, 0.01),
    "base": Scenario("base", 0.05, 0.10, 0.02),
    "high": Scenario("high", 0.10, 0.20, 0.04),
}
BASE = SCENARIOS["base"]


def _summ(x: np.ndarray) -> dict:
    lo, med, hi = np.percentile(x, [2.5, 50.0, 97.5])
    return {"p2_5": float(lo), "median": float(med), "p97_5": float(hi),
            "P_pos_pct": float(100.0 * np.mean(x > 0))}


def run_monte_carlo(scenario: Scenario = BASE, n: int = N_DRAWS, seed: int = SEED,
                    single_stent: bool = True) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Run the Monte Carlo with the exact draw order of spec Section 6.7.

    Order: boundaries in BOUNDARIES order, matched lengths ascending; per length draw
    Ma, Mb, Da, Db, La, Lb (a = smaller stent S, b = larger stent B). Then the single-stent
    example: D = 3.5 + 0.1 z, Lr = 1 + 0.02 z, dilution = 100(1 - 3.25/(D Lr)).
    """
    rng = np.random.default_rng(seed)
    sM, sD, sL = scenario.sigma_M, scenario.sigma_D, scenario.sigma_L
    rows = []
    for b in BOUNDARIES:
        Dt = b.target
        for L, MS, MB in boundary_masses(b).itertuples(index=False):
            Ma, Mb, Da, Db, La, Lb = (rng.standard_normal(n) for _ in range(6))
            ms = MS * (1 + sM * Ma)
            mb = MB * (1 + sM * Mb)
            ds = Dt + sD * Da
            db = Dt + sD * Db
            ls = L * (1 + sL * La)
            lb = L * (1 + sL * Lb)
            delta = 100.0 * (1.0 - (ms * db * lb) / (mb * ds * ls))
            rows.append({"boundary": b.number, "label": b.key, "length_mm": int(L),
                         "MS_ug": MS, "MB_ug": MB, **_summ(delta)})
    mc = pd.DataFrame(rows)
    single = None
    if single_stent:
        D = 3.5 + 0.1 * rng.standard_normal(n)
        Lr = 1 + 0.02 * rng.standard_normal(n)
        dil = 100.0 * (1.0 - 3.25 / (D * Lr))
        single = pd.DataFrame([{"example": "XIENCE 3.25 -> 3.50", "D0_mm": 3.25, "Dt_mm": 3.5,
                                "sigma_D_mm": 0.1, "sigma_L": 0.02, "n": n, **_summ(dil)}])
        single.attrs["samples"] = dil
    return mc, single


def mc_boundary_summary(mc: pd.DataFrame) -> pd.DataFrame:
    """Per boundary: range of medians, 95% envelope and minimum P across lengths."""
    rows = []
    for b in BOUNDARIES:
        s = mc[mc.boundary == b.number]
        worst = s.loc[s.P_pos_pct.idxmin()]
        rows.append({
            "boundary": b.number, "label": b.key,
            "median_min": s["median"].min(), "median_max": s["median"].max(),
            "envelope_lo": s.p2_5.min(), "envelope_hi": s.p97_5.max(),
            "P_min_pct": s.P_pos_pct.min(), "worst_length_mm": int(worst.length_mm),
            "worst_p2_5": worst.p2_5, "worst_p97_5": worst.p97_5,
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- analytic (Eq. 18-19)
def sigma_lnR(Dt, scenario: Scenario, mode: str = "independent") -> float:
    """Eq. 18: SD of ln(rho_S/rho_B).

    independent: 2 sM^2 + 2 (sD/Dt)^2 + 2 sL^2;  common geometry: sqrt(2) sM.
    """
    if mode == "common":
        return float(np.sqrt(2.0) * scenario.sigma_M)
    if mode != "independent":
        raise ValueError(mode)
    return float(np.sqrt(2 * scenario.sigma_M**2 + 2 * (scenario.sigma_D / Dt) ** 2
                         + 2 * scenario.sigma_L**2))


def analytic(MS, MB, Dt, scenario: Scenario, mode: str = "independent") -> dict:
    """Eq. 19: P(Delta > 0) ~ Phi(-ln(MS/MB)/sigma); Delta+- ~ 100(1 - (MS/MB) e^(-+1.96 sigma))."""
    s = sigma_lnR(Dt, scenario, mode)
    r = MS / MB
    return {
        "sigma_lnR": s,
        "P_pos_pct": float(100.0 * norm.cdf(-np.log(r) / s)),
        "lo": float(100.0 * (1.0 - r * np.exp(Z975 * s))),
        "hi": float(100.0 * (1.0 - r * np.exp(-Z975 * s))),
        "median": float(100.0 * (1.0 - r)),
    }


def analytic_per_length(scenario: Scenario, mode: str = "independent") -> pd.DataFrame:
    rows = []
    for b in BOUNDARIES:
        for L, MS, MB in boundary_masses(b).itertuples(index=False):
            rows.append({"boundary": b.number, "label": b.key, "length_mm": int(L),
                         "scenario": scenario.name, "mode": mode,
                         **analytic(MS, MB, b.target, scenario, mode)})
    return pd.DataFrame(rows)


def table6_sensitivity() -> pd.DataFrame:
    """Minimum analytic P across matched lengths per boundary x scenario x mode."""
    rows = []
    for mode in ("independent", "common"):
        for sc in SCENARIOS.values():
            a = analytic_per_length(sc, mode)
            for b in BOUNDARIES:
                s = a[a.boundary == b.number]
                rows.append({"boundary": b.number, "label": b.key, "mode": mode,
                             "scenario": sc.name, "P_min_pct": s.P_pos_pct.min(),
                             "worst_length_mm": int(s.loc[s.P_pos_pct.idxmin(), "length_mm"])})
    return pd.DataFrame(rows)


def format_p(p: float) -> str:
    """Paper format for probabilities: '>99.9' when p >= 99.95, else one decimal."""
    return ">99.9" if p >= 99.95 else f"{p:.1f}"


def analytic_vs_mc(mc_base: pd.DataFrame, mc_high: pd.DataFrame) -> pd.DataFrame:
    """Per-length comparison of analytic (independent) and Monte Carlo results."""
    out = []
    for name, mc in (("base", mc_base), ("high", mc_high)):
        a = analytic_per_length(SCENARIOS[name], "independent")
        m = a.merge(mc, on=["boundary", "label", "length_mm"], suffixes=("_an", "_mc"))
        out.append(pd.DataFrame({
            "scenario": name, "boundary": m.boundary, "label": m.label,
            "length_mm": m.length_mm,
            "P_analytic": m.P_pos_pct_an, "P_mc": m.P_pos_pct_mc,
            "lo_analytic": m.lo, "lo_mc": m.p2_5, "hi_analytic": m.hi, "hi_mc": m.p97_5,
            "abs_diff_P": (m.P_pos_pct_an - m.P_pos_pct_mc).abs(),
            "abs_diff_lo": (m.lo - m.p2_5).abs(), "abs_diff_hi": (m.hi - m.p97_5).abs(),
        }))
    return pd.concat(out, ignore_index=True)
