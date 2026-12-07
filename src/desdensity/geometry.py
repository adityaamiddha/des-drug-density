"""Geometric model of theoretical drug density (equation numbers follow the paper).

All functions are pure. Units: M in ug, D and L in mm, rho in ug/mm^2 unless the name
says ug/cm^2. The reference area is the lateral surface of an ideal cylinder (the modeled
luminal surface), not the stent's metal surface.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


def area(D, L):
    """Eq. 1: modeled luminal area A = pi D L (mm^2)."""
    return np.pi * np.asarray(D, float) * np.asarray(L, float)


def density(M, D, L):
    """Eq. 1: theoretical drug density rho = M / (pi D L) (ug/mm^2)."""
    return np.asarray(M, float) / area(D, L)


def to_ug_cm2(rho):
    """Convert ug/mm^2 to ug/cm^2 (x100)."""
    return np.asarray(rho, float) * 100.0


def linear_loading(M, L):
    """Eq. 2: linear drug loading lambda = M / L (ug/mm); rho = lambda / (pi D)."""
    return np.asarray(M, float) / np.asarray(L, float)


def family_density_ratio(Da, Db):
    """Eq. 3: within one family (same M at each L), rho0(Da)/rho0(Db) = Db/Da."""
    return np.asarray(Db, float) / np.asarray(Da, float)


def dilution_general(D0, L0, Df, Lf):
    """Eq. 4: percent density reduction from (D0, L0) to (Df, Lf): 100(1 - D0 L0 / (Df Lf))."""
    return 100.0 * (1.0 - np.asarray(D0, float) * np.asarray(L0, float)
                    / (np.asarray(Df, float) * np.asarray(Lf, float)))


def dilution(D0, Df):
    """Eq. 5: percent dilution on expansion from D0 to Df at constant length: 100(1 - D0/Df)."""
    return 100.0 * (1.0 - np.asarray(D0, float) / np.asarray(Df, float))


def max_dilution(Dmin, Dlim):
    """Eq. 6: maximum family dilution, smallest member expanded to its limit."""
    return dilution(Dmin, Dlim)


def deficit(MS, MB):
    """Eq. 7: density deficit of overexpanded S vs directly selected B at the same D, L.

    Delta_SB = 100(1 - MS/MB), relative to the larger stent.
    """
    return 100.0 * (1.0 - np.asarray(MS, float) / np.asarray(MB, float))


def extra_drug(MS, MB):
    """Eq. 8: extra drug carried by B, relative to S: J = 100(MB/MS - 1)."""
    return 100.0 * (np.asarray(MB, float) / np.asarray(MS, float) - 1.0)


def deficit_from_J(J):
    """Eq. 8: Delta = 100 J / (100 + J)."""
    J = np.asarray(J, float)
    return 100.0 * J / (100.0 + J)


def eligible_families(platform: str, Dt: float, system: str | None = None) -> list[str]:
    """Eq. 9: families F with min D_F <= Dt <= D_lim,F, confirmed per nominal size.

    A family is eligible if at least one of its nominal diameters is <= Dt and that
    size's own post-dilation limit is >= Dt.
    """
    from . import data

    out = []
    for fam in data.families(platform):
        for d in data.family_diameters(platform, fam):
            if d <= Dt + 1e-9 and data.diameter_limit(platform, d, system) >= Dt - 1e-9:
                out.append(fam)
                break
    return out


def iso_density_diameter(Dt, MS, MB):
    """Eq. 10: diameter at which B's density falls to S's density at Dt: D_iso = Dt MB/MS."""
    return np.asarray(Dt, float) * np.asarray(MB, float) / np.asarray(MS, float)


def breakeven_foreshortening(MS, MB):
    """Eq. 11: fractional shortening of S that offsets the mass deficit: s* = 1 - MS/MB."""
    return 1.0 - np.asarray(MS, float) / np.asarray(MB, float)


@dataclass(frozen=True)
class LinearFit:
    """Eq. 12-13: OLS fit M = a + b L."""

    a: float
    b: float
    r2: float
    max_residual: float
    n: int


def fit_linear(L, M) -> LinearFit:
    """Eq. 12-13: ordinary least squares M = a + b L; returns a, b, R^2, max |residual|, n."""
    L = np.asarray(L, float)
    M = np.asarray(M, float)
    n = len(L)
    Lm, Mm = L.mean(), M.mean()
    b = float(np.sum((L - Lm) * (M - Mm)) / np.sum((L - Lm) ** 2))
    a = float(Mm - b * Lm)
    resid = M - (a + b * L)
    r2 = float(1.0 - np.sum(resid**2) / np.sum((M - Mm) ** 2))
    return LinearFit(a=a, b=b, r2=r2, max_residual=float(np.max(np.abs(resid))), n=n)


def long_stent_limit(bS, bB):
    """Eq. 14: deficit as L -> infinity from fitted slopes: 100(1 - bS/bB)."""
    return 100.0 * (1.0 - np.asarray(bS, float) / np.asarray(bB, float))


def exp_ratio(alpha, s):
    """Eq. A1: density ratio after expansion ratio alpha and fractional shortening s."""
    return 1.0 / (np.asarray(alpha, float) * (1.0 - np.asarray(s, float)))


def frustum_area(r1, r2, ell):
    """Eq. A6: lateral area of a conical frustum (provided for completeness; unused)."""
    return math.pi * (r1 + r2) * math.sqrt(ell**2 + (r2 - r1) ** 2)
