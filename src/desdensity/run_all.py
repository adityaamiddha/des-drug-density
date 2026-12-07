"""Entry point: regenerate every table and figure (python -m desdensity.run_all)."""
from __future__ import annotations

import argparse
import sys

from . import analyses as A
from . import data
from . import tables as T
from . import uncertainty as U
from .paths import FIGURES_DIR, TABLES_DIR


def compute():
    """Run all analyses; returns a dict of DataFrames (and MC samples)."""
    res = {}
    res["nominal_density"] = A.nominal_density()
    res["nominal_density_by_length"] = A.nominal_density_by_length()
    res["table2_boundaries"] = A.table2_boundaries()
    res["table2_summary"] = A.table2_summary(res["table2_boundaries"])
    res["table3_limits"] = A.table3_limits()
    res["fig3_families"] = A.fig3_families()
    res["table4_linear"] = A.table4_linear()
    res["table5_derived"] = A.table5_derived()
    res["table5_summary"] = A.table5_summary(res["table5_derived"])
    mc, single = U.run_monte_carlo(U.BASE)
    res["mc_base"] = mc
    res["mc_base_summary"] = U.mc_boundary_summary(mc)
    res["mc_single_stent"] = single
    res["single_samples"] = single.attrs["samples"]
    mc_high, _ = U.run_monte_carlo(U.SCENARIOS["high"], single_stent=False)
    res["mc_high"] = mc_high
    res["table6_sensitivity"] = U.table6_sensitivity()
    res["analytic_vs_mc"] = U.analytic_vs_mc(mc, mc_high)
    return res


CSV_OUTPUTS = ["nominal_density", "nominal_density_by_length", "table2_boundaries",
               "table2_summary", "table3_limits", "fig3_families", "table4_linear",
               "table5_derived", "table5_summary", "mc_base", "mc_base_summary",
               "mc_single_stent", "mc_high", "table6_sensitivity", "analytic_vs_mc"]


def write_tables(res) -> None:
    for name in CSV_OUTPUTS:
        T.write_csv(res[name], f"{name}.csv")
    T.write_tex(T.table2_tex(res["table2_summary"]), "table2.tex")
    T.write_tex(T.table3_tex(res["table3_limits"]), "table3.tex")
    T.write_tex(T.table4_tex(res["table4_linear"]), "table4.tex")
    T.write_tex(T.table5_tex(res["table5_summary"]), "table5.tex")
    T.write_tex(T.table6_tex(res["table6_sensitivity"]), "table6.tex")


def write_figures(res) -> None:
    from . import figures as F

    F.fig_density(res["nominal_density"])
    F.fig_families(res["fig3_families"])
    F.fig_mc(res["mc_base_summary"], res["single_samples"])


def summary(res) -> str:
    out = ["", "Key numbers (densities in ug/cm^2)", "-" * 60]
    t2 = res["table2_summary"]
    for r in t2.itertuples():
        out.append(f"{r.label:20s} n={r.n}  J {r.J_min:.1f}-{r.J_max:.1f}%  "
                   f"deficit {r.deficit_min:.1f}-{r.deficit_max:.1f}%  own dil {r.own_dilution_pct:.1f}%")
    out.append(f"Matched boundary lengths: {int(t2.n.sum())}")
    out.append("Monte Carlo (base): minimum P(deficit > 0) across lengths")
    for r in res["mc_base_summary"].itertuples():
        out.append(f"  {r.label:20s} {U.format_p(r.P_min_pct):>6s}%   95% envelope "
                   f"{r.envelope_lo:.1f} to {r.envelope_hi:.1f}")
    s = res["mc_single_stent"].iloc[0]
    out.append(f"Single stent XIENCE 3.25->3.50: median {s['median']:.1f}%, 95% interval "
               f"{s.p2_5:.1f} to {s.p97_5:.1f}")
    cmp_ = res["analytic_vs_mc"].groupby("scenario")[["abs_diff_P", "abs_diff_lo", "abs_diff_hi"]].max()
    for sc, r in cmp_.iterrows():
        out.append(f"Analytic vs MC ({sc}): max |dP| {r.abs_diff_P:.2f} pp, max |d lo| "
                   f"{r.abs_diff_lo:.2f}, max |d hi| {r.abs_diff_hi:.2f}")
    return "\n".join(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Regenerate all tables and figures.")
    ap.add_argument("--tables", action="store_true", help="write results/tables")
    ap.add_argument("--figures", action="store_true", help="write results/figures")
    args = ap.parse_args(argv)
    do_tables = args.tables or not (args.tables or args.figures)
    do_figures = args.figures or not (args.tables or args.figures)
    data.validate(data.load_matrix(), data.load_limits())
    res = compute()
    if do_tables:
        write_tables(res)
        print(f"Tables written to {TABLES_DIR}")
    if do_figures:
        write_figures(res)
        print(f"Figures written to {FIGURES_DIR}")
    print(summary(res))
    return 0


if __name__ == "__main__":
    sys.exit(main())
