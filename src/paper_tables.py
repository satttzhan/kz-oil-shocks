"""
Print every table and in-text estimate used in the paper, in the paper's order.

    python src/paper_tables.py            # prints to screen and writes results/paper_tables.txt

Stars: *** p < 0.01, ** p < 0.05, * p < 0.1. Standard errors (Newey-West) in parentheses.
"""

from __future__ import annotations

import io
from contextlib import redirect_stdout

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.diagnostic import acorr_ljungbox

from data_prep import build_monthly_panel, load_cpi
from step1_structural_break import (
    COVID_MONTHS, DEVALUATION_MONTHS, RESULTS_DIR, Spec, chow_tests, cumulative_effects, fit,
    month_dummies, newey_west_lags,
)
from step2_passthrough import FLOAT_EPISODE, YEAR_2022, PTSpec, cumulative, long_run
from step2_passthrough import fit as fit_pt
from step3_asymmetry import SplitSpec, fit_split, summarize

FIRST_FLOAT_YEAR = [str(p) for p in pd.period_range("2015-09", "2016-08", freq="M")]


def stars(p: float) -> str:
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


def fmt(est: float, se: float, p: float) -> str:
    return f"{est:.3f}{stars(p)} ({se:.3f}) [p={p:.3f}]"


def table1(panels) -> None:
    print("TABLE 1. Oil elasticity of USD/KZT before and after the float")
    cols = [
        ("(1) K=0", Spec("", 0)),
        ("(2) K=0, Mar 2020 dummy", Spec("", 0, dummies=DEVALUATION_MONTHS + COVID_MONTHS[:1])),
        ("(3) K=0, Mar-May 2020 dummies", Spec("", 0, dummies=DEVALUATION_MONTHS + COVID_MONTHS)),
        ("(4) K=0, + USD/RUB", Spec("", 0, rub_control=True)),
        ("(5) K=3", Spec("", 3)),
        ("(6) K=3, + USD/RUB", Spec("", 3, rub_control=True)),
    ]
    for label, spec in cols:
        r = fit(panels["last"], spec)
        ce = cumulative_effects(r)
        joint = chow_tests(r).loc["Wald F (Newey-West HAC)", "p_value"]
        print(f"  {label}")
        for name, row in ce.iterrows():
            print(f"    {name:22s} {fmt(row.estimate, row.se_hac, row.p_value)}")
        print(f"    joint test incl. intercept p={joint:.4f}   n={int(r.ols.nobs)}  R2={r.ols.rsquared:.2f}")
    print()


def in_text_model1(panels) -> None:
    print("IN-TEXT, Model 1 checks")
    for label, spec, agg in [
        ("K=0 + lagged USD/KZT change", Spec("", 0, ar_lag=True), "last"),
        ("K=0, IMF monthly Brent", Spec("", 0, agg="imf"), "imf"),
        ("K=0, IMF monthly Brent, Mar-May 2020", Spec("", 0, agg="imf", dummies=DEVALUATION_MONTHS + COVID_MONTHS), "imf"),
    ]:
        r = fit(panels[agg], spec)
        post = cumulative_effects(r).iloc[1]
        lb = acorr_ljungbox(r.ols.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0]
        print(f"  {label:40s} post {fmt(post.estimate, post.se_hac, post.p_value)}  LB(12) p={lb:.3f}")
    r = fit(panels["last"], Spec("", 0))
    lb = acorr_ljungbox(r.ols.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0]
    print(f"  {'K=0 baseline residuals':40s} LB(12) p={lb:.3f}")
    print()


def float_only(panel, a, b, dummies=(), rub=False):
    d = panel.loc[a:b, ["dl_kzt", "dl_brent", "dl_rub"]].dropna()
    X = d[["dl_brent"] + (["dl_rub"] if rub else [])]
    if dummies:
        X = X.join(month_dummies(d.index, list(dummies)))
        X = X.loc[:, (X != 0).any()]
    r = sm.OLS(d["dl_kzt"], sm.add_constant(X)).fit(cov_type="HAC", cov_kwds={"maxlags": newey_west_lags(len(d))})
    return r.params["dl_brent"], r.bse["dl_brent"], r.pvalues["dl_brent"], int(r.nobs)


def table2(panels) -> None:
    print("TABLE 2. Oil elasticity of USD/KZT within the float, by sub-period (K=0)")
    windows = [
        ("Sep 2015 - Dec 2025", "2015-09", "2025-12", ()),
        ("Sep 2015 - Aug 2016 (first year of float)", "2015-09", "2016-08", ()),
        ("Sep 2016 - Dec 2019", "2016-09", "2019-12", ()),
        ("Jan 2020 - Dec 2025", "2020-01", "2025-12", ()),
        ("Jan 2020 - Dec 2025, Mar-May 2020 dummies", "2020-01", "2025-12", tuple(COVID_MONTHS)),
        ("Jan 2021 - Dec 2025", "2021-01", "2025-12", ()),
        ("Jan 2023 - Dec 2025", "2023-01", "2025-12", ()),
    ]
    for label, a, b, d in windows:
        out = []
        for agg, rub in [("last", False), ("last", True), ("imf", False)]:
            e, s, p, n = float_only(panels[agg], a, b, d, rub)
            out.append(f"{e:+.3f}{stars(p)} ({s:.3f})")
        print(f"  {label:44s} spot: {out[0]:18s} +RUB: {out[1]:18s} IMF: {out[2]:18s} n={n}")
    print()


def table3(panels) -> None:
    print("TABLE 3. Sign and size splits, float period")
    specs = [
        SplitSpec("sign K=0"), SplitSpec("sign K=0, Mar-May 2020", dummies=COVID_MONTHS),
        SplitSpec("sign K=0, + RUB", rub_control=True), SplitSpec("sign K=3", lags=3),
        SplitSpec("sign K=3, Mar-May 2020", lags=3, dummies=COVID_MONTHS),
        SplitSpec("size 10%", kind="size"), SplitSpec("size 10%, Mar-May 2020", kind="size", dummies=COVID_MONTHS),
        SplitSpec("size 10%, first float year + Mar-May 2020", kind="size", dummies=FIRST_FLOAT_YEAR + COVID_MONTHS),
        SplitSpec("size 10%, + RUB", kind="size", rub_control=True),
        SplitSpec("size 7.5%", kind="size", threshold=7.5), SplitSpec("size 15%", kind="size", threshold=15.0),
        SplitSpec("size 10%, IMF", kind="size", agg="imf"),
        SplitSpec("size 10%, IMF, Mar-May 2020", kind="size", agg="imf", dummies=COVID_MONTHS),
    ]
    for s in specs:
        res, parts, idx = fit_split(panels, s)
        t = summarize(res, parts, idx, s)
        print(f"  {s.label:44s} {t['A']:5s} {fmt(t['coef A'], t['se A'], t['p A'])}   {t['B']:5s} "
              f"{fmt(t['coef B'], t['se B'], t['p B'])}   equal p={t['equal p']:.3f}  months B={t['months with B != 0']}")
    sd = panels["last"].loc["2015-09":, "dl_brent"].std()
    print(f"  sd of monthly Brent changes, float period: {sd:.1f}%\n")


def table4(panels, cpi) -> None:
    print("TABLE 4. Cumulative pass-through to CPI")
    r = fit_pt(panels, cpi, PTSpec("baseline"))
    for h in (0, 1, 3, 6, 12):
        m = cumulative(r, "managed", h)
        f = cumulative(r, "float", h)
        d = cumulative(r, "float", h, minus="managed")
        print(f"  h={h:2d} managed {fmt(*m)}  float {fmt(*f)}  equal p={d[2]:.3f}")
    lb = acorr_ljungbox(r.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0]
    print(f"  residual Ljung-Box Q(12) p={lb:.5f}")
    a = fit_pt(panels, cpi, PTSpec("adl", inflation_lag=True))
    for prefix in ("managed", "float"):
        lr, se = long_run(a, prefix)
        sr = cumulative(a, prefix, 12)
        print(f"  ADL {prefix:8s} short-run 12m {fmt(*sr)}  long-run {lr:.3f} ({se:.3f})")
    lb = acorr_ljungbox(a.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0]
    print(f"  ADL rho={a.params['cpi_L1']:.3f}  residual Ljung-Box Q(12) p={lb:.4f}\n")

    print("TABLE A1. Pass-through robustness")
    specs = [PTSpec("Baseline"), PTSpec("End-of-month rate", agg="last"), PTSpec("+ Brent lags 0-3", oil_control=True),
             PTSpec("+ USD/RUB lags 0-3", rub_control=True), PTSpec("2022 removed", dummies=YEAR_2022),
             PTSpec("Aug 2015 assigned to managed", float_start="2015-09"),
             PTSpec("Aug 2015 - Jul 2016 removed", dummies=FLOAT_EPISODE),
             PTSpec("Lagged inflation (short-run sums)", inflation_lag=True)]
    for s in specs:
        r = fit_pt(panels, cpi, s)
        f3, f12, m12 = cumulative(r, "float", 3), cumulative(r, "float", 12), cumulative(r, "managed", 12)
        d12 = cumulative(r, "float", 12, minus="managed")
        print(f"  {s.label:36s} float3 {f3[0]:.3f}{stars(f3[2])}  float12 {f12[0]:.3f}{stars(f12[2])} "
              f"(p={f12[2]:.3f})  managed12 {m12[0]:.3f}{stars(m12[2])}  equal12 p={d12[2]:.3f}")
    print()


def main() -> None:
    panels = {h: build_monthly_panel(h, save=False) for h in ("last", "mean", "imf")}
    cpi = load_cpi()
    buf = io.StringIO()
    with redirect_stdout(buf):
        table1(panels)
        in_text_model1(panels)
        table2(panels)
        table3(panels)
        table4(panels, cpi)
    text = buf.getvalue()
    print(text)
    RESULTS_DIR.mkdir(exist_ok=True)
    (RESULTS_DIR / "paper_tables.txt").write_text(text)


if __name__ == "__main__":
    main()
