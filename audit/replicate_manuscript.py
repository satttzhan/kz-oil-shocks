"""
Phase 1 replication audit: recompute every number reported in the manuscript
(revision 51; the manuscript text itself is not distributed with the code) and compare it with the text.

    python audit/replicate_manuscript.py

Writes audit/manuscript_check.csv (one row per reported number) and prints a
summary. A number "matches" when the recomputed value, rounded half-up to the
number of decimals shown in the manuscript, equals the manuscript value.
Significance stars are checked against Newey-West p-values.
"""

from __future__ import annotations

import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from statsmodels.stats.diagnostic import acorr_ljungbox  # noqa: E402

from data_prep import RAW_DIR, build_monthly_panel, load_cpi, load_daily  # noqa: E402
from step1_structural_break import (  # noqa: E402
    COVID_MONTHS, DEVALUATION_MONTHS, Spec, chow_tests, correlation_table, cumulative_effects,
    diagnostics, fit, unit_root_table,
)
from step2_passthrough import (  # noqa: E402
    FLOAT_EPISODE, YEAR_2022, PTSpec, cumulative, long_run,
)
from step2_passthrough import fit as fit_pt  # noqa: E402
from step3_asymmetry import SplitSpec, fit_split, summarize  # noqa: E402
from paper_tables import FIRST_FLOAT_YEAR, float_only  # noqa: E402

ROWS: list[dict] = []


def stars(p: float) -> str:
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


def rnd(x: float, dec: int) -> str:
    q = Decimal(1).scaleb(-dec)
    return str(Decimal(repr(float(x))).quantize(q, rounding=ROUND_HALF_UP))


def claim(where: str, what: str, reported: str, value: float, dec: int, p: float | None = None,
          reported_stars: str | None = None, note: str = "") -> None:
    rep = reported.replace("−", "-").strip()
    got = rnd(value, dec)
    ok = float(rep) == float(got)
    star_ok = None
    if reported_stars is not None and p is not None:
        star_ok = stars(p) == reported_stars
    ROWS.append({
        "location": where, "quantity": what, "manuscript": reported, "recomputed": got,
        "recomputed_full": f"{value:.6f}", "p_value": "" if p is None else f"{p:.4f}",
        "stars_manuscript": "" if reported_stars is None else reported_stars,
        "stars_recomputed": "" if p is None or reported_stars is None else stars(p),
        "match": ok and (star_ok is not False), "note": note,
    })


def cell(where, what, text, est, se, p):
    """text like '−0.105*** (0.015)' -> checks estimate, stars and SE."""
    t = text.replace("−", "-")
    num, rest = t.split("(") if "(" in t else (t, "")
    s = "".join(ch for ch in num if ch == "*")
    e = num.replace("*", "").strip()
    dec = len(e.split(".")[1]) if "." in e else 0
    claim(where, what + " estimate", e, est, dec, p, s)
    if rest:
        se_txt = rest.strip(") ")
        claim(where, what + " SE", se_txt, se, len(se_txt.split(".")[1]))


def main() -> None:
    panels = {h: build_monthly_panel(h, save=False) for h in ("last", "mean", "imf")}
    P = panels["last"]

    # ---------------- Section 2 (descriptive) ----------------
    wb = pd.read_csv(RAW_DIR / "worldbank_annual.csv").set_index("year")
    claim("2.1", "fuel share avg 2005-2024 (%)", "68", wb.loc[2005:2024, "fuel_exports_pct"].mean(), 0)
    claim("2.1", "fuel share 2013 (%)", "76", wb.loc[2013, "fuel_exports_pct"], 0)
    claim("2.1", "fuel share 2014 (%)", "76", wb.loc[2014, "fuel_exports_pct"], 0)
    claim("2.1", "fuel share 2024 (%)", "57", wb.loc[2024, "fuel_exports_pct"], 0)
    claim("2.1", "fuel share 2025 (%)", "55", wb.loc[2025, "fuel_exports_pct"], 0)
    for y, v in [(2011, "7.3"), (2015, "-5.4"), (2016, "-5.1"), (2020, "-6.5")]:
        claim("2.1", f"current account {y} (% GDP)", v, wb.loc[y, "current_account_pct_gdp"], 1)
    kzt = load_daily("kzt")
    def at(d):
        return kzt.asof(pd.Timestamp(d))
    claim("2.3", "USD/KZT rise Feb 2009 (%)", "23.8", 100 * (at("2009-02-28") / at("2009-01-31") - 1), 1)
    claim("2.3", "USD/KZT rise Feb 2014 (%)", "18.3", 100 * (at("2014-02-28") / at("2014-01-31") - 1), 1)
    claim("2.3", "tenge dollar-value loss Feb 2009 (%)", "19", 100 * (1 - at("2009-01-31") / at("2009-02-28")), 0)
    claim("2.3", "tenge dollar-value loss Feb 2014 (%)", "15", 100 * (1 - at("2014-01-31") / at("2014-02-28")), 0)
    claim("2.3", "official rate 20 Aug 2015", "188", float(kzt.loc["2015-08-20"]), 0,
          note="NBK official rate dated 20 Aug (set before the float announcement)")
    claim("2.3", "official rate 21 Aug 2015", "255", float(kzt.loc["2015-08-21"]), 0)
    claim("2.3", "official rate end-Jan 2016", "365", at("2016-01-31"), 0)
    claim("2.3", "official rate end-2025", "503", at("2025-12-31"), 0)
    claim("5.4", "tenge loss of dollar value Jul 2015-Jan 2016 ('about half', %)", "49",
          100 * (1 - at("2015-07-31") / at("2016-01-31")), 0, note="manuscript says 'about half'")
    cpi = load_cpi()
    claim("5.4", "CPI m/m Oct 2015 (%)", "5.2", 100 * (np.exp(cpi.loc["2015-10"] / 100) - 1), 1)
    rates = pd.read_csv(RAW_DIR / "policy_rate_decisions.csv", parse_dates=["date"]).set_index("date").rate_pct
    claim("6", "base rate before 2022 hikes (%)", "9.75", rates[:"2021-12-31"].iloc[-1], 2)
    claim("6", "base rate end-2022 (%)", "16.75", rates[:"2022-12-31"].iloc[-1], 2)

    # ---------------- Section 4 ----------------
    ur = unit_root_table(P)
    claim("4.2", "ADF p, ln USD/KZT", "0.43", ur.loc[("2005-2025", "ln_kzt"), "ADF p"], 2)
    claim("4.2", "KPSS p, ln USD/KZT", "0.01", ur.loc[("2005-2025", "ln_kzt"), "KPSS p"], 2)
    claim("4.2", "ADF p, ln Brent", "0.02", ur.loc[("2005-2025", "ln_brent"), "ADF p"], 2)
    claim("4.2", "KPSS p, ln Brent", "0.04", ur.loc[("2005-2025", "ln_brent"), "KPSS p"], 2)
    for s in ("dl_kzt", "dl_brent"):
        claim("4.2", f"ADF p < 0.001, {s}", "0.000", ur.loc[("2005-2025", s), "ADF p"], 3)
        claim("4.2", f"KPSS p >= 0.10, {s}", "0.10", ur.loc[("2005-2025", s), "KPSS p"], 2)
    ct = correlation_table(P)
    claim("4.2", "corr levels pre", "0.15", ct.iloc[0, 0], 2)
    claim("4.2", "corr levels post", "0.47", ct.iloc[1, 0], 2)
    claim("4.2", "corr changes pre", "-0.06", ct.iloc[0, 1], 2)
    claim("4.2", "corr changes post", "-0.50", ct.iloc[1, 1], 2)
    claim("4.4", "sd monthly Brent change post-float (%)", "15.5", P.loc["2015-09":, "dl_brent"].std(), 1)

    base = fit(P, Spec("b", 0))
    dg = diagnostics(base)
    claim("4.6", "resid variance post/pre ('about eight')", "8", dg["resid variance post/pre"], 0)
    claim("4.6", "Ljung-Box Q(12) p Model 1", "0.02", dg["Ljung-Box Q(12) p"], 2)

    # ---------------- Table 1 ----------------
    t1 = {
        1: Spec("", 0), 2: Spec("", 0, dummies=DEVALUATION_MONTHS + COVID_MONTHS[:1]),
        3: Spec("", 0, dummies=DEVALUATION_MONTHS + COVID_MONTHS), 4: Spec("", 0, rub_control=True),
        5: Spec("", 3), 6: Spec("", 3, rub_control=True),
    }
    rep1 = {
        1: ("−0.017* (0.009)", "−0.105*** (0.015)", "−0.089*** (0.018)", 252, "0.59"),
        2: ("−0.017* (0.009)", "−0.082*** (0.029)", "−0.066** (0.030)", 252, "0.60"),
        3: ("−0.017* (0.009)", "−0.079** (0.040)", "−0.062 (0.041)", 252, "0.60"),
        4: ("−0.011 (0.011)", "−0.088*** (0.017)", "−0.077*** (0.020)", 252, "0.62"),
        5: ("−0.037*** (0.014)", "−0.111*** (0.039)", "−0.074* (0.042)", 249, "0.60"),
        6: ("−0.026 (0.019)", "−0.084*** (0.031)", "−0.059 (0.036)", 249, "0.63"),
    }
    joint = {}
    for c, spec in t1.items():
        r = fit(P, spec)
        ce = cumulative_effects(r)
        for i, lab in enumerate(["pre", "post", "change"]):
            row = ce.iloc[i]
            cell("Table 1", f"col {c} {lab}", rep1[c][i], row.estimate, row.se_hac, row.p_value)
        claim("Table 1", f"col {c} N", str(rep1[c][3]), r.ols.nobs, 0)
        claim("Table 1", f"col {c} R2", rep1[c][4], r.ols.rsquared, 2)
        joint[c] = chow_tests(r).loc["Wald F (Newey-West HAC)", "p_value"]
    for c in (1, 4, 5, 6):
        claim("Table 1 notes", f"joint test rejects col {c} (p<0.05)", "1", float(joint[c] < 0.05), 0)
    claim("5.1 text", "col 3 post p", "0.050", cumulative_effects(fit(P, t1[3])).iloc[1].p_value, 3)
    r = fit(P, Spec("", 3, dummies=DEVALUATION_MONTHS + COVID_MONTHS[:1]))
    ce = cumulative_effects(r).iloc[1]
    claim("5.1 text", "K=3, Mar 2020 removed, post", "-0.076", ce.estimate, 3)
    claim("5.1 text", "K=3, Mar 2020 removed, post p", "0.28", ce.p_value, 2)
    claim("5.1 text", "Brent end-Mar 2020 ($)", "14.85", P.loc["2020-03", "lvl_brent"], 2)
    claim("5.1 text", "dl Brent Mar 2020 (log points)", "-124", P.loc["2020-03", "dl_brent"], 0)
    claim("5.1 text", "Brent price fall Mar 2020 (%)", "71", 100 * (1 - np.exp(P.loc["2020-03", "dl_brent"] / 100)), 0)
    claim("5.1 text", "dl USD/KZT Mar 2020 (log points)", "16", P.loc["2020-03", "dl_kzt"], 0)
    r = fit(P, Spec("", 0, ar_lag=True))
    claim("5.1 text", "post with lagged dep. var.", "-0.104", cumulative_effects(r).iloc[1].estimate, 3)
    claim("5.1 text", "LB(12) p with lagged dep. var.", "0.18",
          acorr_ljungbox(r.ols.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0], 2)
    r = fit(panels["imf"], Spec("", 0, agg="imf"))
    ce = cumulative_effects(r).iloc[1]
    claim("5.1 text", "IMF Brent post", "-0.102", ce.estimate, 3)
    claim("5.1 text", "IMF Brent post p", "0.04", ce.p_value, 2)
    r = fit(panels["imf"], Spec("", 0, agg="imf", dummies=DEVALUATION_MONTHS + COVID_MONTHS))
    ce = cumulative_effects(r).iloc[1]
    claim("5.1 text", "IMF Brent post, Mar-May 2020 removed", "-0.064", ce.estimate, 3)
    claim("5.1 text", "IMF Brent post p, Mar-May 2020 removed", "0.36", ce.p_value, 2)

    # ---------------- Table 2 ----------------
    rep2 = [
        ("Sep 2015 - Dec 2025", "2015-09", "2025-12", (), ("−0.105*** (0.015)", "−0.088*** (0.017)", "−0.102** (0.050)"), 124),
        ("Sep 2015 - Aug 2016", "2015-09", "2016-08", (), ("−0.364*** (0.068)", "−0.281*** (0.079)", "−0.380*** (0.079)"), 12),
        ("Sep 2016 - Dec 2019", "2016-09", "2019-12", (), ("−0.039* (0.023)", "0.003 (0.017)", "−0.043 (0.028)"), 40),
        ("Jan 2020 - Dec 2025", "2020-01", "2025-12", (), ("−0.094*** (0.021)", "−0.086*** (0.022)", "−0.068 (0.069)"), 72),
        ("Jan 2020 - Dec 2025 excl", "2020-01", "2025-12", tuple(COVID_MONTHS), ("−0.008 (0.032)", "−0.005 (0.031)", "0.040 (0.081)"), 72),
        ("Jan 2021 - Dec 2025", "2021-01", "2025-12", (), ("0.019 (0.041)", "0.018 (0.038)", "0.098 (0.095)"), 60),
        ("Jan 2023 - Dec 2025", "2023-01", "2025-12", (), ("0.108* (0.056)", "0.082 (0.061)", "0.088** (0.043)"), 36),
    ]
    for lab, a, b, d, cells, n in rep2:
        for j, (agg, rub) in enumerate([("last", False), ("last", True), ("imf", False)]):
            e, s, p, nobs = float_only(panels[agg], a, b, d, rub)
            cell("Table 2", f"{lab} [{['spot','spot+RUB','IMF'][j]}]", cells[j], e, s, p)
        claim("Table 2", f"{lab} months", str(n), nobs, 0)

    # ---------------- Table 3 ----------------
    rep3 = [
        (SplitSpec("A1"), "−0.078*** (0.027)", "−0.118*** (0.012)", "0.11", 52),
        (SplitSpec("A2", dummies=COVID_MONTHS), "−0.084* (0.049)", "−0.072 (0.067)", "0.89", 51),
        (SplitSpec("A3", rub_control=True), "−0.065** (0.027)", "−0.100*** (0.014)", "0.17", 52),
        (SplitSpec("A4", lags=3), "0.028 (0.054)", "−0.052 (0.036)", "0.04", 50),
        (SplitSpec("A5", lags=3, dummies=COVID_MONTHS), "0.032 (0.059)", "−0.054 (0.079)", "0.40", 49),
        (SplitSpec("B1", kind="size"), "−0.025 (0.088)", "−0.113*** (0.010)", "0.31", 30),
        (SplitSpec("B2", kind="size", dummies=COVID_MONTHS), "−0.025 (0.088)", "−0.098*** (0.033)", "0.37", 27),
        (SplitSpec("B3", kind="size", dummies=FIRST_FLOAT_YEAR + COVID_MONTHS), "0.070 (0.057)", "−0.051** (0.021)", "0.06", 23),
        (SplitSpec("B4", kind="size", rub_control=True), "−0.029 (0.083)", "−0.095*** (0.013)", "0.42", 30),
        (SplitSpec("B5", kind="size", threshold=7.5), "0.000 (0.086)", "−0.110*** (0.014)", "0.20", 48),
        (SplitSpec("B6", kind="size", threshold=15.0), "−0.030 (0.050)", "−0.119*** (0.009)", "0.06", 16),
        (SplitSpec("B7", kind="size", agg="imf"), "−0.008 (0.041)", "−0.141*** (0.053)", "0.009", 19),
        (SplitSpec("B8", kind="size", agg="imf", dummies=COVID_MONTHS), "−0.008 (0.042)", "−0.107 (0.099)", "0.24", 16),
    ]
    for spec, ca, cb, peq, m in rep3:
        res, parts, idx = fit_split(panels, spec)
        t = summarize(res, parts, idx, spec)
        cell("Table 3", f"{spec.label} A", ca, t["coef A"], t["se A"], t["p A"])
        cell("Table 3", f"{spec.label} B", cb, t["coef B"], t["se B"], t["p B"])
        claim("Table 3", f"{spec.label} equal p", peq, t["equal p"], len(peq.split(".")[1]))
        claim("Table 3", f"{spec.label} months B", str(m), t["months with B != 0"], 0)
        if spec.label == "B3":
            claim("5.3 text", "large moves excl. first year & spring 2020, p", "0.015", t["p B"], 3)

    # ---------------- Table 4 and A1 ----------------
    cpi = load_cpi()
    r = fit_pt(panels, cpi, PTSpec("baseline"))
    rep4 = {0: ("0.016 (0.022)", "0.035* (0.021)", "0.51"), 1: ("0.016 (0.021)", "0.094*** (0.024)", "0.03"),
            3: ("0.028 (0.024)", "0.154*** (0.032)", "0.004"), 6: ("0.022 (0.029)", "0.122*** (0.034)", "0.04"),
            12: ("0.004 (0.050)", "0.120*** (0.034)", "0.06")}
    for h, (cm, cf, pe) in rep4.items():
        cell("Table 4", f"h={h} managed", cm, *cumulative(r, "managed", h))
        cell("Table 4", f"h={h} float", cf, *cumulative(r, "float", h))
        claim("Table 4", f"h={h} equal p", pe, cumulative(r, "float", h, minus="managed")[2], len(pe.split(".")[1]))
    claim("Table 4", "N", "216", r.nobs, 0)
    claim("4.6", "LB(12) p Model 3 (< 0.001)", "0.000",
          acorr_ljungbox(r.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0], 3)
    names = list(r.params.index)
    Rm = np.vstack([np.eye(len(names))[names.index(n)] for n in names if n.startswith("m_")])
    claim("4.5", "month dummies joint p", "0.007", float(r.wald_test(Rm, use_f=True, scalar=True).pvalue), 3)
    a = fit_pt(panels, cpi, PTSpec("adl", inflation_lag=True))
    for prefix, txt in (("managed", "0.019 (0.063)"), ("float", "0.123** (0.059)")):
        lr, se = long_run(a, prefix)
        from scipy.stats import norm
        cell("Table 4", f"long run {prefix}", txt, lr, se, 2 * (1 - norm.cdf(abs(lr / se))))
    claim("Table A1 notes", "long-run float SE", "0.060", long_run(a, "float")[1], 3,
          note="Table 4 reports the same SE as 0.059")
    claim("Table 4 notes", "rho on lagged inflation", "0.51", a.params["cpi_L1"], 2)
    claim("5.4 text", "LB(12) p with lagged inflation", "0.40",
          acorr_ljungbox(a.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0], 2)

    repA1 = [
        (PTSpec("Baseline"), "0.154***", "0.120***", "0.004", "0.06"),
        (PTSpec("EOM", agg="last"), "0.137***", "0.105***", "0.024", "0.19"),
        (PTSpec("Brent", oil_control=True), "0.174***", "0.133***", "0.008", "0.03"),
        (PTSpec("RUB", rub_control=True), "0.163***", "0.120***", "0.060", "0.29"),
        (PTSpec("2022", dummies=YEAR_2022), "0.132***", "0.114***", "0.008", "0.07"),
        (PTSpec("Aug15 managed", float_start="2015-09"), "0.146***", "0.125***", "0.021", "0.18"),
        (PTSpec("Aug15-Jul16 removed", dummies=FLOAT_EPISODE), "0.139", "0.174", "0.004", "0.21"),
        (PTSpec("lagged infl", inflation_lag=True), "0.087***", "0.060**", "0.009", "0.25"),
    ]
    for spec, f3, f12, m12, pe in repA1:
        rr = fit_pt(panels, cpi, spec)
        cell("Table A1", f"{spec.label} float 3m", f3, *cumulative(rr, "float", 3))
        cell("Table A1", f"{spec.label} float 12m", f12, *cumulative(rr, "float", 12))
        cell("Table A1", f"{spec.label} managed 12m", m12, *cumulative(rr, "managed", 12))
        claim("Table A1", f"{spec.label} equal 12m p", pe, cumulative(rr, "float", 12, minus="managed")[2], 2)
        if spec.label == "Aug15-Jul16 removed":
            claim("5.4 text", "float 3m p, Aug15-Jul16 removed", "0.10", cumulative(rr, "float", 3)[2], 2)
            claim("5.4 text", "float 12m p, Aug15-Jul16 removed", "0.16", cumulative(rr, "float", 12)[2], 2)

    # ---------------- Section 6 arithmetic ----------------
    dl = 100 * np.log(0.7)
    claim("6", "30% fall in log points", "-36", dl, 0)
    dep = dl * -0.105
    claim("6", "implied depreciation (%)", "3.7", dep, 1)
    claim("6", "implied extra inflation (pp)", "0.45", dep * 0.12, 2)

    out = pd.DataFrame(ROWS)
    out.to_csv(ROOT / "audit" / "manuscript_check.csv", index=False)
    bad = out[~out["match"]]
    print(f"Checked {len(out)} reported numbers; {len(bad)} mismatches.\n")
    pd.set_option("display.width", 220)
    pd.set_option("display.max_colwidth", 60)
    if len(bad):
        print(bad[["location", "quantity", "manuscript", "recomputed", "recomputed_full", "p_value",
                   "stars_manuscript", "stars_recomputed", "note"]].to_string(index=False))


if __name__ == "__main__":
    main()
