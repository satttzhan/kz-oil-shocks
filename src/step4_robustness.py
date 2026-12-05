"""
Step 4. Robustness audit of Models 1-3 (Phases 2-5 of the robustness review).

    python src/step4_robustness.py            # all phases, ~2-4 minutes
    python src/step4_robustness.py --phase 2  # one phase

Outputs: results/robustness/*.csv and figures/robustness/*.png.

Conventions
- All regressions use 100*monthly log changes, as in steps 1-3.
- Standard errors: Newey-West (Bartlett) computed on calendar time (econ_utils.hac_ols),
  bandwidth floor(4(T/100)^(2/9)) unless stated. With no missing months this equals the
  statsmodels HAC used in steps 1-3.
- "Dummy" = single-month indicator (removes the month's own residual, keeps the calendar).
- "Exclusion" = row deletion. With lagged regressors, a month's oil change also appears in
  later rows; "full removal" dummies every row in which the month's value appears.
- Global controls (dl_usd = Fed broad dollar index, dl_vix = log change of VIX) are allowed
  to have different coefficients before and after the float in Model 1.
"""

from __future__ import annotations

import argparse
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.stats.outliers_influence import OLSInfluence
import statsmodels.api as sm

from data_prep import build_monthly_panel, load_cpi
from econ_utils import Fit, block_bootstrap, hac_ols, nw_rule, sup_wald_critical_values
from global_data import add_global
from step1_structural_break import (
    COVID_MONTHS, DEVALUATION_MONTHS, FIGURES_DIR, GRID, INK, MUTED, POST_START, RESULTS_DIR, SERIES,
    lag_block, month_dummies,
)

OUT = RESULTS_DIR / "robustness"
FIG = FIGURES_DIR / "robustness"
FLOAT_END = "2025-12"
FIRST_YEAR = [str(p) for p in pd.period_range("2015-09", "2016-08", freq="M")]
MAR_MAY_2020 = list(COVID_MONTHS)
FEB_MAR_2022 = ["2022-02", "2022-03"]
YEAR_2022 = [str(p) for p in pd.period_range("2022-01", "2022-12", freq="M")]
SECOND = "#f47230"  # categorical slot 2 (second series only)

CONTROL_SETS = {
    "none": [],
    "USD": ["dl_usd"],
    "VIX": ["dl_vix"],
    "USD+VIX": ["dl_usd", "dl_vix"],
    "RUB": ["dl_rub"],
    "USD+RUB": ["dl_usd", "dl_rub"],
    "VIX+RUB": ["dl_vix", "dl_rub"],
    "USD+VIX+RUB": ["dl_usd", "dl_vix", "dl_rub"],
}


def stars(p: float) -> str:
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


def load_panels() -> dict[str, pd.DataFrame]:
    return {
        "last": add_global(build_monthly_panel("last", save=False), "eop"),
        "mean": add_global(build_monthly_panel("mean", save=False), "avg"),
        "imf": add_global(build_monthly_panel("imf", save=False), "avg"),
    }


def _dummies(index: pd.PeriodIndex, months) -> pd.DataFrame:
    d = month_dummies(index, list(months))
    return d.loc[:, (d != 0).any(axis=0)]


def _finish(y: pd.Series, X: pd.DataFrame, dummies) -> tuple[pd.Series, pd.DataFrame]:
    data = pd.concat([y.rename("__y"), X], axis=1).dropna()
    if dummies:
        data = data.join(_dummies(data.index, dummies))
    y = data.pop("__y")
    return y, sm.add_constant(data, has_constant="add")


# ---------------------------------------------------------------- designs

def m1_design(panel, K=0, controls=(), dummies=tuple(DEVALUATION_MONTHS), ctrl_lag=False, ar=False,
              start="2005-01", end=FLOAT_END):
    p = panel.loc[start:end] if start else panel.loc[:end]
    post = pd.Series((p.index >= POST_START).astype(float), index=p.index)
    full = panel.loc[:end]
    oil = lag_block(full["dl_brent"], K, "oil").loc[p.index]
    X = oil.copy()
    X["post"] = post
    for k in range(K + 1):
        X[f"post_x_oil_L{k}"] = post * oil[f"oil_L{k}"]
    for c in controls:
        cols = {f"{c}_L0": full[c].loc[p.index]}
        if ctrl_lag:
            cols[f"{c}_L1"] = full[c].shift(1).loc[p.index]
        for name, s in cols.items():
            X[name] = s
            X[f"post_x_{name}"] = post * s
    if ar:
        dummied = full.index.isin([pd.Period(m, "M") for m in dummies])
        X["kzt_L1"] = full["dl_kzt"].where(~dummied, 0.0).shift(1).loc[p.index]
    return _finish(p["dl_kzt"], X, dummies)


def float_design(panel, start="2015-09", end=FLOAT_END, controls=(), dummies=(), ctrl_lag=False, K=0):
    p = panel.loc[start:end]
    X = lag_block(p["dl_brent"], K, "oil")
    for c in controls:
        X[f"{c}_L0"] = p[c]
        if ctrl_lag:
            X[f"{c}_L1"] = panel[c].shift(1).loc[p.index]
    return _finish(p["dl_kzt"], X, [m for m in dummies if pd.Period(m, "M") in p.index])


def m2_design(panel, kind="size", threshold=10.0, controls=(), dummies=(), K=0, start="2015-09"):
    p = panel.loc[start:FLOAT_END]
    x = p["dl_brent"]
    if kind == "sign":
        parts = {"A": x.clip(lower=0), "B": x.clip(upper=0)}  # A = rises, B = falls
    else:
        big = x.abs() > threshold
        parts = {"A": x.where(~big, 0.0), "B": x.where(big, 0.0)}  # A = small, B = large
    X = pd.concat([lag_block(s, K, n) for n, s in parts.items()], axis=1)
    for c in controls:
        X[f"{c}_L0"] = p[c]
    y, X = _finish(p["dl_kzt"], X, [m for m in dummies if pd.Period(m, "M") in p.index])
    nb = int(((parts["B"] != 0) & ~p.index.isin([pd.Period(m, "M") for m in dummies])).sum())
    return y, X, nb


def m3_design(panel, cpi, L=12, float_start="2015-08", inflation_lag=False, dummies=(), controls=(),
              start="2008-01", end=FLOAT_END):
    de = panel["dl_kzt"]
    is_float = pd.Series(panel.index >= pd.Period(float_start, "M"), index=panel.index)
    X = pd.concat([lag_block(de.where(~is_float, 0.0), L, "managed"), lag_block(de.where(is_float, 0.0), L, "float")], axis=1)
    for c in controls:
        X = X.join(lag_block(panel[c], 3, c))
    if inflation_lag:
        X["cpi_L1"] = cpi.shift(1)
    X["float_regime"] = is_float.astype(float)
    data = pd.concat([cpi.rename("__y"), X], axis=1).loc[start:end].dropna()
    months = pd.get_dummies(data.index.month, prefix="m", drop_first=True, dtype=float)
    months.index = data.index
    data = data.join(months)
    if dummies:
        data = data.join(_dummies(data.index, dummies))
    y = data.pop("__y")
    return y, sm.add_constant(data, has_constant="add")


def sums(prefix, upto):
    return {f"{prefix}_L{k}": 1.0 for k in range(upto + 1)}


def m1_effects(f: Fit, K: int) -> dict:
    pre = f.lincom(sums("oil", K))
    chg = f.lincom(sums("post_x_oil", K))
    post = f.lincom({**sums("oil", K), **sums("post_x_oil", K)})
    return {"pre": pre[0], "pre_se": pre[1], "pre_p": pre[2], "post": post[0], "post_se": post[1], "post_p": post[2],
            "change": chg[0], "change_se": chg[1], "change_p": chg[2], "n": f.nobs, "r2": f.rsquared}


def save(df: pd.DataFrame, name: str) -> pd.DataFrame:
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"{name}.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", None, "display.float_format", "{:.4f}".format):
        print(f"\n=== {name} ===\n{df.to_string(index=False)}")
    return df


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


# ---------------------------------------------------------------- Phase 2

def phase2(P):
    p = P["last"]
    rows = []
    for name, ctrls in CONTROL_SETS.items():
        for lagged in (False, True):
            if lagged and not ctrls:
                continue
            # common sample Feb 2005 - Dec 2025: the lagged rouble change is first available in Feb 2005
            y, X = m1_design(p, 0, ctrls, ctrl_lag=lagged, start="2005-02")
            f = hac_ols(y, X)
            r = {"model": "Model 1, K=0", "controls": name, "control lags": "0,1" if lagged else "0", **m1_effects(f, 0)}
            for c in ctrls:
                r[f"post coef {c}"] = f.lincom({f"{c}_L0": 1, f"post_x_{c}_L0": 1})[0]
                r[f"post p {c}"] = f.lincom({f"{c}_L0": 1, f"post_x_{c}_L0": 1})[2]
            r["sample"] = f"{y.index.min()}..{y.index.max()}"
            rows.append(r)
    alt = {"DXY (monthly avg panel)": ["dl_dxy"], "DXY+VIX (monthly avg panel)": ["dl_dxy", "dl_vix"],
                        "USD+VIX (monthly avg panel)": ["dl_usd", "dl_vix"], "none (monthly avg panel)": []}
    if "dl_dxy" not in P["mean"]:  # ICE DXY is optional (not redistributable); see data/SOURCES.md
        alt = {k: v for k, v in alt.items() if "dl_dxy" not in v}
    for name, ctrls in {**{f"{k} [IMF Brent]": v for k, v in {"none": [], "USD": ["dl_usd"], "USD+VIX": ["dl_usd", "dl_vix"],
                                                             "USD+VIX+RUB": ["dl_usd", "dl_vix", "dl_rub"]}.items()}}.items():
        y, X = m1_design(P["imf"], 0, ctrls, start="2005-02")
        f = hac_ols(y, X)
        rows.append({"model": "Model 1, K=0", "controls": name, "control lags": "0", **m1_effects(f, 0),
                     "sample": f"{y.index.min()}..{y.index.max()}"})
    for name, ctrls in alt.items():
        y, X = m1_design(P["mean"], 0, ctrls, start="2005-02")
        f = hac_ols(y, X)
        rows.append({"model": "Model 1, K=0", "controls": name, "control lags": "0", **m1_effects(f, 0),
                     "sample": f"{y.index.min()}..{y.index.max()}"})
    t = pd.DataFrame(rows)
    assert t.loc[t["controls"].isin(CONTROL_SETS), "n"].nunique() == 1, "control specs must share a sample"
    save(t, "p2_model1_global_controls")

    rows = []
    windows = {"Sep 2015-Dec 2025": ("2015-09", FLOAT_END, ()), "Sep 2015-Dec 2025, Mar-May 2020 dummies": ("2015-09", FLOAT_END, MAR_MAY_2020),
               "Sep 2016-Dec 2019": ("2016-09", "2019-12", ()), "Jan 2021-Dec 2025": ("2021-01", FLOAT_END, ())}
    for wname, (a, b, d) in windows.items():
        for name, ctrls in CONTROL_SETS.items():
            y, X = float_design(p, a, b, ctrls, d)
            f = hac_ols(y, X)
            e = f.lincom({"oil_L0": 1})
            rows.append({"window": wname, "controls": name, "oil": e[0], "se": e[1], "p": e[2], "n": f.nobs, "r2": f.rsquared})
    save(pd.DataFrame(rows), "p2_float_global_controls")

    # figure: post-float elasticity across control sets (Model 1, K=0)
    sel = t[(t["control lags"] == "0") & t["controls"].isin(CONTROL_SETS)].iloc[::-1]
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    ys = np.arange(len(sel))
    ax.errorbar(sel["post"], ys, xerr=1.96 * sel["post_se"], fmt="o", color=SERIES, ecolor=SERIES, elinewidth=2, capsize=0, markersize=6)
    for yv, (_, r) in zip(ys, sel.iterrows()):
        ax.annotate(f"{r['post']:.3f}", (r["post"], yv), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=7, color=INK)
    ax.set_yticks(ys, sel["controls"], fontsize=8, color=INK)
    ax.axvline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("Post-float oil elasticity of USD/KZT (95% Newey-West interval)", fontsize=8, color=INK)
    ax.set_title("Model 1 (K = 0), identical sample Feb 2005-Dec 2025, by global controls", fontsize=9, color=INK, loc="left")
    _style(ax)
    fig.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "p2_controls.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- Phase 3

KEY_SPECS = {
    "M1 K=0 post": ("m1", dict(K=0), {**sums("oil", 0), **sums("post_x_oil", 0)}),
    "M1 K=0 change": ("m1", dict(K=0), sums("post_x_oil", 0)),
    "M1 K=0 post, Mar-May 2020 dummies": ("m1", dict(K=0, dummies=tuple(DEVALUATION_MONTHS + MAR_MAY_2020)), {**sums("oil", 0), **sums("post_x_oil", 0)}),
    "M1 K=0 post, USD+VIX": ("m1", dict(K=0, controls=("dl_usd", "dl_vix")), {**sums("oil", 0), **sums("post_x_oil", 0)}),
    "Float Sep16-Dec19": ("float", dict(start="2016-09", end="2019-12"), {"oil_L0": 1}),
    "Float Jan21-Dec25": ("float", dict(start="2021-01"), {"oil_L0": 1}),
    "Float Sep15-Aug16 (n=12)": ("float", dict(start="2015-09", end="2016-08"), {"oil_L0": 1}),
}


def _key_design(P, kind, kw):
    return m1_design(P["last"], **kw) if kind == "m1" else float_design(P["last"], **kw)


def phase3(P, cpi):
    p = P["last"]
    rows = []
    for name, (kind, kw, w) in KEY_SPECS.items():
        y, X = _key_design(P, kind, kw)
        for L in (None, 0, 1, 3, 6, 12):
            for use_t, ss in ((False, False), (True, True)):
                f = hac_ols(y, X, maxlags=L, use_t=use_t, small_sample=ss)
                e = f.lincom(w)
                rows.append({"estimate": name, "HAC lags": f"auto ({nw_rule(len(y))})" if L is None else L,
                             "inference": "t(n-k), n/(n-k) correction" if use_t else "normal, no correction",
                             "coef": e[0], "se": e[1], "p": e[2], "n": f.nobs})
    # Model 2 and 3 headline estimates
    y, X, _ = m2_design(p, "size", 10, dummies=FIRST_YEAR + MAR_MAY_2020)
    y3, X3 = m3_design(P["mean"], cpi)
    for L in (None, 0, 1, 3, 6, 12):
        for use_t in (False, True):
            f = hac_ols(y, X, maxlags=L, use_t=use_t, small_sample=use_t)
            e = f.lincom({"B_L0": 1})
            d = f.lincom({"B_L0": 1, "A_L0": -1})
            lab = f"auto ({nw_rule(len(y))})" if L is None else L
            inf = "t(n-k), n/(n-k) correction" if use_t else "normal, no correction"
            rows.append({"estimate": "M2 large moves, first year + Mar-May 2020 dummies", "HAC lags": lab, "inference": inf, "coef": e[0], "se": e[1], "p": e[2], "n": f.nobs})
            rows.append({"estimate": "M2 large minus small, same", "HAC lags": lab, "inference": inf, "coef": d[0], "se": d[1], "p": d[2], "n": f.nobs})
            g = hac_ols(y3, X3, maxlags=L, use_t=use_t, small_sample=use_t)
            e = g.lincom(sums("float", 12))
            d = g.lincom({**sums("float", 12), **{k: -1.0 for k in sums("managed", 12)}})
            lab3 = f"auto ({nw_rule(len(y3))})" if L is None else L
            rows.append({"estimate": "M3 float pass-through, 12 months", "HAC lags": lab3, "inference": inf, "coef": e[0], "se": e[1], "p": e[2], "n": g.nobs})
            rows.append({"estimate": "M3 float minus managed, 12 months", "HAC lags": lab3, "inference": inf, "coef": d[0], "se": d[1], "p": d[2], "n": g.nobs})
    save(pd.DataFrame(rows), "p3_hac_bandwidth")

    # block bootstrap (rows with single-month dummies are dropped: identical OLS coefficients)
    rows = []
    boot = {
        "Float Sep15-Dec25": ("2015-09", FLOAT_END, []),
        "Float Sep15-Dec25 excl Mar-May 2020": ("2015-09", FLOAT_END, MAR_MAY_2020),
        "Float Sep16-Dec19": ("2016-09", "2019-12", []),
        "Float Jan21-Dec25": ("2021-01", FLOAT_END, []),
    }
    for name, (a, b, excl) in boot.items():
        d = p.loc[a:b]
        d = d[~d.index.isin([pd.Period(m, "M") for m in excl])]
        X = sm.add_constant(d[["dl_brent"]])
        for block in (3, 6, 12):
            r = block_bootstrap(d["dl_kzt"], X, {"dl_brent": 1.0}, block=block)
            rows.append({"estimate": name, **r, "n": len(d)})
    save(pd.DataFrame(rows), "p3_block_bootstrap")

    # influence: float-only K=0 without any dummies, and Model 1 K=0 without devaluation dummies
    rows = []
    for name, (y, X) in {"float K=0, no dummies": float_design(p),
                         "Model 1 K=0, no dummies": m1_design(p, 0, dummies=())}.items():
        ols = sm.OLS(y, X).fit()
        inf = OLSInfluence(ols)
        col = "oil_L0" if name.startswith("float") else "post_x_oil_L0"
        j = list(X.columns).index(col)
        df = pd.DataFrame({"month": y.index.astype(str), "leverage": np.asarray(inf.hat_matrix_diag), "cooks_d": np.asarray(inf.cooks_distance[0]),
                           f"dfbeta_{col}": inf.dfbetas[:, j], "dl_brent": X["oil_L0"].to_numpy(), "dl_kzt": y.to_numpy()})
        df = df.sort_values("cooks_d", ascending=False).head(10)
        df.insert(0, "regression", name)
        df["cooks_threshold_4_over_n"] = 4 / len(y)
        rows.append(df)
    save(pd.concat(rows), "p3_influence_top10")

    # exclusion vs dummies, calendar vs compressed HAC
    rows = []
    for ename, months in {"Mar-May 2020": MAR_MAY_2020, "first year of float": FIRST_YEAR, "Feb-Mar 2022": FEB_MAR_2022, "2022": YEAR_2022}.items():
        y, X = float_design(p, dummies=months)
        f = hac_ols(y, X)
        e = f.lincom({"oil_L0": 1})
        rows.append({"episode": ename, "method": "single-month dummies (calendar kept)", "coef": e[0], "se": e[1], "p": e[2], "n": f.nobs})
        y2, X2 = float_design(p)
        keep = ~y2.index.isin([pd.Period(m, "M") for m in months])
        for cal, lab in ((False, "row exclusion, rows treated as consecutive (gap compressed)"), (True, "row exclusion, calendar-time HAC")):
            f = hac_ols(y2[keep], X2[keep], calendar=cal, maxlags=nw_rule(int(keep.sum())))
            e = f.lincom({"oil_L0": 1})
            rows.append({"episode": ename, "method": lab, "coef": e[0], "se": e[1], "p": e[2], "n": f.nobs})
    save(pd.DataFrame(rows), "p3_exclusion_vs_dummies")

    # lagged regressors: full removal of an extreme month
    rows = []
    cases = {
        "K=3, no episode dummies": list(DEVALUATION_MONTHS),
        "K=3, Mar 2020 dummy (row only)": DEVALUATION_MONTHS + ["2020-03"],
        "K=3, Mar-Jun 2020 dummies (Mar 2020 fully removed)": DEVALUATION_MONTHS + ["2020-03", "2020-04", "2020-05", "2020-06"],
        "K=3, Mar-May 2020 dummies (rows only)": DEVALUATION_MONTHS + MAR_MAY_2020,
        "K=3, Mar-Aug 2020 dummies (Mar-May fully removed)": DEVALUATION_MONTHS + [str(x) for x in pd.period_range("2020-03", "2020-08", freq="M")],
    }
    for name, d in cases.items():
        y, X = m1_design(p, 3, dummies=tuple(d))
        rows.append({"model": "Model 1", "case": name, **m1_effects(hac_ols(y, X), 3)})
    t = pd.DataFrame(rows)
    rows = []
    for name, d in {"no episode dummies": [], "CPI months Aug 2015-Jul 2016 dummied (paper, Table A1)": FIRST_YEAR_CPI(),
                    "CPI months Aug 2015-Jul 2017 dummied (all rows where 2015-16 depreciation enters)": FULL_CPI()}.items():
        y, X = m3_design(P["mean"], cpi, dummies=d)
        f = hac_ols(y, X)
        e3, e12 = f.lincom(sums("float", 3)), f.lincom(sums("float", 12))
        dd = f.lincom({**sums("float", 12), **{k: -1.0 for k in sums("managed", 12)}})
        rows.append({"model": "Model 3", "case": name, "float_3m": e3[0], "float_3m_se": e3[1], "float_3m_p": e3[2],
                     "float_12m": e12[0], "float_12m_se": e12[1], "float_12m_p": e12[2], "diff_12m_p": dd[2], "n": f.nobs})
    save(t, "p3_lagged_influence_model1")
    save(pd.DataFrame(rows), "p3_lagged_influence_model3")

    # figure: Cook's distance over time, float-only K=0 without dummies
    y, X = float_design(p)
    inf = OLSInfluence(sm.OLS(y, X).fit())
    cd = np.asarray(inf.cooks_distance[0])
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    ax.bar(y.index.to_timestamp(), cd, width=25, color=SERIES)
    ax.axhline(4 / len(y), color=MUTED, linewidth=0.9, linestyle="--")
    for m in ("2020-03", "2020-05", "2015-12", "2015-09"):
        i = list(y.index.astype(str)).index(m)
        ax.annotate(m, (y.index[i].to_timestamp(), cd[i]), xytext=(4, 2), textcoords="offset points", fontsize=7, color=INK)
    ax.set_title("Cook's distance, float-period regression of USD/KZT on Brent (K = 0, no dummies); dashed line = 4/n",
                 fontsize=8.5, color=INK, loc="left")
    ax.set_yscale("log")
    _style(ax)
    fig.tight_layout()
    fig.savefig(FIG / "p3_cooks_distance.png", dpi=300)
    plt.close(fig)


def FIRST_YEAR_CPI():
    return [str(x) for x in pd.period_range("2015-08", "2016-07", freq="M")]


def FULL_CPI():
    return [str(x) for x in pd.period_range("2015-08", "2017-07", freq="M")]


# ---------------------------------------------------------------- Phase 4

def rolling(panel, window, controls=(), extra=()):
    rows = []
    idx = panel.loc["2005-01":FLOAT_END].index
    dev = [pd.Period(m, "M") for m in list(DEVALUATION_MONTHS) + list(extra)]
    for end in range(window - 1, len(idx)):
        a, b = idx[end - window + 1], idx[end]
        d = [str(m) for m in dev if a <= m <= b]
        y, X = float_design(panel, str(a), str(b), controls, d)
        f = hac_ols(y, X)
        e = f.lincom({"oil_L0": 1})
        rows.append({"window": window, "controls": "+".join(controls) or "none", "dummies": "devaluations" + (" + Mar-May 2020" if extra else ""), "end": str(b), "coef": e[0], "se": e[1], "p": e[2]})
    return pd.DataFrame(rows)


def phase4(P):
    p = P["last"]
    roll = pd.concat([rolling(p, w) for w in (24, 36, 48, 60)] + [rolling(p, w, extra=MAR_MAY_2020) for w in (24, 36, 48, 60)]
                     + [rolling(p, 36, ("dl_usd", "dl_vix"))])
    roll.to_csv(OUT / "p4_rolling.csv", index=False)
    print("\n=== p4_rolling: share of post-float windows ending 2023-07 or later with coef < 0 and p < 0.05 ===")
    late = roll[roll["end"] >= "2023-07"]
    print(late.groupby(["window", "controls", "dummies"]).apply(lambda g: pd.Series({"windows": len(g), "neg_sig": int(((g.coef < 0) & (g.p < 0.05)).sum()),
                                                                           "pos_sig": int(((g.coef > 0) & (g.p < 0.05)).sum()),
                                                                           "median_coef": g.coef.median()}), include_groups=False).to_string())

    fig, axes = plt.subplots(4, 1, figsize=(7.5, 8.2), sharex=True, sharey=True)
    for ax, w in zip(axes, (24, 36, 48, 60)):
        for dummies, color, style, lab in (("devaluations", SERIES, "-", "devaluation dummies"),
                                           ("devaluations + Mar-May 2020", SECOND, "--", "+ Mar-May 2020 dummies")):
            r = roll[(roll["window"] == w) & (roll["controls"] == "none") & (roll["dummies"] == dummies)]
            x = pd.PeriodIndex(r["end"], freq="M").to_timestamp()
            ax.fill_between(x, r.coef - 1.96 * r.se, r.coef + 1.96 * r.se, color=color, alpha=0.14, linewidth=0)
            ax.plot(x, r.coef, color=color, linewidth=1.5, linestyle=style, label=lab)
        ax.axhline(0, color=MUTED, linewidth=0.8)
        ax.axvline(pd.Timestamp("2015-08-20"), color=INK, linewidth=0.9, linestyle="--")
        ax.set_title(f"{w}-month windows", fontsize=8.5, color=INK, loc="left")
        ax.set_ylim(-0.8, 0.4)
        _style(ax)
    axes[0].legend(frameon=False, fontsize=7.5, loc="lower left", ncol=2)
    axes[-1].set_xlabel("End of window", fontsize=8, color=INK)
    fig.supylabel("Oil elasticity of USD/KZT (95% Newey-West band)", fontsize=8, color=INK)
    fig.suptitle("Rolling oil elasticity, K = 0; excluded months enter as dummies (no calendar gaps); vertical dashed line = float",
                 fontsize=8.5, color=INK, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(FIG / "p4_rolling_windows.png", dpi=300)
    plt.close(fig)

    # alternative sub-period boundaries
    rows = []
    for s in ("2016-03", "2016-06", "2016-09", "2016-12", "2017-03"):
        for name in ("none", "USD+VIX", "USD+VIX+RUB"):
            y, X = float_design(p, s, "2019-12", CONTROL_SETS[name])
            e = hac_ols(y, X).lincom({"oil_L0": 1})
            rows.append({"segment": "middle (start .. 2019-12)", "start": s, "end": "2019-12", "controls": name, "coef": e[0], "se": e[1], "p": e[2], "n": len(y)})
    for s in ("2020-06", "2021-01", "2021-07", "2022-01", "2022-04", "2023-01"):
        for name in ("none", "USD", "VIX", "USD+VIX", "USD+VIX+RUB"):
            y, X = float_design(p, s, FLOAT_END, CONTROL_SETS[name])
            f = hac_ols(y, X)
            e = f.lincom({"oil_L0": 1})
            vs_avg = f.lincom({"oil_L0": 1})
            rows.append({"segment": "late (start .. 2025-12)", "start": s, "end": FLOAT_END, "controls": name, "coef": e[0], "se": e[1], "p": e[2], "n": len(y),
                         "ci90_low": e[0] - 1.645 * e[1], "ci90_high": e[0] + 1.645 * e[1],
                         "p_equal_to_-0.105": float(2 * (1 - __import__("scipy").stats.norm.cdf(abs((vs_avg[0] + 0.105) / vs_avg[1]))))})
    save(pd.DataFrame(rows), "p4_boundaries")

    # formal tests within the float
    rows = []
    cv1 = sup_wald_critical_values(1)
    cv2 = sup_wald_critical_values(2)
    pd.DataFrame([{k: v for k, v in c.items() if k != "draws"} for c in (cv1, cv2)]).to_csv(OUT / "p4_supwald_critical_values.csv", index=False)
    print(f"\nsimulated sup-Wald critical values (15% trimming): q=1 {cv1['cv90']:.2f}/{cv1['cv95']:.2f}/{cv1['cv99']:.2f}; "
          f"q=2 {cv2['cv90']:.2f}/{cv2['cv95']:.2f}/{cv2['cv99']:.2f}")
    paths = {}
    for dname, d in {"no episode dummies": [], "Mar-May 2020 dummies": MAR_MAY_2020, "first year + Mar-May 2020 dummies": FIRST_YEAR + MAR_MAY_2020}.items():
        for cname in ("none", "USD+VIX", "USD+VIX+RUB"):
            y0, X0 = float_design(p, controls=CONTROL_SETS[cname], dummies=d)
            n = len(y0)
            lo, hi = int(np.ceil(0.15 * n)), int(np.floor(0.85 * n))
            stats_q1, stats_q2 = [], []
            for tau in range(lo, hi + 1):
                D = pd.Series((np.arange(n) >= tau).astype(float), index=y0.index)
                X = X0.copy()
                X["brk"] = D
                X["brk_x_oil"] = D * X0["oil_L0"]
                f = hac_ols(y0, X)
                stats_q1.append(f.wald([{"brk_x_oil": 1}])[0])
                stats_q2.append(2 * f.wald([{"brk_x_oil": 1}, {"brk": 1}])[0])
            s1, s2 = np.array(stats_q1), np.array(stats_q2)
            dates = y0.index[lo:hi + 1]
            paths[(dname, cname)] = (dates, s1)
            rows.append({"test": "sup-Wald, unknown break in oil slope (intercept break allowed)", "dummies": dname, "controls": cname,
                         "stat": s1.max(), "break_date": str(dates[s1.argmax()]), "p_sim": float(np.mean(cv1["draws"] >= s1.max())),
                         "cv95": cv1["cv95"], "n": n})
            rows.append({"test": "sup-Wald, unknown break in intercept and oil slope (q=2)", "dummies": dname, "controls": cname,
                         "stat": s2.max(), "break_date": str(dates[s2.argmax()]), "p_sim": float(np.mean(cv2["draws"] >= s2.max())),
                         "cv95": cv2["cv95"], "n": n})
            # known date Jan 2021
            D = pd.Series((y0.index >= pd.Period("2021-01", "M")).astype(float), index=y0.index)
            X = X0.copy()
            X["brk"] = D
            X["brk_x_oil"] = D * X0["oil_L0"]
            f = hac_ols(y0, X)
            st, pv = f.wald([{"brk_x_oil": 1}])
            ch = f.lincom({"brk_x_oil": 1})
            rows.append({"test": "Chow-type, known break Jan 2021, oil slope only", "dummies": dname, "controls": cname,
                         "stat": st, "break_date": "2021-01", "p_sim": pv, "cv95": 3.84, "n": n, "slope_change": ch[0], "slope_change_se": ch[1]})
    save(pd.DataFrame(rows), "p4_stability_tests")

    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    for (dname, cname), color, style in ((("no episode dummies", "none"), SERIES, "-"), (("Mar-May 2020 dummies", "none"), SECOND, "--")):
        dates, s = paths[(dname, cname)]
        ax.plot(dates.to_timestamp(), s, color=color, linewidth=1.6, linestyle=style, label=dname)
    ax.axhline(cv1["cv95"], color=INK, linewidth=0.9, linestyle=":")
    ax.annotate(f"5% critical value {cv1['cv95']:.2f}", (dates[0].to_timestamp(), cv1["cv95"]), xytext=(2, 3), textcoords="offset points", fontsize=7, color=INK)
    ax.set_title("Wald statistic for a break in the oil slope at each candidate month (float period, K = 0, 15% trimming)",
                 fontsize=8.5, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=7.5)
    _style(ax)
    fig.tight_layout()
    fig.savefig(FIG / "p4_supwald_path.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- Phase 5

def phase5(P, cpi):
    rows = []
    excl = {"none": [], "Mar-May 2020": MAR_MAY_2020, "first year": FIRST_YEAR, "first year + Mar-May 2020": FIRST_YEAR + MAR_MAY_2020}
    for cname in ("none", "RUB", "USD+VIX", "USD+VIX+RUB"):
        for ename, d in excl.items():
            for kind, thresholds in (("sign", [None]), ("size", [5.0, 7.5, 10.0, 12.5, 15.0, 20.0])):
                for th in thresholds:
                    y, X, nb = m2_design(P["last"], kind, th or 10.0, CONTROL_SETS[cname], d)
                    f = hac_ols(y, X)
                    a, b = f.lincom({"A_L0": 1}), f.lincom({"B_L0": 1})
                    df = f.lincom({"B_L0": 1, "A_L0": -1})
                    rows.append({"split": kind, "threshold": th, "controls": cname, "exclusion": ename,
                                 "A (rise/small)": a[0], "A_se": a[1], "A_p": a[2], "B (fall/large)": b[0], "B_se": b[1], "B_p": b[2],
                                 "B-A": df[0], "B-A_se": df[1], "B-A_p": df[2], "months_B": nb, "n": f.nobs})
    save(pd.DataFrame(rows), "p5_model2_grid")

    # Model 3: lag length, direct sums, dynamic cumulative, long run
    pm = P["mean"]
    rows, paths = [], {}
    for L in (3, 6, 9, 12):
        y, X = m3_design(pm, cpi, L=L)
        f = hac_ols(y, X)
        lb = acorr_ljungbox(f.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0]
        for h in (0, 1, 3, 6, 12):
            hh = min(h, L)
            fl, ma = f.lincom(sums("float", hh)), f.lincom(sums("managed", hh))
            d = f.lincom({**sums("float", hh), **{k: -1.0 for k in sums("managed", hh)}})
            rows.append({"model": f"DL, L={L}", "measure": "cumulative = direct lag sum", "h": h, "float": fl[0], "float_se": fl[1], "float_p": fl[2],
                         "managed": ma[0], "managed_se": ma[1], "diff_p": d[2], "n": f.nobs, "LB12_p": lb})
    for L in (3, 6, 12):
        y, X = m3_design(pm, cpi, L=L, inflation_lag=True)
        f = hac_ols(y, X)
        lb = acorr_ljungbox(f.resid, lags=[12], return_df=True)["lb_pvalue"].iloc[0]
        names = list(f.params.index)

        def dyn(theta, prefix, h):
            rho = theta[names.index("cpi_L1")]
            b = [theta[names.index(f"{prefix}_L{k}")] if k <= L else 0.0 for k in range(h + 1)]
            irf, cum = 0.0, 0.0
            for k in range(h + 1):
                irf = b[k] + rho * irf
                cum += irf
            return cum

        def lr(theta, prefix):
            rho = theta[names.index("cpi_L1")]
            return sum(theta[names.index(f"{prefix}_L{k}")] for k in range(L + 1)) / (1 - rho)

        def delta(fun):
            th = f.params.to_numpy()
            g = np.zeros_like(th)
            for i in range(len(th)):
                e = np.zeros_like(th)
                e[i] = 1e-6
                g[i] = (fun(th + e) - fun(th - e)) / 2e-6
            se = float(np.sqrt(g @ f.cov.to_numpy() @ g))
            v = fun(th)
            from scipy.stats import norm
            return v, se, float(2 * norm.sf(abs(v / se)))

        for h in (0, 1, 3, 6, 12, 24):
            df_ = delta(lambda t: dyn(t, "float", h))
            dm_ = delta(lambda t: dyn(t, "managed", h))
            dd_ = delta(lambda t: dyn(t, "float", h) - dyn(t, "managed", h))
            ds_ = f.lincom(sums("float", min(h, L)))
            rows.append({"model": f"ADL, L={L}", "measure": "dynamic cumulative (incl. lagged inflation)", "h": h, "float": df_[0], "float_se": df_[1], "float_p": df_[2],
                         "managed": dm_[0], "managed_se": dm_[1], "diff_p": dd_[2], "n": f.nobs, "LB12_p": lb, "rho": f.params["cpi_L1"]})
            rows.append({"model": f"ADL, L={L}", "measure": "direct lag sum only", "h": h, "float": ds_[0], "float_se": ds_[1], "float_p": ds_[2],
                         "managed": np.nan, "managed_se": np.nan, "diff_p": np.nan, "n": f.nobs, "LB12_p": lb, "rho": f.params["cpi_L1"]})
        lf, lm = delta(lambda t: lr(t, "float")), delta(lambda t: lr(t, "managed"))
        rows.append({"model": f"ADL, L={L}", "measure": "long run", "h": np.inf, "float": lf[0], "float_se": lf[1], "float_p": lf[2],
                     "managed": lm[0], "managed_se": lm[1], "diff_p": np.nan, "n": f.nobs, "LB12_p": lb, "rho": f.params["cpi_L1"]})
        if L == 12:
            paths["dyn"] = [delta(lambda t, h=h: dyn(t, "float", h)) for h in range(25)]
            paths["direct"] = [f.lincom(sums("float", min(h, 12))) for h in range(25)]
    y, X = m3_design(pm, cpi)
    f = hac_ols(y, X)
    paths["dl"] = [f.lincom(sums("float", min(h, 12))) for h in range(25)]
    # with oil and dollar controls
    for cname, ctrls in {"Brent+USD lags 0-3": ("dl_brent", "dl_usd")}.items():
        y, X = m3_design(pm, cpi, controls=ctrls)
        f = hac_ols(y, X)
        for h in (3, 12):
            fl = f.lincom(sums("float", h))
            rows.append({"model": f"DL, L=12, {cname}", "measure": "cumulative = direct lag sum", "h": h, "float": fl[0], "float_se": fl[1], "float_p": fl[2], "n": f.nobs})
    save(pd.DataFrame(rows), "p5_model3_passthrough")

    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    hs = np.arange(25)
    for key, lab, color, style in (("dl", "Distributed lag (L = 12), cumulative sum", SERIES, "-"),
                                   ("dyn", "ADL (L = 12 + lagged inflation), dynamic cumulative", SECOND, "--")):
        v = np.array([x[0] for x in paths[key]])
        s = np.array([x[1] for x in paths[key]])
        ax.fill_between(hs, v - 1.96 * s, v + 1.96 * s, color=color, alpha=0.13, linewidth=0)
        ax.plot(hs, v, color=color, linewidth=1.8, linestyle=style, marker="o", markersize=3, label=lab)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("Months after a 1% depreciation (float regime)", fontsize=8, color=INK)
    ax.set_ylabel("% rise in CPI", fontsize=8, color=INK)
    ax.set_title("Pass-through to the CPI under the float: static distributed lag vs dynamic ADL (95% bands)", fontsize=8.5, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    _style(ax)
    fig.tight_layout()
    fig.savefig(FIG / "p5_passthrough_dynamic.png", dpi=300)
    plt.close(fig)


def main() -> None:
    warnings.simplefilter("ignore", FutureWarning)
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", type=int, choices=[2, 3, 4, 5])
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    P = load_panels()
    cpi = load_cpi()
    if a.phase in (None, 2):
        phase2(P)
    if a.phase in (None, 3):
        phase3(P, cpi)
    if a.phase in (None, 4):
        phase4(P)
    if a.phase in (None, 5):
        phase5(P, cpi)


if __name__ == "__main__":
    main()
