"""
Step 1. Did the August 2015 float change how the tenge responds to oil prices?

Main regression (monthly, t = 2005..2025):

    dl_kzt[t] = a + d*POST[t]
                + sum_{k=0..K} b_k * dl_brent[t-k]
                + sum_{k=0..K} g_k * POST[t] * dl_brent[t-k]
                + devaluation-month dummies + e[t]

    dl_kzt   = 100 * monthly log change of USD/KZT (positive = tenge weakens)
    dl_brent = 100 * monthly log change of Brent (USD/bbl)
    POST     = 1 from September 2015 (first full month of the free float)

    sum(b_k)         cumulative elasticity before the float
    sum(b_k + g_k)   cumulative elasticity after the float
    Chow-type test   H0: d = g_0 = ... = g_K = 0  (the relationship did not change)

Standard errors are Newey-West (HAC): robust to the residual variance being
much larger after 2015 and to leftover autocorrelation.

Run from the repository root:
    python src/step1_structural_break.py              # baseline + all checks
    python src/step1_structural_break.py --lags 3 --agg last
"""

from __future__ import annotations

import argparse
import math
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.diagnostic import acorr_breusch_godfrey, acorr_ljungbox, het_breuschpagan
from statsmodels.tools.sm_exceptions import InterpolationWarning
from statsmodels.tsa.stattools import adfuller, kpss

from data_prep import RAW_DIR, ROOT, build_monthly_panel

RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"

FLOAT_MONTH = pd.Period("2015-08", "M")  # float announced 20 Aug 2015
POST_START = pd.Period("2015-09", "M")
DEVALUATION_MONTHS = ["2009-02", "2014-02", "2015-08"]
SANCTIONS_MONTHS = ["2022-02", "2022-03"]  # rouble crash after the invasion of Ukraine
COVID_MONTHS = ["2020-03", "2020-04", "2020-05"]  # Brent spot fell to $14.85 at end-March 2020
MAX_LAG_SEARCH = 6

# chart styling (single hue; pre/post shown as separate panels, not colours)
INK = "#1f1f1f"
MUTED = "#6b6b6b"
GRID = "#e4e4e4"
SERIES = "#257de0"
BAND = "#b6d5f8"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def newey_west_lags(n_obs: int) -> int:
    """Standard rule of thumb: floor(4 * (T/100)^(2/9))."""
    return int(math.floor(4 * (n_obs / 100) ** (2 / 9)))


def month_dummies(index: pd.PeriodIndex, months: list[str]) -> pd.DataFrame:
    return pd.DataFrame(
        {f"d_{m}": (index == pd.Period(m, "M")).astype(float) for m in months}, index=index
    )


def lag_block(series: pd.Series, n_lags: int, prefix: str) -> pd.DataFrame:
    return pd.concat({f"{prefix}_L{k}": series.shift(k) for k in range(n_lags + 1)}, axis=1)


@dataclass
class Spec:
    """One regression specification."""
    label: str
    lags: int = 3
    agg: str = "last"
    dummies: list[str] = field(default_factory=lambda: list(DEVALUATION_MONTHS))
    rub_control: bool = False
    end: str | None = None  # e.g. "2021-12" to stop before 2022
    ar_lag: bool = False    # add last month's USD/KZT change (dummied months set to 0)


def build_design(panel: pd.DataFrame, spec: Spec) -> tuple[pd.Series, pd.DataFrame]:
    idx = panel.index
    post = pd.Series((idx >= POST_START).astype(float), index=idx)

    oil = lag_block(panel["dl_brent"], spec.lags, "oil")
    X = oil.copy()
    X["post"] = post
    for k in range(spec.lags + 1):
        X[f"post_x_oil_L{k}"] = post * oil[f"oil_L{k}"]

    if spec.rub_control:
        if "dl_rub" not in panel:
            raise ValueError("rub_control=True but data/raw/usdrub_daily.csv was not found.")
        rub = lag_block(panel["dl_rub"], spec.lags, "rub")
        X = X.join(rub)
        for k in range(spec.lags + 1):
            X[f"post_x_rub_L{k}"] = post * rub[f"rub_L{k}"]

    if spec.ar_lag:
        # a devaluation jump is absorbed by its own dummy; keep it out of next month's lag
        dummied = idx.isin([pd.Period(m, "M") for m in spec.dummies])
        X["kzt_L1"] = panel["dl_kzt"].where(~dummied, 0.0).shift(1)

    if spec.dummies:
        X = X.join(month_dummies(idx, spec.dummies))

    data = pd.concat([panel["dl_kzt"].rename("dl_kzt"), X], axis=1).dropna()
    if spec.end is not None:
        data = data.loc[: pd.Period(spec.end, "M")]
    # a dummy for a month outside the sample is all zeros: drop it
    data = data.loc[:, (data != 0).any(axis=0) | ~data.columns.str.startswith("d_")]

    y = data.pop("dl_kzt")
    return y, sm.add_constant(data)


@dataclass
class FitResult:
    spec: Spec
    ols: sm.regression.linear_model.RegressionResultsWrapper   # plain OLS errors
    hac: sm.regression.linear_model.RegressionResultsWrapper   # Newey-West errors
    hac_lags: int


def fit(panel: pd.DataFrame, spec: Spec) -> FitResult:
    y, X = build_design(panel, spec)
    model = sm.OLS(y, X)
    lags = newey_west_lags(len(y))
    return FitResult(spec, model.fit(), model.fit(cov_type="HAC", cov_kwds={"maxlags": lags}), lags)


def restriction(names: list[str], weights: dict[str, float]) -> np.ndarray:
    row = np.zeros(len(names))
    for name, w in weights.items():
        row[names.index(name)] = w
    return row


def cumulative_effects(res: FitResult) -> pd.DataFrame:
    """Pre-float, post-float and difference of the summed oil coefficients (HAC)."""
    names = list(res.hac.params.index)
    K = res.spec.lags
    pre = {f"oil_L{k}": 1.0 for k in range(K + 1)}
    diff = {f"post_x_oil_L{k}": 1.0 for k in range(K + 1)}
    rows = {"pre-float  sum(b)": pre, "post-float sum(b+g)": {**pre, **diff}, "change     sum(g)": diff}

    out = []
    for label, w in rows.items():
        t = res.hac.t_test(restriction(names, w))
        out.append({
            "effect": label,
            "estimate": float(np.squeeze(t.effect)),
            "se_hac": float(np.squeeze(t.sd)),
            "p_value": float(np.squeeze(t.pvalue)),
        })
    return pd.DataFrame(out).set_index("effect")


def chow_tests(res: FitResult) -> pd.DataFrame:
    """
    H0: post = post_x_oil_L0 = ... = post_x_oil_LK = 0.
    Classical Chow F assumes equal error variance before and after 2015 (it is
    reported for reference); the HAC Wald F is the version we rely on.
    """
    names = list(res.hac.params.index)
    tested = ["post"] + [f"post_x_oil_L{k}" for k in range(res.spec.lags + 1)]
    R = np.vstack([restriction(names, {n: 1.0}) for n in tested])

    classical = res.ols.f_test(R)
    robust = res.hac.wald_test(R, use_f=True, scalar=True)
    return pd.DataFrame(
        {
            "F": [float(np.squeeze(classical.fvalue)), float(np.squeeze(robust.statistic))],
            "df_num": [len(tested)] * 2,
            "p_value": [float(np.squeeze(classical.pvalue)), float(np.squeeze(robust.pvalue))],
        },
        index=["Chow F (classical OLS)", "Wald F (Newey-West HAC)"],
    )


def diagnostics(res: FitResult) -> pd.Series:
    resid = res.ols.resid
    lb = acorr_ljungbox(resid, lags=[6, 12], return_df=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)  # statsmodels >= 0.15 API notice
        bg_p = acorr_breusch_godfrey(res.ols, nlags=12)[1]
    bp_p = het_breuschpagan(resid, res.ols.model.exog)[1]
    pre_var = resid[resid.index < FLOAT_MONTH].var()
    post_var = resid[resid.index >= POST_START].var()
    return pd.Series({
        "n_obs": int(res.ols.nobs),
        "R2": res.ols.rsquared,
        "newey_west_lags": res.hac_lags,
        "Ljung-Box Q(6) p": lb.loc[6, "lb_pvalue"],
        "Ljung-Box Q(12) p": lb.loc[12, "lb_pvalue"],
        "Breusch-Godfrey(12) p": bg_p,
        "Breusch-Pagan p": bp_p,
        "resid variance post/pre": post_var / pre_var,
    })


# ---------------------------------------------------------------------------
# preliminary checks
# ---------------------------------------------------------------------------

def unit_root_table(panel: pd.DataFrame) -> pd.DataFrame:
    """
    ADF:  H0 = unit root (non-stationary). Small p -> stationary.
    KPSS: H0 = stationary.                 Small p -> non-stationary.
    Levels are tested with a trend, changes without. KPSS p-values are
    truncated to [0.01, 0.10] by statsmodels.
    """
    rows = []
    post = panel.loc[POST_START:]
    for sample_name, df in [("2005-2025", panel), ("post-float", post)]:
        for col in ["ln_brent", "ln_kzt", "dl_brent", "dl_kzt"]:
            x = df[col].dropna()
            trend = "ct" if col.startswith("ln_") else "c"
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", InterpolationWarning)
                warnings.simplefilter("ignore", FutureWarning)  # statsmodels >= 0.15 API notice
                adf_stat, adf_p, *_ = adfuller(x, regression=trend, autolag="AIC")
                kpss_stat, kpss_p, *_ = kpss(x, regression=trend, nlags="auto")
            rows.append({
                "sample": sample_name, "series": col, "n": len(x),
                "ADF stat": adf_stat, "ADF p": adf_p, "KPSS stat": kpss_stat, "KPSS p": kpss_p,
            })
    return pd.DataFrame(rows).set_index(["sample", "series"])


def correlation_table(panel: pd.DataFrame) -> pd.DataFrame:
    """Shows why the levels correlation in the draft is misleading."""
    windows = {
        "pre-float (to 2015-07)": panel.loc[: FLOAT_MONTH - 1],
        "post-float (from 2015-09)": panel.loc[POST_START:],
    }
    rows = []
    for name, df in windows.items():
        changes = df[["dl_brent", "dl_kzt"]].dropna()
        rows.append({
            "window": name,
            "corr levels (spurious)": df["lvl_brent"].corr(df["lvl_kzt"]),
            "corr monthly log changes": changes["dl_brent"].corr(changes["dl_kzt"]),
            "n months": len(changes),
        })
    return pd.DataFrame(rows).set_index("window")


def lag_selection(panel: pd.DataFrame, agg: str) -> pd.DataFrame:
    """AIC/BIC for K = 0..6 on a common sample so the criteria are comparable."""
    rows = []
    common_start = panel.index[MAX_LAG_SEARCH + 1]
    trimmed = panel.copy()
    for K in range(MAX_LAG_SEARCH + 1):
        y, X = build_design(trimmed, Spec(label=f"K={K}", lags=K, agg=agg))
        keep = y.index >= common_start
        r = sm.OLS(y[keep], X[keep]).fit()
        rows.append({"lags K": K, "AIC": r.aic, "BIC": r.bic, "n": int(r.nobs)})
    return pd.DataFrame(rows).set_index("lags K")


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------

def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def plot_scatter(panel: pd.DataFrame, path: Path) -> None:
    windows = {
        "Managed regime, 2005 to Jul 2015": panel.loc[: FLOAT_MONTH - 1],
        "Free float, Sep 2015 to 2025": panel.loc[POST_START:],
    }
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharex=True, sharey=True)
    for ax, (title, df) in zip(axes, windows.items()):
        d = df[["dl_brent", "dl_kzt"]].dropna()
        d = d[~d.index.isin([pd.Period(m, "M") for m in DEVALUATION_MONTHS])]
        ax.scatter(d["dl_brent"], d["dl_kzt"], s=16, color=SERIES, alpha=0.75, linewidths=0)
        slope, intercept = np.polyfit(d["dl_brent"], d["dl_kzt"], 1)
        xs = np.linspace(d["dl_brent"].min(), d["dl_brent"].max(), 50)
        ax.plot(xs, intercept + slope * xs, color=INK, linewidth=1.5)
        ax.axhline(0, color=MUTED, linewidth=0.8)
        ax.axvline(0, color=MUTED, linewidth=0.8)
        ax.set_title(f"{title}\nOLS slope = {slope:.3f}", fontsize=10, color=INK, loc="left")
        ax.set_xlabel("Brent, monthly log change (%)", fontsize=9, color=INK)
        _style(ax)
    axes[0].set_ylabel("USD/KZT, monthly log change (%)\n(positive = tenge weakens)", fontsize=9, color=INK)
    fig.text(0.01, 0.01, "Devaluation months (Feb 2009, Feb 2014, Aug 2015) excluded.",
             fontsize=8, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(path, dpi=300)
    plt.close(fig)


def rolling_elasticity(panel: pd.DataFrame, lags: int, window: int = 36) -> pd.DataFrame:
    """Cumulative oil elasticity of USD/KZT in rolling windows (no regime dummy)."""
    oil = lag_block(panel["dl_brent"], lags, "oil")
    data = pd.concat([panel["dl_kzt"], oil], axis=1).dropna()
    data = data[~data.index.isin([pd.Period(m, "M") for m in DEVALUATION_MONTHS])]
    rows = []
    for end in range(window, len(data) + 1):
        chunk = data.iloc[end - window:end]
        X = sm.add_constant(chunk.drop(columns="dl_kzt"))
        r = sm.OLS(chunk["dl_kzt"], X).fit(cov_type="HAC", cov_kwds={"maxlags": newey_west_lags(window)})
        w = np.r_[0.0, np.ones(lags + 1)]
        t = r.t_test(w)
        rows.append({"window_end": chunk.index[-1],
                     "elasticity": float(np.squeeze(t.effect)), "se": float(np.squeeze(t.sd))})
    return pd.DataFrame(rows).set_index("window_end")


def plot_rolling(roll: pd.DataFrame, window: int, path: Path) -> None:
    x = roll.index.to_timestamp()
    lo, hi = roll["elasticity"] - 1.96 * roll["se"], roll["elasticity"] + 1.96 * roll["se"]
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.fill_between(x, lo, hi, color=BAND, linewidth=0)
    ax.plot(x, roll["elasticity"], color=SERIES, linewidth=2)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.axvline(FLOAT_MONTH.to_timestamp(), color=INK, linewidth=1, linestyle="--")
    ax.annotate("Float, Aug 2015", xy=(FLOAT_MONTH.to_timestamp(), ax.get_ylim()[1]),
                xytext=(4, -12), textcoords="offset points", fontsize=8, color=INK)
    ax.set_title(f"Cumulative oil elasticity of USD/KZT, {window}-month rolling windows "
                 f"(95% Newey-West band)", fontsize=10, color=INK, loc="left")
    ax.set_xlabel("End of window", fontsize=9, color=INK)
    ax.set_ylabel("% change in USD/KZT per\n1% change in Brent", fontsize=9, color=INK)
    _style(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def coefficient_table(res: FitResult) -> pd.DataFrame:
    return pd.DataFrame({
        "coef": res.hac.params, "se_hac": res.hac.bse, "p_hac": res.hac.pvalues, "p_ols": res.ols.pvalues,
    })


def robustness(panels: dict[str, pd.DataFrame], lags: int, has_rub: bool) -> pd.DataFrame:
    """Alternative specifications; every row reports summed oil elasticities and the break test."""
    specs = [
        Spec("baseline", lags),
        Spec("K = 0 (AIC/BIC choice)", 0),
        Spec("K = 0, + dummies Mar-May 2020", 0, dummies=DEVALUATION_MONTHS + COVID_MONTHS),
        Spec("K = 0, + lagged USD/KZT change", 0, ar_lag=True),
        Spec("K = 3, + lagged USD/KZT change", lags, ar_lag=True),
        Spec("K = 1", 1),
        Spec("K = 6", 6),
        Spec("no devaluation dummies", lags, dummies=[]),
        Spec("+ dummies Feb-Mar 2022", lags, dummies=DEVALUATION_MONTHS + SANCTIONS_MONTHS),
        Spec("+ dummies Mar 2020", lags, dummies=DEVALUATION_MONTHS + COVID_MONTHS[:1]),
        Spec("+ dummies Mar-May 2020", lags, dummies=DEVALUATION_MONTHS + COVID_MONTHS),
        Spec("K = 0, + dummy Mar 2020", 0, dummies=DEVALUATION_MONTHS + COVID_MONTHS[:1]),
        Spec("sample ends 2021-12", lags, end="2021-12"),
        Spec("monthly averages", lags, agg="mean"),
    ]
    if "imf" in panels:
        specs += [
            Spec("K = 0, IMF monthly Brent", 0, agg="imf"),
            Spec("K = 0, IMF monthly Brent, dummies Mar-May 2020", 0, agg="imf",
                 dummies=DEVALUATION_MONTHS + COVID_MONTHS),
        ]
    if has_rub:
        specs.append(Spec("+ USD/RUB control", lags, rub_control=True))

    rows = []
    for spec in specs:
        res = fit(panels[spec.agg], spec)
        ce = cumulative_effects(res)
        ch = chow_tests(res)
        rows.append({
            "specification": spec.label,
            "pre sum(b)": ce.iloc[0]["estimate"], "pre p": ce.iloc[0]["p_value"],
            "post sum(b+g)": ce.iloc[1]["estimate"], "post p": ce.iloc[1]["p_value"],
            "change p": ce.iloc[2]["p_value"],
            "break test p (HAC)": ch.loc["Wald F (Newey-West HAC)", "p_value"],
            "n": int(res.ols.nobs),
        })
    return pd.DataFrame(rows).set_index("specification")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lags", type=int, default=3, help="oil lags K in the baseline (default 3)")
    parser.add_argument("--agg", choices=["last", "mean"], default="last", help="monthly aggregation")
    parser.add_argument("--raw-dir", type=Path, default=RAW_DIR, help="folder with the raw CSV files")
    parser.add_argument("--window", type=int, default=36, help="rolling window in months")
    args = parser.parse_args()

    RESULTS_DIR.mkdir(exist_ok=True)
    FIGURES_DIR.mkdir(exist_ok=True)
    pd.set_option("display.float_format", "{:.4f}".format)
    pd.set_option("display.width", 160)
    pd.set_option("display.max_columns", None)

    panels = {how: build_monthly_panel(how, raw_dir=args.raw_dir) for how in ("last", "mean")}
    if (args.raw_dir / "brent_imf_monthly.csv").exists():
        panels["imf"] = build_monthly_panel("imf", raw_dir=args.raw_dir)
    panel = panels[args.agg]
    has_rub = "dl_rub" in panel

    print(f"Sample: {panel.index.min()} to {panel.index.max()} ({len(panel)} months); aggregation = {args.agg}\n")

    tables = {}
    tables["unit_roots"] = unit_root_table(panel)
    tables["correlations"] = correlation_table(panel)
    tables["lag_selection"] = lag_selection(panel, args.agg)

    base = fit(panel, Spec("baseline", args.lags, args.agg))
    tables["baseline_coefficients"] = coefficient_table(base)
    tables["baseline_cumulative"] = cumulative_effects(base)
    tables["baseline_break_test"] = chow_tests(base)
    tables["baseline_diagnostics"] = diagnostics(base).to_frame("value")

    for label, sub in {"pre": panel.loc[: FLOAT_MONTH - 1], "post": panel.loc[POST_START:]}.items():
        oil = lag_block(sub["dl_brent"], args.lags, "oil")
        d = pd.concat([sub["dl_kzt"], oil, month_dummies(sub.index, DEVALUATION_MONTHS)], axis=1).dropna()
        d = d.loc[:, (d != 0).any(axis=0)]
        y = d.pop("dl_kzt")
        r = sm.OLS(y, sm.add_constant(d)).fit(cov_type="HAC", cov_kwds={"maxlags": newey_west_lags(len(y))})
        tables[f"subsample_{label}"] = pd.DataFrame({"coef": r.params, "se_hac": r.bse, "p_hac": r.pvalues})

    tables["robustness"] = robustness(panels, args.lags, has_rub)

    for name, table in tables.items():
        print(f"=== {name} ===\n{table}\n")
        table.to_csv(RESULTS_DIR / f"step1_{name}.csv")

    plot_scatter(panel, FIGURES_DIR / "step1_scatter_pre_post.png")
    plot_rolling(rolling_elasticity(panel, args.lags, args.window), args.window,
                 FIGURES_DIR / "step1_rolling_elasticity.png")
    print(f"Tables saved to {RESULTS_DIR}, figures to {FIGURES_DIR}")


if __name__ == "__main__":
    main()
