"""
Step 2. How much of a tenge depreciation shows up in consumer prices, and did
this change after the August 2015 float?

Distributed-lag regression (monthly, January 2008 to December 2025):

    dl_cpi[t] = a + d*FLOAT[t] + month-of-year dummies
                + sum_{k=0..12} bA_k * de_managed[t-k]
                + sum_{k=0..12} bF_k * de_float[t-k] + e[t]

    dl_cpi      = 100 * monthly log change of the CPI
    de          = 100 * monthly log change of the MONTHLY AVERAGE USD/KZT
                  (prices are collected over the month, so the average rate
                  matches them better than the end-of-month rate)
    de_managed  = de in months before August 2015, zero otherwise
    de_float    = de from August 2015 (the float), zero otherwise

FLOAT[t] (1 from August 2015) gives each regime its own average inflation.
Without it the higher average inflation and the steady average depreciation of
the float years would be attributed to pass-through.

Splitting the exchange-rate change by the regime in force WHEN THE TENGE MOVED
lets the August 2015 devaluation pass into prices in September-December 2015
under the float coefficients, which is where it belongs.

Cumulative pass-through at horizon h = sum_{k=0..h} b_k: the % rise in the CPI
after h months per 1% depreciation (0.10 = 10% pass-through). Month dummies
absorb the seasonal pattern of the CPI. Standard errors are Newey-West (HAC).

Run from the repository root:
    python src/step2_passthrough.py
"""

from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.diagnostic import acorr_ljungbox

from data_prep import build_monthly_panel, load_cpi
from step1_structural_break import (
    FIGURES_DIR, GRID, INK, MUTED, RESULTS_DIR, lag_block, month_dummies, newey_west_lags,
)

FLOAT_START = pd.Period("2015-08", "M")   # regime of the exchange-rate move
CPI_START, CPI_END = "2008-01", "2025-12"
MAX_H = 12
HORIZONS = [0, 1, 3, 6, 12]
YEAR_2022 = [f"2022-{m:02d}" for m in range(1, 13)]
FLOAT_EPISODE = [str(p) for p in pd.period_range("2015-08", "2016-07", freq="M")]  # first year of the float

MANAGED_COLOR = "#f47230"  # categorical slot 2
FLOAT_COLOR = "#257de0"    # categorical slot 1


@dataclass
class PTSpec:
    label: str
    agg: str = "mean"                 # aggregation of the exchange rate
    float_start: str = "2015-08"
    inflation_lag: bool = False       # add dl_cpi[t-1]
    oil_control: bool = False         # add dl_brent lags 0..3
    rub_control: bool = False         # add dl_rub lags 0..3
    dummies: list[str] = field(default_factory=list)


def build(panels: dict[str, pd.DataFrame], cpi: pd.Series, spec: PTSpec):
    panel = panels[spec.agg]
    de = panel["dl_kzt"]
    is_float = pd.Series(panel.index >= pd.Period(spec.float_start, "M"), index=panel.index)
    blocks = [
        lag_block(de.where(~is_float, 0.0), MAX_H, "managed"),
        lag_block(de.where(is_float, 0.0), MAX_H, "float"),
    ]
    if spec.oil_control:
        blocks.append(lag_block(panel["dl_brent"], 3, "oil"))
    if spec.rub_control:
        blocks.append(lag_block(panel["dl_rub"], 3, "rub"))
    X = pd.concat(blocks, axis=1)
    if spec.inflation_lag:
        X["cpi_L1"] = cpi.shift(1)
    X["float_regime"] = is_float.astype(float)

    data = pd.concat([cpi, X], axis=1).loc[pd.Period(CPI_START, "M"): pd.Period(CPI_END, "M")].dropna()
    months = pd.get_dummies(data.index.month, prefix="m", drop_first=True, dtype=float)
    months.index = data.index
    data = data.join(months)
    if spec.dummies:
        data = data.join(month_dummies(data.index, spec.dummies))
    y = data.pop("dl_cpi")
    return y, sm.add_constant(data)


def fit(panels, cpi, spec: PTSpec):
    y, X = build(panels, cpi, spec)
    lags = newey_west_lags(len(y))
    return sm.OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": lags})


def cumulative(res, prefix: str, h: int, minus: str | None = None):
    names = list(res.params.index)
    w = np.zeros(len(names))
    for k in range(h + 1):
        w[names.index(f"{prefix}_L{k}")] += 1.0
        if minus:
            w[names.index(f"{minus}_L{k}")] -= 1.0
    t = res.t_test(w)
    return float(np.squeeze(t.effect)), float(np.squeeze(t.sd)), float(np.squeeze(t.pvalue))


def long_run(res, prefix: str):
    """Long-run pass-through sum(b)/(1 - rho) with a delta-method standard error."""
    names = list(res.params.index)
    idx = [names.index(f"{prefix}_L{k}") for k in range(MAX_H + 1)]
    r = names.index("cpi_L1")
    s, rho = res.params.iloc[idx].sum(), res.params.iloc[r]
    grad = np.zeros(len(names))
    grad[idx] = 1 / (1 - rho)
    grad[r] = s / (1 - rho) ** 2
    se = float(np.sqrt(grad @ res.cov_params().to_numpy() @ grad))
    return s / (1 - rho), se


def pt_table(res) -> pd.DataFrame:
    rows = []
    for h in HORIZONS:
        m, ms, mp = cumulative(res, "managed", h)
        f, fs, fp = cumulative(res, "float", h)
        d, ds, dp = cumulative(res, "float", h, minus="managed")
        rows.append({"horizon (months)": h, "managed": m, "managed se": ms, "managed p": mp,
                     "float": f, "float se": fs, "float p": fp, "difference p": dp})
    return pd.DataFrame(rows).set_index("horizon (months)")


def plot_paths(res, path) -> None:
    fig, ax = plt.subplots(figsize=(8, 4.6))
    hs = np.arange(MAX_H + 1)
    for prefix, label, color, style in [("managed", "Managed regime, 2008 to Jul 2015", MANAGED_COLOR, "--"),
                                        ("float", "Free float, from Aug 2015", FLOAT_COLOR, "-")]:
        est = np.array([cumulative(res, prefix, h)[:2] for h in hs])
        ax.fill_between(hs, est[:, 0] - 1.96 * est[:, 1], est[:, 0] + 1.96 * est[:, 1],
                        color=color, alpha=0.15, linewidth=0)
        ax.plot(hs, est[:, 0], color=color, linewidth=2, linestyle=style, marker="o", markersize=4, label=label)
        ax.annotate(f"{est[-1, 0]:.2f}", xy=(hs[-1], est[-1, 0]), xytext=(6, 0), textcoords="offset points",
                    va="center", fontsize=8, color=INK)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xticks(hs)
    ax.set_xlim(-0.3, MAX_H + 1)
    ax.set_title("Cumulative exchange-rate pass-through to Kazakhstan's CPI (95% Newey-West bands)",
                 fontsize=10, color=INK, loc="left")
    ax.set_xlabel("Months after the depreciation", fontsize=9, color=INK)
    ax.set_ylabel("% rise in CPI per 1% depreciation\nof the tenge against the dollar", fontsize=9, color=INK)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(exist_ok=True)
    FIGURES_DIR.mkdir(exist_ok=True)
    pd.set_option("display.float_format", "{:.4f}".format)
    pd.set_option("display.width", 200)
    pd.set_option("display.max_columns", None)

    panels = {how: build_monthly_panel(how) for how in ("last", "mean")}
    cpi = load_cpi()
    has_rub = "dl_rub" in panels["mean"]

    base = fit(panels, cpi, PTSpec("baseline"))
    table = pt_table(base)
    print(f"Baseline: n = {int(base.nobs)}, {base.model.data.row_labels[0]} to {base.model.data.row_labels[-1]}\n")
    print("=== cumulative pass-through, baseline ===")
    print(table, "\n")
    table.to_csv(RESULTS_DIR / "step2_passthrough_baseline.csv")

    names = list(base.params.index)
    R = np.vstack([np.eye(len(names))[names.index(n)] for n in names if n.startswith("m_")])
    season = base.wald_test(R, use_f=True, scalar=True)
    lb = acorr_ljungbox(base.resid, lags=[12], return_df=True)
    diag = pd.Series({
        "R2": base.rsquared,
        "month dummies jointly zero, p": float(season.pvalue),
        "Ljung-Box Q(12) p": float(lb["lb_pvalue"].iloc[0]),
    })
    print("=== diagnostics ===\n", diag, "\n")
    diag.to_frame("value").to_csv(RESULTS_DIR / "step2_diagnostics.csv")

    specs = [
        PTSpec("baseline"),
        PTSpec("end-of-month exchange rate", agg="last"),
        PTSpec("+ lagged inflation", inflation_lag=True),
        PTSpec("+ Brent lags 0-3", oil_control=True),
        PTSpec("2022 excluded (dummies)", dummies=YEAR_2022),
        PTSpec("Aug 2015 counted as managed", float_start="2015-09"),
        PTSpec("Aug 2015-Jul 2016 excluded (dummies)", dummies=FLOAT_EPISODE),
    ]
    if has_rub:
        specs.append(PTSpec("+ USD/RUB lags 0-3", rub_control=True))

    rows = []
    for spec in specs:
        r = fit(panels, cpi, spec)
        row = {"specification": spec.label}
        for h in (3, 12):
            m, _, mp = cumulative(r, "managed", h)
            f, _, fp = cumulative(r, "float", h)
            _, _, dp = cumulative(r, "float", h, minus="managed")
            row.update({f"managed h={h}": m, f"float h={h}": f, f"float p h={h}": fp, f"diff p h={h}": dp})
        if spec.inflation_lag:
            for prefix in ("managed", "float"):
                lr, se = long_run(r, prefix)
                row[f"{prefix} long-run"] = lr
                row[f"{prefix} long-run se"] = se
            row["rho (cpi_L1)"] = r.params["cpi_L1"]
        row["n"] = int(r.nobs)
        rows.append(row)
    robust = pd.DataFrame(rows).set_index("specification")
    print("=== robustness (cumulative pass-through at 3 and 12 months) ===")
    print(robust.to_string(na_rep=""))
    robust.to_csv(RESULTS_DIR / "step2_robustness.csv")

    plot_paths(base, FIGURES_DIR / "step2_passthrough_paths.png")
    print(f"\nTables saved to {RESULTS_DIR}, figure to {FIGURES_DIR}")


if __name__ == "__main__":
    main()
