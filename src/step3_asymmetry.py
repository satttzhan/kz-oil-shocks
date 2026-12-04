"""
Step 3. Does the tenge react differently to oil falls and oil rises, or to large
and small oil moves?

Sign split (Mork, 1989):
    oil_pos[t] = max(dl_brent[t], 0)      oil_neg[t] = min(dl_brent[t], 0)
    dl_kzt[t] = a + sum_k bp_k*oil_pos[t-k] + sum_k bn_k*oil_neg[t-k] + dummies + e[t]

    bn = response to a fall: oil -10% moves USD/KZT by -10*bn %
    bp = response to a rise
    Symmetry test: H0  sum(bp) = sum(bn)

Size split (are big moves different from everyday noise?):
    oil_large[t] = dl_brent[t] if |dl_brent[t]| > c, else 0
    oil_small[t] = dl_brent[t] if |dl_brent[t]| <= c, else 0
    Test: H0  sum(b_large) = sum(b_small)
    c = 10% (about one standard deviation of monthly Brent changes), with 7.5% and 15% as checks.

The main sample is the free float (Sep 2015 to Dec 2025): before the float the
tenge barely moved with oil, so there is little to split. Standard errors are
Newey-West (HAC). Monthly data: few months have large oil moves, so these
tests have limited power; the counts are reported next to every estimate.

Run from the repository root:
    python src/step3_asymmetry.py
"""

from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm

from data_prep import build_monthly_panel
from step1_structural_break import (
    COVID_MONTHS, DEVALUATION_MONTHS, FIGURES_DIR, FLOAT_MONTH, GRID, INK, MUTED, POST_START,
    RESULTS_DIR, lag_block, month_dummies, newey_west_lags,
)

RISE_COLOR = "#257de0"   # single series colour


def split_oil(x: pd.Series, kind: str, threshold: float) -> dict[str, pd.Series]:
    if kind == "sign":
        return {"rise": x.clip(lower=0), "fall": x.clip(upper=0)}
    if kind == "size":
        big = x.abs() > threshold
        return {"small": x.where(~big, 0.0), "large": x.where(big, 0.0)}
    raise ValueError(kind)


@dataclass
class SplitSpec:
    label: str
    kind: str = "sign"                     # "sign" or "size"
    lags: int = 0
    threshold: float = 10.0                # only for kind="size"
    window: str = "post"                   # "post" or "pre"
    dummies: list[str] = field(default_factory=list)
    rub_control: bool = False
    agg: str = "last"


def fit_split(panels: dict[str, pd.DataFrame], spec: SplitSpec):
    panel = panels[spec.agg]
    sub = panel.loc[POST_START:] if spec.window == "post" else panel.loc[: FLOAT_MONTH - 1]
    parts = split_oil(sub["dl_brent"], spec.kind, spec.threshold)

    X = pd.concat([lag_block(s, spec.lags, name) for name, s in parts.items()], axis=1)
    if spec.rub_control:
        X = X.join(lag_block(sub["dl_rub"], spec.lags, "rub"))
    dummies = list(spec.dummies) + (DEVALUATION_MONTHS[:2] if spec.window == "pre" else [])
    if dummies:
        X = X.join(month_dummies(sub.index, dummies))

    data = pd.concat([sub["dl_kzt"], X], axis=1).dropna()
    data = data.loc[:, (data != 0).any(axis=0)]
    y = data.pop("dl_kzt")
    X = sm.add_constant(data)
    res = sm.OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": newey_west_lags(len(y))})
    return res, parts, y.index


def summarize(res, parts: dict[str, pd.Series], index: pd.PeriodIndex, spec: SplitSpec) -> dict:
    names = list(res.params.index)
    a, b = list(parts)  # ("rise","fall") or ("small","large")

    def weights(part, sign=1.0):
        w = np.zeros(len(names))
        for k in range(spec.lags + 1):
            col = f"{part}_L{k}"
            if col in names:
                w[names.index(col)] = sign
        return w

    ta, tb = res.t_test(weights(a)), res.t_test(weights(b))
    diff = res.t_test(weights(a) - weights(b))
    in_sample = parts[b].reindex(index)
    excluded = [pd.Period(m, "M") for m in spec.dummies]
    in_sample = in_sample[~in_sample.index.isin(excluded)]
    return {
        "specification": spec.label,
        "A": a, "coef A": float(np.squeeze(ta.effect)), "se A": float(np.squeeze(ta.sd)),
        "p A": float(np.squeeze(ta.pvalue)),
        "B": b, "coef B": float(np.squeeze(tb.effect)), "se B": float(np.squeeze(tb.sd)),
        "p B": float(np.squeeze(tb.pvalue)),
        "equal p": float(np.squeeze(diff.pvalue)),
        "months with B != 0": int((in_sample != 0).sum()),
        "n": int(res.nobs),
    }


def plot_coefficients(table: pd.DataFrame, path) -> None:
    """Dot-and-whisker plot (95% Newey-West intervals) of the key split estimates."""
    picks = [
        ("Oil rises", "sign, K=0", "A"),
        ("Oil falls", "sign, K=0", "B"),
        ("Oil rises, excl. Mar-May 2020", "sign, K=0, dummies Mar-May 2020", "A"),
        ("Oil falls, excl. Mar-May 2020", "sign, K=0, dummies Mar-May 2020", "B"),
        (None, None, None),
        ("Small moves (|change| <= 10%)", "size c=10, K=0", "A"),
        ("Large moves (|change| > 10%)", "size c=10, K=0", "B"),
        ("Large moves, excl. Mar-May 2020", "size c=10, K=0, dummies Mar-May 2020", "B"),
        ("Large moves, + USD/RUB control", "size c=10, K=0, + USD/RUB", "B"),
    ]
    picks = [p for p in picks if p[1] is None or p[1] in table.index]
    fig, ax = plt.subplots(figsize=(8, 4.8))
    labels, y = [], 0
    for label, spec, part in reversed(picks):
        if spec is None:
            y += 0.6
            continue
        est, se = table.loc[spec, f"coef {part}"], table.loc[spec, f"se {part}"]
        ax.plot([est - 1.96 * se, est + 1.96 * se], [y, y], color=RISE_COLOR, linewidth=2, solid_capstyle="round")
        ax.plot(est, y, "o", color=RISE_COLOR, markersize=7, markeredgecolor="white", markeredgewidth=1.5)
        ax.annotate(f"{est:.3f}", xy=(est, y), xytext=(0, 7), textcoords="offset points",
                    ha="center", fontsize=8, color=INK)
        labels.append((y, label))
        y += 1
    ax.set_yticks([p for p, _ in labels], [l for _, l in labels], fontsize=9, color=INK)
    ax.axvline(0, color=MUTED, linewidth=0.9)
    ax.set_xlabel("% change in USD/KZT per 1% change in Brent (95% Newey-West interval)", fontsize=9, color=INK)
    ax.set_title("Free float, Sep 2015 to Dec 2025: which oil moves move the tenge?",
                 fontsize=10, color=INK, loc="left")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(axis="x", colors=MUTED, labelsize=9)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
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
    try:
        panels["imf"] = build_monthly_panel("imf")
    except FileNotFoundError:
        pass
    has_rub = "dl_rub" in panels["last"]

    post = panels["last"].loc[POST_START:, "dl_brent"].dropna()
    print(f"Post-float Brent monthly changes: sd = {post.std():.1f}%, "
          f"falls = {(post < 0).sum()}, rises = {(post > 0).sum()}, "
          f"|change| > 10%: {(post.abs() > 10).sum()} months\n")

    specs = [
        SplitSpec("sign, K=0"),
        SplitSpec("sign, K=0, dummies Mar-May 2020", dummies=COVID_MONTHS),
        SplitSpec("sign, K=3", lags=3),
        SplitSpec("sign, K=3, dummies Mar-May 2020", lags=3, dummies=COVID_MONTHS),
        SplitSpec("sign, K=0, monthly averages", agg="mean"),
        SplitSpec("sign, K=0, pre-float window", window="pre"),
        SplitSpec("size c=10, K=0", kind="size"),
        SplitSpec("size c=10, K=0, dummies Mar-May 2020", kind="size", dummies=COVID_MONTHS),
        SplitSpec("size c=7.5, K=0", kind="size", threshold=7.5),
        SplitSpec("size c=15, K=0", kind="size", threshold=15.0),
    ]
    if "imf" in panels:
        specs += [
            SplitSpec("sign, K=0, IMF monthly Brent", agg="imf"),
            SplitSpec("size c=10, K=0, IMF monthly Brent", kind="size", agg="imf"),
            SplitSpec("size c=10, K=0, IMF monthly Brent, dummies Mar-May 2020", kind="size", agg="imf",
                      dummies=COVID_MONTHS),
        ]
    if has_rub:
        specs += [
            SplitSpec("sign, K=0, + USD/RUB", rub_control=True),
            SplitSpec("sign, K=0, + USD/RUB, dummies Mar-May 2020", rub_control=True, dummies=COVID_MONTHS),
            SplitSpec("size c=10, K=0, + USD/RUB", kind="size", rub_control=True),
        ]

    rows = []
    for spec in specs:
        res, parts, index = fit_split(panels, spec)
        rows.append(summarize(res, parts, index, spec))

    table = pd.DataFrame(rows).set_index("specification")
    print(table.to_string())
    table.to_csv(RESULTS_DIR / "step3_asymmetry.csv")
    plot_coefficients(table, FIGURES_DIR / "step3_coefficients.png")
    print(f"\nTable saved to {RESULTS_DIR}, figure to {FIGURES_DIR}")


if __name__ == "__main__":
    main()
