"""
Phase 1 data-pipeline checks. Prints a report and writes audit/data_checks.txt.

    python audit/data_checks.py
"""

from __future__ import annotations

import io
import sys
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from data_prep import RAW_DIR, build_monthly_panel, load_cpi, load_daily  # noqa: E402
from step1_structural_break import COVID_MONTHS, DEVALUATION_MONTHS, POST_START, Spec, cumulative_effects, fit  # noqa: E402


def daily_report(name: str, s: pd.Series) -> None:
    d = s.index.to_series().diff().dt.days
    dow = s.index.dayofweek
    print(f"{name}: {len(s)} obs, {s.index.min().date()} to {s.index.max().date()}, "
          f"duplicates={s.index.duplicated().sum()}, non-positive={(s <= 0).sum()}, "
          f"max calendar gap={int(d.max())} days (at {d.idxmax().date()}), weekend obs={(dow >= 5).sum()}")
    per_month = s.resample("ME").count()
    per_month = per_month.loc["2004-12":"2025-12"]
    print(f"    obs per month 2004-12..2025-12: min={per_month.min()} (at {per_month.idxmin():%Y-%m}), "
          f"months with zero obs={(per_month == 0).sum()}")


def main() -> None:
    print("=== Raw daily series ===")
    series = {n: load_daily(n) for n in ("brent", "kzt", "rub")}
    for n, s in series.items():
        daily_report(n, s)

    print("\n=== Month-end alignment (date of the last observation used for each month) ===")
    last_dates = {}
    for n, s in series.items():
        ld = s.groupby(s.index.to_period("M")).apply(lambda x: x.index.max())
        last_dates[n] = ld.loc["2004-12":"2025-12"]
    ld = pd.DataFrame(last_dates)
    gap = (ld["kzt"] - ld["brent"]).dt.days
    print(f"kzt month-end date minus Brent month-end date (days): distribution {gap.value_counts().sort_index().to_dict()}")
    print("NBK publishes an official rate for every calendar day (weekend values repeat the previous "
          "business day). The NBK official rate dated d is set from KASE trading on the previous "
          "business day; the CBR rate dated d is likewise set on d-1. Month-end KZT and RUB values "
          "therefore lag Brent by roughly one trading day.")

    print("\n=== Effect of a one-day timing shift (KZT taken as the official rate dated the first day of the next month) ===")
    kzt = series["kzt"]
    nxt = kzt.resample("ME").last().copy()
    shifted = []
    for p in nxt.index:
        first_next = (p + pd.offsets.MonthBegin(1))
        v = kzt[kzt.index >= first_next]
        shifted.append(v.iloc[0] if len(v) else np.nan)
    alt = pd.Series(shifted, index=nxt.index.to_period("M")).loc["2004-12":"2025-12"]
    panel = build_monthly_panel("last", save=False)
    panel_alt = panel.copy()
    panel_alt["lvl_kzt"] = alt
    panel_alt["ln_kzt"] = np.log(alt)
    panel_alt["dl_kzt"] = 100 * np.log(alt).diff()
    for lab, p in (("as in paper", panel), ("next-day official rate", panel_alt)):
        r = fit(p, Spec("", 0))
        ce = cumulative_effects(r)
        print(f"  {lab:24s} pre {ce.iloc[0].estimate:+.3f}  post {ce.iloc[1].estimate:+.3f} "
              f"(se {ce.iloc[1].se_hac:.3f})  change {ce.iloc[2].estimate:+.3f} (p={ce.iloc[2].p_value:.4f})")

    print("\n=== Monthly panel ===")
    print(f"rows={len(panel)} ({panel.index.min()}..{panel.index.max()}); missing dl_* values: "
          f"{panel[['dl_brent','dl_kzt','dl_rub']].isna().sum().to_dict()} (first row has no change by construction)")
    print(f"units: dl_* = 100*log change. Example Mar 2020: Brent {panel.loc['2020-03','dl_brent']:.1f}, "
          f"USD/KZT {panel.loc['2020-03','dl_kzt']:.1f}")
    print(f"regime: POST_START={POST_START}; months with post=1: {(panel.index >= POST_START).sum()} of {len(panel)}")
    for m in DEVALUATION_MONTHS + COVID_MONTHS:
        print(f"  dummy month {m}: present={pd.Period(m,'M') in panel.index}, dl_kzt={panel.loc[m,'dl_kzt']:+.2f}, dl_brent={panel.loc[m,'dl_brent']:+.2f}")
    big = panel["dl_kzt"].abs().sort_values(ascending=False).head(8)
    print("largest |dl_kzt| months:", {str(k): round(v, 1) for k, v in big.items()})

    print("\n=== CPI ===")
    cpi_raw = pd.read_csv(RAW_DIR / "cpi_monthly.csv")
    cpi = load_cpi()
    print(f"rows={len(cpi_raw)}, {cpi.index.min()}..{cpi.index.max()}, duplicates={cpi.index.duplicated().sum()}, "
          f"missing months={len(pd.period_range(cpi.index.min(), cpi.index.max(), freq='M').difference(cpi.index))}")
    print("units: published % change on previous month (one decimal) converted to 100*log(1+x/100); "
          f"max rounding error from one-decimal publication = 0.05 pp per month")
    chained = (cpi_raw.groupby("year")["cpi_mom_pct"].apply(lambda x: (np.prod(1 + x / 100) - 1) * 100)).round(1)
    print("Dec/Dec inflation chained from monthly data:", chained.to_dict())

    print("\n=== Code issues found by inspection ===")
    print("1. step1 rolling_elasticity() removes devaluation months by row deletion before forming "
          "36-row windows: windows containing a deleted month span 37 calendar months, and the "
          "Newey-West covariance treats months either side of the gap as adjacent.")
    print("2. step2 'Aug 2015 - Jul 2016 excluded' dummies the CPI months only; the exchange-rate "
          "changes of that period still enter CPI months up to Jul 2017 through lags 1-12.")
    print("3. All p-values use the normal distribution (statsmodels use_t=False) with the HAC rule "
          "floor(4(T/100)^(2/9)); sub-samples of 12 months get 2 HAC lags.")
    print("4. Table A1 note reports the long-run float SE as 0.060; recomputed 0.0595 (0.059 as in Table 4).")


if __name__ == "__main__":
    buf = io.StringIO()
    with redirect_stdout(buf):
        main()
    out = buf.getvalue()
    print(out)
    (ROOT / "audit" / "data_checks.txt").write_text(out)
