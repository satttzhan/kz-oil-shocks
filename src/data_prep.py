"""
Load raw daily series and build the monthly panel used in every step.

Expected files in data/raw/ (see README.md for where to download them):

    brent_daily.csv    FRED export of DCOILBRENTEU
                       columns: observation_date (or DATE), DCOILBRENTEU
    usdkzt_daily.csv   official NBK rate, tenge per US dollar
                       columns: date, usdkzt
    usdrub_daily.csv   OPTIONAL, official CBR rate, roubles per US dollar
                       columns: date, usdrub
    brent_imf_monthly.csv  OPTIONAL, FRED export of POILBREUSDM (IMF global
                       price of Brent, monthly average); used by how="imf"

Dates may be ISO (2015-08-20) or day-first (20.08.2015); decimals may use a
comma (185,40). Missing values ("." in older FRED files, empty cells) are dropped.

Every *_dl column is a monthly log change in percent:
    dl_x[t] = 100 * (ln x[t] - ln x[t-1])
which is approximately the % change and is the right input for regressions
(levels of trending series give spurious correlations).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
PROCESSED_DIR = ROOT / "data" / "processed"

# Months kept for analysis. The level in SAMPLE_START is used only to compute
# the first monthly change (January 2005). Months after SAMPLE_END, including
# any incomplete current month, are dropped.
SAMPLE_START = "2004-12"
SAMPLE_END = "2025-12"

# file name -> (date column candidates, value column, short name)
SOURCES = {
    "brent": ("brent_daily.csv", ["observation_date", "DATE", "date"], "DCOILBRENTEU"),
    "kzt": ("usdkzt_daily.csv", ["date"], "usdkzt"),
    "rub": ("usdrub_daily.csv", ["date"], "usdrub"),
}
REQUIRED = ("brent", "kzt")


def _parse_dates(raw: pd.Series) -> pd.DatetimeIndex:
    """Parse ISO dates as-is and anything else as day-first (NBK/CBR style)."""
    text = raw.astype(str).str.strip()
    if text.str.match(r"^\d{4}-\d{2}-\d{2}").all():
        return pd.DatetimeIndex(pd.to_datetime(text, format="%Y-%m-%d"))
    return pd.DatetimeIndex(pd.to_datetime(text, dayfirst=True))


def _parse_numbers(raw: pd.Series) -> pd.Series:
    """Turn '185,40', ' 1 234.5', '.' and '' into floats (NaN if not a number)."""
    text = (
        raw.astype(str)
        .str.replace(" ", "", regex=False)
        .str.replace(" ", "", regex=False)
        .str.replace(",", ".", regex=False)
    )
    return pd.to_numeric(text, errors="coerce")


def load_daily(name: str, raw_dir: Path = RAW_DIR) -> pd.Series | None:
    """Return a clean daily series, or None if an optional file is missing."""
    filename, date_candidates, value_col = SOURCES[name]
    path = raw_dir / filename
    if not path.exists():
        if name in REQUIRED:
            raise FileNotFoundError(f"Missing {path}. See README.md for the expected format.")
        return None

    df = pd.read_csv(path, dtype=str)
    df.columns = [c.strip() for c in df.columns]
    date_col = next((c for c in date_candidates if c in df.columns), None)
    if date_col is None or value_col not in df.columns:
        raise ValueError(
            f"{path.name}: expected a date column {date_candidates} and a value column "
            f"'{value_col}', found {list(df.columns)}"
        )

    series = pd.Series(_parse_numbers(df[value_col]).values, index=_parse_dates(df[date_col]), name=name)
    series = series.dropna().sort_index()
    series = series[~series.index.duplicated(keep="last")]
    if (series <= 0).any():
        raise ValueError(f"{path.name}: non-positive values cannot be logged.")
    return series


def to_monthly(daily: pd.Series, how: str = "last") -> pd.Series:
    """
    Aggregate daily data to months.

    how="last": last trading day of the month (end-of-period). Preferred for
                regressions on changes: monthly averages smooth the data and
                mechanically create autocorrelation in their changes.
    how="mean": monthly average. Used as a robustness check.
    """
    if how not in {"last", "mean"}:
        raise ValueError("how must be 'last' or 'mean'")
    grouped = daily.resample("ME")
    monthly = grouped.last() if how == "last" else grouped.mean()
    monthly.index = monthly.index.to_period("M")
    return monthly


def load_imf_brent(raw_dir: Path = RAW_DIR) -> pd.Series | None:
    """IMF monthly Brent price (FRED POILBREUSDM), indexed by month; None if absent."""
    path = raw_dir / "brent_imf_monthly.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    series = pd.Series(df["POILBREUSDM"].astype(float).to_numpy(),
                       index=pd.PeriodIndex(pd.to_datetime(df["observation_date"]), freq="M"), name="brent")
    return series.sort_index()


def build_monthly_panel(
    how: str = "last",
    raw_dir: Path = RAW_DIR,
    start: str = SAMPLE_START,
    end: str = SAMPLE_END,
    save: bool = True,
) -> pd.DataFrame:
    """
    Monthly panel with log levels (ln_*) and monthly log changes in % (dl_*).

    how="last": end-of-month values; how="mean": monthly averages;
    how="imf": IMF monthly Brent with monthly-average exchange rates (robustness).
    """
    columns = {}
    for name in SOURCES:
        if how == "imf" and name == "brent":
            imf = load_imf_brent(raw_dir)
            if imf is None:
                raise FileNotFoundError("how='imf' needs data/raw/brent_imf_monthly.csv")
            monthly = imf.loc[pd.Period(start, "M"): pd.Period(end, "M")]
        else:
            daily = load_daily(name, raw_dir)
            if daily is None:
                continue
            monthly = to_monthly(daily, "mean" if how == "imf" else how)
            monthly = monthly.loc[pd.Period(start, "M"): pd.Period(end, "M")]
        columns[f"lvl_{name}"] = monthly
        columns[f"ln_{name}"] = np.log(monthly)
        columns[f"dl_{name}"] = 100 * np.log(monthly).diff()

    panel = pd.DataFrame(columns)
    # keep months where both core series exist
    panel = panel.dropna(subset=["lvl_brent", "lvl_kzt"])
    panel.index.name = "month"

    if save:
        PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
        panel.to_csv(PROCESSED_DIR / f"monthly_panel_{how}.csv")
    return panel


def load_cpi(raw_dir: Path = RAW_DIR) -> pd.Series:
    """
    Monthly CPI inflation from data/raw/cpi_monthly.csv (columns year, month,
    cpi_mom_pct), returned as a monthly log change in percent so that it is on
    the same scale as the dl_* columns: 100 * ln(1 + cpi_mom_pct / 100).
    """
    df = pd.read_csv(raw_dir / "cpi_monthly.csv")
    idx = pd.PeriodIndex([pd.Period(year=y, month=m, freq="M") for y, m in zip(df["year"], df["month"])])
    series = pd.Series(100 * np.log1p(df["cpi_mom_pct"].to_numpy() / 100), index=idx, name="dl_cpi")
    series.index.name = "month"
    return series.sort_index()


if __name__ == "__main__":
    for how in ("last", "mean"):
        p = build_monthly_panel(how)
        print(f"[{how}] {len(p)} months, {p.index.min()} to {p.index.max()}, columns: {list(p.columns)}")
