"""
Global financial controls: US dollar indices and the VIX.

Files (see data/SOURCES.md for provenance and licensing):

    data/raw/fred_DTWEXBGS_monthly_{eop,avg}.csv   Fed nominal broad dollar index (Jan 2006=100), 2006-
    data/raw/fred_DTWEXB_monthly_{eop,avg}.csv     Fed trade-weighted broad index (old basket), 1995-2019
    data/raw/fred_DTWEXEMEGS_monthly_{eop,avg}.csv Fed dollar index vs emerging-market currencies, 2006-
    data/external/fred_VIXCLS_monthly_{eop,avg}.csv CBOE VIX via FRED (copyrighted: not committed)
    data/external/yahoo_DXY_daily.csv               ICE US Dollar Index via Yahoo (not committed)

Run `python src/global_data.py --fetch` to download the external files (needs internet;
checksums are compared with data/external/MANIFEST.json where present).

All controls enter as 100 * monthly log changes, like the other series. The broad dollar
series splices the old DTWEXB log changes (to Jan 2006) with DTWEXBGS log changes (from
Feb 2006); in their 2006-2019 overlap the two sets of month-end changes correlate at 0.997.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

from data_prep import RAW_DIR, ROOT

EXT_DIR = ROOT / "data" / "external"
SPLICE_MONTH = pd.Period("2006-02", "M")  # first month whose change comes from DTWEXBGS

FRED_URL = "https://fred.stlouisfed.org/graph/fredgraph.csv?id={id}&cosd=2004-01-01&coed=2025-12-31&fq=Monthly&fam={fam}"
YAHOO_URL = ("https://query1.finance.yahoo.com/v8/finance/chart/DX-Y.NYB?"
             "period1=1072915200&period2=1767225600&interval=1d")


def _fred_monthly(path: Path) -> pd.Series:
    df = pd.read_csv(path)
    col = [c for c in df.columns if c != "observation_date"][0]
    s = pd.to_numeric(df[col], errors="coerce")
    s.index = pd.PeriodIndex(pd.to_datetime(df["observation_date"]), freq="M")
    return s.dropna()


def _dl(s: pd.Series) -> pd.Series:
    return 100 * np.log(s).diff()


def dxy_monthly(how: str) -> pd.Series | None:
    """ICE DXY from Yahoo daily closes. Yahoo dates can be shifted by one day around the
    session start, so the monthly average ('avg') is the preferred aggregation."""
    path = EXT_DIR / "yahoo_DXY_daily.csv"
    if not path.exists():
        return None
    d = pd.read_csv(path, parse_dates=["date"]).dropna().drop_duplicates("date", keep="last")
    s = d.set_index("date")["close"].sort_index()
    m = s.resample("ME").last() if how == "eop" else s.resample("ME").mean()
    m.index = m.index.to_period("M")
    return m


def load_global(how: str = "eop") -> pd.DataFrame:
    """
    Monthly controls as 100*log changes, indexed by month.
    how="eop" (end of month, matches the end-of-month panel) or "avg" (monthly average).

    Columns: dl_usd (spliced broad dollar), dl_usd_em (EM dollar index, 2006-02 on),
    dl_vix, vix (level), dl_dxy (ICE DXY, if the external file is present).
    """
    if how not in {"eop", "avg"}:
        raise ValueError("how must be 'eop' or 'avg'")
    old = _fred_monthly(RAW_DIR / f"fred_DTWEXB_monthly_{how}.csv")
    new = _fred_monthly(RAW_DIR / f"fred_DTWEXBGS_monthly_{how}.csv")
    dl_old, dl_new = _dl(old), _dl(new)
    usd = pd.concat([dl_old[dl_old.index < SPLICE_MONTH], dl_new[dl_new.index >= SPLICE_MONTH]])
    out = {"dl_usd": usd, "dl_usd_em": _dl(_fred_monthly(RAW_DIR / f"fred_DTWEXEMEGS_monthly_{how}.csv"))}
    vix_path = EXT_DIR / f"fred_VIXCLS_monthly_{how}.csv"
    if vix_path.exists():
        vix = _fred_monthly(vix_path)
        out["vix"] = vix
        out["dl_vix"] = _dl(vix)
    dxy = dxy_monthly(how)
    if dxy is not None:
        out["dl_dxy"] = _dl(dxy)
    df = pd.DataFrame(out)
    df.index.name = "month"
    return df


def add_global(panel: pd.DataFrame, how: str = "eop") -> pd.DataFrame:
    return panel.join(load_global(how), how="left")


def fetch(force: bool = False) -> None:
    """Download the external (not redistributed) files and check them against MANIFEST.json."""
    EXT_DIR.mkdir(parents=True, exist_ok=True)
    manifest_path = EXT_DIR / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text())["files"] if manifest_path.exists() else {}
    targets = {f"fred_VIXCLS_monthly_{fam}.csv": FRED_URL.format(id="VIXCLS", fam=fam) for fam in ("eop", "avg")}
    for name, url in targets.items():
        path = EXT_DIR / name
        if path.exists() and not force:
            continue
        with urllib.request.urlopen(url, timeout=60) as r:
            data = r.read()
        path.write_bytes(data)
        digest = hashlib.sha256(data).hexdigest()
        ref = manifest.get(name, {}).get("sha256")
        status = "matches manifest" if ref == digest else "DIFFERS from manifest (data revised?)" if ref else "no manifest entry"
        print(f"{name}: {len(data)} bytes, sha256 {digest[:12]}... {status}")
    print("ICE DXY: download manually from", YAHOO_URL,
          "and convert to data/external/yahoo_DXY_daily.csv (columns date,close); see data/SOURCES.md.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if a.fetch:
        fetch(a.force)
    g = load_global("eop")
    print(g.describe().round(2).to_string())
    print("coverage:", {c: f"{g[c].first_valid_index()}..{g[c].last_valid_index()}" for c in g})
