# Data sources, coverage and licensing

All files in `data/raw/` are committed and their SHA-256 checksums are in `data/CHECKSUMS.sha256`
(`sha256sum -c data/CHECKSUMS.sha256`). Files in `data/external/` are **not** committed because their
licences do not allow redistribution; `python src/global_data.py --fetch` downloads them and compares
them with `data/external/MANIFEST.json` (URLs, SHA-256, retrieval time 2026-12-04 20:04 UTC).

| File | Series | Provider | Coverage used | Frequency | Licence / redistribution |
|---|---|---|---|---|---|
| `raw/brent_daily.csv` | Brent spot, USD/bbl (DCOILBRENTEU) | U.S. EIA via FRED | 2004-12 – 2025-12 | daily | U.S. government data, public domain |
| `raw/brent_imf_monthly.csv` | Global price of Brent (POILBREUSDM) | IMF via FRED | 2004-12 – 2025-12 | monthly average | IMF data, free reuse with attribution |
| `raw/usdkzt_daily.csv` | Official USD/KZT rate | National Bank of Kazakhstan | 2004-12 – 2025-12 | daily (calendar days) | public statistics, attribution |
| `raw/usdrub_daily.csv` | Official USD/RUB rate | Bank of Russia | 2004-12 – 2025-12 | daily (business days) | public statistics, attribution |
| `raw/cpi_monthly.csv` | CPI, % change on previous month | Bureau of National Statistics, Kazakhstan | 2008-01 – 2025-12 | monthly | public statistics, attribution |
| `raw/policy_rate_decisions.csv` | Refinancing / base rate decisions | National Bank of Kazakhstan | 2004 – 2025 | event | public statistics, attribution |
| `raw/worldbank_annual.csv` | WDI indicators | World Bank | 2005 – 2024 | annual | CC BY 4.0 |
| `raw/worldbank_oil_rents.csv` | Oil rents, % of GDP (NY.GDP.PETR.RT.ZS), Kazakhstan | World Bank WDI API, retrieved 5 Dec 2026 | 2005 – 2021 | annual | CC BY 4.0 |
| `raw/fred_DTWEXBGS_*` | Nominal broad U.S. dollar index (Jan 2006 = 100) | Federal Reserve Board H.10 via FRED | 2006-01 – 2025-12 | daily; monthly end-of-period and average | Federal Reserve data, public domain |
| `raw/fred_DTWEXB_*` | Trade-weighted broad dollar index (discontinued 2020) | Federal Reserve Board H.10 via FRED | 1995 – 2019 (used to Jan 2006) | as above | public domain |
| `raw/fred_DTWEXEMEGS_*` | Nominal emerging-market economies dollar index | Federal Reserve Board H.10 via FRED | 2006-01 – 2025-12 | as above | public domain |
| `external/fred_VIXCLS_*` | CBOE Volatility Index, close | Cboe Global Markets via FRED | 2004-01 – 2025-12 | daily; monthly end-of-period and average | © Cboe; FRED shows it "with permission"; **not redistributed** |
| `external/yahoo_DXY_daily.csv` | ICE U.S. Dollar Index (DX-Y.NYB), close | ICE Futures U.S. via Yahoo Finance | 2004-01 – 2025-12 | daily | proprietary (ICE); Yahoo terms forbid redistribution; **optional**, not redistributed |

## Notes on construction

* **Broad dollar (`dl_usd`)**: 100 × monthly log change of DTWEXB up to January 2006 and of DTWEXBGS
  from February 2006. In the 2006–2019 overlap the two series' monthly changes correlate at 0.997.
  Only log changes are spliced, so the different base years do not matter.
* **VIX (`dl_vix`)**: 100 × monthly log change. The level is also loaded (`vix`).
* **DXY (`dl_dxy`)**: Yahoo daily dates can be shifted by one day around the session start, and the
  download contains 24 duplicated dates and about 52 blank rows a year; duplicates are dropped (last kept)
  and the **monthly average** is used. The monthly-average DXY change correlates 0.867 with the Fed broad
  index. DXY is a six-currency, euro-dominated index, so the Fed broad index is the main dollar control.
  If the file is absent, `step4_robustness.py` skips the DXY rows.
* **Timing**: the NBK (and CBR) official rate dated *d* is set from trading on the previous business day,
  so month-end KZT and RUB lag Brent by about one trading day. Using the official rate dated the first
  day of the next month leaves the headline results unchanged (`audit/data_checks.txt`).
* **Aggregation**: end-of-month (`how="last"`) panels use end-of-period FRED controls; monthly-average
  panels (`"mean"`, `"imf"`) use monthly-average controls.
