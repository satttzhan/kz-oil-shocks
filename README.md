# Oil Shocks and the Tenge after the 2015 Float

Replication code and data for the paper **"Oil Shocks and the Tenge after the 2015 Float: Exchange-Rate Sensitivity and Pass-Through in Kazakhstan"** by Satzhan Sekenov (Nazarbayev Intellectual School, Almaty). The first version of the paper was written in the Lumiere Research Scholar Program (2026).

## Main results (monthly data, 2005-2025)

- Under the managed regime the tenge barely moved with oil. Averaged over the float (Sep 2015-Dec 2025), a 10% fall in Brent coincides with a depreciation of about 1% in the same month.
- That average comes almost entirely from two episodes: the first year of the float and the oil collapse of March-May 2020. Since 2021 there is no negative monthly relationship between oil and the tenge.
- Outside those episodes the tenge still responds to large oil moves (above 10% a month), by about 0.5% per 10% move; there is no robust evidence that falls matter more than rises.
- About 12% of a depreciation reaches consumer prices after a year under the float (peak 15% after three months); no pass-through is detectable under the managed regime.

![Cumulative pass-through to the CPI](figures/step2_passthrough_paths.png)

## Repository structure

```
data/raw/        raw data files (all public sources, see below)
src/             analysis code
  data_prep.py              loads raw files, builds the monthly panel
  step1_structural_break.py oil -> tenge elasticity before and after the float (Figures 3-4)
  step2_passthrough.py      exchange-rate pass-through to the CPI (Figure 6)
  step3_asymmetry.py        oil falls vs rises, large vs small moves (Figure 5)
  figures_background.py     descriptive figures for Section 2 (Figures 1-2)
  paper_tables.py           prints every table and in-text estimate of the paper (Tables 1-4, A1)
figures/         figures used in the paper
```

## Data (`data/raw/`)

| File | Source | Columns |
|---|---|---|
| `brent_daily.csv` | FRED, series `DCOILBRENTEU` (EIA Brent spot price) | `observation_date`, `DCOILBRENTEU` |
| `usdkzt_daily.csv` | National Bank of Kazakhstan, official USD rate | `date`, `usdkzt` |
| `usdrub_daily.csv` | Bank of Russia, official USD rate | `date`, `usdrub` |
| `cpi_monthly.csv` | Bureau of National Statistics of Kazakhstan, CPI, % change to previous month, 2008-2025 | `year`, `month`, `cpi_mom_pct`, `source` |
| `brent_imf_monthly.csv` | FRED, series `POILBREUSDM` (IMF global price of Brent, monthly average); robustness check | `observation_date`, `POILBREUSDM` |
| `worldbank_annual.csv` | World Bank WDI: fuel exports (% of merchandise exports), current account (% of GDP); Section 2 figures | `year`, `fuel_exports_pct`, `current_account_pct_gdp` |
| `policy_rate_decisions.csv` | NBK refinancing rate (2003-2013) and base rate decisions (from September 2015) | `date`, `rate_pct`, `type`, `source` |

## How to reproduce

Requires Python 3.10 or newer.

```bash
pip install -r requirements.txt
python src/step1_structural_break.py
python src/step2_passthrough.py
python src/step3_asymmetry.py
python src/figures_background.py
python src/paper_tables.py        # all tables of the paper, also saved to results/paper_tables.txt
```

Tables are written to `results/` and figures to `figures/`. Each script prints its tables to the screen as well.

## Robustness audit (branch `robustness-audit`)

The branch adds an audit of the baseline results without changing them:

* `REPLICATION_AUDIT.md`: every number in the manuscript recomputed; data and code checks.
* `ROBUSTNESS_REPORT.md`: global dollar, VIX and rouble controls; HAC bandwidths; bootstrap; influence;
  rolling windows; sup-Wald and Chow tests; asymmetry grid; distributed-lag vs ADL pass-through.
* `REFERENCES_AUDIT.md`: DOIs, and whether each reference supports its sentence.
* `MANUSCRIPT_REVISION_REPORT.md`: which claims to retain, weaken or correct.
* Code: `src/econ_utils.py` (calendar-time HAC, block bootstrap, sup-Wald critical values),
  `src/global_data.py` and `src/step4_robustness.py`. Tests are in `tests/`.
* Data provenance and licences: `data/SOURCES.md`. Checksums: `data/CHECKSUMS.sha256`.

```bash
pip install -r requirements.lock
python src/global_data.py --fetch   # VIX (not redistributed)
./run_all.sh                         # everything, then pytest
```

## Methods in brief

All variables enter as monthly log changes in percent. Model 1 regresses the change in USD/KZT on the change in Brent, with every coefficient allowed to differ after September 2015 and single-month dummies for the devaluations of February 2009, February 2014 and August 2015. Model 2 splits oil changes by sign (Mork, 1989) and by size. Model 3 regresses monthly CPI inflation on current and 12 lagged exchange-rate changes, split by regime, with month-of-year dummies. Standard errors are Newey-West (HAC). Every model is re-estimated with alternative lags, aggregation, controls for the rouble and oil, and with the largest episodes removed.

## Citation

Sekenov, S. (2026). Oil Shocks and the Tenge after the 2015 Float: Exchange-Rate Sensitivity and Pass-Through in Kazakhstan. Working paper.

## License

Code: MIT License. Data files are taken from the public sources listed above and remain subject to their terms.
