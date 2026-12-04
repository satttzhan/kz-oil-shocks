# Oil Shocks and the Tenge after the 2015 Float

Replication code and data for the paper **"Oil Shocks and the Tenge after the 2015 Float: Exchange-Rate Sensitivity and Pass-Through in Kazakhstan"** by Satzhan Sekenov (Nazarbayev Intellectual School, Almaty). The first version of the paper was written in the Lumiere Research Scholar Program (2026).

## Main results (monthly data, 2005-2025)

- Since the August 2015 float, a 10% fall in Brent weakens the tenge by about 1% within the same month; under the managed regime the tenge barely moved.
- The response is concentrated in months with large oil moves (above 10%) and is the same for oil falls and rises.
- About 12-15% of a depreciation reaches consumer prices within a year under the float.
- Much of the statistical precision comes from the 2015-16 float and the March 2020 oil collapse; the paper reports every result with and without them.

![Cumulative pass-through to the CPI](figures/step2_passthrough_paths.png)

## Repository structure

```
data/raw/        raw data files (all public sources, see below)
src/             analysis code
  data_prep.py              loads raw files, builds the monthly panel
  step1_structural_break.py oil -> tenge elasticity before and after the float (Table 1, Figures 3-4)
  step2_passthrough.py      exchange-rate pass-through to the CPI (Table 3, Table A1, Figure 6)
  step3_asymmetry.py        oil falls vs rises, large vs small moves (Table 2, Figure 5)
  figures_background.py     descriptive figures for Section 2 (Figures 1-2)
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
```

Tables are written to `results/` and figures to `figures/`. Each script prints its tables to the screen as well.

## Methods in brief

All variables enter as monthly log changes in percent. Model 1 regresses the change in USD/KZT on the change in Brent, with every coefficient allowed to differ after September 2015 and single-month dummies for the devaluations of February 2009, February 2014 and August 2015. Model 2 splits oil changes by sign (Mork, 1989) and by size. Model 3 regresses monthly CPI inflation on current and 12 lagged exchange-rate changes, split by regime, with month-of-year dummies. Standard errors are Newey-West (HAC). Every model is re-estimated with alternative lags, aggregation, controls for the rouble and oil, and with the largest episodes removed.

## Citation

Sekenov, S. (2026). Oil Shocks and the Tenge after the 2015 Float: Exchange-Rate Sensitivity and Pass-Through in Kazakhstan. Working paper.

## License

Code: MIT License. Data files are taken from the public sources listed above and remain subject to their terms.
