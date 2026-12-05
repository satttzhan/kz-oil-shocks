# Robustness report (Phases 2–5)

All estimates come from `python src/step4_robustness.py` and are stored in `results/robustness/*.csv`
(the log is `results/robustness/step4_log.txt`). Figures are in `figures/robustness/`. Unless stated
otherwise, the dependent variable is 100 × Δln USD/KZT (a positive value means the tenge weakened), the
sample is the end-of-month panel, and standard errors are Newey–West (Bartlett kernel) computed in calendar
time with the paper's bandwidth rule. p-values are two-sided and normal-based, as in the paper.
"Dummies" are single-month indicators.

**Bottom line.**

* The **average** post-float oil elasticity (≈ −0.1) and the **change** at the float survive every global
  control.
* Outside the first year of the float and spring 2020, the oil–tenge link is weak and its significance
  depends on the control set, the bandwidth and the window.
* The claim that the link **"disappeared in 2021"** is only partly supported:
  * 2021–25 estimates are close to zero and reject the full-float average of −0.105;
  * once the two episodes are neutralised, formal tests find **no reliable break in 2021**;
  * 2021–25 confidence intervals still admit elasticities of about −0.05.
* Pass-through to the CPI (≈ 0.12–0.13 after a year) is robust to lag length and to modelling inflation
  persistence. It is, however, identified mainly by the 2015–16 depreciation.

---

## 2. Global financial controls

**Data**: the Fed broad dollar index (H.10, public domain), VIX (Cboe, via FRED) and ICE DXY (via Yahoo,
optional). Provenance, coverage and licences are in `data/SOURCES.md`.

**Design**:
* Every control enters Model 1 with its own pre- and post-float coefficient (control × post).
* Specifications are compared on one **identical sample**, Feb 2005 – Dec 2025 (n = 251). The sample starts
  in February so that lagged controls are available.

### 2.1 Model 1, K = 0 (`p2_model1_global_controls.csv`, `figures/robustness/p2_controls.png`)

| Controls (contemporaneous) | Pre-float | Post-float (SE) | Change at float (SE) | Post-float coefficient on control |
|---|---|---|---|---|
| none | −0.017* | −0.105*** (0.015) | −0.088*** (0.018) | — |
| USD | −0.011 | −0.092*** (0.013) | −0.081*** (0.017) | USD 0.52*** |
| VIX | −0.018* | −0.108*** (0.017) | −0.091*** (0.020) | VIX −0.008 |
| USD + VIX | −0.011 | −0.099*** (0.013) | −0.087*** (0.017) | USD 0.65, VIX −0.025 |
| RUB | −0.012 | −0.088*** (0.017) | −0.077*** (0.020) | RUB 0.16 |
| USD + RUB | −0.010 | −0.078*** (0.013) | −0.068*** (0.018) | USD 0.48, RUB 0.14 |
| USD + VIX + RUB | −0.010 | −0.084*** (0.014) | −0.074*** (0.019) | USD 0.60, VIX −0.022, RUB 0.14 |

Adding first lags of the controls changes the post-float elasticity by at most 0.006, and every change at
the float stays significant at 1%. The pre-float elasticity is significant only at 10% without controls,
and it is insignificant with any dollar or rouble control.

**Averaged data are weaker.** On the monthly-average panel, the post-float elasticity is:

| Controls (monthly-average panel) | Post-float elasticity (SE) | p |
|---|---|---|
| none | −0.076 (0.034) | 0.03 |
| DXY | −0.072 | 0.03 |
| DXY + VIX | −0.060 | 0.06 |
| USD + VIX | −0.044 | 0.14 |

With the IMF monthly-average Brent series used in the paper (Table 2, IMF column):

| Controls (IMF Brent, monthly-average FX) | Post-float elasticity (SE) | p |
|---|---|---|
| none | −0.102 (0.050) | 0.04 |
| USD | −0.069 (0.042) | 0.10 |
| USD + VIX | −0.062 (0.044) | 0.17 |
| USD + VIX + RUB | −0.046 (0.022) | 0.04 |

The averaged-data result is therefore the more fragile one once the dollar is controlled for.

### 2.2 Float-only windows (`p2_float_global_controls.csv`)

| Window | none | USD + VIX | RUB | USD + VIX + RUB |
|---|---|---|---|---|
| Sep 2015 – Dec 2025 | −0.105*** | −0.099*** | −0.088*** | −0.084*** |
| … with Mar–May 2020 dummies | −0.079** (p 0.050) | −0.084** | −0.063* | −0.070* |
| Sep 2016 – Dec 2019 | −0.039* | −0.051** | +0.003 | −0.010 |
| Jan 2021 – Dec 2025 | +0.019 | +0.009 | +0.018 | +0.008 |

In 2016–19, the oil coefficient is fully absorbed by the rouble. In 2021–25, no control set produces a
negative estimate; all p-values are above 0.58.

### 2.3 Why these controls do not identify causal effects

* **The dollar is not exogenous to oil.**
  * Brent is priced in dollars. In the float sample, Δln Brent and Δln broad dollar correlate at −0.25.
  * A dollar control therefore removes part of the oil variation as well as a common "global dollar"
    factor. The control coefficient is a partial association, not the effect of the dollar.
* **VIX is a bad control in the same sense.** Oil falls in risk-off episodes (correlation −0.27 with
  ΔVIX). Conditioning on VIX can either remove an omitted global-risk factor or remove part of the oil
  shock itself. The data cannot tell these apart.
  * The VIX coefficient is small and negative (about −0.02, conditional on the dollar), so VIX adds little
    once the dollar is included.
* **The rouble is a mediator.** USD/RUB responds to oil itself. Controlling for it estimates the oil
  effect that does **not** pass through the rouble, which is a different estimand from the total effect
  (this is why the 2016–19 estimate falls to zero).
* **Timing.** Monthly data cannot order within-month moves. All three controls can respond to the same
  news as Brent.

Hence the controls test whether the oil–tenge **association** is merely a proxy for global dollar or risk
cycles. It is not: the average post-float association and the change at the float survive. The controls do
not turn the estimates into causal effects.

---

## 3. Inference and influence

### 3.1 HAC bandwidth and small-sample inference (`p3_hac_bandwidth.csv`)

p-values for HAC lags 0 / 1 / 3 / 6 / 12. The paper's automatic rule gives 4 lags for the full panels,
3 for 40–60-month windows and 2 for 12 months. Each p-value is shown as normal / t(n−k) with an
n/(n−k) correction.

| Estimate | Coef. | L = 0 | L = 1 | L = 3 | L = 6 | L = 12 |
|---|---|---|---|---|---|---|
| M1 post-float | −0.105 | .000/.000 | .000/.000 | .000/.000 | .000/.000 | .000/.000 |
| M1 change at float | −0.089 | .000 | .000 | .000 | .000 | .000 |
| M1 post-float, Mar–May 2020 dummies | −0.079 | .007/.008 | .020/.023 | .040/.045 | .066/.073 | .109/.117 |
| Float, Sep 2016 – Dec 2019 | −0.039 | .164/.183 | .118/.136 | .082/.098 | .046/.059 | .016/.024 |
| Float, Jan 2021 – Dec 2025 | +0.019 | .643/.650 | .663/.670 | .640/.648 | .607/.615 | .606/.614 |
| Float, first year (n = 12) | −0.364 | .000 | .000 | .000/.001 | .000/.001 | .000 |
| M2 large moves (first year + Mar–May 2020 dummies) | −0.051 | .034/.052 | .039/.059 | .024/.040 | .010/.018 | .010/.019 |
| M2 large minus small (same) | −0.120 | .022/.037 | .030/.048 | .049/.072 | .083/.112 | .130/.165 |
| M3 float pass-through, 12 months | 0.120 | .005/.012 | .009/.019 | .002/.005 | .000/.000 | .000/.000 |
| M3 float minus managed, 12 months | 0.115 | .048/.076 | .079/.114 | .073/.106 | .055/.084 | .055/.084 |

**Robust:**
* the full-float elasticity;
* the change at the float;
* the float pass-through;
* the 2021–25 null.

**Bandwidth-dependent:**
* the ex-COVID elasticity (significant at 5% only with L ≤ 3);
* the 2016–19 elasticity (significant only with L ≥ 6);
* the large-minus-small difference in Model 2;
* the float-versus-managed difference in pass-through, which is never significant at 5% with
  t-inference.

**Moving-block bootstrap** (1,999 replications, OLS slope, `p3_block_bootstrap.csv`):

| Sample | Estimate | 95% interval by block length (3 / 6 / 12 months) |
|---|---|---|
| Full float | −0.105 | [−0.133, −0.029], [−0.133, −0.024], [−0.127, −0.006] |
| Full float excluding Mar–May 2020 | −0.079 | [−0.154, −0.011], [−0.149, +0.001], [−0.138, +0.010] |
| 2016–19 | — | includes zero at every block length |
| 2021–25 | — | [−0.071, +0.116] (block 3) |

### 3.2 Leverage and Cook's distance (`p3_influence_top10.csv`, `figures/robustness/p3_cooks_distance.png`)

In the float-only regression (K = 0, no dummies), **March 2020** has:
* leverage 0.53 (one observation carries half the leverage of a 124-month sample);
* Cook's D 0.97 (the 4/n threshold is 0.032);
* DFBETA −1.39.

The next most influential months are September 2015 (D = 0.08) and December 2015 (D = 0.07). In Model 1
without dummies, Cook's D is 0.41 for March 2020 and 0.23 for August 2015.

### 3.3 Exclusion versus dummies (`p3_exclusion_vs_dummies.csv`)

At K = 0, a single-month dummy and row deletion give identical coefficients. With calendar-time HAC they
also give identical standard errors. Treating the rows as consecutive ("gap compression") changes the SE
only in the fourth decimal for the episodes tested (Mar–May 2020, first year, Feb–Mar 2022, all of 2022).
Dropping 2022 leaves the full-float elasticity at −0.108.

### 3.4 Extreme months entering through lags (`p3_lagged_influence_*.csv`)

**Model 1, K = 3.** A dummy for March 2020 removes its residual, but the −124% Brent change still enters
the April–June rows as lags 1–3. Removing it fully requires dummies through June.

| K = 3 specification | Post-float sum (SE) | p |
|---|---|---|
| Devaluation dummies only | −0.111 (0.039) | 0.005 |
| + Mar 2020 dummy (row only; paper's col. 6) | −0.076 (0.070) | 0.28 |
| + Mar–Jun 2020 (Mar 2020 fully removed) | −0.096 (0.077) | 0.21 |
| + Mar–Aug 2020 (Mar–May fully removed) | −0.142 (0.090) | 0.11 |

Once the 2020 shock is removed in any way, the distributed-lag post-float sum is insignificant. The point
estimate, however, stays between −0.08 and −0.14. This is **imprecision, not evidence of zero**.

**Model 3.** The paper's "August 2015 – July 2016 removed" row dummies only those CPI months. The 2015–16
depreciation keeps entering through lags until July 2017.

| Model 3 specification | Float pass-through, 3 months | Float pass-through, 12 months |
|---|---|---|
| Baseline | 0.154 (0.032) | 0.120 (0.034) |
| Paper's row (CPI months Aug 2015 – Jul 2016 dummied) | 0.139 (0.085) | 0.174 (0.125), p 0.16 |
| Full removal (dummies Aug 2015 – Jul 2017) | 0.144 (0.093) | 0.206 (0.159), p 0.20 |

The float pass-through estimate is identified mainly by the 2015–16 depreciation. Without it the point
estimates are, if anything, larger, but too imprecise to distinguish from zero.

---

## 4. Parameter stability within the float

### 4.1 Rolling windows (`p4_rolling.csv`, `figures/robustness/p4_rolling_windows.png`)

Windows of 24, 36, 48 and 60 months use single-month dummies on a full calendar.

Among the 30 windows ending July 2023 or later:

| Window length | Windows with significantly negative elasticity, devaluation dummies only | … with Mar–May 2020 also dummied |
|---|---|---|
| 24 or 36 months | 0 | 0 |
| 48 months | 10 | 0 |
| 60 months | 22 | 4 |

* The apparent persistence of a negative elasticity in long windows is the March 2020 observation.
* The 24- and 36-month windows that contain March 2020 show a flat estimate near −0.11 with very narrow
  bands, which is the same leverage effect.
* Adding USD + VIX to the 36-month windows changes nothing material.

**Comparison with the paper's Figure 4.** The paper's rolling routine deleted devaluation rows. The
gap-free version differs only in windows ending 2015-08 … 2018-07, by at most 0.037.

### 4.2 Alternative sub-period boundaries (`p4_boundaries.csv`)

**Middle segment** (start … Dec 2019):

| Start | none | USD + VIX | USD + VIX + RUB |
|---|---|---|---|
| Mar 2016 | −0.090*** | −0.100*** | −0.052* |
| Jun 2016 | −0.075** | −0.089*** | −0.037 |
| Sep 2016 | −0.039* | −0.051** | −0.010 |
| Dec 2016 | −0.044* | −0.052** | −0.012 |
| Mar 2017 | −0.042* | −0.049** | −0.026 |

The 2016–19 estimate depends on whether the tail of the adjustment (spring 2016) is included and on
whether the rouble is controlled for.

**Late segment** (start … Dec 2025). The last column tests H₀: elasticity = −0.105, the full-float
average.

| Start | none | USD + VIX | 90% CI (USD + VIX) | p vs −0.105 (USD + VIX) |
|---|---|---|---|---|
| Jun 2020 | −0.011 | −0.011 | [−0.067, 0.044] | 0.005 |
| Jan 2021 | +0.019 | +0.009 | [−0.061, 0.078] | 0.007 |
| Jul 2021 | +0.034 | +0.022 | [−0.058, 0.102] | 0.009 |
| Jan 2022 | +0.050 | +0.035 | [−0.057, 0.127] | 0.012 |
| Apr 2022 | +0.027 | −0.011 | [−0.115, 0.093] | 0.14 |
| Jan 2023 | +0.108* | +0.069 | [−0.019, 0.157] | 0.001 |

* **What is rejected.** For most start dates, an elasticity as large as the full-float average is
  rejected.
  * The exception is a start in April 2022, i.e. after the sanctions shock, with global controls.
  * There the window is short (45 months) and −0.105 cannot be rejected.
* **What is not rejected.** No window can rule out elasticities of about −0.05.
* **A positive estimate?** The positive 2023–25 estimate (+0.108 without controls) falls to +0.06 –
  +0.08 and becomes insignificant once the dollar is controlled for.

### 4.3 Formal tests (`p4_stability_tests.csv`, `figures/robustness/p4_supwald_path.png`)

The tests are run on the float-only regression with K = 0. Two kinds are reported:
* **Andrews sup-Wald.** 15% trimming. Critical values are simulated with 20,000 Brownian-bridge draws:
  8.74 (q = 1) and 11.70 (q = 2) at 5%, in line with Andrews' tables.
* **Chow test.** Known break in January 2021.

| Episodes dummied | Controls | sup-Wald, slope only: stat (date, p) | Chow Jan 2021, slope: change (p) |
|---|---|---|---|
| none | none | 20.4 (2022-08, 0.000) | +0.142 (0.001) |
| none | USD + VIX + RUB | 12.1 (2021-03, 0.011) | +0.100 (0.001) |
| Mar–May 2020 | none | 11.9 (2017-04, 0.012) | +0.162 (0.017) |
| Mar–May 2020 | USD + VIX + RUB | 13.9 (2017-07, 0.005) | +0.122 (0.024) |
| first year + Mar–May 2020 | none | 8.9 (2022-08, 0.046) | +0.070 (0.093) |
| first year + Mar–May 2020 | USD + VIX | 6.4 (2022-08, 0.14) | +0.057 (0.15) |
| first year + Mar–May 2020 | USD + VIX + RUB | 3.1 (2022-12, 0.55) | +0.039 (0.23) |

* **With both episodes in the sample**, instability is decisive; the slope-break date is 2021-03 or 2022-08
  depending on the controls. With only spring 2020 dummied, the estimated date moves to 2017. *(Corrected
  5 Dec 2026.)*
* **Once both episodes are dummied**, there is no robust evidence of a break in the oil slope, either at
  January 2021 or at an unknown date.
* **The remaining picture** is a weak link throughout the calm months, not a link that switched off in
  2021.
* **Tests that allow an intercept break (q = 2)** reject in most specifications. These rejections mainly
  reflect shifts in the tenge's drift, not in its response to oil.

---

## 5. Asymmetry and pass-through

### 5.1 Model 2 (`p5_model2_grid.csv`)

The grid covers 3 control sets × 4 exclusion sets × (sign split + six size thresholds) = 84 regressions.

**Sign (rise vs fall).**
* The fall-minus-rise difference is significant only when the first year is dummied and March 2020 is
  kept: −0.069 (p = 0.013), and similarly with controls.
* In that case the result is driven by the March 2020 fall.
* With both episodes dummied, the difference is +0.022 (p = 0.76), and ≤ 0.002 in absolute value with
  controls.
* The paper's statement that there is **no robust asymmetry by sign** is confirmed.

**Size (large vs small moves)**, with first-year and Mar–May 2020 dummies:

| Threshold | Months above threshold | Large moves, no controls | Large moves, USD + VIX + RUB |
|---|---|---|---|
| 5% | 53 | −0.021 (p 0.35) | −0.012 (p 0.58) |
| 7.5% | 37 | −0.025 (p 0.26) | −0.017 (p 0.47) |
| 10% (paper) | 23 | −0.051 (p 0.015) | −0.040 (p 0.17) |
| 12.5% | 14 | −0.074 (p < 0.001) | −0.061 (p 0.005) |
| 15% | 9 | −0.056 (p 0.001) | −0.046 (p 0.057) |
| 20% | 3 | −0.055 (p 0.005) | −0.027 (p 0.17) |

* A response to **very** large moves (≥ 12.5%) is fairly robust, but it rests on 9–14 months.
* At the paper's 10% threshold the result is not significant at 5% with the rouble alone (−0.039, p = 0.057) or
  with dollar + VIX + rouble (−0.040, p = 0.17).
* At 5–7.5% there is nothing.
* The large-minus-small difference is significant only at 12.5% (p ≈ 0.004–0.006).

### 5.2 Model 3: lag length, persistence, and three different "pass-through" numbers (`p5_model3_passthrough.csv`, `figures/robustness/p5_passthrough_dynamic.png`)

**Distributed lag (DL)**: cumulative pass-through = the direct sum of lag coefficients.

| L | Float, 3 months | Float, 12 months | Managed, 12 months | p (float = managed, 12 months) |
|---|---|---|---|---|
| 3 | 0.144*** | 0.144*** | 0.029 | 0.012 |
| 6 | 0.151*** | 0.121*** | 0.027 | 0.043 |
| 9 | 0.155*** | 0.133*** | 0.005 | 0.013 |
| 12 (paper) | 0.154*** | 0.120*** | 0.004 | 0.064 |

Every DL specification fails Ljung–Box(12) (p < 0.001), so the residuals are autocorrelated and inflation
persistence is not modelled. Newey–West SEs remain valid, but the lag sums are not dynamic multipliers.

**ADL (lagged inflation added, ρ ≈ 0.50–0.51).** Ljung–Box p = 0.25–0.40.

| L | Direct lag sum, 12 months | **Dynamic cumulative, 12 months** | Long run Σb/(1−ρ) | Managed, long run |
|---|---|---|---|---|
| 3 | 0.078** | 0.154** | 0.154** (0.064) | 0.052* |
| 6 | 0.062** | 0.124** | 0.124** (0.056) | 0.058 |
| 12 | 0.060** | 0.132** | 0.123** (0.059) | 0.019 |

* The paper's Table A1 row "Lagged inflation added (short-run sums)" reports the **direct** lag sums
  (0.087 at 3 months, 0.060 at 12). These leave out the feedback through lagged inflation, so they are not
  the cumulative effect of a depreciation.
* The dynamic cumulative response, which includes that feedback, is 0.165 at 3 months and 0.132 at
  12 months (L = 12).
* The ADL therefore **supports** the baseline ≈ 0.12–0.13 rather than halving it.
* In the ADL, the float-minus-managed difference in dynamic cumulative pass-through is not significant at
  12 months (0.097, p = 0.24); at 3 months p = 0.05.
* Adding Brent and the broad dollar (lags 0–3) gives 0.174 at 3 months and 0.133 at 12 months.

**Robust:**
* float pass-through of roughly 0.12–0.15 within a year, positive and significant in every specification
  that keeps 2015–16;
* small managed-regime pass-through.

**Not robust:**
* the regime difference (p 0.01–0.24 depending on L, bandwidth and inference);
* any pass-through estimate without the 2015–16 episode (§3.4).
