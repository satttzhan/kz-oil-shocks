# Final pre-submission audit

**Manuscript:** *Oil Shocks and the Tenge after the 2015 Float: Exchange-Rate Sensitivity and Pass-Through in Kazakhstan*
(final edited version, `Oil_Shocks_and_the_Tenge_final_edited.docx`, dated 4 December 2026).

**Code:** `github.com/satttzhan/kz-oil-shocks`, branches `main` (1ec9fef) and `robustness-audit` (audited at 2fcab35 plus
this commit).

**Date of audit:** 5 December 2026. The manuscript was not modified.

## Recommendation: **REVISION REQUIRED** (limited in scope)

* **No CRITICAL errors.** All 240 numbers in the manuscript's tables reproduce exactly from the raw data.
* **Text and figures.** The numbers in the text reproduce too, except for the wording points below, and the
  six figures are the current output of the code.
* **One MAJOR issue.** The repository that the paper cites (the `main` branch) cannot reproduce about a
  quarter of the reported results, and one of its scripts prints a superseded number.
* **Several MINOR issues.** These are mis-stated sentences, three of which I introduced in the previous
  revision round.

All required fixes are textual or repository-level. None changes an estimate or a conclusion. Once M1 and m1–m4
are fixed, the paper is ready for supervisor review.

## Status after fixes (5 December 2026, later the same day)

Repository (`main` = `robustness-audit` = eda4a4c):
* **M1 fixed.** `main` now holds the audited code. `paper_tables.py` prints the final Table A1 (full-removal and
  dynamic-cumulative rows) and Table A2. `run_all.sh` runs `step4_robustness.py` before `paper_tables.py`.
* **m10 fixed.** `matplotlibrc` pins the font, `figure.dpi` and `text.hinting`. A fresh clone run in a clean
  environment now redraws every figure pixel-identical to the committed PNGs (byte differences are PNG metadata only).
* **m7 data.** `data/raw/worldbank_oil_rents.csv` (WDI NY.GDP.PETR.RT.ZS) added. A test checks the 14.9% average
  and the 2014–15 fall.
* **Tests.** 13 tests pass. A clean-environment run of `run_all.sh` completes with exit code 0.

Manuscript: `Oil_Shocks_and_the_Tenge_final_edited (tracked).docx`.
* **Changes laid as tracked changes** (author "Claude (audit)"): M1 (Data and Code Availability), m1, m2, m3,
  m4 (with three new Table A2 rows), m5, m6, m7, m8 and m11, plus o3 (press-release date) and o5 (test name).
* **Checks on the file.** Rejecting all changes restores the original text exactly. `audit/verify_final.py`
  on the tracked file still matches 240/240 table cells.

Still open:
* m9: optional replacement of Figure 4.
* m12: page references for the NBK and IMF figures.
* o1, o2, o4, o6 and o7: optional.

---

## 1. Verification results

### 1.1 Tables (task 1)

Script: `python audit/verify_final.py <manuscript.docx>`.
* It re-runs `audit/replicate_manuscript.py`, which recomputes every number from `data/raw`.
* It then matches every numeric cell of the .docx tables (value and significance stars) to a recomputed
  value, rounding half-up to the printed decimals.
* Output: `audit/final_check.csv`.

| Table | Cells | Matched |
|---|---|---|
| Table 1 (Model 1, six columns) | 48 | 48 |
| Table 2 (sub-periods, three series) | 49 | 49 |
| Table 3, Panel A (sign split) | 30 | 30 |
| Table 3, Panel B (size split) | 48 | 48 |
| Table 4 (pass-through by horizon, long run) | 29 | 29 |
| Table A1 (pass-through robustness, incl. two rows added after revision 51) | 36 | 36 |
| **Total** | **240** | **240** |

Further checks:
* **Observation counts.** Table 1: 252 (K = 0) and 249 (K = 3). Table 2: 124/12/40/72/72/60/36.
  Table 3 notes: 124 (121 with K = 3). Table 4: 216. Section 6.1: 91 managed-regime CPI months
  (Jan 2008 – Jul 2015). All are correct.
* **Table 1 notes.** The joint test rejects in columns 1, 4, 5 and 6. Correct.
* **Table A1 note.** The long-run SE now reads 0.059. The earlier typo (0.060) is fixed.

### 1.2 Numbers in the text (tasks 1–2)

* **Numbers already in revision 51.** All 58 text numbers checked in revision 51 still appear in the final text
  and reproduce: background data, ADF/KPSS, correlations, Section 5 numbers and the Section 6 calculation
  (`audit/manuscript_check.csv`).
* **Numbers new since revision 51.** These were checked against `src/step4_robustness.py`
  (`audit/final_text_claims.csv`):

| Location | Manuscript | Recomputed | Verdict |
|---|---|---|---|
| 5.1 | post-float elasticity −0.108 to −0.078 across dollar/VIX/rouble controls | −0.108 to −0.078 (contemporaneous controls; −0.077 with lagged controls) | ✓ |
| 5.1 | slope change significant at 1% | max p = 0.0024 | ✓ |
| 5.1, A2 | IMF Brent + dollar + VIX: −0.062, p = 0.17 | −0.062, p = 0.165 | ✓ |
| 5.1, A2 | Mar–May 2020 dummies: p = 0.04 (3 lags), 0.07 (6 lags) | 0.040, 0.066 | ✓ |
| 5.2 | from March 2016: −0.09 | −0.090 | ✓ |
| 5.2 | 2021–25 vs −0.105: p = 0.003 | 0.0026 | ✓ |
| 5.2 | cannot rule out about −0.05 | 90% CI lower bound −0.049; 95% lower bound −0.061 | ✓ |
| 5.2, A2 | Jan 2021 break, episodes dummied: p = 0.09 | 0.093 | ✓ |
| 5.2, A2 | unknown-date break, episodes dummied, dollar/VIX/rouble: p = 0.55 | 0.550 | ✓ |
| 5.2 | "with both episodes in the sample … date ranges from 2017 to 2022" | 2021-03, 2022-08, 2022-08 | **✗ m1** |
| 5.3, A2 | "adding the rouble gives p = 0.17" | rouble alone: −0.039, p = 0.057; dollar+VIX+rouble: p = 0.169 | **✗ m3** |
| 5.3 | insignificant at 5% and 7.5% thresholds | p = 0.349, 0.255 | ✓ |
| 5.3 | "survives … only above about 12%, which occur in 9 to 14 months" | significant at 10% (23 months), 12.5% (14), 15% (9), 20% (3) | **✗ m4** |
| 5.4 | ADL dynamic cumulative 0.17 (3m), 0.13 (12m) | 0.165, 0.132 | ✓ |
| 5.4, A1, A2 | full removal 0.14 / 0.21, p = 0.12 / 0.20 | 0.144 (p 0.121), 0.206 (p 0.197) | ✓ |
| 2.1 | oil rents averaged 14.8% of GDP in 2005–2021 | 14.86% (World Bank API, NY.GDP.PETR.RT.ZS, retrieved 5 Dec 2026) | **✗ m7** (rounds to 14.9) |
| 2.1 | oil rents fell by nearly half in 2014–16 | 13.44% (2014) → 6.77% (2015), −49.6% | ✓ |

### 1.3 Figures (task 1)

The eight images embedded in the .docx were compared with the repository output by pixel difference
(mean absolute difference on a 0–255 scale):

| Manuscript | Repository file | Difference |
|---|---|---|
| Figure 1 | `figures/background_external.png` | 0.2 (identical up to re-encoding) |
| Figure 2 | `figures/background_levels.png` | 0.2 |
| Figure 3 | `figures/step1_scatter_pre_post.png` | 1.6 (same data and slopes −0.017 / −0.105; layout spacing differs slightly) |
| Figure 4 | `figures/step1_rolling_elasticity.png` | 0.2 |
| Figure 5 | `figures/step3_coefficients.png` | 0.3 |
| Figure 6 | `figures/step2_passthrough_paths.png` | 0.3 |
| Two remaining images | Model 1 and Model 3 equations | Checked by eye; consistent with the code (dummies, month dummies m = 2…12, lags 0–12, regime split by date of the exchange-rate move) |

### 1.4 Methods (task 3)

* **Newey–West bandwidth.** Every regression uses `maxlags = floor(4(T/100)^(2/9))`, where T is the
  regression's own sample (`step1.newey_west_lags`).
  * This gives 4 lags for T = 124–252, 3 for T = 36–72 and 2 for T = 12.
  * The kernel is Bartlett with no small-sample correction.
  * p-values use the normal distribution (statsmodels defaults, `use_t=False`).
  * The manuscript does not state the rule, the kernel or the normal approximation (m5).
* **Model 1.**
  * The regime dummy P equals 1 from 2015-09.
  * Devaluation dummies: 2009-02, 2014-02 and 2015-08.
  * Main test: slope only (Σγ = 0). The Chow-type test adds δ.
  * K is chosen by AIC/BIC; K = 3 is reported as a check.
  * All of this matches Section 4.3.
* **Model 2.** Float sample Sep 2015 – Dec 2025.
  * The sign split follows Mork.
  * The size split uses |Δo| > 10%, with 7.5% and 15% in Table 3.
  * The direct Wald test of equal slopes is HAC.
  * Matches Section 4.4.
* **Model 3.**
  * Exchange-rate lags 0–12, split by the date of the move (float from 2015-08).
  * Float-regime dummy and month dummies 2–12.
  * Sample Jan 2008 – Dec 2025 (216 months).
  * The ADL long run is Σb/(1−ρ) with delta-method SE (ρ = 0.51); the dynamic cumulative responses include
    feedback through ρ.
  * Matches Section 4.5.
  * The dependent variable is 100·ln(1 + π/100), not the published π itself (m6).
* **Structural-break tests** (`step4_robustness.py`, Phase 4):
  * Andrews sup-Wald on the float-only regression (n = 124), 15% trimming.
  * HAC Wald statistic, testing the slope with an intercept break allowed (q = 1) and both together (q = 2).
  * Critical values simulated from 20,000 Brownian-bridge paths: 8.74 for q = 1 and 11.70 for q = 2 at 5%,
    close to the tabulated values in Andrews (1993; corrected 2003). A unit test checks this.
  * The Chow-type test at January 2021 uses the same regression with a known break date.
  * None of these implementation details are in the manuscript (m5).
* **Sample boundaries.** All windows in Table 2 and the text match the code's date ranges.

### 1.5 References (task 4)

* **DOIs.** All 26 DOIs in the reference list resolve in Crossref to the cited work (title, first author
  and year agree). None carries a retraction, withdrawal, correction or expression-of-concern notice
  (Crossref record, checked 5 Dec 2026).
* **References without a DOI.**
  * Köse & Baimaganbetov (2015) are confirmed in IJEEP 5(4), 1058–1064.
  * Korhonen & Mehrotra are confirmed as BOFIT Discussion Paper No. 6/2009.
  * Sugawara is confirmed as IMF WP 2014/043.
* **Interpretations checked against the sources:**
  * Czech & Niftiyev (full text): the floating period only, from December 2015, with no regime comparison.
    The manuscript now says exactly this. ✓
  * Köse & Baimaganbetov (full text): SVAR, monthly 2000–2013, no policy rate, larger effects of negative
    shocks. ✓
  * Edwards & Levy Yeyati (abstract) ✓.
  * Korhonen & Mehrotra (abstract): oil shocks explain a modest share of real-exchange-rate movements. ✓
  * Campa & Goldberg (import prices) ✓.
  * Sugawara (abstract): **overstated** (m11).
  * Not read in full and still unverified at the level of the specific characterisation: Azhgaliyeva
    ("similar conclusion"), Ossowski et al. and El Anshasy & Bradley ("difficult to reduce in downturns"),
    Davis et al. and Sachs & Warner (standard readings).
* **Numerical claims from grey literature not verified:**
  * NBK (2025a): transfers of 5.6 trillion tenge, receipts of 3.8 trillion;
  * NBK (2025b): currency sales of $10.2 billion;
  * IMF (2025a): Fund assets of 24.7% → 21.4% of GDP.
  * Verified: the non-oil deficit of 7.2% (IMF 2025a) and 7.9% (IMF 2025b).

### 1.6 Shocks versus price changes; association versus causation (task 5)

The manuscript is consistent on this. The main statements:
* Section 1 ("comparisons of observed movements, not estimates of identified structural oil shocks").
* Section 2.3 (the reform date does not isolate the effect of the reform).
* Section 3.1 ("my method does not identify structural shocks").
* Section 4.3 ("coefficient stability, not the causal effect").
* Section 5.1 ("conditional associations rather than causal effects").
* Section 6 ("neither of which identifies a causal effect").
* The limitations bullet "Co-movement, not causation".

Every use of "shock" refers either to cited structural-VAR studies or to the general concept. Remaining
wording points are OPTIONAL: the title, and "response" in the heading of 5.2, the title of Table 3 and
Figure 5.

### 1.7 Robustness, influence and small samples (task 6)

* **The paper's own checks.** The reported robustness checks match `ROBUSTNESS_REPORT.md`, including
  * HAC bandwidths 0–12;
  * t-inference;
  * block bootstrap;
  * leverage and Cook's D (March 2020: leverage 0.53, D = 0.97);
  * full removal of influential months through lags.
* **Twelve-month first-year window.** It stays significant under t-inference (p ≤ 0.001). The manuscript
  flags its small size.
* **2023–25 window (n = 36).** The IMF coefficient (0.088**) is significant at 5% only with the normal
  approximation:
  * with t(34) and a small-sample correction p = 0.056;
  * with 0–1 HAC lags p = 0.055–0.071 (m8).
* **Thresholds.** Thresholds of 5%, 12.5% and 20% are discussed in the text but tabulated nowhere in the
  paper (m4).

### 1.8 Clean-environment reproduction (task 7)

* **Setup.**
  * Fresh `git clone --branch robustness-audit`.
  * New virtual environment from `requirements.lock`: numpy 2.5.3, pandas 3.0.5, scipy 1.18.1,
    statsmodels 0.15.0, matplotlib 3.11.2, pytest 9.1.1.
  * Then `./run_all.sh`.
* **Result.** Completed in 39 s with exit code 0, and all 12 tests passed.
  * Every CSV in `results/robustness/` and `results/paper_tables.txt` is **byte-identical** to the audited
    working copy.
* **External data.** In this audit environment, `src/global_data.py --fetch` could not reach FRED: the
  sandbox proxy refuses the host. The VIX and DXY files were therefore copied in and verified against the
  SHA-256 sums in `data/external/MANIFEST.json` (4/4 match). The download path itself is untested here.
* **Figures** regenerate with identical data but a different font. The committed PNGs were drawn with a
  system-wide matplotlib setting (Inter) that is not in the repository; a clean environment uses DejaVu Sans
  (m10).
* **The `main` branch** (the one the manuscript cites): see M1.

---

## 2. Findings

### CRITICAL

None.

### MAJOR

**M1. The cited repository does not reproduce the final manuscript.**

The manuscript points to `github.com/satttzhan/kz-oil-shocks` and says that `src/paper_tables.py` prints the
paper's tables. The default branch `main` (1ec9fef) has neither `src/step4_robustness.py` nor the Fed dollar
or VIX data. Its `paper_tables.py` prints:
```
Lagged inflation (short-run sums)    float3 0.087***  float12 0.060** ...
```
The manuscript's Table A1 reports 0.165*** and 0.132** for this row (dynamic cumulative).

The following results exist only on the `robustness-audit` branch:
* Table A1, rows 8–9;
* all of Table A2;
* Section 5.1: the global-control range, the IMF-with-controls estimate and the bandwidth p-values;
* Section 5.2: the March 2016 estimate, the test against −0.105 and the formal break tests;
* Section 5.3: the fragility checks;
* Section 5.4: the dynamic cumulative and full-removal estimates.

*Fix (needs your approval, as it changes the public default branch and one manuscript sentence):*
1. Merge `robustness-audit` into `main`.
2. Have `paper_tables.py` print the final Table A1 and Table A2, or point to `step4_robustness.py`.
3. Change the Data and Code Availability sentence to name both scripts and `run_all.sh`.

### MINOR

**m1. Section 5.2, break dates.** The sentence "With both episodes in the sample … the estimated date ranges
from 2017 to 2022" is inaccurate.
* With both episodes in the sample, the slope-break date is 2021-03 or 2022-08.
* 2017 appears only once spring 2020 is dummied.
* *Introduced by my suggestion in the previous round.*
* *Suggested:* "…rejects stability, with the estimated break in 2021–22; once spring 2020 enters as dummies,
  the estimated date moves to 2017."

**m2. Section 5.2, an unknown-date test that rejects is not reported.** With both episodes dummied and no
controls, the unknown-date slope test gives p = 0.046 (break 2022-08). The text reports only the Chow test
(p = 0.09) and the fully controlled test (p = 0.55), which reads as selective.
* *Suggested:* add "(p = 0.05 without controls)".

**m3. Section 5.3 and Table A2, "rouble control".** p = 0.17 belongs to the dollar + VIX + rouble
specification. The rouble alone gives −0.039 (p = 0.057).
* The conclusion (not significant at 5%) is unchanged.
* *Introduced by my revision report.*

**m4. Section 5.3, "survives … only for moves above about 12%, which occur in 9 to 14 months".**
* Without controls the estimate is significant at 10% (23 months), 12.5% (14), 15% (9) and 20% (3).
* With dollar + VIX + rouble it is significant only at 12.5% (p = 0.005), with p = 0.057 at 15% and 0.17 at 20%.
* The 5%, 12.5% and 20% thresholds are not tabulated anywhere.
* *Suggested:* "With dollar, VIX and rouble controls it remains significant only at the 12.5% threshold (14
  months)". Add the threshold grid to Table A2 or cite `results/robustness/p5_model2_grid.csv`.

**m5. Inference details missing from Section 4.6.** The manuscript should state:
* the Newey–West rule floor(4(T/100)^(2/9)), Bartlett kernel;
* normal-based p-values;
* the sup-Wald implementation (15% trimming, HAC Wald statistic, simulated Andrews critical values).

**m6. CPI transformation.** Section 4.1 says monthly CPI inflation "is taken from the published series". The
code uses 100·ln(1 + π/100), and the manuscript should say so.

**m7. Oil rents.** The World Bank series gives a 2005–2021 mean of 14.86% of GDP, which is "14.9%", not 14.8%.
The series is not in `data/raw/worldbank_annual.csv`, so the number cannot be reproduced from the repository.

**m8. Section 5.2, 2023–25 IMF coefficient "at 5%".** p = 0.042 relies on the normal approximation with n = 36.
With t-inference p = 0.056.
* *Suggested:* "significant at 5% with the default bandwidth, but not with small-sample t-inference".

**m9. Figure 4 rolling windows** delete the devaluation months, so a window containing one spans 37 calendar
months and the Newey–West covariance treats the gap as adjacent months.
* This affects windows ending 2015-08 … 2018-07, by at most 0.037.
* The caption is accurate ("excluded"). Optionally replace the figure with the gap-free version
  (`figures/robustness/p4_rolling_windows.png`).

**m10. Figure typography is not reproducible from the repository.** Data and shapes are identical; the
font is not.
* *Fix:* add a `matplotlibrc` or set `rcParams["font.family"]` in the plotting code.

**m11. Sugawara (2014) overstated.** The abstract reports about 13% lower spending volatility with
stabilisation funds. It lists fiscal rules and political institutions as separate factors that reduce
volatility. It does not say the fund effect is larger "where fiscal rules bind".
* *Suggested:* "…finds lower spending volatility in countries with stabilisation funds, and that fiscal
  rules and political institutions also reduce volatility."

**m12. Unverified figures from grey literature.**
* NBK transfers and receipts (5.6 / 3.8 trillion tenge);
* NBK currency sales ($10.2 billion);
* IMF Fund assets (24.7% → 21.4% of GDP).

Give a page or table reference for each, or verify them before submission.

### OPTIONAL

**o1. Title.** "Oil Shocks" while the paper estimates associations with observed price changes. The
disclaimers make this acceptable. "Oil Price Movements" would match the content more closely.

**o2. "Response".** The 5.2 heading, the Table 3 title and Figure 5 use "response". Consider "coefficient"
or "association".

**o3. IMF (2025b) date.** The IMF page dates Press Release 25/164 **29 May 2025** (the URL path shows
2025/05/28); the reference says 28 May 2025.

**o4. Newer sources.** The 2025 Article IV (IMF Country Report 26/17, January 2026) and the June 2026 staff
visit are available and could update the fiscal figures in Section 2.2.

**o5. Section 5.4, "gives a test p-value of 0.40".** Name the test (Ljung–Box Q(12)).

**o6. Model 3 and causation.** One sentence in 5.4 noting that the exchange rate is not exogenous to
inflation would mirror the oil discussion. Section 6 already says neither regression is causal.

**o7. Related work.** Akhmet & Mussa (2025, NBK Economic Study 2025-2) examine asymmetric oil effects on
Kazakhstan's business cycle. It was not read here, so check its relevance before citing.

---

## 3. Remaining limitations of this audit

* **External data.** External-data downloads (VIX from FRED, DXY from Yahoo) could not be tested from the
  audit environment. Only their checksums were verified.
* **Literature.** Literature characterisations were checked against full texts only for Czech & Niftiyev
  and Köse & Baimaganbetov, and against abstracts for the rest. Items under m11 and m12 remain open.
* **Pixel comparison.** The figure comparison is a pixel similarity check, not a replot of the embedded
  images.
* **Script coverage.** `audit/verify_final.py` matches table cells as a multiset within each table, on value
  and stars. Row and column positions were checked by eye for Tables 1–4 and A1. The text checks cover
  the numbers new since revision 51 plus the 58 numbers re-verified from revision 51.
* **Substantive limits of the paper are unchanged:**
  * results are concentrated in a few episodes;
  * there is no structural identification;
  * many specifications are reported;
  * the managed-regime pass-through rests on two devaluations.

  The manuscript states each of these.
