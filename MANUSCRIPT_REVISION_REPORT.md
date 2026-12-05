# Manuscript revision report

Applies to manuscript revision 51. **Status (5 Dec 2026):** every item below except (f) has been laid in the
manuscript (revision 155) as a separate suggestion for the author to accept or reject. Table A1's ADL row now
shows dynamic cumulative pass-through (0.165***, 0.132**, managed 0.035, p = 0.24), and a full-removal row
was added (0.144, 0.206, 0.006, p = 0.24).
* Line numbers refer to a local plain-text snapshot of revision 51, which is not distributed.
* The manuscript itself has **not** been edited.
* Every proposal below points to a reproducible result in `ROBUSTNESS_REPORT.md` (R§) or
  `REFERENCES_AUDIT.md` (Ref§).
* Proposed wording keeps British English, the paper's short declarative style, and the language of
  association rather than causation.

## Retain

| Claim | Where | Evidence |
|---|---|---|
| The tenge barely reacted to oil under the managed regime; the post-float average elasticity is about −0.1 (a 10% fall in Brent ≈ 1% depreciation in the same month). | Abstract, §1, §5.1 | Ranges from −0.078 to −0.108 across all dollar, VIX and rouble controls on an identical sample. Significant at every HAC bandwidth (R§2.1, R§3.1). |
| The response to oil changed at the float (slope-only test). | §5.1, Table 2 | The change is −0.068 to −0.091, p ≤ 0.002, with every control set (R§2.1). |
| The average comes largely from the first year of the float and spring 2020. | Abstract, §5.2 | Cook's D for March 2020 = 0.97 (leverage 0.53). The rolling windows and sup-Wald tests behave as described (R§3.2, R§4.1, R§4.3). |
| No robust asymmetry by sign. | §5.3 | 84-regression grid (R§5.1). |
| Float pass-through of roughly 12% after a year; little under the managed regime. | Abstract, §5.4 | Lag lengths 3–12, the ADL dynamic cumulative response and Brent/USD controls all give 0.12–0.15 (R§5.2). |
| The "removed months enter as dummies" convention, and the explanation of why a single dummy is not enough with lags (§5.1, line 215). | §5.1 | Confirmed and extended (R§3.4). |
| The back-of-the-envelope calculation framed as an average across episodes, not a forecast (line 440). | §6 | Consistent with R§3–4. |

## Weaken or qualify

1. **"since 2021 it has disappeared" / "vanished" / "no negative relationship at all"** (lines 7, 22, 273,
   438, 440, 445, 461).
   * **What the data show.** The 2021–25 estimates are near zero (+0.008 to +0.019) and reject the
     full-float average (p ≤ 0.009 with controls). However:
     * the 90% intervals reach about −0.05 to −0.06;
     * once both episodes are dummied, formal tests find no reliable break in 2021 (Chow p = 0.09–0.23;
       sup-Wald p = 0.05–0.55) (R§4.2–4.3).
   * **Why the current wording is too strong.** "Disappeared" claims evidence of zero and of a change.
     The data show weakness, but not a separate 2021 switch.
   * **Proposed:** "Since 2021 the monthly estimate has been close to zero and statistically
     insignificant. The data reject an elasticity as large as the float-period average, but they cannot
     rule out a small negative response. Once the two episodes are removed, there is no clear evidence
     that the link changed in 2021: it was weak in calm months before 2021 as well."
   * **Related claim (line 273).** "In 2023–2025 the estimate is even positive" (+0.108, p = 0.053) loses
     significance and falls to +0.06 – +0.08 with the dollar control.
     **Proposed:** "…the point estimate is positive but not significant, and it shrinks once the dollar is
     controlled for."

2. **"Between and after these episodes the monthly link remains weak"** (abstract): **retain**, and add the
   sensitivity.
   * The 2016–19 estimate is −0.039 to −0.051 without the rouble and close to zero with it. Its p-value
     moves from 0.16 to 0.02 across HAC bandwidths. It also depends on the start month (spring 2016
     belongs to the adjustment) (R§4.2).
   * **Proposed addition to §5.2:** "The 2016–19 estimate depends on whether spring 2016 is included and
     on whether the rouble is held fixed, so the evidence for this period is weak rather than zero."

3. **Ex-COVID post-float elasticity "only just significant at 5% (p = 0.050)"** (line 215): **keep, and
   add** that this depends on the bandwidth.
   * The p-value is 0.007 with no HAC lags, 0.11 with 12 lags, and 0.056 with t-inference.
   * A moving-block bootstrap interval with 6-month blocks just includes zero (R§3.1).

4. **"the tenge still reacts to large oil moves"** (lines 22, 461; §5.3).
   * Outside the two episodes, the 10% threshold result (−0.051, p = 0.015) loses significance at 5% with the
     rouble control (p = 0.057) and with dollar + VIX + rouble controls (p = 0.17). *(Corrected 5 Dec 2026: an
     earlier version attributed p = 0.17 to the rouble control alone.)* It vanishes at thresholds of 5–7.5%. It is robust only for moves of 12.5% and
     above, which means 9–14 months (R§5.1).
   * **Proposed:** "Outside those episodes, a response is detectable only in the few months with very
     large oil moves (above about 12%), and this rests on a small number of observations."

5. **Pass-through: "about 12% after a year"** (lines 22, 461): **retain the number, qualify its source.**
   * Without the 2015–16 depreciation, including its lagged effects through July 2017, the 12-month
     estimate is 0.21 with SE 0.16 (R§3.4).
   * **Proposed addition to §5.4:** "This estimate is identified mainly by the 2015–16 depreciation;
     without that episode the estimate is larger but imprecise."
   * The claim "under the managed regime no pass-through is detected" is fine. However, the **difference**
     between the regimes is not robust (p 0.01–0.24, and never below 0.05 with t-inference at the
     paper's bandwidth), so avoid "significantly higher under the float".

6. **Table A1, row "Lagged inflation added (short-run sums)".**
   * The row reports direct lag sums (0.087 at 3 months, 0.060 at 12 months). These are not cumulative
     effects once lagged inflation is in the model, and a reader will take them as "pass-through halves".
   * The dynamic cumulative responses are 0.165 (3 months) and 0.132 (12 months), against a long run of
     0.123 (R§5.2).
   * **Proposed:** report the dynamic cumulative responses in the row. Note in the text that the
     distributed-lag residuals are autocorrelated (Ljung–Box p < 0.001), which the ADL removes.

7. **Table A1, row "August 2015 – July 2016 removed".**
   * Rename it "CPI months August 2015 – July 2016 dummied".
   * Add a note, or an extra row, that the episode still enters through lags until July 2017. Full
     removal gives 0.144 at 3 months and 0.206 at 12 months, both insignificant (R§3.4).

8. **Averaged data.** In Table 2's discussion, note that with monthly-average data the post-float
   elasticity becomes insignificant once the dollar and VIX are controlled for (IMF Brent: −0.062, p = 0.17)
   (R§2.1). The end-of-month result is the robust one.

9. **Global controls** (new short paragraph in §5.1 or a robustness subsection). Suggested text:
   > "Controlling for the broad dollar index, the VIX and the rouble, separately and together, leaves the post-float elasticity between −0.08 and −0.11 and the change at the float significant. These controls are not exogenous: oil is priced in dollars, falls in risk-off episodes and moves the rouble, so the estimates with controls describe the association that is not shared with these variables rather than a causal effect."

## Remove or correct

| # | Text | Problem | Correction |
|---|---|---|---|
| a | Czech & Niftiyev "find no significant link … under fixed rates, but a significant negative link after floating" (line 53). Also "consistent with Czech and Niftiyev (2021)" (line 95). | Their Kazakh model covers the float only and does not compare regimes (Ref§B). | "Czech and Niftiyev (2021) find that oil shocks affected USD/KZT in the floating period after December 2015, but they do not compare it with the managed regime." In line 95, drop "which is consistent with…" or attach it only to the post-float correlation. |
| b | "A structural VAR with the policy rate, as in Köse and Baimaganbetov (2015)" (line 458) | Their SVAR has no policy rate. | "A structural VAR that includes the base rate would trace…" (no citation), or cite a study that has one. |
| c | "they study output and inflation in the managed period" (line 380) | They also study the real exchange rate, which responds only to negative shocks. | "…but they study the real effective exchange rate, output and inflation in the managed period with a structural VAR, so the two findings do not necessarily conflict." |
| d | Edwards & Levy Yeyati: flexible rates dampen shocks "more so for negative ones" (line 50) | Misstates the scope of their asymmetry. | See Ref§B. |
| e | Table A1 note: long-run SE "0.060" | Recomputed 0.0595, which rounds to 0.059 (as in Table 4). | 0.059 |
| f | "Oil rents averaged about 14.8% of GDP over 2005–2021" (line 29) | Not verified: the series could not be downloaded in this session. | Verify against WDI NY.GDP.PETR.RT.ZS before submission, or remove. |
| g | ADF/KPSS sentence (line 94) | Muddled null hypotheses; "augmented" is credited to Said & Dickey (1984). | See Ref§B. |
| h | Campa & Goldberg "regressions of inflation" | Their dependent variable is import-price inflation. | See Ref§B. |

## Not changed

* The headline numbers in Tables 1–4. All 301 printed numbers except one reproduce exactly
  (`REPLICATION_AUDIT.md`).
* The six baseline figures, which regenerate byte-identically. Figure 4's routine compresses the
  devaluation gaps. This matters only for windows ending before mid-2018, by at most 0.037, so the
  figure can stay. Alternatively, replace it with `figures/robustness/p4_rolling_windows.png`, which also
  shows the March 2020 leverage effect.

## Still to do before submission

* Check the "Unchecked" literature characterisations against the full texts (Ref§B), especially:
  * Sugawara (2014);
  * Azhgaliyeva (2014);
  * El Anshasy & Bradley (2012);
  * Korhonen & Mehrotra (2009).
* Read Akhmet & Mussa (2025, NBK). It may need to be cited in §2 and §5.3.
* Add DOIs to the reference list (Ref§A).
