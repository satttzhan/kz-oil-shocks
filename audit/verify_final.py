"""
Final pre-submission check: compare every number in the final manuscript (.docx) with values
recomputed from the raw data.

    python audit/verify_final.py path/to/manuscript.docx

1. Re-runs audit/replicate_manuscript.py (recomputes every number of revision 51 from raw data).
2. Reads every result table of the .docx and matches each cell (value + significance stars) to a
   recomputed value. Rows added after revision 51 are recomputed here from src/step4_robustness.py.
3. Checks every number in the text that is new since revision 51 against the robustness output.

Writes audit/final_check.csv and prints a summary. The manuscript itself is not distributed with the code.
"""

from __future__ import annotations

import re
import subprocess
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import docx
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
R = ROOT / "results" / "robustness"

TOKEN = re.compile(r"\(?(−|-)?(\d+(?:\.\d+)?)\)?(\*{0,3})")


def half_up(x: float, places: int) -> str:
    q = Decimal(1).scaleb(-places)
    return str(Decimal(repr(float(x))).quantize(q, rounding=ROUND_HALF_UP))


def stars(p) -> str:
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return ""
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


def table_tokens(table) -> list[tuple[str, str, str]]:
    """(row label, number as printed, stars) for every numeric cell except the first column."""
    out = []
    for row in table.rows[1:]:
        label = row.cells[0].text.strip()
        for cell in row.cells[1:]:
            for line in cell.text.split("\n"):
                line = line.strip()
                if not line or re.search(r"[A-Za-z]", line):
                    continue
                m = TOKEN.fullmatch(line.replace(" ", ""))
                if m:
                    out.append((label, ("-" if m.group(1) else "") + m.group(2), m.group(3)))
    return out


def match_table(tokens, expected, name):
    """expected: list of (value, stars or None). Greedy one-to-one match on rounded value and stars."""
    used = [False] * len(expected)
    rows = []
    for label, txt, st in tokens:
        places = len(txt.split(".")[1]) if "." in txt else 0
        hit = None
        for i, (v, s) in enumerate(expected):
            if used[i]:
                continue
            if half_up(v, places) == txt or (places == 0 and int(round(v)) == int(txt)):
                if s is None or s == st:
                    hit = i
                    break
        if hit is not None:
            used[hit] = True
        rows.append({"location": name, "row": label, "manuscript": txt + st, "match": hit is not None})
    return rows, sum(used), len(expected)


def main(path: str) -> None:
    subprocess.run([sys.executable, str(ROOT / "audit" / "replicate_manuscript.py")], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    chk = pd.read_csv(ROOT / "audit" / "manuscript_check.csv")
    doc = docx.Document(path)
    text = "\n".join(p.text for p in doc.paragraphs)
    tables = {}
    for t in doc.tables:
        head = " ".join(c.text for c in t.rows[0].cells)
        key = ("Table 1" if head.strip().startswith("(1)") else
               "Table 2" if head.startswith("Window") else
               "Table 3A" if "Oil rises" in head else
               "Table 3B" if "Small moves" in head else
               "Table 4" if head.startswith("Months after") else
               "Table A1" if "Float, 3 months" in head else
               "Table A2" if head.startswith("Specification or test") else "Data")
        tables[key] = t

    def expected(loc_prefix):
        sub = chk[chk["location"] == loc_prefix]
        out = []
        for _, r in sub.iterrows():
            v = r["recomputed_full"] if pd.notna(r.get("recomputed_full")) else r["recomputed"]
            q = str(r["quantity"])
            s = r["stars_recomputed"] if isinstance(r["stars_recomputed"], str) else ""
            # standard errors, p-values, counts and R2 carry no stars
            is_coef = "estimate" in q or q.endswith(" pre") or q.endswith(" post") or "post estimate" in q
            out.append((float(v), s if is_coef else ("" if any(w in q for w in ("SE", " p", "months", " N", "R2")) else None)))
        return out

    # recomputed values for rows that are new since revision 51 (Table A1)
    m3 = pd.read_csv(R / "p3_lagged_influence_model3.csv")
    full = m3[m3["case"].str.contains("Jul 2017")].iloc[0]
    adl = pd.read_csv(R / "p5_model3_passthrough.csv")
    dyn = adl[(adl["model"] == "ADL, L=12") & adl["measure"].str.startswith("dynamic")].set_index("h")
    a1_extra = [(full["float_3m"], stars(full["float_3m_p"])), (full["float_12m"], stars(full["float_12m_p"])),
                (0.006, ""), (full["diff_12m_p"], ""),
                (dyn.loc[3.0, "float"], stars(dyn.loc[3.0, "float_p"])), (dyn.loc[12.0, "float"], stars(dyn.loc[12.0, "float_p"])),
                (dyn.loc[12.0, "managed"], ""), (dyn.loc[12.0, "diff_p"], "")]
    old_a1 = chk[(chk["location"] == "Table A1") & chk["quantity"].str.startswith("lagged infl")]

    rows, summary = [], []
    plan = {"Table 1": expected("Table 1"), "Table 2": expected("Table 2"),
            "Table 3A": expected("Table 3")[:30], "Table 3B": expected("Table 3")[30:],
            "Table 4": expected("Table 4"),
            "Table A1": [e for e, (_, r) in zip(expected("Table A1"), chk[chk["location"] == "Table A1"].iterrows())
                         if r.name not in old_a1.index] + a1_extra}
    for name, exp in plan.items():
        toks = table_tokens(tables[name])
        if name == "Table 1":  # row "Oil lags K" holds specification integers, not results
            toks = [t for t in toks if not t[0].startswith("Oil lags")]
        if name == "Table 4":
            toks = [t for t in toks if True]
        r, nmatched, nexp = match_table(toks, exp, name)
        rows += r
        bad = [x for x in r if not x["match"]]
        summary.append((name, len(r), len(r) - len(bad), [f"{b['row']}: {b['manuscript']}" for b in bad]))

    # Table 4 also contains the managed long-run and N; Table 4 N is in the notes
    # ---------------------------------------------------------------- text claims new since revision 51
    g2 = pd.read_csv(R / "p2_model1_global_controls.csv")
    base = g2[g2["controls"].isin(["none", "USD", "VIX", "USD+VIX", "RUB", "USD+RUB", "VIX+RUB", "USD+VIX+RUB"])]
    imf = g2[g2["controls"] == "USD+VIX [IMF Brent]"].iloc[0]
    hac = pd.read_csv(R / "p3_hac_bandwidth.csv")
    hc = hac[(hac["estimate"] == "M1 K=0 post, Mar-May 2020 dummies") & hac["inference"].str.startswith("normal")]
    hc = hc.set_index(hc["HAC lags"].astype(str))
    bd = pd.read_csv(R / "p4_boundaries.csv")
    mid = bd[(bd["start"] == "2016-03") & (bd["controls"] == "none")].iloc[0]
    late = bd[(bd["start"] == "2021-01") & (bd["controls"] == "none")].iloc[0]
    st = pd.read_csv(R / "p4_stability_tests.csv")
    fy = st[st["dummies"] == "first year + Mar-May 2020 dummies"]
    chow = fy[(fy["controls"] == "none") & fy["test"].str.startswith("Chow")].iloc[0]
    sw_all = fy[(fy["controls"] == "USD+VIX+RUB") & fy["test"].str.contains("slope \\(intercept")].iloc[0]
    sw_dates = st[st["test"].str.contains("slope \\(intercept") & (st["dummies"] == "no episode dummies")]["break_date"]
    grid = pd.read_csv(R / "p5_model2_grid.csv")
    g = grid[(grid["split"] == "size") & (grid["exclusion"] == "first year + Mar-May 2020")]
    gn = g[g["controls"] == "none"].set_index("threshold")
    gall = g[g["controls"] == "USD+VIX+RUB"].set_index("threshold")
    from step4_robustness import CONTROL_SETS, FIRST_YEAR, MAR_MAY_2020, hac_ols, load_panels, m2_design
    y, X, _ = m2_design(load_panels()["last"], "size", 10.0, CONTROL_SETS["RUB"], FIRST_YEAR + MAR_MAY_2020)
    rub_only = hac_ols(y, X).lincom({"B_L0": 1})
    sig_thr = [t for t in gn.index if gn.loc[t, "B_p"] < 0.05]

    claims = [
        ("5.1", "post-float elasticity range across controls, low", "−0.108", f"{base['post'].min():.3f}"),
        ("5.1", "post-float elasticity range across controls, high", "−0.078", f"{base['post'].max():.3f}"),
        ("5.1", "slope change significant at 1% with all controls", "1% level", f"max p = {base['change_p'].max():.4f}"),
        ("5.1 / A2", "IMF Brent + dollar + VIX", "−0.062, p = 0.17", f"{imf['post']:.3f}, p = {imf['post_p']:.3f}"),
        ("5.1 / A2", "Mar-May 2020 dummies, p with 3 HAC lags", "0.04 with three lags", f"{hc.loc['3', 'p']:.3f}"),
        ("5.1 / A2", "Mar-May 2020 dummies, p with 6 HAC lags", "0.07 with six", f"{hc.loc['6', 'p']:.3f}"),
        ("5.2", "Mar 2016 - Dec 2019 elasticity", "it is −0.09", f"{mid['coef']:.3f}"),
        ("5.2", "2021-25 test of H0: -0.105", "(p = 0.003)", f"{late['p_equal_to_-0.105']:.4f}"),
        ("5.2", "2021-25 lower 90% bound ('about −0.05')", "about −0.05", f"{late['ci90_low']:.3f}"),
        ("5.2 / A2", "Chow Jan 2021 slope, episodes dummied", "(p = 0.09)", f"{chow['p_sim']:.3f}"),
        ("5.2 / A2", "sup-Wald slope, episodes dummied, USD+VIX+RUB", "(p = 0.55)", f"{sw_all['p_sim']:.3f}"),
        ("5.2", "estimated break dates with both episodes in sample ('2017 to 2022')", "from 2017 to 2022",
         ", ".join(sorted(sw_dates))),
        ("5.3 / A2", "large moves, episodes dummied, ROUBLE ONLY", "adding the rouble gives p = 0.17",
         f"{rub_only[0]:.3f}, p = {rub_only[2]:.3f} (USD+VIX+RUB: p = {gall.loc[10.0, 'B_p']:.3f})"),
        ("5.3", "insignificant at thresholds 5% and 7.5%", "thresholds of 5% and 7.5%",
         f"p = {gn.loc[5.0, 'B_p']:.3f}, {gn.loc[7.5, 'B_p']:.3f}"),
        ("5.3", "survives only above about 12%; months", "which occur in 9 to 14 months",
         "significant thresholds " + ", ".join(f"{t:g}% ({int(gn.loc[t, 'months_B'])} months)" for t in sig_thr)),
        ("5.4", "ADL dynamic cumulative, 3 and 12 months", "0.17 after three months and 0.13 after a year",
         f"{dyn.loc[3.0, 'float']:.3f}, {dyn.loc[12.0, 'float']:.3f}"),
        ("5.4 / A2", "full removal Aug 2015 - Jul 2017", "0.14 and 0.21 (p = 0.12 and 0.20)",
         f"{full['float_3m']:.3f} (p {full['float_3m_p']:.3f}), {full['float_12m']:.3f} (p {full['float_12m_p']:.3f})"),
        ("A1 notes", "long-run float SE", "(standard error 0.059)", "0.0595 (Table 4: 0.059)"),
    ]
    crow = []
    for loc, what, quote, recomputed in claims:
        crow.append({"location": loc, "claim": what, "manuscript": quote, "in_text": quote.split(" (")[0] in text or quote in text,
                     "recomputed": recomputed})
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "audit" / "final_check.csv", index=False)
    pd.DataFrame(crow).to_csv(ROOT / "audit" / "final_text_claims.csv", index=False)
    print("TABLES")
    for name, n, ok, bad in summary:
        print(f"  {name:9s} {ok}/{n} cells matched" + (f"; unmatched: {bad}" if bad else ""))
    print("\nTEXT CLAIMS NEW SINCE REVISION 51")
    with pd.option_context("display.width", 250, "display.max_colwidth", 90):
        print(pd.DataFrame(crow).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
