"""Regression tests for the data pipeline, the HAC implementation and the paper's headline numbers."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm

from data_prep import build_monthly_panel, load_cpi
from econ_utils import hac_ols, nw_rule
from global_data import load_global

ROOT = Path(__file__).resolve().parents[1]
HAS_VIX = (ROOT / "data/external/fred_VIXCLS_monthly_eop.csv").exists()


@pytest.fixture(scope="module")
def panel():
    return build_monthly_panel("last", save=False)


def test_checksums_of_committed_raw_data():
    for line in (ROOT / "data/CHECKSUMS.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name


def test_panel_shape_and_no_gaps(panel):
    assert panel.index.min() == pd.Period("2005-01", "M") or panel.index.min() == pd.Period("2004-12", "M")
    assert panel.index.max() == pd.Period("2025-12", "M")
    full = pd.period_range(panel.index.min(), panel.index.max(), freq="M")
    assert len(full) == len(panel), "monthly calendar must have no gaps"
    assert panel[["dl_brent", "dl_kzt"]].dropna().shape[0] == 252


def test_log_changes_are_100_times_log_differences(panel):
    d = 100 * np.log(panel["lvl_kzt"]).diff()
    pd.testing.assert_series_equal(d.dropna(), panel["dl_kzt"].dropna(), check_names=False)


def test_cpi_chaining():
    cpi = load_cpi()
    assert cpi.notna().sum() >= 200
    assert cpi.abs().max() < 10  # monthly log inflation in percent


def test_dollar_splice_continuity():
    g = load_global("eop")
    s = g["dl_usd"].loc["2005-01":"2025-12"]
    assert s.notna().all()
    assert s.abs().max() < 10


def test_nw_rule():
    assert nw_rule(252) == 4 and nw_rule(124) == 4 and nw_rule(40) == 3 and nw_rule(12) == 2


def test_hac_matches_statsmodels(panel):
    d = panel.loc["2015-09":"2025-12", ["dl_kzt", "dl_brent"]].dropna()
    X = sm.add_constant(d[["dl_brent"]])
    ref = sm.OLS(d["dl_kzt"], X).fit(cov_type="HAC", cov_kwds={"maxlags": 4})
    f = hac_ols(d["dl_kzt"], X, maxlags=4)
    np.testing.assert_allclose(f.bse.to_numpy(), ref.bse.to_numpy(), rtol=1e-10)
    ref2 = sm.OLS(d["dl_kzt"], X).fit(cov_type="HAC", cov_kwds={"maxlags": 4, "use_correction": True})
    f2 = hac_ols(d["dl_kzt"], X, maxlags=4, small_sample=True)
    np.testing.assert_allclose(f2.bse.to_numpy(), ref2.bse.to_numpy(), rtol=1e-10)


def test_calendar_hac_differs_from_compressed_when_gap(panel):
    d = panel.loc["2015-09":"2025-12", ["dl_kzt", "dl_brent"]].dropna()
    d = d[~d.index.isin(pd.period_range("2017-01", "2017-06", freq="M"))]
    X = sm.add_constant(d[["dl_brent"]])
    a = hac_ols(d["dl_kzt"], X, maxlags=4, calendar=True).bse["dl_brent"]
    b = hac_ols(d["dl_kzt"], X, maxlags=4, calendar=False).bse["dl_brent"]
    assert a != pytest.approx(b, rel=1e-12)


def test_headline_post_float_elasticity(panel):
    """Table 2 of the paper: post-float elasticity -0.105 (0.015)."""
    d = panel.loc["2015-09":"2025-12", ["dl_kzt", "dl_brent"]].dropna()
    f = hac_ols(d["dl_kzt"], sm.add_constant(d[["dl_brent"]]))
    est, se, _ = f.lincom({"dl_brent": 1})
    assert round(est, 3) == -0.105 and round(se, 3) == 0.015 and f.nobs == 124


def test_dummy_equals_exclusion_point_estimate(panel):
    from step4_robustness import float_design, MAR_MAY_2020
    y, X = float_design(panel, dummies=MAR_MAY_2020)
    a = hac_ols(y, X).params["oil_L0"]
    y2, X2 = float_design(panel)
    keep = ~y2.index.isin([pd.Period(m, "M") for m in MAR_MAY_2020])
    b = sm.OLS(y2[keep], X2[keep]).fit().params["oil_L0"]
    assert a == pytest.approx(b, rel=1e-10)


@pytest.mark.skipif(not HAS_VIX, reason="VIX file not downloaded (python src/global_data.py --fetch)")
def test_global_controls_sample_is_identical(panel):
    from step4_robustness import m1_design, CONTROL_SETS
    from global_data import add_global
    p = add_global(panel, "eop")
    ns = {name: len(m1_design(p, 0, c, start="2005-02")[0]) for name, c in CONTROL_SETS.items()}
    assert len(set(ns.values())) == 1


def test_sup_wald_critical_values_close_to_andrews_tables():
    """Andrews (1993, corrected 2003), 15% trimming: q=1 5% cv 8.68; q=2 5% cv 11.70."""
    from econ_utils import sup_wald_critical_values
    assert sup_wald_critical_values(1)["cv95"] == pytest.approx(8.68, abs=0.25)
    assert sup_wald_critical_values(2)["cv95"] == pytest.approx(11.70, abs=0.3)


def test_oil_rents_average_in_section_2():
    """Section 2.1: oil rents averaged 14.9% of GDP in 2005-2021 and fell by about half in 2014-15."""
    r = pd.read_csv(ROOT / "data/raw/worldbank_oil_rents.csv").set_index("year")["oil_rents_pct_gdp"]
    assert round(r.loc[2005:2021].mean(), 1) == 14.9
    assert r.loc[2015] / r.loc[2014] - 1 == pytest.approx(-0.50, abs=0.01)
