"""
Small, dependency-light estimation utilities used by step4_robustness.py.

Why not only statsmodels: the robustness work needs (i) Newey-West covariance
computed on calendar time, so that dropping observations never makes two
non-adjacent months look adjacent, (ii) a choice between normal and Student-t
reference distributions, and (iii) linear combinations and Wald tests on the
same covariance matrix. With no gaps and no small-sample correction,
hac_ols() reproduces statsmodels' HAC (Bartlett kernel) exactly; see
tests/test_econ_utils.py.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats


def nw_rule(n_obs: int) -> int:
    """Newey-West (1994) rule of thumb used throughout the paper: floor(4 (T/100)^(2/9))."""
    return int(np.floor(4 * (n_obs / 100) ** (2 / 9)))


@dataclass
class Fit:
    params: pd.Series
    cov: pd.DataFrame
    resid: pd.Series
    nobs: int
    k: int
    df_resid: int
    maxlags: int
    use_t: bool
    rsquared: float
    index: pd.PeriodIndex
    X: pd.DataFrame
    y: pd.Series

    @property
    def bse(self) -> pd.Series:
        return pd.Series(np.sqrt(np.diag(self.cov.to_numpy())), index=self.params.index)

    def _p(self, t: float) -> float:
        if self.use_t:
            return float(2 * stats.t.sf(abs(t), self.df_resid))
        return float(2 * stats.norm.sf(abs(t)))

    def lincom(self, weights: dict[str, float]) -> tuple[float, float, float]:
        w = np.array([weights.get(n, 0.0) for n in self.params.index])
        est = float(w @ self.params.to_numpy())
        se = float(np.sqrt(w @ self.cov.to_numpy() @ w))
        return est, se, self._p(est / se) if se > 0 else np.nan

    def wald(self, rows: list[dict[str, float]], r: np.ndarray | None = None) -> tuple[float, float]:
        """Wald test of R b = r. Returns (statistic/q, p) using F(q, df) if use_t else chi2(q)/q."""
        names = list(self.params.index)
        R = np.array([[row.get(n, 0.0) for n in names] for row in rows])
        r = np.zeros(len(rows)) if r is None else r
        d = R @ self.params.to_numpy() - r
        V = R @ self.cov.to_numpy() @ R.T
        stat = float(d @ np.linalg.solve(V, d))
        q = len(rows)
        if self.use_t:
            return stat / q, float(stats.f.sf(stat / q, q, self.df_resid))
        return stat / q, float(stats.chi2.sf(stat, q))


def hac_ols(y: pd.Series, X: pd.DataFrame, maxlags: int | None = None, use_t: bool = False,
            small_sample: bool = False, calendar: bool = True) -> Fit:
    """
    OLS with Newey-West (Bartlett) covariance.

    y, X: indexed by a monthly PeriodIndex (rows may be missing months).
    maxlags: HAC bandwidth; None -> nw_rule(n). 0 -> White (HC0).
    calendar: if True, autocovariances are computed at calendar distances, with
              zero scores for months that are not in the sample (no gap compression).
              If False, rows are treated as consecutive (what statsmodels does).
    small_sample: multiply the covariance by n/(n-k).
    """
    idx = pd.PeriodIndex(y.index)
    Xa = X.to_numpy(dtype=float)
    ya = y.to_numpy(dtype=float)
    n, k = Xa.shape
    XtX_inv = np.linalg.pinv(Xa.T @ Xa)
    b = XtX_inv @ Xa.T @ ya
    e = ya - Xa @ b
    L = nw_rule(n) if maxlags is None else int(maxlags)

    u = Xa * e[:, None]
    if calendar:
        pos = np.array([(p - idx.min()).n for p in idx])
        G = np.zeros((pos.max() + 1, k))
        G[pos] = u
    else:
        G = u
    S = G.T @ G
    for lag in range(1, L + 1):
        w = 1 - lag / (L + 1)
        Gamma = G[lag:].T @ G[:-lag]
        S += w * (Gamma + Gamma.T)
    V = XtX_inv @ S @ XtX_inv
    if small_sample:
        V *= n / (n - k)
    names = list(X.columns)
    tss = ((ya - ya.mean()) ** 2).sum()
    return Fit(
        params=pd.Series(b, index=names), cov=pd.DataFrame(V, index=names, columns=names),
        resid=pd.Series(e, index=idx), nobs=n, k=k, df_resid=n - k, maxlags=L, use_t=use_t,
        rsquared=float(1 - (e ** 2).sum() / tss), index=idx, X=X, y=y,
    )


def block_bootstrap(y: pd.Series, X: pd.DataFrame, weights: dict[str, float], block: int = 6,
                    reps: int = 1999, seed: int = 20261204) -> dict[str, float]:
    """
    Moving-block (pairs) bootstrap of a linear combination of OLS coefficients.
    Rows must not contain single-observation dummies (drop those rows first).
    Returns percentile 95% CI and the share of draws with the opposite sign to the estimate.
    """
    rng = np.random.default_rng(seed)
    Xa = X.to_numpy(float)
    ya = y.to_numpy(float)
    n = len(ya)
    w = np.array([weights.get(c, 0.0) for c in X.columns])
    est = float(w @ np.linalg.lstsq(Xa, ya, rcond=None)[0])
    starts_max = n - block + 1
    nblocks = int(np.ceil(n / block))
    draws = np.empty(reps)
    for r in range(reps):
        s = rng.integers(0, starts_max, nblocks)
        ix = (s[:, None] + np.arange(block)[None, :]).ravel()[:n]
        bb = np.linalg.lstsq(Xa[ix], ya[ix], rcond=None)[0]
        draws[r] = w @ bb
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return {"estimate": est, "ci_low": float(lo), "ci_high": float(hi),
            "share_opposite_sign": float(np.mean(np.sign(draws) != np.sign(est))), "reps": reps, "block": block}


def sup_wald_critical_values(q: int, trim: float = 0.15, reps: int = 20000, steps: int = 2000,
                             seed: int = 1993) -> dict[str, float]:
    """
    Simulated asymptotic critical values of the Andrews (1993) sup-Wald statistic for q
    restrictions with symmetric trimming `trim`: sup over pi in [trim, 1-trim] of
    ||B(pi) - pi B(1)||^2 / (pi (1 - pi)), B a q-dimensional Brownian motion.
    """
    rng = np.random.default_rng(seed)
    grid = np.arange(1, steps + 1) / steps
    lo, hi = int(np.ceil(trim * steps)) - 1, int(np.floor((1 - trim) * steps)) - 1
    sups = np.empty(reps)
    for r in range(reps):
        W = np.cumsum(rng.standard_normal((steps, q)) / np.sqrt(steps), axis=0)
        g = grid[lo:hi + 1]
        bridge = W[lo:hi + 1] - g[:, None] * W[-1]
        sups[r] = ((bridge ** 2).sum(axis=1) / (g * (1 - g))).max()
    return {"q": q, "trim": trim, "cv90": float(np.quantile(sups, 0.90)), "cv95": float(np.quantile(sups, 0.95)),
            "cv99": float(np.quantile(sups, 0.99)), "draws": sups}
