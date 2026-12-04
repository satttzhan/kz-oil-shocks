"""
Descriptive figures for Section 2 of the paper.

    figures/background_levels.png    Brent (USD/bbl) and USD/KZT, monthly, 2005-2025
    figures/background_external.png  fuel share of exports and current account, annual

Run from the repository root:
    python src/figures_background.py
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd

from data_prep import RAW_DIR, build_monthly_panel
from step1_structural_break import FIGURES_DIR, GRID, INK, MUTED, SERIES

EVENTS = [("2009-02", "Feb 2009\ndevaluation"), ("2014-02", "Feb 2014\ndevaluation"), ("2015-08", "Aug 2015\nfloat")]


def _style(ax) -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def plot_levels(path) -> None:
    panel = build_monthly_panel("last", save=False).loc["2005-01":]
    x = panel.index.to_timestamp()
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 5.6), sharex=True)
    for ax, col, title in [(top, "lvl_brent", "Brent crude, USD per barrel (end of month)"),
                           (bottom, "lvl_kzt", "USD/KZT, tenge per dollar (end of month; up = weaker tenge)")]:
        ax.plot(x, panel[col], color=SERIES, linewidth=1.8)
        ax.set_title(title, fontsize=10, color=INK, loc="left")
        _style(ax)
        for month, _ in EVENTS:
            ax.axvline(pd.Period(month, "M").to_timestamp(), color=MUTED, linewidth=0.9, linestyle="--")
    ymax = bottom.get_ylim()[1]
    for month, label in EVENTS:
        bottom.annotate(label, xy=(pd.Period(month, "M").to_timestamp(), ymax), xytext=(-4, -4),
                        textcoords="offset points", ha="right", va="top", fontsize=8, color=INK)
    fig.text(0.01, 0.01, "Sources: FRED (DCOILBRENTEU); National Bank of Kazakhstan.", fontsize=8, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=300)
    plt.close(fig)


def plot_external(path) -> None:
    wb = pd.read_csv(RAW_DIR / "worldbank_annual.csv").set_index("year").loc[2005:2025]
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 5.6), sharex=True)
    top.plot(wb.index, wb["fuel_exports_pct"], color=SERIES, linewidth=1.8, marker="o", markersize=4)
    top.set_title("Fuel exports, % of merchandise exports", fontsize=10, color=INK, loc="left")
    top.set_ylim(0, 85)
    bottom.bar(wb.index, wb["current_account_pct_gdp"], color=SERIES, width=0.7)
    bottom.axhline(0, color=MUTED, linewidth=0.9)
    bottom.set_title("Current account balance, % of GDP", fontsize=10, color=INK, loc="left")
    bottom.set_ylim(-8.5, 9)
    for year in (2011, 2015, 2016, 2020):
        v = wb.loc[year, "current_account_pct_gdp"]
        bottom.annotate(f"{v:+.1f}", xy=(year, v), xytext=(0, 4 if v > 0 else -11),
                        textcoords="offset points", ha="center", fontsize=8, color=INK)
    for ax in (top, bottom):
        _style(ax)
    bottom.set_xticks(range(2005, 2026, 2))
    fig.text(0.01, 0.01, "Source: World Bank, World Development Indicators (TX.VAL.FUEL.ZS.UN, BN.CAB.XOKA.GD.ZS).",
             fontsize=8, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main() -> None:
    FIGURES_DIR.mkdir(exist_ok=True)
    plot_levels(FIGURES_DIR / "background_levels.png")
    plot_external(FIGURES_DIR / "background_external.png")
    print(f"Figures saved to {FIGURES_DIR}")


if __name__ == "__main__":
    main()
