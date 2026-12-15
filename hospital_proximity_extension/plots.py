"""Plot the hospital comparison and simulated distance groups."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
COLORS = {"baseline": "#365674", "hospital": "#C55528"}
LABELS = {"baseline": "Junye baseline", "hospital": "Hospital proximity + SES"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=HERE / "output",
        help="Directory with monthly.csv and distance_groups.csv",
    )
    args = parser.parse_args()
    months = pd.read_csv(args.out / "monthly.csv")
    groups = pd.read_csv(args.out / "distance_groups.csv")
    arms = list(months.scenario.unique())
    n = months.seed.nunique()
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.5))
    fig.subplots_adjust(left=0.07, right=0.97, bottom=0.23, top=0.72, wspace=0.25)
    fig.text(
        0.055,
        0.915,
        "Hospital access and HIV treatment",
        fontsize=21,
        weight="bold",
        color="#152D43",
    )
    fig.text(
        0.055,
        0.845,
        f"{n:,} networks per scenario   /   440 people per network   /   60 monthly steps   /   Incarceration off",
        fontsize=11,
        color="#456077",
    )
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, labelcolor="#3C5163")
        ax.grid(axis="y", color="#E1E8EF", lw=0.8)
        ax.set_axisbelow(True)
    left.set_title("Mean HIV cases over time", loc="left", weight="bold", pad=12)
    right.set_title(
        "Adherent among those on ART at month 60", loc="left", weight="bold", pad=12
    )
    for i, arm in enumerate(arms):
        curve = months[months.scenario == arm].groupby("month").infections.mean()
        left.plot(
            curve.index, curve.values, lw=2.6, label=LABELS[arm], color=COLORS[arm]
        )
        pooled = (
            groups[groups.scenario == arm]
            .groupby("km_from")[["adherent", "on_art"]]
            .sum()
        )
        rates = pooled.adherent.div(pooled.on_art.replace(0, np.nan))
        width = 0.36 if len(arms) > 1 else 0.6
        x = np.arange(len(rates)) + width * (i - (len(arms) - 1) / 2)
        bars = right.bar(x, rates, color=COLORS[arm], width=width, label=LABELS[arm])
        for bar, val in zip(bars, rates):
            if np.isfinite(val):
                right.text(
                    bar.get_x() + bar.get_width() / 2,
                    val + 0.012,
                    f"{val:.0%}",
                    ha="center",
                    va="bottom",
                    fontsize=8.6,
                    color=COLORS[arm],
                )
    left.legend(loc="upper left", frameon=False, fontsize=9)
    left.set_xticks([1, 12, 24, 36, 48, 60])
    left.set_xlim(1, 60)
    left.set_ylim(bottom=0)
    left.set_xlabel("Month", labelpad=9)
    right.set_xticks(np.arange(5), [f"{a}–{a + 10}" for a in range(0, 50, 10)])
    right.set_xlabel("Simulated distance to hospital (km)", labelpad=9)
    right.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    right.set_ylim(0, min(1.15, max(0.5, right.get_ylim()[1] * 1.18)))
    fig.text(
        0.055,
        0.045,
        "Synthetic distances and socioeconomic status (SES). Rates pool people across runs. Blank bars indicate no one on ART.",
        fontsize=9.2,
        color="#456077",
    )
    fig.savefig(args.out / "hospital_summary.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
