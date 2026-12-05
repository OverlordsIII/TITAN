"""Figures (output/figures/*.svg) and tables (output/summary.md) from experiment.py's output."""
from pathlib import Path

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
FIGURES = OUT / "figures"
DATA = HERE / "data"

SURFACE, INK, INK2, MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"  # validated categorical slots 1-3
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 8.5,
        "axes.titlesize": 9,
        "axes.titlecolor": INK,
        "axes.titlelocation": "left",
        "axes.labelcolor": INK2,
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "grid.linestyle": "-",
        "axes.axisbelow": True,
        "xtick.color": AXIS,
        "ytick.color": AXIS,
        "xtick.labelcolor": INK2,
        "ytick.labelcolor": INK2,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "lines.linewidth": 1.5,
        "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round",
        "legend.frameon": False,
        "legend.fontsize": 8,
        "svg.fonttype": "none",
        "svg.hashsalt": "transitivity",  # stable element ids, so reruns give identical files
    }
)

MEASURES = {  # column: (panel title, format of the observed value, format in tables)
    "transitivity": ("Transitivity", "{:.3f}", "{:.3f}"),
    "distance": ("Mean geodesic distance", "{:.1f}", "{:.2f}"),
    "betweenness": ("Mean betweenness centrality", "{:.3f}", "{:.4f}"),
    "diameter": ("Diameter", "{:.0f}", "{:.1f}"),
    "two_core": ("Proportion in 2-cores", "{:.3f}", "{:.3f}"),
    "centralization": ("Degree centralization", "{:.3f}", "{:.3f}"),
    "density": ("Density", "{:.3f}", "{:.4f}"),
    "main_size": ("Size of main component", "{:.0f}", "{:.1f}"),
    "components": ("Connected components", "{:.0f}", "{:.1f}"),
}
CONDITIONS = {  # (closure, condition) -> label, colour
    (0.0, "baseline acts"): ("No closure", BLUE),
    (1.0, "baseline acts"): ("Full closure, same injection acts", ORANGE),
    (1.0, "recalibrated acts"): ("Full closure, injection acts recalibrated", AQUA),
}


def save(fig, name):
    """SVG for the repository, PNG (200 dpi) for documents and slides."""
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / name, bbox_inches="tight", metadata={"Date": None})
    fig.savefig(FIGURES / name.replace(".svg", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def bootstrap(values, statistic, n=2000, seed=0):
    values = np.asarray(values, float)
    rng = np.random.default_rng(seed)
    draws = [
        statistic(values[rng.integers(len(values), size=len(values))]) for _ in range(n)
    ]
    return np.percentile(draws, [2.5, 97.5])


# ---------------------------------------------------------------- network figures
def figure_measures(
    networks, table2, name="network_measures.svg", series=None, columns=None
):
    """Measures against the closure probability; series: [(label, networks, colour)]."""
    series = series or [("Mean of 1,000 networks", networks, BLUE)]
    columns = columns or list(MEASURES)
    ncols = len(columns) if len(columns) <= 4 else 3
    nrows = -(-len(columns) // ncols)
    size = (8.6, 2.2 * nrows) if ncols == 3 else (2.35 * ncols, 2.7 * nrows)
    fig, axes = plt.subplots(
        nrows, ncols, figsize=size, layout="constrained", squeeze=False
    )
    for ax, column in zip(axes.flat, columns):
        title, fmt, _ = MEASURES[column]
        first = None
        for label, frame, color in series:
            grouped = frame.groupby("closure_prob")
            p = np.array(sorted(frame.closure_prob.unique()))
            mean = grouped[column].mean().loc[p]
            low, high = (
                grouped[column].quantile(0.025).loc[p],
                grouped[column].quantile(0.975).loc[p],
            )
            band = "95% of networks" if len(series) == 1 else None
            ax.fill_between(
                p, low, high, color=color, alpha=0.1, linewidth=0, label=band
            )
            ax.plot(p, mean, color=color, label=label)
            first = mean if first is None else first
        observed = float(table2.loc[column, "observed"])
        ax.axhline(observed, color=INK2, linewidth=0.9)
        # label at the left end, on the side of the line away from the curve there
        below = first.iloc[0] > observed
        ax.annotate(
            f"observed {fmt.format(observed)}",
            (0.0, observed),
            xytext=(10, -3 if below else 3),
            textcoords="offset points",
            ha="left",
            va="top" if below else "bottom",
            color=INK2,
            fontsize=7.5,
        )
        ax.plot(
            0,
            float(table2.loc[column, "simulated_mean"]),
            "o",
            ms=5,
            color=MUTED,
            markeredgecolor=SURFACE,
            markeredgewidth=1.2,
            label="Paper's simulated networks",
        )
        ax.set_title(title)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
        ax.set_xticklabels(["0", ".25", ".5", ".75", "1"])
        ax.margins(x=0.03)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    handles.append(matplotlib.lines.Line2D([], [], color=INK2, linewidth=0.9))
    labels.append("Observed network")
    fig.legend(handles, labels, loc="outside upper center", ncol=4, fontsize=8)
    fig.supxlabel("Triadic closure probability", color=INK2, fontsize=8.5)
    save(fig, name)


def figure_degrees(degrees):
    panels = [
        ("all", "All ties", 20),
        ("Inj", "Injection ties", 20),
        ("SexInj", "Sexual-injection ties", 8),
        ("Sex", "Sexual ties", 4),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(9.4, 2.6), layout="constrained")
    for ax, (tie, title, top) in zip(axes, panels):
        for p, color, size, width, label in [
            (0.0, BLUE, 6.5, 2.6, "No closure"),
            (1.0, ORANGE, 3.5, 1.1, "Full closure"),
        ]:
            d = degrees[
                (degrees.tie_type == tie)
                & (degrees.closure_prob == p)
                & (degrees.degree <= top)
            ]
            ax.plot(
                d.degree,
                d.agents,
                color=color,
                marker="o",
                ms=size,
                lw=width,
                markeredgecolor=SURFACE,
                markeredgewidth=0.8,
                label=label,
            )
        ax.set_title(title)
        ax.set_xlabel("Partners")
    axes[0].set_ylabel("Agents per network")
    axes[0].legend(loc="upper right")
    save(fig, "degree_distributions.svg")


# ---------------------------------------------------------------- outbreak figures
def condition(outbreaks, p, label):
    return outbreaks[(outbreaks.closure_prob == p) & (outbreaks.condition == label)]


def figure_sizes(
    outbreaks,
    name="outbreak_sizes.svg",
    left_title="No closure, calibrated to the paper's median",
):
    s7 = pd.read_csv(DATA / "figure_s7.csv")
    width = (s7.right - s7.left).mean()
    top = max(outbreaks.cases.max(), s7.right.iloc[-1])
    edges = np.r_[s7.left.to_numpy(), np.arange(s7.right.iloc[-1], top + width, width)]
    fig, axes = plt.subplots(
        1, 2, figsize=(9.0, 3.0), layout="constrained", sharey=True
    )
    axes[0].stairs(
        s7.runs,
        np.r_[s7.left, s7.right.iloc[-1]],
        color=MUTED,
        lw=1.5,
        label="Paper (Figure S7)",
    )
    series = [
        ((0.0, "baseline acts"), axes[:2]),
        ((1.0, "baseline acts"), axes[1:]),
        ((1.0, "recalibrated acts"), axes[1:]),
    ]
    for key, targets in series:
        label, color = CONDITIONS[key]
        counts, _ = np.histogram(condition(outbreaks, *key).cases, bins=edges)
        for ax in targets:
            ax.stairs(
                counts * 1000 / counts.sum(), edges, color=color, lw=1.5, label=label
            )
    axes[0].set_title(left_title)
    axes[1].set_title("With full triadic closure")
    for ax in axes:
        ax.set_xlabel("Cumulative infections over five years")
        ax.legend(loc="upper center", bbox_to_anchor=(0.45, 1.0))
    axes[0].set_ylabel("Runs per 1,000")
    save(fig, name)


def month_columns(runs):
    """Infections by step: t = 0-60 under the authors' rules, months 1-60 under the inferred ones."""
    first = 0 if "m00" in runs.columns else 1
    return first, [f"m{m:02d}" for m in range(first, 61)]


def figure_curves(outbreaks, name="epidemic_curves.svg"):
    first, months = month_columns(outbreaks)
    x = np.arange(0, 61)
    fig, axes = plt.subplots(
        1, 2, figsize=(9.0, 3.1), layout="constrained", sharey=True
    )
    for ax, title, established in [
        (axes[0], "All runs", False),
        (axes[1], "Runs with 20 or more infections", True),
    ]:
        for key, (label, color) in CONDITIONS.items():
            runs = condition(outbreaks, *key)
            if established:
                runs = runs[runs.cases >= 20]
            curves = runs[months].to_numpy(float)
            if first:  # the initial infection alone at month 0
                curves = np.c_[np.ones(len(runs)), curves]
            q25, q50, q75 = np.percentile(curves, [25, 50, 75], axis=0)
            ax.fill_between(x, q25, q75, color=color, alpha=0.1, linewidth=0)
            ax.plot(x, q50, color=color, label=label)
        ax.set_title(title)
        ax.set_xlabel("Month")
        ax.set_xticks(range(0, 61, 12))
    axes[0].set_ylabel("Cumulative infections (median, IQR)")
    axes[0].legend(loc="upper left")
    save(fig, name)


def figure_dose(outbreaks, networks, name="closure_and_outbreaks.svg"):
    runs = outbreaks[outbreaks.condition == "baseline acts"]
    p = np.array(sorted(runs.closure_prob.unique()))
    transitivity = runs.groupby("closure_prob").transitivity.mean()
    panels = [
        ("Median infections", lambda c: np.median(c), "{:.0f}"),
        ("Runs with fewer than 20 infections", lambda c: np.mean(c < 20), "{:.0%}"),
        (
            "Mean infections, runs with 20 or more",
            lambda c: c[c >= 20].mean(),
            "{:.0f}",
        ),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(9.0, 2.8), layout="constrained")
    for ax, (title, statistic, fmt) in zip(axes, panels):
        values, low, high = [], [], []
        for q in p:
            cases = runs[runs.closure_prob == q].cases.to_numpy(float)
            values.append(statistic(cases))
            lo, hi = bootstrap(cases, statistic)
            low.append(lo)
            high.append(hi)
        values = np.array(values)
        ax.errorbar(
            p,
            values,
            yerr=[values - low, np.array(high) - values],
            color=BLUE,
            marker="o",
            ms=5,
            markeredgecolor=SURFACE,
            markeredgewidth=1,
            capsize=0,
            elinewidth=1.2,
        )
        for q, v, side in [(p[0], values[0], -1), (p[-1], values[-1], 1)]:
            ax.annotate(
                fmt.format(v),
                (q, v),
                xytext=(7 * side, 0),
                textcoords="offset points",
                ha="left" if side > 0 else "right",
                va="center",
                color=INK2,
                fontsize=7.5,
            )
        ax.set_title(title)
        ax.set_xticks(p)
        ax.set_xticklabels([f"{q:g}\n({transitivity[q]:.3f})" for q in p], fontsize=7.5)
        ax.margins(x=0.22, y=0.15)
    axes[1].yaxis.set_major_formatter(
        matplotlib.ticker.PercentFormatter(1.0, decimals=0)
    )
    fig.supxlabel(
        "Triadic closure probability (mean transitivity)", color=INK2, fontsize=8.5
    )
    save(fig, name)


# ---------------------------------------------------------------- tables
def md_table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def mean_sd(series, fmt):
    return f"{fmt.format(series.mean())} ({fmt.format(series.std(ddof=1))})"


def table_networks(networks, table2):
    base, full = (networks[networks.closure_prob == p] for p in (0.0, 1.0))
    rows = []
    for column, (title, _, fmt) in [
        ("people", ("People with a tie", "", "{:.1f}")),
        ("ties", ("Ties", "", "{:.1f}")),
    ] + list(MEASURES.items()):
        if column in table2.index:
            t = table2.loc[column]
            observed, paper = (
                t.observed,
                f"{t.simulated_mean} ({t.simulated_sd})",
            )  # as printed
            share = [
                f"{np.mean(d[column] >= float(t.observed)):.0%}" for d in (base, full)
            ]
        else:
            observed, paper, share = (
                "",
                {"people": "421 (6.6)", "ties": "950 (38.5)"}[column],
                ["", ""],
            )
        rows.append(
            [
                title,
                observed,
                paper,
                mean_sd(base[column], fmt),
                share[0],
                mean_sd(full[column], fmt),
                share[1],
            ]
        )
    return md_table(
        [
            "Measure",
            "Observed",
            "Paper's model",
            "No closure",
            "≥ observed",
            "Full closure",
            "≥ observed",
        ],
        rows,
    )


def table_sweep(networks, pass_rates):
    rows = []
    rates = pass_rates.set_index("closure_prob").pass_rate
    for p, d in networks.groupby("closure_prob"):
        low, high = d.transitivity.quantile([0.025, 0.975])
        rows.append(
            [
                f"{p:g}",
                f"{d.transitivity.mean():.3f} ({low:.3f}–{high:.3f})",
                f"{d.triangles.mean():.0f}",
                f"{d.clustering.mean():.3f}",
                f"{d.distance.mean():.2f}",
                f"{d.diameter.mean():.1f}",
                f"{d.betweenness.mean():.4f}",
                f"{d.main_size.mean():.1f}",
                f"{np.mean(d.transitivity >= 0.166):.0%}",
                f"{rates[p]:.2f}",
            ]
        )
    return md_table(
        [
            "Closure",
            "Transitivity (95% of networks)",
            "Triangles",
            "Mean local clustering",
            "Distance",
            "Diameter",
            "Betweenness",
            "Main component",
            "Transitivity ≥ 0.166",
            "Networks kept",
        ],
        rows,
    )


def table_outbreaks(outbreaks):
    rows = []
    for (label, p), runs in outbreaks.groupby(
        ["condition", "closure_prob"], sort=False
    ):
        cases = runs.cases.to_numpy(float)
        big = cases >= 20
        lo, hi = bootstrap(cases, np.median)
        first, months = month_columns(runs)
        to50 = runs[months].ge(50).to_numpy().argmax(axis=1) + first
        reached = runs.cases >= 50
        rows.append(
            [
                f"{p:g}",
                label,
                f"{runs.injection_acts.iloc[0]:.2f}",
                f"{runs.transitivity.mean():.3f}",
                f"{np.median(cases):.0f} ({lo:.0f}–{hi:.0f})",
                f"{cases.mean():.1f}",
                f"{cases.std(ddof=1):.1f}",
                f"{(~big).mean():.1%}",
                f"{cases[big].mean():.1f}",
                f"{np.median(to50[reached]):.0f}",
                f"{runs.diagnosed.mean() / cases.mean():.0%}",
            ]
        )
    return md_table(
        [
            "Closure",
            "Injection acts set",
            "Injection acts per partnership-month",
            "Transitivity",
            "Median infections (95% CI)",
            "Mean",
            "SD",
            "< 20 infections",
            "Mean of runs ≥ 20",
            "Month of 50th infection",
            "Diagnosed by month 60",
        ],
        rows,
    )


def table_paired(outbreaks):
    base = condition(outbreaks, 0.0, "baseline acts").set_index("seed").cases
    rows = []
    for key in [(1.0, "baseline acts"), (1.0, "recalibrated acts")]:
        other = condition(outbreaks, *key).set_index("seed").cases
        common = base.index.intersection(other.index)
        diff = (other.loc[common] - base.loc[common]).to_numpy(float)
        lo, hi = bootstrap(diff, np.mean)
        w = stats.wilcoxon(diff)
        rows.append(
            [
                CONDITIONS[key][0],
                len(common),
                f"{diff.mean():+.1f} ({lo:+.1f} to {hi:+.1f})",
                f"{np.median(diff):+.0f}",
                f"{w.pvalue:.2g}",
            ]
        )
    return md_table(
        [
            "Against no closure (same seeds: same people and targets)",
            "Pairs",
            "Mean difference in infections (95% CI)",
            "Median difference",
            "Wilcoxon p",
        ],
        rows,
    )


def table_calibration(calibration):
    rows = [
        [
            f"{r.closure_prob:g}",
            f"{r.injection_acts:.2f}",
            r.stage,
            f"{r.median_cases:.1f}",
            f"{r.mean_cases:.1f}",
            f"{r.below_20:.1%}",
            "✓" if r.chosen else "",
        ]
        for r in calibration.sort_values(
            ["closure_prob", "injection_acts"]
        ).itertuples()
    ]
    return md_table(
        ["Closure", "Injection acts", "Stage", "Median", "Mean", "< 20", "Chosen"], rows
    )


def table_sensitivity(sensitivity):
    rows = [
        [
            r.rules,
            f"{r.closure_prob:g}",
            f"{r.transitivity:.3f} ({r.transitivity_sd:.3f})",
            f"{r.people:.1f}",
            f"{r.ties:.1f}",
            f"{r.components:.1f}",
            f"{r.main_size:.1f}",
            f"{r.distance:.2f}",
            f"{r.diameter:.1f}",
            f"{r.pass_rate:.2f}",
        ]
        for r in sensitivity.itertuples()
    ]
    return md_table(
        [
            "Network rules",
            "Closure",
            "Transitivity (SD)",
            "People",
            "Ties",
            "Components",
            "Main component",
            "Distance",
            "Diameter",
            "Networks kept",
        ],
        rows,
    )


def main():
    table2 = pd.read_csv(DATA / "table2.csv", dtype=str).set_index("metric")
    networks = pd.read_csv(OUT / "networks.csv")
    degrees = pd.read_csv(OUT / "degrees.csv")
    figure_measures(networks, table2)
    figure_degrees(degrees)
    sections = [
        (
            "Network measures: observed, the paper's model, and 1,000 networks without and with full closure",
            table_networks(networks, table2),
        ),
        (
            "Closure sweep (1,000 networks each)",
            table_sweep(networks, pd.read_csv(OUT / "pass_rates.csv")),
        ),
    ]
    if (OUT / "sensitivity.csv").exists():
        sections.append(
            (
                "Unstated network rules (500 networks each)",
                table_sensitivity(pd.read_csv(OUT / "sensitivity.csv")),
            )
        )
    if (OUT / "outbreaks.csv").exists():
        outbreaks = pd.read_csv(OUT / "outbreaks.csv")
        figure_sizes(outbreaks)
        figure_curves(outbreaks)
        figure_dose(outbreaks, networks)
        sections += [
            (
                "Injection-act calibration (1,000 runs each, calibration seeds)",
                table_calibration(pd.read_csv(OUT / "calibration.csv")),
            ),
            (
                "Outbreaks (1,000 runs each, evaluation seeds)",
                table_outbreaks(outbreaks),
            ),
            ("Paired comparison", table_paired(outbreaks)),
        ]
    text = "\n\n".join(f"## {title}\n\n{table}" for title, table in sections)
    (OUT / "summary.md").write_text(
        f"# Summary tables\n\nWritten by figures.py.\n\n{text}\n"
    )
    print(text)


if __name__ == "__main__":
    main()
