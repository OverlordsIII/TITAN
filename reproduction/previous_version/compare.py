"""Compare simulated cohorts with every published result of Singleton et al. (2021).

Input: output/runs.csv from simulate.py (one row per accepted network), or label=path@statistic
arguments for several run sets. Output: output/comparison/outbreak.csv, table2.csv, figure3.csv,
figure4.csv.

Verdict rules (fixed before looking at results):
  outbreak statistics   reproduced if within 10% of the published value (5 percentage points for
                        shares), partial within 25% (10 points), otherwise not. The statistic an
                        engine was calibrated to is marked instead of graded.
  Table 2 and size      reproduced if the simulated mean is within one published SD of the
                        published mean, partial within two, otherwise not.
  Figures 3 and 4       the paper states a direction for some associations. Reproduced if the OLS
                        slope has that sign and its 95% interval excludes zero, partial if the sign
                        agrees but the interval includes zero, otherwise not. Associations the paper
                        does not describe are reported without a verdict.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

# Results section and supplement (Incidence Calibration, Figure S7 caption).
OUTBREAK = [  # statistic, published value, kind
    ("mean", 176.0, "relative"),  # supplement: mean after incidence calibration
    ("median", 156.0, "relative"),
    ("sd", 87.4, "relative"),
    ("minimum", 1.0, "relative"),
    ("maximum", 273.0, "relative"),
    ("below_20_share", 0.231, "points"),
    ("mean_of_runs_20_plus", 165.0, "relative"),
    # Share of the 60 months in which more than half of the infected were on treatment.
    ("majority_treated_time_below_20", 0.467, "points"),
    ("majority_treated_time_20_plus", 0.029, "points"),
]
SIZE = [("people", 421.0, 6.6), ("ties", 950.0, 38.5)]  # supplement, accepted networks
FIGURE3_SIGN = {"density": 1, "betweenness": -1, "distance": -1, "diameter": -1}
FIGURE3 = [
    "components",
    "main_size",
    "density",
    "betweenness",
    "distance",
    "diameter",
    "centralization",
    "two_core",
    "transitivity",
]
FIGURE4 = {  # Figure 4 panel: (runs.csv column, stated sign)
    "betweenness of the initial infection": ("ii_betweenness", 1),
    "degree centrality of the initial infection": ("ii_degree_centrality", 1),
    "geodesic distance of the initial infection": ("ii_mean_distance", -1),
    "degree of the initial infection": ("ii_degree", None),
    "closeness of the initial infection": ("ii_closeness", None),
    "eigenvector centrality of the initial infection": ("ii_eigenvector", None),
    "eccentricity of the initial infection": ("ii_eccentricity", None),
}


def grade(error, reproduced, partial):
    return (
        "reproduced"
        if error <= reproduced
        else "partial"
        if error <= partial
        else "not reproduced"
    )


def s7_distance(cases):
    """Half chi-square distance between run proportions and the Figure S7 histogram."""
    s7 = pd.read_csv(DATA / "figure_s7.csv")
    edges = np.r_[s7["left"].to_numpy(), s7["right"].iloc[-1]]
    counts, _ = np.histogram(np.clip(cases, None, edges[-1] - 1e-9), bins=edges)
    p, q = counts / len(cases), s7["runs"].to_numpy() / s7["runs"].sum()
    return float(np.sum((p - q) ** 2 / (p + q + 1e-12)) / 2)


def outbreak(runs, label, calibrated):
    cases = runs["cases_including_initial"].to_numpy(float)
    big = cases >= 20
    values = dict(
        mean=cases.mean(),
        median=np.median(cases),
        sd=cases.std(ddof=1),
        minimum=cases.min(),
        maximum=cases.max(),
        below_20_share=(~big).mean(),
        mean_of_runs_20_plus=cases[big].mean(),
    )
    if "majority_treated_months" in runs:
        treated = runs["majority_treated_months"].to_numpy(float) / runs[
            "months"
        ].to_numpy(float)
        values.update(
            majority_treated_time_below_20=treated[~big].mean(),
            majority_treated_time_20_plus=treated[big].mean(),
        )
    rows = []
    for name, published, kind in OUTBREAK:
        if name not in values:
            continue
        if kind == "points":
            error, verdict = abs(values[name] - published), grade(
                abs(values[name] - published), 0.05, 0.10
            )
        else:
            error = abs(values[name] / published - 1)
            verdict = grade(error, 0.10, 0.25)
        rows.append(
            dict(
                engine=label,
                statistic=name,
                published=published,
                simulated=values[name],
                error=error,
                verdict="calibration target" if name == calibrated else verdict,
            )
        )
    rows.append(
        dict(
            engine=label,
            statistic="figure_s7_distance",
            published=0.0,
            simulated=s7_distance(cases),
            error=np.nan,
            verdict="lower is closer",
        )
    )
    return rows


def table2(runs, label):
    published = pd.read_csv(DATA / "table2.csv").set_index("metric")
    rows = []
    for name, mean, sd in SIZE:
        z = abs(runs[name].mean() - mean) / sd
        rows.append(
            dict(
                engine=label,
                metric=name,
                published_mean=mean,
                published_sd=sd,
                simulated_mean=runs[name].mean(),
                simulated_sd=runs[name].std(ddof=1),
                z=z,
                verdict=grade(z, 1, 2),
            )
        )
    for name, row in published.iterrows():
        if name not in runs:
            continue
        z = abs(runs[name].mean() - row["mean"]) / row["sd"]
        rows.append(
            dict(
                engine=label,
                metric=name,
                published_mean=row["mean"],
                published_sd=row["sd"],
                simulated_mean=runs[name].mean(),
                simulated_sd=runs[name].std(ddof=1),
                z=z,
                verdict=grade(z, 1, 2),
            )
        )
    return rows


def regression(runs, column, sign, label, panel):
    x, y = runs[column].to_numpy(float), runs["cases_including_initial"].to_numpy(float)
    fit = stats.linregress(x, y)
    half = stats.t.ppf(0.975, len(x) - 2) * fit.stderr
    lower, upper = fit.slope - half, fit.slope + half
    if sign is None:
        verdict = "direction not stated"
    elif np.sign(fit.slope) == sign:
        verdict = "reproduced" if lower > 0 or upper < 0 else "partial"
    else:
        verdict = "not reproduced"
    return dict(
        engine=label,
        panel=panel,
        column=column,
        stated_sign=sign or "",
        slope=fit.slope,
        lower_95=lower,
        upper_95=upper,
        p_value=fit.pvalue,
        r_squared=fit.rvalue**2,
        verdict=verdict,
    )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "runs",
        nargs="*",
        default=[f"main={HERE / 'output' / 'runs.csv'}@median"],
        help="label=path/to/runs.csv@calibrated statistic (mean or median)",
    )
    parser.add_argument("--out", type=Path, default=HERE / "output" / "comparison")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    tables = {k: [] for k in ("outbreak", "table2", "figure3", "figure4")}
    for item in args.runs:
        label, path = item.split("=", 1)
        path, _, calibrated = path.partition("@")
        runs = pd.read_csv(path)
        tables["outbreak"] += outbreak(runs, label, calibrated)
        tables["table2"] += table2(runs, label)
        tables["figure3"] += [
            regression(runs, m, FIGURE3_SIGN.get(m), label, m)
            for m in FIGURE3
            if m in runs
        ]
        tables["figure4"] += [
            regression(runs, c, s, label, panel)
            for panel, (c, s) in FIGURE4.items()
            if c in runs
        ]
    for name, rows in tables.items():
        frame = pd.DataFrame(rows)
        frame.to_csv(args.out / f"{name}.csv", index=False)
        print(
            f"\n{name}\n{frame.to_string(index=False, float_format=lambda v: f'{v:.4g}')}"
        )


if __name__ == "__main__":
    main()
