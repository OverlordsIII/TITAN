"""Compare the simulated runs with every published result of Singleton et al. (2021).

Input: output/runs.csv from simulate.py. Output: output/comparison/*.csv.

Verdict rules:
  outbreak statistics   both values are estimates from 1000 runs, so the difference is compared with
                        sqrt(2) x the runs' bootstrap standard error (as for the slopes below):
                        reproduced if within 1.96 of those, partial if within 10% (5 points for shares).
                        The bootstrap cannot move a sample minimum or maximum, so those two are
                        reproduced within 5% and partial within 10%.
  Figure S7             two-sample chi-square homogeneity test of the 20 published bins against the
                        runs' counts (df 19): reproduced if p >= 0.05.
  Table 2 and sizes     reproduced if the simulated mean is within one published SD of the published
                        mean (and the published SD within 25% of the simulated SD), partial within two.
                        Published means are rounded (e.g. betweenness 0.006), so the distance is taken to
                        the rounding interval of the printed value.
  Figures 3 and 4       the published regression line (digitized, data/figure3_4_lines.csv) against
                        the runs' OLS slope: z = difference / (sqrt(2) x standard error), treating the
                        published slope as an estimate from 1000 runs of the same model. Reproduced if
                        |z| < 1.96, partial if < 3. The direction stated in Section 3.2 is also checked.
  Figures S4-S6         the authors' 2000 unfiltered networks against 2000 unfiltered networks built
                        with network.py: mean count of main-component members at each typed degree.

Against the authors' own runs (data/authors_runs.csv, from their December 2026 release; skipped if
absent), written to output/comparison/authors_*.csv:
  authors_outbreak      the outbreak statistics of the authors' 1000 published runs, unrounded:
                        z = difference / sqrt(se_authors^2 + se_runs^2), both bootstrap SEs.
  authors_slopes        the authors' exact OLS line of every Figure 3/4 panel:
                        z = difference / sqrt(se_authors^2 + se_runs^2). Reproduced if |z| < 1.96,
                        partial if < 3.
  authors_distributions every network measure and the outcome: mean difference in the authors' SDs
                        and the two-sample KS test. Reproduced if KS p >= 0.05, partial if the means
                        are within 0.2 SD.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
AUTHORS = DATA / "authors_runs.csv"  # data/extract_authors.py

OUTBREAK = [  # statistic, published value, kind (Results section 3.2 and Figure S7)
    ("median", 156.0, "relative"),
    ("sd", 87.4, "relative"),
    ("minimum", 1.0, "relative"),
    ("maximum", 273.0, "relative"),
    ("below_20_share", 0.231, "points"),
    ("mean_of_runs_20_plus", 165.0, "relative"),
    ("half_treated_time_below_20", 0.467, "points"),
    ("half_treated_time_20_plus", 0.029, "points"),
]
SIZE = [("people", 421.0, 6.6), ("ties", 950.0, 38.5)]  # Results 3.1
STATED_SIGN = {
    "density": 1,
    "betweenness": -1,
    "distance": -1,
    "diameter": -1,
    "ii_betweenness": 1,
    "ii_degree": 1,
    "ii_eccentricity": -1,
}


def outbreak_values(runs):
    cases = runs["cases_including_initial"].to_numpy(float)
    big = cases >= 20
    # share of months with ART / HIV >= 0.5, the authors' definition (their script 6)
    treated = runs["half_treated_months"].to_numpy(float) / runs["months"].to_numpy(
        float
    )
    return dict(
        median=np.median(cases),
        sd=cases.std(ddof=1),
        minimum=cases.min(),
        maximum=cases.max(),
        below_20_share=(~big).mean(),
        mean_of_runs_20_plus=cases[big].mean(),
        half_treated_time_below_20=treated[~big].mean(),
        half_treated_time_20_plus=treated[big].mean(),
    )


def outbreak(runs, boot=2000, seed=0):
    values = outbreak_values(runs)
    rng = np.random.default_rng(seed)
    samples = [
        outbreak_values(runs.iloc[rng.integers(len(runs), size=len(runs))])
        for _ in range(boot)
    ]
    rows = []
    for name, published, kind in OUTBREAK:
        boot = np.array([s[name] for s in samples])
        lo, hi = np.percentile(boot, [2.5, 97.5])
        z = (
            (values[name] - published) / (np.sqrt(2) * boot.std(ddof=1))
            if boot.std() > 0
            else np.nan
        )
        if name in ("minimum", "maximum"):
            error = abs(values[name] / published - 1)
            verdict = (
                "reproduced"
                if error <= 0.05
                else "partial"
                if error <= 0.10
                else "not reproduced"
            )
            lo = hi = z = np.nan
        elif abs(z) < 1.96:
            verdict = "reproduced"
        else:
            close = (
                abs(values[name] - published) <= 0.05
                if kind == "points"
                else abs(values[name] / published - 1) <= 0.10
            )
            verdict = "partial" if close else "not reproduced"
        rows.append(
            dict(
                statistic=name,
                published=published,
                simulated=values[name],
                lower_95=lo,
                upper_95=hi,
                z=z,
                verdict=verdict,
            )
        )
    return rows


def figure_s7(runs):
    s7 = pd.read_csv(DATA / "figure_s7.csv")
    edges = np.r_[s7["left"].to_numpy(), s7["right"].iloc[-1]]
    cases = runs["cases_including_initial"].to_numpy(float)
    counts, _ = np.histogram(np.clip(cases, None, edges[-1] - 1e-9), bins=edges)
    published = s7["runs"].to_numpy()
    a, b = counts * 1000 / len(cases), published
    chi2 = float(((a - b) ** 2 / (a + b)).sum())
    p = float(stats.chi2.sf(chi2, len(a) - 1))
    table = pd.DataFrame(
        dict(left=s7["left"], right=s7["right"], published=published, simulated=counts)
    )
    return table, dict(
        statistic="figure_s7_two_sample_chi2",
        published=0.0,
        simulated=chi2,
        lower_95=np.nan,
        upper_95=p,
        verdict="reproduced" if p >= 0.05 else "not reproduced",
    )


def _half_unit(text):
    """Half of the last printed digit's unit, e.g. '0.006' -> 0.0005, '421' -> 0.5."""
    decimals = len(text.split(".")[1]) if "." in text else 0
    return 0.5 * 10**-decimals


def table2(runs):
    published = pd.read_csv(DATA / "table2.csv", dtype=str).set_index("metric")
    rows = []
    items = [(n, m, s, 0.5) for n, m, s in SIZE] + [
        (n, float(r["mean"]), float(r["sd"]), _half_unit(r["mean"]))
        for n, r in published.iterrows()
    ]
    for name, mean, sd, half in items:
        z = max(0.0, abs(runs[name].mean() - mean) - half) / sd
        sd_ratio = runs[name].std(ddof=1) / sd
        verdict = (
            "reproduced"
            if z <= 1 and 0.75 <= sd_ratio <= 1.25
            else "partial"
            if z <= 2
            else "not reproduced"
        )
        rows.append(
            dict(
                metric=name,
                published_mean=mean,
                published_sd=sd,
                simulated_mean=runs[name].mean(),
                simulated_sd=runs[name].std(ddof=1),
                simulated_min=runs[name].min(),
                simulated_max=runs[name].max(),
                z=z,
                verdict=verdict,
            )
        )
    return rows


def regressions(runs):
    lines = pd.read_csv(DATA / "figure3_4_lines.csv")
    y = runs["cases_including_initial"].to_numpy(float)
    rows = []
    for _, line in lines.iterrows():
        column = line["panel"]
        x = runs[column].to_numpy(float)
        fit = stats.linregress(x, y)
        z = (fit.slope - line["slope"]) / (np.sqrt(2) * fit.stderr)
        half = stats.t.ppf(0.975, len(x) - 2) * fit.stderr
        sign = STATED_SIGN.get(column)
        direction = (
            ""
            if sign is None
            else "stated direction, 95% CI excludes 0"
            if np.sign(fit.slope) == sign and abs(fit.slope) > half
            else "stated direction"
            if np.sign(fit.slope) == sign
            else "opposite direction"
        )
        rows.append(
            dict(
                figure=line["figure"],
                panel=column,
                published_slope=line["slope"],
                slope=fit.slope,
                lower_95=fit.slope - half,
                upper_95=fit.slope + half,
                z=z,
                published_intercept=line["intercept"],
                intercept=fit.intercept,
                direction=direction,
                verdict="reproduced"
                if abs(z) < 1.96
                else "partial"
                if abs(z) < 3
                else "not reproduced",
            )
        )
    return rows


def _z_verdict(z):
    return (
        "reproduced" if abs(z) < 1.96 else "partial" if abs(z) < 3 else "not reproduced"
    )


def against_authors(runs, boot=2000, seed=0):
    """The runs against the authors' 1000 published runs, measure by measure (see the docstring)."""
    ref = pd.read_csv(AUTHORS).query("published == 1").assign(months=61)  # t = 0-60
    rng = np.random.default_rng(seed)

    def bootstrap(frame):
        values = outbreak_values(frame)
        samples = [
            outbreak_values(frame.iloc[rng.integers(len(frame), size=len(frame))])
            for _ in range(boot)
        ]
        return values, {k: np.std([s[k] for s in samples], ddof=1) for k in values}

    (a, a_se), (r, r_se) = bootstrap(ref), bootstrap(runs)
    outbreak_rows = []
    for name, _, _ in OUTBREAK:
        se = np.hypot(a_se[name], r_se[name])
        z = (r[name] - a[name]) / se if se > 0 else np.nan
        outbreak_rows.append(
            dict(
                statistic=name,
                authors=a[name],
                simulated=r[name],
                authors_se=a_se[name],
                simulated_se=r_se[name],
                z=z,
                verdict="" if np.isnan(z) else _z_verdict(z),
            )
        )

    y_a = ref["cases_including_initial"].to_numpy(float)
    y_r = runs["cases_including_initial"].to_numpy(float)
    slope_rows = []
    for _, line in pd.read_csv(DATA / "figure3_4_lines.csv").iterrows():
        panel = line["panel"]
        fa = stats.linregress(ref[panel].to_numpy(float), y_a)
        fr = stats.linregress(runs[panel].to_numpy(float), y_r)
        z = (fr.slope - fa.slope) / np.hypot(fa.stderr, fr.stderr)
        slope_rows.append(
            dict(
                figure=line["figure"],
                panel=panel,
                authors_slope=fa.slope,
                authors_se=fa.stderr,
                digitized_slope=line["slope"],
                slope=fr.slope,
                se=fr.stderr,
                z=z,
                authors_intercept=fa.intercept,
                intercept=fr.intercept,
                verdict=_z_verdict(z),
            )
        )

    published = pd.read_csv(DATA / "table2.csv")["metric"].tolist()
    measures = [n for n, _, _ in SIZE] + published
    measures += ["ii_degree", "ii_betweenness", "ii_eccentricity"]
    distribution_rows = []
    for name in measures + ["cases_including_initial"]:
        x_a, x_r = ref[name].to_numpy(float), runs[name].to_numpy(float)
        difference = (x_r.mean() - x_a.mean()) / x_a.std(ddof=1)
        ks = stats.ks_2samp(x_a, x_r).pvalue
        distribution_rows.append(
            dict(
                metric=name,
                authors_mean=x_a.mean(),
                authors_sd=x_a.std(ddof=1),
                simulated_mean=x_r.mean(),
                simulated_sd=x_r.std(ddof=1),
                difference_in_sd=difference,
                ks_p=ks,
                verdict="reproduced"
                if ks >= 0.05
                else "partial"
                if abs(difference) <= 0.2
                else "not reproduced",
            )
        )
    return outbreak_rows, slope_rows, distribution_rows


def degree_curves(n=2000, start=1):
    """Main-component typed degree counts of n unfiltered networks from network.py (seeds start..)."""
    import networkx as nx
    import simulate

    lengths = {"Inj": 55, "Sex": 5, "SexInj": 9}
    out = []
    for seed in range(start, start + n):
        network = simulate.network_for(seed)
        graph = nx.Graph((a, b) for a, b, _ in network.edges)
        main = max(nx.connected_components(graph), key=len)
        degree = {t: dict.fromkeys(main, 0) for t in lengths}
        for a, b, t in network.edges:
            if a in main:
                degree[t][a] += 1
                degree[t][b] += 1
        out.append(
            {
                t: np.bincount(list(degree[t].values()), minlength=lengths[t])[
                    : lengths[t]
                ]
                for t in lengths
            }
        )
    return out


def figures_s4_s6(n=2000):
    published = pd.read_csv(DATA / "figure_s4_s6_curves.csv")
    simulated = degree_curves(n)
    rows = []
    for tie, prefix, length in [
        ("Inj", "inj", 55),
        ("Sex", "sex", 5),
        ("SexInj", "sexinj", 9),
    ]:
        sim = np.array([s[tie] for s in simulated], float)
        for k in range(length):
            col = published[f"{prefix}_{k}"].to_numpy(float)
            if (
                tie == "SexInj" and k == 0
            ):  # clipped above the plot: rebuild from the S5 totals
                total = published[[f"sex_{j}" for j in range(5)]].sum(1).to_numpy(float)
                col = np.where(
                    np.isnan(col),
                    total - published[[f"sexinj_{j}" for j in range(1, 9)]].sum(1),
                    col,
                )
            ok = ~np.isnan(col)
            z = (sim[:, k].mean() - col[ok].mean()) / np.sqrt(
                col[ok].var() / ok.sum() + sim[:, k].var() / len(sim) + 1e-12
            )
            rows.append(
                dict(
                    tie_type=tie,
                    degree=k,
                    published_mean=col[ok].mean(),
                    simulated_mean=sim[:, k].mean(),
                    published_sd=col[ok].std(),
                    simulated_sd=sim[:, k].std(),
                    z=z,
                )
            )
    return rows


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "runs", nargs="?", default=HERE / "output" / "runs.csv", type=Path
    )
    parser.add_argument("--out", type=Path, default=HERE / "output" / "comparison")
    parser.add_argument(
        "--curves",
        type=int,
        default=2000,
        help="unfiltered networks for Figures S4-S6 (0 skips)",
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    runs = pd.read_csv(args.runs)
    histogram, s7_row = figure_s7(runs)
    tables = {
        "outbreak": outbreak(runs) + [s7_row],
        "table2": table2(runs),
        "figures_3_4": regressions(runs),
    }
    if args.curves:
        tables["figures_s4_s6"] = figures_s4_s6(args.curves)
    if AUTHORS.exists():
        names = ["authors_outbreak", "authors_slopes", "authors_distributions"]
        tables.update(zip(names, against_authors(runs)))
    histogram.to_csv(args.out / "figure_s7.csv", index=False)
    for name, rows in tables.items():
        frame = pd.DataFrame(rows)
        frame.to_csv(args.out / f"{name}.csv", index=False)
        print(
            f"\n{name}\n{frame.to_string(index=False, float_format=lambda v: f'{v:.4g}')}"
        )


if __name__ == "__main__":
    main()
