"""Fit TITAN v1.2.2 to the authors' runs, then run the reproduction's networks under the same rules.

TITAN v1.2.2 with the authors' parameters grows about 10% faster than the authors' branch (see
README). calibration.injection.act (0.21 in the parameter file) is refitted so that v1.2.2 gives
the authors' outcomes on the authors' 999 unpublished networks: two-sample chi-square on the
Figure S7 bins against the authors' runs on the same networks, minimised over the grid of
output/act_*/ (and output/release/, act 0.21), refined by the vertex of a quadratic through the
lowest three points. The published 1,000 runs are the test set.

The reproduction's 1,000 networks (export_networks.py, then run.py --jobs) are run at 0.21 and at
the fitted value. Under the same rules, their outcomes against those of the authors' networks show
whether the reproduction's networks behave like the authors' in the authors' own model.

Reads output/<name>/runs.csv; writes output/calibration.csv and output/rules_comparison.csv. Runs
in the reproduction's environment:

    python calibrate.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "output"
sys.path.insert(0, str(HERE.parent))
import compare as reproduction  # noqa: E402

RELEASE_ACT = 0.21


def chi2(cases, reference):
    """Two-sample chi-square of two sets of outcomes on the Figure S7 bins, and its p-value."""
    s7 = pd.read_csv(reproduction.DATA / "figure_s7.csv")
    bins = np.r_[s7["left"].to_numpy(), s7["right"].iloc[-1]]
    top = bins[-1] - 1e-9
    a, _ = np.histogram(np.clip(cases, None, top), bins=bins)
    b, _ = np.histogram(np.clip(reference, None, top), bins=bins)
    a = a * len(reference) / len(cases)
    keep = (a + b) > 0
    value = float(((a - b)[keep] ** 2 / (a + b)[keep]).sum())
    return value, float(stats.chi2.sf(value, keep.sum() - 1))


def read_runs(name):
    runs = pd.read_csv(OUTPUT / name / "runs.csv", dtype={"run_id": str})
    return runs.rename(
        columns=dict(
            hiv_month60="cases_including_initial",
            months_half_on_art="half_treated_months",
        )
    ).assign(months=61)


def grid():
    out = {RELEASE_ACT: "release"}
    for path in OUTPUT.glob("act_0.*/runs.csv"):
        out[float(path.parent.name[4:])] = path.parent.name
    return dict(sorted(out.items()))


def main():
    authors = pd.read_csv(reproduction.AUTHORS, dtype={"run_id": str})
    authors = authors.assign(months=61)
    fit_ids = set(authors.loc[authors.published == 0, "run_id"])
    test_ids = set(authors.loc[authors.published == 1, "run_id"])
    reference = authors.set_index("run_id")["cases_including_initial"]

    rows = []
    for act, name in grid().items():
        runs = read_runs(name)
        row = dict(act=act, source=name)
        for label, ids in [("fit", fit_ids), ("test", test_ids)]:
            part = runs[runs.run_id.isin(ids)]
            assert len(part) == len(ids & set(runs.run_id))
            row[f"{label}_runs"] = len(part)
            row[f"{label}_chi2"], row[f"{label}_p"] = chi2(
                part.cases_including_initial.to_numpy(float),
                reference[part.run_id].to_numpy(float),
            )
            row[f"{label}_median"] = part.cases_including_initial.median()
        rows.append(row)
    table = pd.DataFrame(rows)
    best = table.fit_chi2.idxmin()
    near = table.iloc[max(0, best - 1) : best + 2]
    a, b, _ = np.polyfit(near.act, near.fit_chi2, 2)
    fitted = round(float(-b / (2 * a)), 3) if a > 0 else float(table.act[best])
    table["fitted_act"] = fitted
    table.to_csv(OUTPUT / "calibration.csv", index=False)
    print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(f"\nfitted calibration.injection.act = {fitted}")

    sources = {
        "authors": authors[authors.published == 1],
        "v1.2.2, authors' networks, act 0.21": read_runs("release"),
        "v1.2.2, reproduction networks, act 0.21": "reproduction_networks",
        f"v1.2.2, authors' networks, act {fitted}": "act_fit",
        f"v1.2.2, reproduction networks, act {fitted}": "reproduction_networks_fit",
    }
    compared = []
    paired = {}
    for label, source in sources.items():
        if isinstance(source, str):
            if not (OUTPUT / source / "runs.csv").exists():
                print(f"{source}: not run yet")
                continue
            source = read_runs(source)
        if "authors' networks" in label:
            source = source[source.run_id.isin(test_ids)]
        cases = source.cases_including_initial.to_numpy(float)
        row = dict(source=label, runs=len(source))
        row.update(reproduction.outbreak_values(source))
        ref = reference[list(test_ids)].to_numpy(float)
        row["s7_chi2_vs_authors"], row["s7_p_vs_authors"] = chi2(cases, ref)
        row["ks_p_vs_authors"] = stats.ks_2samp(cases, ref).pvalue
        act = label.rsplit("act ", 1)[-1] if "act " in label else None
        if "reproduction networks" in label and act in paired:
            other = paired[act]
            row["ks_p_vs_authors_networks_same_act"] = stats.ks_2samp(
                cases, other
            ).pvalue
            row["s7_p_vs_authors_networks_same_act"] = chi2(cases, other)[1]
        elif act is not None:
            paired[act] = cases
        compared.append(row)
    result = pd.DataFrame(compared).set_index("source").T
    result.to_csv(OUTPUT / "rules_comparison.csv")
    with pd.option_context("display.width", 250, "display.max_columns", 10):
        print(result.round(4))


if __name__ == "__main__":
    main()
