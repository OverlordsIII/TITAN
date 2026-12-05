"""Compare the runs of run.py with the authors' own runs, run by run and month by month.

The authors' 1,000 published runs are the reference (in_published_1000 in their analysis dataset);
each variant ran on the same 1,000 networks with the same seeds, and act_fit is release with
calibration.injection.act refitted by calibrate.py. Writes output/comparison.csv.
Runs in the reproduction's environment (pandas, scipy):

    python compare.py --authors /path/to/scott-county-scripts
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import compare as reproduction  # noqa: E402

STRATA = ["hiv_hm_inj", "hiv_hf_inj", "hiv_hm_none", "hiv_hf_none"]
# run.py outputs on the authors' networks: the three variants, and act_fit (calibrate.py)
VARIANTS = ["release", "durations", "fixed_roles", "act_fit"]


def key(ids):
    """Run ids as in the edgelist file names (leading '-' became '_')."""
    return ids.str.replace(r"^-+", lambda m: "_" * len(m.group()), regex=True)


def authors_monthly(path, runs):
    report = pd.read_csv(path, sep="\t", keep_default_na=False)
    report["key"] = key(report.run_id)
    report = report[report.key.isin(runs)]
    report["stratum"] = (
        "hiv_" + report.sex_type.str.lower() + "_" + report.drug_type.str.lower()
    )
    strata = report.pivot_table(
        index=["key", "t"], columns="stratum", values="HIV", aggfunc="sum"
    )
    totals = report.groupby(["key", "t"])[["HIV", "Dx", "ART"]].sum()
    out = totals.join(strata).reset_index()
    return out.rename(columns=dict(HIV="hiv", Dx="dx", ART="art"))


def dx_hazard(monthly, low=10, high=21):
    """Monthly diagnosis hazard of undiagnosed HIV-positive agents, by diagnoses so far."""
    m = monthly.sort_values(["key", "t"]).copy()
    m["dx_before"] = m.groupby("key").dx.shift(1)
    m = m[(m.t >= 2) & (m.hiv > m.dx_before)]
    new, at_risk = m.dx - m.dx_before, m.hiv - m.dx_before
    lo, hi = m.dx_before <= low, m.dx_before >= high
    return new[lo].sum() / at_risk[lo].sum(), new[hi].sum() / at_risk[hi].sum()


def summary(name, runs, monthly, reference_cases):
    """Published statistics plus dynamics for one set of 1,000 runs."""
    cases = runs.cases.to_numpy(float)
    frame = pd.DataFrame(
        dict(
            cases_including_initial=cases,
            half_treated_months=runs.half_treated.to_numpy(float),
            months=61,  # t = 0-60
        )
    )
    row = dict(source=name, runs=len(runs))
    row.update(reproduction.outbreak_values(frame))
    edges = pd.read_csv(reproduction.DATA / "figure_s7.csv")
    bins = np.r_[edges["left"].to_numpy(), edges["right"].iloc[-1]]
    if reference_cases is not None:
        a, _ = np.histogram(np.clip(cases, None, bins[-1] - 1e-9), bins=bins)
        b, _ = np.histogram(np.clip(reference_cases, None, bins[-1] - 1e-9), bins=bins)
        keep = (a + b) > 0
        chi2 = float(((a - b)[keep] ** 2 / (a + b)[keep]).sum())
        row.update(
            figure_s7_chi2_vs_authors=chi2,
            figure_s7_p=float(stats.chi2.sf(chi2, keep.sum() - 1)),
            ks_p_vs_authors=float(stats.ks_2samp(cases, reference_cases).pvalue),
        )
    low, high = dx_hazard(monthly)
    row.update(dx_hazard_10_or_fewer_dx=low, dx_hazard_21_or_more_dx=high)
    for t in (1, 6, 12, 24, 60):
        row[f"mean_hiv_t{t}"] = monthly.loc[monthly.t == t, "hiv"].mean()
    end = monthly[monthly.t == 60]
    row["art_per_dx_t60"] = end.art.sum() / end.dx.sum()
    for s in STRATA:
        row[f"{s}_t60"] = end[s].mean()
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--authors", required=True, help="scott-county-scripts clone")
    args = parser.parse_args()
    authors = Path(args.authors)

    data = pd.read_csv(
        authors / "02_analysis_dataset" / "analysis_dataset_all_2000_runs.csv"
    )
    data["key"] = key(data.run_id)
    published = data[data.in_published_1000 == 1]
    keys = set(published.key)
    ref = published.rename(
        columns=dict(
            HIV_positive_at_month60="cases",
            months_with_50pct_or_more_of_HIV_positive_on_ART="half_treated",
        )
    )
    monthly = authors_monthly(
        authors / "03_raw_model_outputs" / "monthly_report_by_run_and_stratum.txt", keys
    )
    rows = [summary("authors", ref, monthly, None)]

    for variant in VARIANTS:
        path = HERE / "output" / variant / "runs.csv"
        runs = pd.read_csv(path)
        runs["key"] = key(runs.run_id)
        runs = runs[runs.key.isin(keys)].rename(
            columns=dict(hiv_month60="cases", months_half_on_art="half_treated")
        )
        assert len(runs) == len(keys), variant
        months = pd.read_csv(path.parent / "monthly.csv")
        months["key"] = key(months.run_id)
        months = months[months.key.isin(keys)]
        row = summary(variant, runs, months, ref.cases.to_numpy(float))
        row["same_agent_zero"] = int(runs.same_agent_zero.sum())
        merged = runs.merge(ref[["key", "cases"]], on="key", suffixes=("", "_authors"))
        row["spearman_vs_authors"] = stats.spearmanr(
            merged.cases, merged.cases_authors
        ).statistic
        rows.append(row)

    table = pd.DataFrame(rows).set_index("source").T
    table.to_csv(HERE / "output" / "comparison.csv")
    with pd.option_context("display.width", 200, "display.max_rows", 100):
        print(table.round(4))


if __name__ == "__main__":
    main()
