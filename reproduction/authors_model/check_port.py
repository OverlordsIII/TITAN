"""The authors' rules in the reproduction's model against the same rules in TITAN v1.2.2.

../simulate.py implements the authors' parameter file (TITAN v1.2.2 semantics) in TITAN 3.3.2.
reproduction_rules.py --all runs it on the authors' 1,999 networks with their initial infections;
run.py runs v1.2.2 on the same networks. With the same act scale the two must give the same
outbreaks run for run in distribution (not one by one: the random draws differ). Compares, at
act 0.21 (output/release/) and 0.197 (output/act_fit/): HIV-positive, diagnosed and on ART at
t = 60, the months with at least half of the infected on ART, and the mean number infected over
time (needs output/<v1.2.2 run>/monthly.csv, written by run.py). Writes output/port_check.csv.

    python reproduction_rules.py --authors $A --all --acts 0.21 --out output/port_0.21
    python reproduction_rules.py --authors $A --all --acts 0.197 --out output/port_0.197
    python check_port.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "output"
sys.path.insert(0, str(HERE))
import calibrate  # noqa: E402

PAIRS = {"0.21": "release", "0.197": "act_fit"}
MONTHS = (0, 1, 2, 6, 12, 24, 36, 48, 60)


def main():
    rows = []
    for act, v122 in PAIRS.items():
        port = pd.read_csv(OUTPUT / f"port_{act}" / "runs.csv", dtype={"run_id": str})
        port = port.set_index("run_id")
        old = pd.read_csv(OUTPUT / v122 / "runs.csv", dtype={"run_id": str})
        old = old.set_index("run_id")
        ids = port.index.intersection(old.index)

        def add(statistic, a, b, test=True):
            a, b = np.asarray(a, float), np.asarray(b, float)
            row = dict(act=act, statistic=statistic, runs=len(a))
            row.update(reproduction=a.mean(), v122=b.mean())
            se = np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
            row["z"] = (a.mean() - b.mean()) / se if se > 0 else np.nan
            if test:
                row["ks_p"] = stats.ks_2samp(a, b).pvalue
            rows.append(row)

        a = port.loc[ids, "cases_including_initial"]
        b = old.loc[ids, "hiv_month60"]
        add("hiv_t60", a, b)
        rows[-1].update(
            reproduction_median=a.median(),
            v122_median=b.median(),
            s7_p=calibrate.chi2(a.to_numpy(float), b.to_numpy(float))[1],
            spearman_same_network=stats.spearmanr(a, b).statistic,
        )
        add(
            "half_treated_months",
            port.loc[ids, "half_treated_months"],
            old.loc[ids, "months_half_on_art"],
        )
        monthly = OUTPUT / v122 / "monthly.csv"
        if not monthly.exists():
            print(f"{monthly}: not found (run.py writes it); monthly rows skipped")
            continue
        monthly = pd.read_csv(monthly, dtype={"run_id": str})
        monthly = monthly[monthly.run_id.isin(ids)].set_index(["run_id", "t"])
        last = monthly.xs(60, level="t").loc[ids]
        add("diagnosed_t60", port.loc[ids, "diagnosed"], last.dx)
        add("on_art_t60", port.loc[ids, "on_art"], last.art)
        hiv = monthly.hiv.unstack("t").loc[ids]
        for t in MONTHS:
            add(
                f"mean_infected_t{t:02d}",
                port.loc[ids, f"m{t:02d}"],
                hiv[t],
                test=False,
            )
    table = pd.DataFrame(rows)
    table.to_csv(OUTPUT / "port_check.csv", index=False, float_format="%.6g")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main()
