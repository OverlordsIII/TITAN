"""The transitivity extension in the reproduction's model (../reproduction).

  python reproduction_model.py networks    closure sweep on the reproduction's networks
  python reproduction_model.py outbreaks   outbreaks with ../reproduction/simulate.py, each compared
                                           with the paper by ../reproduction/compare.py
  python reproduction_model.py report      tables (summary.md) and figures
  python reproduction_model.py all

The reproduction's network rules, outbreak model and calibration are used unchanged. Closure and the
order of tie types go through its network.build_network(closure, order); with no closure and the
default order the networks are the reproduction's own, and the baseline below is checked run by run
against ../reproduction/output/runs.csv.

Networks: 1,000 accepted networks per closure probability (0, 0.1, ..., 1), with the reproduction's
order (injection ties first) and with injection ties last (the order in network.py of this folder),
plus the closure probability at which injection ties last give the observed mean transitivity.

Outbreaks, 1,000 runs each on the reproduction's evaluation seeds:
  baseline                     no closure, the reproduction's calibrated injection act scale
  closure_0.25 ... closure_1   the reproduction's order, the same act scale
  closure_1_recalibrated       full closure, act scale recalibrated to Figure S7 (the reproduction's
                               method)
  late_baseline                injection ties last, no closure, the same act scale
  late_matched                 injection ties last, matched closure, the same act scale
  late_matched_recalibrated    the same, recalibrated to Figure S7

The act scale is the authors' calibration.injection.act (the reproduction's default rules), read
from ../reproduction/output/runs.csv.

Writes output/reproduction_model/.
"""
import argparse
import importlib.util
import json
import multiprocessing
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import metrics

HERE = Path(__file__).resolve().parent
REPRODUCTION = HERE.parent / "reproduction"


def _load(name, path):
    """Import a file under its own module name: both folders have a network.py."""
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]


repro_network = _load("reproduction_network", REPRODUCTION / "network.py")

OUT = HERE / "output" / "reproduction_model"
RUNS = OUT / "runs"
# the act scale chosen in ../reproduction/output/calibration.csv
REPRODUCTION_ACTS = float(
    pd.read_csv(
        REPRODUCTION / "output" / "runs.csv", usecols=["injection_acts"]
    ).injection_acts.iloc[0]
)
REPRODUCTION_ORDER = tuple(repro_network.ORDER)  # injection ties first
LATE_ORDER = ("Sex", "SexInj", "Inj")  # injection ties last
GRID = tuple(round(float(x), 2) for x in np.arange(0, 1.0001, 0.1))
OUTBREAK_CLOSURE = (0.25, 0.5, 0.75, 1.0)
OBSERVED_TRANSITIVITY = 0.166
N = 1000
NETWORK_STREAM = 440  # as in ../reproduction/simulate.py
TIE_TYPES = ("Inj", "SexInj", "Sex")
DEGREE_BINS = {"Inj": 56, "SexInj": 9, "Sex": 5, "all": 66}
ENV = {
    **os.environ,
    "PYTHONHASHSEED": "0",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
}
CONDITIONS = (
    [  # name, closure ("matched": from the sweep), order, acts (None: calibrate)
        ("baseline", 0.0, REPRODUCTION_ORDER, REPRODUCTION_ACTS),
        *[
            (f"closure_{p:g}", p, REPRODUCTION_ORDER, REPRODUCTION_ACTS)
            for p in OUTBREAK_CLOSURE
        ],
        ("closure_1_recalibrated", 1.0, REPRODUCTION_ORDER, None),
        ("late_baseline", 0.0, LATE_ORDER, REPRODUCTION_ACTS),
        ("late_matched", "matched", LATE_ORDER, REPRODUCTION_ACTS),
        ("late_matched_recalibrated", "matched", LATE_ORDER, None),
    ]
)
LABELS = {
    "baseline": "No closure (the reproduction)",
    "closure_1": "Full closure, same injection acts",
    "closure_1_recalibrated": "Full closure, injection acts recalibrated",
    "late_baseline": "Injection ties last, no closure",
    "late_matched": "Injection ties last, matched closure, same acts",
    "late_matched_recalibrated": "Injection ties last, matched closure, recalibrated",
}


def order_name(order):
    return "injection first" if tuple(order) == REPRODUCTION_ORDER else "injection last"


# ---------------------------------------------------------------- networks
_steps = None


def network_job(job):
    global _steps
    seed, closure, order = job
    if _steps is None:
        _steps = repro_network.load_steps()
    rng = np.random.default_rng([seed, NETWORK_STREAM])
    network = repro_network.build(rng, _steps, closure, order)
    if not network.accepted:
        return seed, None, None
    counts = {}
    for tie, length in DEGREE_BINS.items():
        degree = np.zeros(len(network.people), dtype=int)
        for a, b, t in network.edges:
            if tie == "all" or t == tie:
                degree[a] += 1
                degree[b] += 1
        counts[tie] = np.bincount(np.minimum(degree, length - 1), minlength=length)
    return seed, metrics.measures(network.edges), counts


def accepted(executor, closure, order, count):
    """Measures and degree counts of the first `count` accepted networks from seed 1."""
    rows, degrees, seed, tried = [], [], 1, 0
    while len(rows) < count:
        block = [
            (s, closure, order)
            for s in range(seed, seed + int(1.3 * (count - len(rows))) + 16)
        ]
        seed += len(block)
        for s, row, counts in executor.map(network_job, block, chunksize=8):
            tried += 1
            if row is not None:
                rows.append(
                    dict(order=order_name(order), closure_prob=closure, seed=s, **row)
                )
                degrees.append(counts)
                if len(rows) == count:
                    break
    return rows, degrees, count / tried


def degree_rows(order, closure, degrees):
    rows = []
    for tie, length in DEGREE_BINS.items():
        mean = np.mean([d[tie] for d in degrees], axis=0)
        rows += [
            dict(
                order=order_name(order),
                closure_prob=closure,
                tie_type=tie,
                degree=k,
                agents=mean[k],
            )
            for k in range(length)
        ]
    return rows


def run_networks(workers, count):
    rows, degrees_out, rates = [], [], []
    with ProcessPoolExecutor(
        workers, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        for order in (REPRODUCTION_ORDER, LATE_ORDER):
            for p in GRID:
                found, degrees, rate = accepted(pool, p, order, count)
                rows += found
                degrees_out += degree_rows(order, p, degrees)
                rates.append(
                    dict(order=order_name(order), closure_prob=p, pass_rate=rate)
                )
                print(
                    f"{order_name(order)} closure {p}: transitivity "
                    f"{np.mean([r['transitivity'] for r in found]):.4f}",
                    flush=True,
                )
        late = pd.DataFrame([r for r in rows if r["order"] == "injection last"])
        mean = late.groupby("closure_prob").transitivity.mean()
        above = mean.index[mean.to_numpy() >= OBSERVED_TRANSITIVITY]
        if not len(above):
            raise RuntimeError(
                f"no closure probability reaches {OBSERVED_TRANSITIVITY}: {mean}"
            )
        high = float(above[0])
        low = float(mean.index[mean.index < high][-1])
        matched = round(
            low
            + (OBSERVED_TRANSITIVITY - mean[low])
            * (high - low)
            / (mean[high] - mean[low]),
            2,
        )
        found, degrees, rate = accepted(pool, matched, LATE_ORDER, count)
        rows += found
        degrees_out += degree_rows(LATE_ORDER, matched, degrees)
        rates.append(dict(order="injection last", closure_prob=matched, pass_rate=rate))
        print(
            f"matched closure (injection last) {matched}: transitivity "
            f"{np.mean([r['transitivity'] for r in found]):.4f}",
            flush=True,
        )
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT / "networks.csv", index=False, float_format="%.6g")
    pd.DataFrame(degrees_out).to_csv(
        OUT / "degrees.csv", index=False, float_format="%.6g"
    )
    pd.DataFrame(rates).to_csv(OUT / "pass_rates.csv", index=False)
    (OUT / "matched.json").write_text(
        json.dumps({"closure": matched, "order": "-".join(LATE_ORDER)}) + "\n"
    )


# ---------------------------------------------------------------- outbreaks
def matched_closure():
    return json.loads((OUT / "matched.json").read_text())["closure"]


def run_outbreaks(workers, count):
    for name, closure, order, acts in CONDITIONS:
        closure = matched_closure() if closure == "matched" else closure
        out = RUNS / name
        command = [
            sys.executable,
            "simulate.py",
            "--runs",
            str(count),
            "--workers",
            str(workers),
            "--out",
            str(out),
            "--closure",
            str(closure),
            "--order",
            ",".join(order),
        ]
        if acts is not None:
            command += ["--acts", str(acts)]
        print(
            f"{name}: closure {closure}, {order_name(order)}, acts {acts or 'calibrated'}",
            flush=True,
        )
        subprocess.run(command, cwd=REPRODUCTION, env=ENV, check=True)
        subprocess.run(
            [
                sys.executable,
                "compare.py",
                str(out / "runs.csv"),
                "--curves",
                "0",
                "--out",
                str(out / "comparison"),
            ],
            cwd=REPRODUCTION,
            env=ENV,
            check=True,
            stdout=subprocess.DEVNULL,
        )
    print(check_baseline(), flush=True)


def check_baseline():
    """The baseline must be the reproduction's own runs, column by column."""
    committed = pd.read_csv(REPRODUCTION / "output" / "runs.csv")
    rerun = pd.read_csv(RUNS / "baseline" / "runs.csv")[committed.columns]
    if not rerun.equals(committed):
        raise AssertionError(
            "baseline runs differ from ../reproduction/output/runs.csv"
        )
    text = (
        f"baseline: all {len(committed)} runs and {len(committed.columns)} columns equal "
        "../reproduction/output/runs.csv\n"
    )
    (OUT / "baseline_check.txt").write_text(text)
    return text.strip()


# ---------------------------------------------------------------- report
def load_runs():
    frames = [pd.read_csv(RUNS / name / "runs.csv") for name, *_ in CONDITIONS]
    names = np.repeat([name for name, *_ in CONDITIONS], [len(f) for f in frames])
    runs = pd.concat(frames, ignore_index=True)
    extra = pd.DataFrame(
        {
            "name": names,
            "cases": runs.cases_including_initial,
            "closure_prob": runs.closure,
            "condition": np.where(
                pd.Series(names).str.endswith("recalibrated"),
                "recalibrated acts",
                "baseline acts",
            ),
        }
    )
    return pd.concat([runs, extra], axis=1)


def comparison(name, table):
    return pd.read_csv(RUNS / name / "comparison" / f"{table}.csv")


def table_outbreaks(runs, figures):
    rows = []
    for name, *_ in CONDITIONS:
        r = runs[runs.name == name]
        cases = r.cases.to_numpy(float)
        big = cases >= 20
        lo, hi = figures.bootstrap(cases, np.median)
        outbreak = comparison(name, "outbreak").set_index("statistic")
        s7 = outbreak.loc["figure_s7_two_sample_chi2"]
        verdicts = pd.concat(
            [comparison(name, t).verdict for t in ("outbreak", "figures_3_4")]
        )
        rows.append(
            [
                LABELS.get(name, name.replace("_", " ")),
                f"{r.closure.iloc[0]:g}",
                f"{r.injection_acts.iloc[0]:.3g}",
                f"{r.transitivity.mean():.3f}",
                f"{np.median(cases):.0f} ({lo:.0f}–{hi:.0f})",
                f"{(~big).mean():.1%}",
                f"{cases[big].mean():.1f}",
                f"{s7.upper_95:.2f}",
                f"{np.median(r.alert_month[r.alert_month > 0]):.0f}",
                f"{(verdicts == 'reproduced').sum()}/{len(verdicts)}",
            ]
        )
    return figures.md_table(
        [
            "Condition",
            "Closure",
            "Injection act scale",
            "Transitivity",
            "Median infections (95% CI)",
            "< 20 infections",
            "Mean of runs ≥ 20",
            "Figure S7 p",
            "Month of 10th diagnosis",
            "Outbreak and Figure 3–4 results reproduced",
        ],
        rows,
    )


def table_paired(runs, figures):
    from scipy import stats

    rows = []
    for name, reference in [
        ("closure_1", "baseline"),
        ("closure_1_recalibrated", "baseline"),
        ("late_matched", "late_baseline"),
        ("late_matched_recalibrated", "late_baseline"),
    ]:
        a = runs[runs.name == reference].set_index("seed").cases
        b = runs[runs.name == name].set_index("seed").cases
        common = a.index.intersection(b.index)
        diff = (b.loc[common] - a.loc[common]).to_numpy(float)
        lo, hi = figures.bootstrap(diff, np.mean)
        rows.append(
            [
                LABELS[name],
                LABELS[reference],
                len(common),
                f"{diff.mean():+.1f} ({lo:+.1f} to {hi:+.1f})",
                f"{np.median(diff):+.0f}",
                f"{stats.wilcoxon(diff).pvalue:.2g}",
            ]
        )
    return figures.md_table(
        [
            "Condition",
            "Against",
            "Pairs",
            "Mean difference (95% CI)",
            "Median difference",
            "Wilcoxon p",
        ],
        rows,
    )


def table_networks(networks, table2, figures):
    matched = matched_closure()
    columns = {
        "No closure": networks[
            (networks.order == "injection first") & (networks.closure_prob == 0)
        ],
        "Full closure": networks[
            (networks.order == "injection first") & (networks.closure_prob == 1)
        ],
        f"Injection last, closure {matched:g}": networks[
            (networks.order == "injection last") & (networks.closure_prob == matched)
        ],
    }
    rows = []
    for column, (title, _, fmt) in [
        ("people", ("People with a tie", "", "{:.1f}")),
        ("ties", ("Ties", "", "{:.1f}")),
    ] + list(figures.MEASURES.items()):
        if column in table2.index:
            t = table2.loc[column]
            observed, paper = t.observed, f"{t.simulated_mean} ({t.simulated_sd})"
        else:
            observed, paper = "", {"people": "421 (6.6)", "ties": "950 (38.5)"}[column]
        cells = [figures.mean_sd(d[column], fmt) for d in columns.values()]
        rows.append([title, observed, paper, *cells])
    return figures.md_table(["Measure", "Observed", "Paper's model", *columns], rows)


def table_sweep(networks, figures):
    rows = []
    for (order, p), d in networks.groupby(["order", "closure_prob"]):
        rows.append(
            [
                order,
                f"{p:g}",
                f"{d.transitivity.mean():.3f} ({d.transitivity.std():.3f})",
                f"{d.distance.mean():.2f}",
                f"{d.diameter.mean():.1f}",
                f"{d.betweenness.mean():.4f}",
                f"{d.main_size.mean():.1f}",
                f"{d.components.mean():.1f}",
                f"{np.mean(d.transitivity >= OBSERVED_TRANSITIVITY):.0%}",
            ]
        )
    return figures.md_table(
        [
            "Order",
            "Closure",
            "Transitivity (SD)",
            "Distance",
            "Diameter",
            "Betweenness",
            "Main component",
            "Components",
            "Transitivity ≥ 0.166",
        ],
        rows,
    )


def report():
    import figures

    figures.FIGURES = OUT / "figures"
    table2 = pd.read_csv(figures.DATA / "table2.csv", dtype=str).set_index("metric")
    networks = pd.read_csv(OUT / "networks.csv")
    degrees = pd.read_csv(OUT / "degrees.csv")
    first = networks[(networks.order == "injection first")]
    last = networks[
        (networks.order == "injection last") & networks.closure_prob.isin(GRID)
    ]
    figures.figure_measures(
        None,
        table2,
        series=[
            ("Injection ties first (the reproduction)", first, figures.BLUE),
            ("Injection ties last", last, figures.ORANGE),
        ],
    )
    figures.figure_degrees(degrees[degrees.order == "injection first"])
    runs = load_runs()
    main = runs[~runs.name.str.startswith("late")]
    figures.figure_sizes(
        main, left_title="No closure: the reproduction, calibrated to Figure S7"
    )
    figures.figure_curves(main)
    figures.figure_dose(main, networks)
    calibration = pd.concat(
        [
            pd.read_csv(RUNS / name / "calibration.csv").assign(condition=name)
            for name, *_, acts in CONDITIONS
            if acts is None
        ]
    )
    chosen = calibration[calibration.chosen == 1][
        ["condition", "injection_acts", "s7_chi2", "median_cases", "below_20_share"]
    ]
    sections = [
        ("Baseline check", (OUT / "baseline_check.txt").read_text().strip()),
        (
            "Network measures (1,000 networks each)",
            table_networks(networks, table2, figures),
        ),
        ("Closure sweep", table_sweep(networks, figures)),
        (
            "Injection act scale recalibrated to Figure S7 (2,000 runs per value, calibration seeds)",
            figures.md_table(
                list(chosen.columns),
                [
                    [f"{v:.3g}" if isinstance(v, float) else v for v in row]
                    for row in chosen.itertuples(index=False)
                ],
            ),
        ),
        ("Outbreaks (1,000 runs each)", table_outbreaks(runs, figures)),
        (
            "Paired comparisons (same seeds: same people and partner targets)",
            table_paired(runs, figures),
        ),
    ]
    text = "\n\n".join(f"## {title}\n\n{table}" for title, table in sections)
    (OUT / "summary.md").write_text(
        f"# The transitivity extension in the reproduction's model\n\n"
        f"Written by reproduction_model.py.\n\n{text}\n"
    )
    print(text)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("step", choices=["networks", "outbreaks", "report", "all"])
    parser.add_argument(
        "--workers", type=int, default=max(1, min(16, (os.cpu_count() or 2) - 2))
    )
    parser.add_argument(
        "--count", type=int, default=N, help="networks and runs per condition"
    )
    args = parser.parse_args()
    os.environ.update(ENV)
    if args.step in ("networks", "all"):
        run_networks(args.workers, args.count)
    if args.step in ("outbreaks", "all"):
        run_outbreaks(args.workers, args.count)
    if args.step in ("report", "all"):
        report()


if __name__ == "__main__":
    main()
