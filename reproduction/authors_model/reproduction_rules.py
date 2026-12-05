"""The authors' 1,000 published networks in the reproduction's transmission model.

The reproduction (../simulate.py) builds its own networks. This script gives it the authors' t = 0
networks instead, each with the authors' initial infection, and leaves everything else as
simulate.py has it (TITAN 3.3.2 with the authors' rules, or with --rules inferred the rules
inferred before the release; the calibrated value from ../output/runs.csv unless --acts is
given). Against the authors' runs on the same networks, any difference is the transmission,
testing and treatment rules alone. It also checks that the reproduction's network measures
(simulate.network_metrics, initial_case_row) give the authors' values (their script 1) on every
network.

Agents are numbered 0-439 within each run's block of 440 agent ids. Agents without a tie are not
in the edgelists; they are created as non-PWID men and never enter the epidemic. Model seeds are
1-1000 in the order of the published runs; with --all the 1,000 unpublished runs follow (seeds
1001-2000; two of them, with no seeds or outcome in the authors' dataset, have networks). Writes to --out (default output/reproduction_rules/): runs.csv (with the number
infected at each step, m00-m60 or m01-m60), measures.csv (largest relative difference from the
authors' measures) and comparison.csv (outbreak statistics against the authors' published runs;
outbreak sizes against the authors' runs and against the reproduction's own runs). Runs in the
reproduction's environment:

    python reproduction_rules.py --authors /path/to/scott-county-scripts
"""

import argparse
import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import calibrate  # noqa: E402
import compare  # noqa: E402
import network as net  # noqa: E402
import simulate  # noqa: E402

OUT = HERE / "output" / "reproduction_rules"
MEASURES = [  # network measures of the authors' script 1, as columns of both tables
    "people",
    "ties",
    "components",
    "main_size",
    "density",
    "betweenness",
    "distance",
    "diameter",
    "centralization",
    "two_core",
    "transitivity",
    "ii_degree",
    "ii_betweenness",
    "ii_closeness",
    "ii_eigenvector",
    "ii_eccentricity",
]
_RUN = {}  # the network and initial infection of the run in progress, per worker
_FILTER = (
    net.accepted
)  # the size filter: checked against the authors' flag, not applied


def _any_size(people, ties):
    return True


def read_network(path):
    """An edgelist as a reproduction Network (agents 0-439), its initial infection, and whether it
    passes the reproduction's size filter."""
    agents, ties = {}, []
    for line in path.read_text().splitlines():
        left, right, bond = line.split("|")
        ends = []
        for field in (left, right):
            _, aid, _age, sex_type, drug_type, _race, _hiv, zero = field.split("\t")
            agents[int(aid)] = (sex_type, drug_type, zero == "True")
            ends.append(int(aid))
        ties.append((ends[0], ends[1], bond))
    first = min(agents) // net.POPULATION * net.POPULATION
    assert max(agents) < first + net.POPULATION
    people = []
    for pid in range(net.POPULATION):
        sex_type, drug_type, _ = agents.get(first + pid, ("HM", "None", False))
        people.append((pid, {"HM": "M", "HF": "F"}[sex_type], drug_type == "Inj"))
    edges = [(a - first, b - first, bond) for a, b, bond in ties]
    (zero,) = [aid - first for aid, v in agents.items() if v[2]]
    network = net.Network(people, {}, edges, True)
    return network, zero, _FILTER(*net.network_size(edges))


def edgelist(edges, stem):
    """Run _kf803m_ (no seeds, no outputs) has the file _kf803m_Edgelist_t0.txt."""
    path = edges / f"{stem}_Edgelist_t0.txt"
    return path if path.exists() else edges / f"{stem.rstrip('_')}_Edgelist_t0.txt"


def _network_for(seed, closure=0.0, order=None):
    assert _RUN["seed"] == seed
    return _RUN["network"]


def _authors_agent_zero(model):
    """Convert the authors' initial infection instead of drawing one."""
    (agent,) = [a for a in model.pop.all_agents if a.id == _RUN["zero"]]
    agent.hiv.convert(model)


def run(job):
    seed, run_id, path, acts, rules = job
    simulate.install(rules)
    simulate.network_for = _network_for
    simulate._titan_make_agent_zero = _authors_agent_zero
    net.accepted = _any_size  # the unpublished networks include ones the filter rejects
    network, zero, passes = read_network(Path(path))
    _RUN.update(seed=seed, network=network, zero=zero)
    row = simulate.simulate((seed, acts, True, 0.0, None))  # with the monthly curve
    assert row["ii_id"] == zero
    return dict(run_id=run_id, passes_filter=passes, **row)


def check_measures(runs, ref):
    """Largest relative difference per network measure, simulate.py against the authors."""
    merged = runs.merge(ref, on="run_id", suffixes=("", "_authors"))
    assert len(merged) == len(runs)
    out = {}
    for m in MEASURES:
        a, b = merged[m].to_numpy(float), merged[f"{m}_authors"].to_numpy(float)
        out[m] = float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-12)))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--authors", required=True, help="scott-county-scripts clone")
    parser.add_argument("--acts", type=float, default=None, help="default: runs.csv")
    parser.add_argument("--rules", choices=simulate.RULE_SETS, default="authors")
    parser.add_argument(
        "--reproduction",
        type=Path,
        default=None,
        help="the reproduction's own runs (default: ../output/runs.csv for the authors' "
        "rules, ../output/inferred/runs.csv for the inferred rules)",
    )
    parser.add_argument("--all", action="store_true", help="the unpublished runs too")
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=min(16, os.cpu_count() or 1))
    args = parser.parse_args()
    authors = Path(args.authors)
    edges = authors / "03_raw_model_outputs" / "network_edgelists_t0"
    own = args.reproduction or HERE.parent / "output" / (
        "runs.csv" if args.rules == "authors" else "inferred/runs.csv"
    )
    reproduction = pd.read_csv(own)
    acts = args.acts or float(reproduction.injection_acts.iloc[0])

    every = pd.read_csv(compare.AUTHORS, dtype={"run_id": str})
    ref = every.query("published == 1").sort_values("published_order")
    order = pd.concat([ref, every.query("published == 0")]) if args.all else ref
    jobs = [
        (seed, r.run_id, str(edgelist(edges, r.edgelist)), acts, args.rules)
        for seed, r in enumerate(order.itertuples(), 1)
    ]
    with ProcessPoolExecutor(
        args.workers,
        mp_context=multiprocessing.get_context("spawn"),
        initializer=simulate._quiet,
    ) as pool:
        rows = list(pool.map(run, jobs, chunksize=8))
    runs = pd.DataFrame(rows).drop(columns=["closure", "order"])
    runs.insert(1, "published", runs.run_id.isin(set(ref.run_id)).astype(int))
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    runs.to_csv(out / "runs.csv", index=False)

    flags = runs.merge(every, on="run_id", suffixes=("", "_authors"))
    assert (flags.passes_filter == flags.passes_filter_authors).all()
    measures = check_measures(runs, every)
    pd.Series(measures, name="largest_relative_difference").rename_axis(
        "measure"
    ).to_csv(out / "measures.csv")
    runs = runs[runs.published == 1]
    print("largest relative difference from the authors' network measures:")
    for m, v in measures.items():
        print(f"  {m:16s} {v:.2e}")

    outbreak, _, _ = compare.against_authors(runs)
    table = pd.DataFrame(outbreak)
    paired = runs.merge(ref, on="run_id", suffixes=("", "_authors"))
    a, b = paired.cases_including_initial, paired.cases_including_initial_authors
    extra = [
        dict(
            statistic="spearman_vs_authors_same_network",
            simulated=stats.spearmanr(a, b).statistic,
        ),
        dict(statistic="ks_p_vs_authors", simulated=stats.ks_2samp(a, b).pvalue),
        dict(statistic="figure_s7_p", simulated=compare.figure_s7(runs)[1]["upper_95"]),
        dict(
            statistic="ks_p_vs_reproduction_own_networks",
            simulated=stats.ks_2samp(a, reproduction.cases_including_initial).pvalue,
        ),
        dict(
            statistic="s7_p_vs_reproduction_own_networks",
            simulated=calibrate.chi2(
                a.to_numpy(float),
                reproduction.cases_including_initial.to_numpy(float),
            )[1],
        ),
    ]
    table = pd.concat([table, pd.DataFrame(extra)], ignore_index=True)
    table.to_csv(out / "comparison.csv", index=False)
    with pd.option_context("display.width", 200):
        print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main()
