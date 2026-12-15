"""Hospital-only experiment on Junye's accepted networks.

Run from the repository root:
    python hospital_proximity_extension/run.py --runs 10 --workers 4

Both arms have incarceration off. No files in titan/ or reproduction/ are edited.
"""

import argparse
import csv
import multiprocessing as mp
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from unittest.mock import patch

import networkx as nx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "reproduction"))
import simulate as study  # noqa: E402
from access import assign_access  # noqa: E402


def network_snapshot(pop):
    """Use Junye's definition of each metric on the final active graph."""
    g = nx.Graph()
    g.add_nodes_from(a.id for a in pop.all_agents)
    g.add_edges_from((rel.agent1.id, rel.agent2.id) for rel in pop.relationships)
    parts = [c for c in nx.connected_components(g) if len(c) > 1]
    return dict(
        people=sum(map(len, parts)),
        ties=g.number_of_edges(),
        **study.network_metrics(g, parts),
    )


def care_counts(agents):
    return dict(
        infections=sum(a.hiv.active for a in agents),
        diagnosed=sum(a.hiv.dx for a in agents),
        on_art=sum(a.haart.active for a in agents),
        adherent=sum(a.haart.active and a.haart.adherent for a in agents),
    )


def by_distance(pop, seed, scenario):
    """Keep counts and denominators so distance groups can be pooled across seeds."""
    bins = [[] for _ in range(5)]
    for a in pop.all_agents:
        bins[min(4, int(a.hospital_distance // 10))].append(a)
    return [
        dict(
            seed=seed,
            scenario=scenario,
            km_from=10 * i,
            km_to=10 * (i + 1),
            people=len(group),
            access_sum=sum(a.access for a in group),
            **care_counts(group),
        )
        for i, group in enumerate(bins)
    ]


def run_one(archived, scenario):
    seed = int(archived["seed"])
    acts = float(archived["injection_acts"])
    months, endpoint, groups = [], {}, []
    original_step = study.TITAN.step

    def step(model, directory):
        pop = model.pop
        if model.time == 1:
            assert not model.params.features.incar
            model.adherence_losses = model.art_dropouts = 0
            assign_access(pop, seed, enabled=scenario == "hospital")
        original_step(model, directory)
        care = care_counts(study.HIV.agents)
        assert care["on_art"] == sum(study.HAART.counts["white"].values())
        assert (
            care["adherent"]
            <= care["on_art"]
            <= care["diagnosed"]
            <= care["infections"]
        )
        assert len(pop.relationships) == int(archived["ties"])
        months.append(
            dict(
                seed=seed,
                scenario=scenario,
                month=model.time,
                **care,
                active_edges=len(pop.relationships),
                art_dropouts=model.art_dropouts,
                adherence_losses=model.adherence_losses,
            )
        )
        if model.time == study.MONTHS:
            assert not any(a.incar.active for a in pop.all_agents)
            endpoint.update(network_snapshot(pop))
            groups.extend(by_distance(pop, seed, scenario))

    # A scoped callback leaves Junye's simulation loop and the next run untouched.
    with patch.object(study.TITAN, "step", step):
        run = study.simulate((seed, acts, False))

    last = months[-1]
    assert len(months) == study.MONTHS
    assert all(run[k] == int(archived[k]) for k in ("ii_id", "ties", "people"))
    assert all(abs(value - float(archived[k])) < 1e-10 for k, value in endpoint.items())
    if scenario == "baseline":
        assert all(run[k] == int(archived[k]) for k in run)
        assert all(last[k] == int(archived[k]) for k in ("on_art", "diagnosed"))
    row = dict(scenario=scenario, seed=seed, injection_acts=acts)
    row.update({k: archived[k] for k in endpoint})
    row.update({f"{k}_t60": v for k, v in endpoint.items()})
    row.update(run)
    for k in ("diagnosed", "on_art", "adherent", "art_dropouts", "adherence_losses"):
        row[k] = last[k]
    return row, months, groups


def do_job(job):
    return run_one(*job)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--runs", type=int, default=3, help="Number of accepted seeds per arm"
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--scenario",
        choices=("baseline", "hospital", "both"),
        default="both",
        help="both means baseline and hospital in separate runs",
    )
    parser.add_argument("--out", type=Path, default=HERE / "output")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Omit -O to keep the reproduction checks enabled.")
    archive = ROOT / "reproduction" / "output"
    with (archive / "runs.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    with (archive / "calibration.csv").open(newline="") as f:
        (chosen,) = [
            float(r["injection_acts"]) for r in csv.DictReader(f) if int(r["chosen"])
        ]
    if not 1 <= args.runs <= len(rows) or args.workers < 1:
        parser.error(f"Choose 1 to {len(rows)} runs and at least one worker.")
    assert all(float(row["injection_acts"]) == chosen for row in rows)
    assert len({row["seed"] for row in rows}) == len(rows)
    names = ["runs.csv", "monthly.csv", "distance_groups.csv", "summary.csv"]
    if any((args.out / name).exists() for name in names):
        parser.error("Results already exist. Pass a fresh --out directory.")
    args.out.mkdir(parents=True, exist_ok=True)
    os.environ.update(PYTHONHASHSEED="0", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    arms = ("baseline", "hospital") if args.scenario == "both" else (args.scenario,)
    jobs = [(row, arm) for row in rows[: args.runs] for arm in arms]
    results, groups = [], []
    with (
        ProcessPoolExecutor(
            min(args.workers, len(jobs)),
            mp_context=mp.get_context("spawn"),
            initializer=study._quiet,
        ) as pool,
        (args.out / "monthly.csv").open("x", newline="") as f,
    ):
        for i, (row, months, bins) in enumerate(pool.map(do_job, jobs), 1):
            if i == 1:
                writer = csv.DictWriter(f, fieldnames=list(months[0]))
                writer.writeheader()
            writer.writerows(months)
            results.append(row)
            groups.extend(bins)
            if i % 100 == 0 or i == len(jobs):
                print(f"Completed {i}/{len(jobs)} simulations", flush=True)
    study.write_csv(args.out / "runs.csv", results)
    study.write_csv(args.out / "distance_groups.csv", groups)
    summary = []
    for arm in arms:
        subset = [r for r in results if r["scenario"] == arm]
        keys = (
            "cases_including_initial",
            "diagnosed",
            "on_art",
            "adherent",
            "art_dropouts",
            "adherence_losses",
            "ties_t60",
            "main_size_t60",
        )
        means = {f"mean_{k}": sum(r[k] for r in subset) / len(subset) for k in keys}
        summary.append(dict(scenario=arm, runs=len(subset), **means))
    study.write_csv(args.out / "summary.csv", summary)
    print(f"Saved to {args.out}")


if __name__ == "__main__":
    main()
