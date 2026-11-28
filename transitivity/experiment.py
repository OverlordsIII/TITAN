"""Triadic closure in the Scott County networks: network measures and five-year HIV outbreaks.

  python experiment.py networks      closure sweep: Table 2 measures of 1,000 networks per closure
                                     probability (output/networks.csv, output/degrees.csv)
  python experiment.py outbreaks     injection acts calibrated to the published median (156 cases)
                                     without closure and with full closure, then 1,000 outbreaks per
                                     closure probability (output/calibration.csv, output/outbreaks.csv)
  python experiment.py sensitivity   the unstated network rules (output/sensitivity.csv)
  python experiment.py all           all three

Networks: network.py. Outbreaks run in this repository's TITAN on each network:
  * The initial infection is TITAN's agent zero: a random agent with 8 or more partners in ties
    that allow injection, infected in month 1 (paper: one initial infection; Figure 4a: its degree
    is 8-55).
  * Injection: Poisson(acts) per partnership per month (TITAN), 34% of them with a shared syringe,
    0.007 per shared act (TITAN default). Sex: Poisson(13) condomless acts per partnership per month.
    Other transmission, ART and AIDS values: the Scott County setting (params/scott_reduced.yml).
  * Testing 1.7% per month, 7.3% in months that start with 10 or more people diagnosed (paper).
  * 60 months, static network, nobody leaves or enters; no syringe services, partner tracing, PrEP.
  * Injection acts per partnership per month are calibrated so that the median outbreak has 156
    cases including the initial one (paper, Section 3.2 and Figure S7), on separate network seeds.

Runs are deterministic for a given seed.
"""
import argparse
import csv
import logging
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np

import metrics
import network as net
from titan.exposures import HIV

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"

CLOSURE_GRID = tuple(round(x, 2) for x in np.arange(0, 1.0001, 0.1))
OUTBREAK_CLOSURE = (0.0, 0.25, 0.5, 0.75, 1.0)
N_NETWORKS = 1000
N_OUTBREAKS = 1000
EVALUATION_SEED, CALIBRATION_SEED = 1, 10_000_001
MEDIAN_TARGET = (
    156  # published median of cumulative infections (including the initial one)
)
TEST_BASE, TEST_ALERT, ALERT_DIAGNOSES = 0.017, 0.073, 10
ACT_GRID = (2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0)
DEGREE_BINS = {"Inj": 56, "SexInj": 9, "Sex": 5, "all": 66}
TIE_COLUMNS = {"Sex": "sex", "Inj": "inj", "SexInj": "sexinj"}


def _quiet():
    logging.disable(logging.WARNING)


def pool(workers):
    return ProcessPoolExecutor(
        workers, mp_context=multiprocessing.get_context("spawn"), initializer=_quiet
    )


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------- networks
def describe(network):
    """Table 2 measures, tie counts and target fulfilment of one network."""
    row = metrics.measures(network.edges)
    assert (row["people"], row["ties"]) == (network.people, network.ties)
    for tie, column in TIE_COLUMNS.items():
        row[f"ties_{column}"] = sum(1 for *_, t in network.edges if t == tie)
        targets = sum(a.target_partners[tie] for a in network.agents)
        row[f"filled_{column}"] = 2 * row[f"ties_{column}"] / targets
    return row


def degree_counts(network):
    """Agents by realized degree, per tie type and overall (all 440 agents)."""
    counts = {}
    for tie, length in DEGREE_BINS.items():
        bonds = net.TIE_TYPES if tie == "all" else (tie,)
        degree = [a.get_num_partners(bonds) for a in network.agents]
        counts[tie] = np.bincount(np.minimum(degree, length - 1), minlength=length)
    return counts


def network_job(job):
    seed, closure_prob, options = job
    network = net.build(seed, closure_prob, **options)
    if not network.accepted:
        return seed, None, None
    return seed, describe(network), degree_counts(network)


def accepted_networks(executor, closure_prob, count, start, options=None):
    """The first `count` accepted networks from seed `start`: (rows, degree counts, pass rate)."""
    options = options or {}
    rows, degrees, tried, seed = [], [], 0, start
    while len(rows) < count:
        block = [
            (s, closure_prob, options)
            for s in range(seed, seed + int(1.3 * (count - len(rows))) + 16)
        ]
        seed += len(block)
        for s, row, counts in executor.map(network_job, block, chunksize=8):
            tried += 1
            if row is not None:
                rows.append(dict(closure_prob=closure_prob, seed=s, **row))
                degrees.append(counts)
                if len(rows) == count:
                    break
    return rows, degrees, count / tried


def run_networks(executor, count):
    rows, degree_rows, pass_rates = [], [], []
    for p in CLOSURE_GRID:
        found, degrees, rate = accepted_networks(executor, p, count, EVALUATION_SEED)
        rows += found
        pass_rates.append(dict(closure_prob=p, pass_rate=rate))
        for tie, length in DEGREE_BINS.items():
            mean = np.mean([d[tie] for d in degrees], axis=0)
            degree_rows += [
                dict(closure_prob=p, tie_type=tie, degree=k, agents=mean[k])
                for k in range(length)
            ]
        last = found[-1]
        print(
            f"closure {p:.2f}: transitivity {np.mean([r['transitivity'] for r in found]):.4f}, "
            f"pass rate {rate:.3f}, last seed {last['seed']}",
            flush=True,
        )
    write_csv(OUT / "networks.csv", rows)
    write_csv(OUT / "degrees.csv", degree_rows)
    write_csv(OUT / "pass_rates.csv", pass_rates)


# ---------------------------------------------------------------- outbreaks
def outbreak(job):
    """One five-year outbreak on an accepted network; None if the network is not accepted."""
    seed, closure_prob, acts, describe_network = job
    network = net.build(seed, closure_prob, injection_acts=acts)
    if not network.accepted:
        return None
    model = network.model
    assert len(HIV.agents) == 0 and model.time == 0
    curve, alert_month = [], 0
    with TemporaryDirectory() as directory:
        while model.time < net.MONTHS:
            alert = sum(a.hiv.dx for a in HIV.agents) >= ALERT_DIAGNOSES
            model.calibration.test_frequency = TEST_ALERT / TEST_BASE if alert else 1.0
            model.time += 1
            if alert and not alert_month:
                alert_month = model.time
            model.step(directory)
            model.reset_trackers()
            curve.append(len(HIV.agents))
    assert len(model.pop.relationships) == network.ties  # static network
    row = dict(
        seed=seed,
        closure_prob=closure_prob,
        injection_acts=acts,
        cases=curve[-1],
        diagnosed=sum(a.hiv.dx for a in HIV.agents),
        on_art=sum(a.haart.active for a in HIV.agents),
        alert_month=alert_month,
    )
    if describe_network:
        zero = model.agent_zero
        graph = metrics.to_graph(network.edges)
        row.update(
            **metrics.measures(network.edges),
            ii_degree=zero.get_num_partners(),
            ii_injection_degree=zero.get_num_partners(("Inj", "SexInj")),
            ii_clustering=nx.clustering(graph, zero.id),
            **{f"m{month:02d}": cases for month, cases in enumerate(curve, 1)},
        )
    return row


def outbreaks(executor, closure_prob, acts, count, start, describe_network):
    """Outbreaks on the first `count` accepted networks from seed `start`."""
    rows, seed = [], start
    while len(rows) < count:
        block = [
            (s, closure_prob, acts, describe_network)
            for s in range(seed, seed + int(1.3 * (count - len(rows))) + 16)
        ]
        seed += len(block)
        rows += [r for r in executor.map(outbreak, block, chunksize=2) if r is not None]
    return rows[:count]


def summarize(cases):
    cases = np.asarray(cases, float)
    return dict(
        median_cases=float(np.median(cases)),
        mean_cases=float(cases.mean()),
        sd_cases=float(cases.std(ddof=1)),
        below_20=float((cases < 20).mean()),
        max_cases=int(cases.max()),
    )


def calibrate(executor, closure_prob, count):
    """Injection acts giving the target median.

    A coarse grid up to the first value whose median exceeds the target; three more values
    inside that last interval; a straight line fitted to the medians of the five values in the
    interval, solved for the target (medians of 1,000 runs move by about 5 cases between
    neighbouring values, so a fit is steadier than picking the closest one); and a check run at
    the chosen value.
    """
    rows, medians = [], {}

    def run(acts, stage):
        cases = [
            r["cases"]
            for r in outbreaks(
                executor, closure_prob, acts, count, CALIBRATION_SEED, False
            )
        ]
        rows.append(
            dict(
                closure_prob=closure_prob,
                injection_acts=acts,
                stage=stage,
                runs=len(cases),
                **summarize(cases),
                chosen=0,
            )
        )
        medians[acts] = rows[-1]["median_cases"]
        print(f"calibration {rows[-1]}", flush=True)

    for acts in ACT_GRID:
        run(acts, "grid")
        if medians[acts] > MEDIAN_TARGET:
            break
    grid = sorted(medians)
    if len(grid) < 2 or medians[grid[-1]] <= MEDIAN_TARGET:
        raise RuntimeError(f"target median {MEDIAN_TARGET} not bracketed: {medians}")
    low, high = grid[-2], grid[-1]
    for fraction in (0.25, 0.5, 0.75):
        run(round(low + fraction * (high - low), 2), "inside interval")
    inside = sorted(a for a in medians if low <= a <= high)
    slope, intercept = np.polyfit(inside, [medians[a] for a in inside], 1)
    chosen = round(float((MEDIAN_TARGET - intercept) / slope), 2)
    if chosen not in medians:
        run(chosen, "fitted")
    for row in rows:
        row["chosen"] = int(row["injection_acts"] == chosen)
    return chosen, rows


def run_outbreaks(executor, count):
    acts_open, rows_open = calibrate(executor, 0.0, count)
    acts_closed, rows_closed = calibrate(executor, 1.0, count)
    write_csv(OUT / "calibration.csv", rows_open + rows_closed)
    runs = []
    conditions = [(p, acts_open, "baseline acts") for p in OUTBREAK_CLOSURE]
    conditions.append((1.0, acts_closed, "recalibrated acts"))
    for p, acts, label in conditions:
        found = outbreaks(executor, p, acts, count, EVALUATION_SEED, True)
        runs += [dict(condition=label, **r) for r in found]
        print(
            f"outbreaks closure {p} acts {acts}: {summarize([r['cases'] for r in found])}",
            flush=True,
        )
    write_csv(OUT / "outbreaks.csv", runs)


# ---------------------------------------------------------------- sensitivity
SENSITIVITY = {  # name: network.build options
    "chosen rules": {},
    "injection ties first": dict(order=("Inj", "SexInj", "Sex")),
    "any opposite-sex sexual partner": dict(mixed_sexual_ties=False),
    "both alternatives": dict(order=("Inj", "SexInj", "Sex"), mixed_sexual_ties=False),
    "lowest target first (not the paper's rule)": dict(highest_first=False),
}


def run_sensitivity(executor, count):
    rows = []
    for name, options in SENSITIVITY.items():
        for p in (0.0, 0.5, 1.0):
            found, _, rate = accepted_networks(
                executor, p, count, EVALUATION_SEED, options
            )
            mean = {
                k: float(np.mean([r[k] for r in found]))
                for k in found[0]
                if k not in ("closure_prob", "seed")
            }
            rows.append(
                dict(
                    rules=name,
                    closure_prob=p,
                    networks=len(found),
                    pass_rate=rate,
                    transitivity_sd=float(
                        np.std([r["transitivity"] for r in found], ddof=1)
                    ),
                    **mean,
                )
            )
            print(
                f"sensitivity {name} closure {p}: transitivity {mean['transitivity']:.4f}",
                flush=True,
            )
    write_csv(OUT / "sensitivity.csv", rows)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("step", choices=["networks", "outbreaks", "sensitivity", "all"])
    parser.add_argument(
        "--workers", type=int, default=max(1, min(16, (os.cpu_count() or 2) - 2))
    )
    parser.add_argument("--networks", type=int, default=N_NETWORKS)
    parser.add_argument("--outbreaks", type=int, default=N_OUTBREAKS)
    args = parser.parse_args()
    _quiet()
    os.environ["PYTHONHASHSEED"] = "0"
    with pool(args.workers) as executor:
        if args.step in ("networks", "all"):
            run_networks(executor, args.networks)
        if args.step in ("sensitivity", "all"):
            run_sensitivity(executor, min(args.networks, 500))
        if args.step in ("outbreaks", "all"):
            run_outbreaks(executor, args.outbreaks)


if __name__ == "__main__":
    main()
