"""Run the authors' 2,000 Scott County networks through the authors' TITAN parameters.

The authors' code was a branch of TITAN, not a release: their parameter file
(TITAN_parameters_final_run.yml in the authors' repository) parses against the schema of
TITAN v1.2.0-v1.2.2 except for two branch-only entries, binned partner targets
(num_partners with prob/min/max bins) and partner_tracing.diagnoses. v1.2.3 moved
prep.pca and prep.random_trial and no longer accepts the file. This script therefore uses

  - TITAN v1.2.2 (2020-10-16) for the epidemic dynamics, unmodified except for the rule below;
  - each run's t = 0 network from the authors' edgelists, with the agent ids of the authors'
    run, so the partner-target bins are not needed;
  - each run's run seed and population seed from the authors' analysis dataset;
  - partner_tracing.diagnoses = 11 read as: partners are traced only from the 11th diagnosis
    in the population onward. In the authors' monthly reports the diagnosis hazard of
    undiagnosed HIV-positive agents is 2.02% (the testing rate) while 10 or fewer have been
    diagnosed, and rises only after the 11th diagnosis (dx_hazard in compare.py).

Python 3.8 with TITAN v1.2.2's pinned dependencies (numpy 1.18.1, networkx 2.4), see README.

    python run.py --titan /path/to/titan-v1.2.2 --authors /path/to/scott-county-scripts

--act replaces calibration.injection.act (0.21 in the parameter file); --jobs runs other networks
in the authors' edgelist format (export_networks.py writes the reproduction's), from a CSV with
columns run_id, random_seed, population_seed, edgelist. Results go to output/<--out>/.
"""

import argparse
import contextlib
import csv
import io
import os
import sys
import tempfile
import time
from multiprocessing import Pool
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "output"
TRACING_FROM_DIAGNOSIS = 11  # partner_tracing.diagnoses in the authors' parameter file
MONTHS = range(0, 61)  # burn_steps 1: steps at t = 0..60, agent zero at t = 0

PARAMS = None  # set per worker
VARIANT = "release"  # set per worker
VARIANTS = {
    "release": "TITAN v1.2.2 as released (sex roles drawn from the sex_role weights)",
    "fixed_roles": "men insertive, women receptive (sex_role weights ignored)",
    "durations": "ties end when their drawn partnership.duration runs out",
}
STRATA = [("HM", "Inj"), ("HF", "Inj"), ("HM", "None"), ("HF", "None")]


def read_params(param_file):
    """The authors' parameters, with the branch-only partner-target bins replaced by zero."""
    from titan.parse_params import create_params

    raw = yaml.safe_load(open(param_file))
    assert raw["partner_tracing"]["diagnoses"] == TRACING_FROM_DIAGNOSIS
    for race in raw["demographics"].values():
        for stratum in race.values():
            if isinstance(stratum, dict) and "num_partners" in stratum:
                for bond in stratum["num_partners"]:
                    stratum["num_partners"][bond] = {
                        "dist_type": "set_value",
                        "vars": {1: {"value": 0, "value_type": "int"}},
                    }
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "params.yml")
        yaml.safe_dump(raw, open(path, "w"))
        with contextlib.redirect_stdout(io.StringIO()):
            params = create_params(None, path, tmp, use_base=True)
    # reports are computed here, not written by TITAN
    params.outputs.reports = []
    params.outputs.network.edge_list = False
    params.outputs.network.calc_network_stats = False
    params.outputs.network.calc_component_stats = False
    return params


def read_edgelist(path):
    """Agents (id -> age, sex type, drug type, race, initial-infection flag) and ties."""
    agents, ties = {}, []
    with open(path) as f:
        for line in f:
            left, right, bond = line.rstrip("\n").split("|")
            ends = []
            for field in (left, right):
                _, aid, age, sex_type, drug_type, race, _hiv, zero = field.split("\t")
                aid = int(aid)
                agents[aid] = (int(age), sex_type, drug_type, race, zero == "True")
                ends.append(aid)
            ties.append((ends[0], ends[1], bond))
    return agents, ties


def build_population(params, agents, ties):
    """A v1.2.2 Population holding the authors' 440 agents (same ids) and t = 0 network."""
    from titan.agent import Agent, Relationship
    from titan.partnering import get_partnership_duration
    from titan.population import Population

    num_pop = params.model.num_pop
    params.model.num_pop = 0
    with contextlib.redirect_stdout(io.StringIO()):
        pop = Population(params)
    params.model.num_pop = num_pop

    location = next(iter(pop.geography.locations.values()))
    # Each worker process numbered agents from 0, 440 per run (no deaths), so a run's ids
    # are the block of 440 holding its agents; agents without a tie are not in the edgelist.
    # The authors ran TITAN under PyPy, whose sets iterate in insertion (here id) order.
    # CPython iterates sets of ints by hash slot, which differs from id order when a block
    # crosses a multiple of 2048, so agents get ids 0-439 here, which CPython iterates in
    # id order too.
    first = min(agents) // num_pop * num_pop
    assert max(agents) < first + num_pop, "agent ids are not one run's 440 agents"
    by_id = {}
    for aid in range(first, first + num_pop):
        Agent.next_agent_id = aid - first
        if aid in agents:
            age, sex_type, drug_type, race, _ = agents[aid]
            agent = pop.create_agent(location, race, -1, sex_type, drug_type)
            agent.age = age
        else:  # no tie: attributes do not enter the epidemic
            agent = pop.create_agent(location, "white", -1)
        assert agent.id == aid - first
        if VARIANT == "fixed_roles":
            agent.sex_role = {"HM": "insertive", "HF": "receptive"}[agent.sex_type]
        pop.add_agent(agent)
        by_id[aid] = agent
    pop.first_id = first
    # relationship ids (set iteration order) depend on the run only, not on earlier runs
    Relationship.next_rel_id = 0
    for a, b, bond in ties:
        if VARIANT == "durations":
            duration = get_partnership_duration(params, pop.np_random, bond)
        else:  # static network: ties never end
            duration = params.model.time.num_steps + 2
        pop.add_relationship(Relationship(by_id[a], by_id[b], duration, bond))
    return pop


def simulate(job):
    """One run: returns its summary row and its monthly HIV, Dx and ART counts."""
    from titan.model import HIVModel

    run_id, run_seed, pop_seed, edgelist = job
    params = PARAMS
    params.model.seed.run = run_seed
    params.model.seed.ppl = pop_seed
    agents, ties = read_edgelist(edgelist)
    pop = build_population(params, agents, ties)

    with contextlib.redirect_stdout(
        io.StringIO()
    ), tempfile.TemporaryDirectory() as tmp:
        os.mkdir(os.path.join(tmp, "network"))
        model = HIVModel(params, population=pop)
        zero = []
        make_agent_zero = model.make_agent_zero

        def record_agent_zero():
            before = set(pop.hiv_agents.members)
            make_agent_zero()
            zero.extend(a.id + pop.first_id for a in pop.hiv_agents.members - before)

        model.make_agent_zero = record_agent_zero
        diagnose_hiv = model.diagnose_hiv

        def diagnose_with_threshold(agent):
            # the diagnosis being made counts toward the threshold (11th triggers tracing)
            done = sum(sum(c.values()) for c in pop.dx_counts.values())
            model.features.partner_tracing = done + 1 >= TRACING_FROM_DIAGNOSIS
            diagnose_hiv(agent)
            model.features.partner_tracing = True

        model.diagnose_hiv = diagnose_with_threshold

        monthly = []
        for _ in range(-params.model.time.burn_steps, params.model.time.num_steps):
            model.time += 1
            model.step(tmp)
            model.reset_trackers()
            if VARIANT == "durations":
                for rel in sorted(pop.relationships, key=lambda r: r.id):
                    if rel.progress():
                        pop.remove_relationship(rel)
            infected = list(pop.hiv_agents)
            monthly.append(
                (
                    model.time,
                    len(infected),
                    sum(a.hiv_dx for a in infected),
                    sum(bool(a.haart) for a in infected),
                )
                + tuple(
                    sum(a.sex_type == st and a.drug_type == dt for a in infected)
                    for st, dt in STRATA
                )
            )
    assert [m[0] for m in monthly] == list(MONTHS)
    (zero_id,) = zero
    authors_zero = [aid for aid, v in agents.items() if v[4]]
    hiv60 = monthly[-1][1]
    row = dict(
        run_id=run_id,
        random_seed=run_seed,
        population_seed=pop_seed,
        agents_with_tie=len(agents),
        ties=len(ties),
        agent_zero=zero_id,
        authors_agent_zero=authors_zero[0] if len(authors_zero) == 1 else "",
        same_agent_zero=int(authors_zero == [zero_id]),
        hiv_month60=hiv60,
        months_half_on_art=sum(art >= 0.5 * hiv for _, hiv, _, art, *_ in monthly),
    )
    return row, [(run_id,) + m for m in monthly]


def file_name(run_id):
    """Edgelist file stem in the authors' archive."""
    if run_id == "-_kf803m":  # the corrected ID still uses _kf803m_Edgelist_t0.txt
        return "_kf803m"
    stripped = run_id.lstrip("-")
    return "_" * (len(run_id) - len(stripped)) + stripped


_REPORT_SEEDS = None


def report_seeds(report):
    """Run and population seeds by file-name id, from the authors' monthly report."""
    global _REPORT_SEEDS
    if _REPORT_SEEDS is None:
        _REPORT_SEEDS = {}
        with open(report) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                _REPORT_SEEDS.setdefault(
                    file_name(r["run_id"]), (r["rseed"], r["pseed"])
                )
    return _REPORT_SEEDS


def init_worker(titan, param_file, variant, act):
    global PARAMS, VARIANT
    VARIANT = variant
    sys.path.insert(0, titan)
    PARAMS = read_params(param_file)
    if act is not None:
        PARAMS.calibration.injection.act = act


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--titan", required=True, help="TITAN v1.2.2 source directory")
    parser.add_argument("--authors", required=True, help="scott-county-scripts clone")
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    parser.add_argument("--limit", type=int, default=None, help="first N runs only")
    parser.add_argument("--variant", choices=list(VARIANTS), default="release")
    parser.add_argument("--act", type=float, default=None, help="injection act scale")
    parser.add_argument("--jobs", default=None, help="CSV of other networks to run")
    parser.add_argument("--out", default=None, help="output folder (default: variant)")
    args = parser.parse_args()

    authors = Path(args.authors)
    param_file = authors / "01_model_config" / "TITAN_parameters_final_run.yml"
    dataset = authors / "02_analysis_dataset" / "analysis_dataset_all_2000_runs.csv"
    edges = authors / "03_raw_model_outputs" / "network_edgelists_t0"
    report = authors / "03_raw_model_outputs" / "monthly_report_by_run_and_stratum.txt"
    jobs = []
    for r in csv.DictReader(open(dataset)) if args.jobs is None else []:
        name = file_name(r["run_id"])
        seeds = (r["random_seed"], r["population_seed"])
        if not all(seeds):
            # In the original data release two rows used filename IDs and lacked seeds.
            seeds = report_seeds(report).get(name)
            if seeds is None:
                print(f"{r['run_id']}: no seeds or monthly output, skipped", flush=True)
                continue
        jobs.append(
            (
                r["run_id"],
                int(seeds[0]),
                int(seeds[1]),
                str(edges / f"{name}_Edgelist_t0.txt"),
            )
        )
    if args.jobs is not None:
        for r in csv.DictReader(open(args.jobs)):
            jobs.append(
                (
                    r["run_id"],
                    int(r["random_seed"]),
                    int(r["population_seed"]),
                    str(Path(args.jobs).parent / r["edgelist"]),
                )
            )
    jobs = jobs[: args.limit]

    out = OUTPUT / (args.out or args.variant)
    out.mkdir(parents=True, exist_ok=True)
    tic = time.time()
    rows, monthly = [], []
    with Pool(
        args.workers,
        init_worker,
        (args.titan, str(param_file), args.variant, args.act),
    ) as pool:
        for i, (row, months) in enumerate(pool.imap(simulate, jobs, chunksize=4), 1):
            rows.append(row)
            monthly.extend(months)
            if i % 100 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} runs, {time.time() - tic:.0f} s", flush=True)

    with open(out / "runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(out / "monthly.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["run_id", "t", "hiv", "dx", "art"]
            + [f"hiv_{st}_{dt}".lower() for st, dt in STRATA]
        )
        w.writerows(monthly)


if __name__ == "__main__":
    main()
