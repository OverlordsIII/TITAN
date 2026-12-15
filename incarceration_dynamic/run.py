"""Our incarceration experiment, using Junye's reproduction only for baseline networks/parameters.

Run from repository root:
    python incarceration/run.py --runs 3
"""
import argparse
import csv
import random
import sys
from contextlib import redirect_stdout
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import io

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'reproduction'))
sys.path.insert(0, str(ROOT))
import simulate as reproduction
from titan.agent import Agent, Relationship
from titan.exposures import HIV
from titan.model import TITAN
from model import IncarcerationNetwork
from metrics import network_metrics

MONTHS = 60
SCALE = 0.199


def create_model(seed, dynamic, probability):
    # Use Junye's reproduction parameters, without modifying his files.
    params = deepcopy(reproduction.base_params(SCALE, 'authors'))
    if dynamic:
        params.features.incar = True
        params.incar.hiv.multiplier = 1.0
        params.incar.hiv.dx = 0.0
        params.incar.haart.prob = 0.0
        params.incar.haart.discontinue = 0.0
        for sex in ('HM', 'HF'):
            cfg = params.demographics.white.sex_type[sex].incar
            cfg.init = 0.0
            cfg.prob = probability
    params.model.num_pop = 0
    params.model.seed.ppl = seed
    params.model.seed.run = seed + 1_000_000_000
    Agent.next_agent_id = 0
    Relationship.next_rel_id = 0
    random.seed(seed)
    np.random.seed(seed % 2**32)
    return TITAN(params)


def run_one(seed, scenario, probability, collect_metrics=False):
    network = reproduction.network_for(seed)
    assert network.accepted
    people, edges = network.people, network.edges
    model = create_model(seed, scenario == 'dynamic', probability)
    pop = model.pop
    model.params.model.num_pop = len(people)
    (location,) = pop.geography.locations.values()
    (race,) = model.params.classes.races
    roles = np.random.default_rng([seed, 8]).integers(2, size=len(people))
    agents = []
    for (pid, sex, pwid) in people:
        a = pop.create_agent(location, race, model.time,
                             sex_type=reproduction.SEX_TYPE[sex],
                             drug_type='Inj' if pwid else 'None')
        assert a.id == pid
        a.act_multiplier = 1.0
        a.sex_role = reproduction.AUTHORS_ROLES[a.sex_type][roles[pid]]
        a.traced, a.trace_time = False, 0
        for bond in a.partners:
            a.mean_num_partners[bond] = a.target_partners[bond] = 0
            pop.partnerable_agents[bond].discard(a)
        pop.add_agent(a)
        agents.append(a)
    for u, v, tie in edges:
        pop.add_relationship(Relationship(agents[u], agents[v],
                            reproduction.RELATIONSHIP_DURATION, bond_type=tie))
    pop.update_agent_components()
    tracker = IncarcerationNetwork(pop)
    months = []
    with TemporaryDirectory() as directory, redirect_stdout(io.StringIO()):
        while model.time < MONTHS:
            diagnosed = sum(a.hiv.dx for a in HIV.agents)
            alert = diagnosed >= reproduction.ALERT_DIAGNOSES
            model.time += 1
            model.step(directory)
            if scenario == 'dynamic':
                record = tracker.update(model.time)
            else:
                record = tracker.metrics(model.time)
            months.append(dict(seed=seed, scenario=scenario, **record))
            model.reset_trackers()
    assert months[-1]['month'] == MONTHS
    if scenario == 'static':
        assert len(pop.relationships) == len(edges)
    if collect_metrics:
        return network_metrics(pop, seed, scenario)
    return months


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--runs', type=int, default=3)
    p.add_argument('--prob', type=float, default=0.063)
    p.add_argument('--metrics-only', action='store_true',
                   help='Save t=60 network metrics without overwriting monthly.csv')
    args = p.parse_args()
    assert args.runs > 0 and 0 <= args.prob <= 1
    output = Path(__file__).parent / 'output'
    output.mkdir(exist_ok=True)
    reproduction.install('authors')
    fields = ['seed', 'scenario', 'month', 'infections', 'incarcerated',
              'ever_incarcerated', 'active_edges', 'transitivity',
              'largest_component', 'edges_suspended', 'edges_restored']
    seeds = []
    seed = reproduction.EVALUATION_SEED
    while len(seeds) < args.runs:
        if reproduction.network_for(seed).accepted:
            seeds.append(seed)
        seed += 1
    if args.metrics_only:
        # Do NOT overwrite the existing 1,000-run monthly.csv.
        metrics_file = output / 'network_metrics.csv'
        with metrics_file.open('w', newline='') as f:
            writer = None
            for i, seed in enumerate(seeds, 1):
                for scenario in ('static', 'dynamic'):
                    row = run_one(seed, scenario, args.prob, collect_metrics=True)
                    if writer is None:
                        writer = csv.DictWriter(f, fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row)
                f.flush()
                if i % 10 == 0 or i == len(seeds):
                    print(f'Metrics completed {i}/{len(seeds)} networks', flush=True)
        print('Saved:', metrics_file)
        return

    with (output / 'monthly.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for i, seed in enumerate(seeds, 1):
            for scenario in ('static', 'dynamic'):
                writer.writerows(run_one(seed, scenario, args.prob))
            f.flush()
            if i % 10 == 0 or i == len(seeds):
                print(f'Completed {i}/{len(seeds)} networks', flush=True)
    print('Saved:', output / 'monthly.csv')

if __name__ == '__main__':
    main()
