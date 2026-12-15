import argparse
import csv
import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'reproduction'))
import simulate as reproduction  # noqa: E402
from titan.agent import Relationship  # noqa: E402
from titan.exposures import HIV  # noqa: E402
from titan.features.incar import Incar  # noqa: E402
from model import IncarcerationNetwork  # noqa: E402

DEFAULT_PROB = 0.02
MONTHS = reproduction.MONTHS


def create_model(seed, injection_acts, dynamic, probability, short_duration):
    model = reproduction.make_model(seed, injection_acts)
    reproduction.check_titan_defaults(model.params)
    model.params.hiv.dx.risk_reduction.sex = 0.0
    if dynamic and probability > 0:
        (location,) = model.pop.geography.locations.values()
        for params in (model.params, location.params):
            params.features.incar = True
            params.incar.hiv.multiplier = 1.0
            params.incar.hiv.dx = 0.0
            params.incar.haart.prob = 0.0
            params.incar.haart.discontinue = 0.0
            for sex in ('HM', 'HF'):
                cfg = params.demographics.white.sex_type[sex].incar
                cfg.init = 0.0
                cfg.prob = probability
                if short_duration:
                    # TITAN excludes the upper bound when drawing a duration.
                    interval = cfg.duration.prob[1]
                    interval.prob, interval.min, interval.max = 1.0, 2, 4
                    cfg.duration.prob = {1: interval}
        model.features.append(Incar)
    return model


def final_metrics(pop):
    graph = nx.Graph()
    graph.add_nodes_from(a.id for a in pop.all_agents)
    graph.add_edges_from((r.agent1.id, r.agent2.id) for r in pop.relationships)
    components = [c for c in nx.connected_components(graph) if len(c) > 1]
    values = dict(people=sum(map(len, components)), ties=graph.number_of_edges())
    if max(map(len, components), default=0) > 2:
        values.update(reproduction.network_metrics(graph, components))
    else:
        values.update(components=len(components), main_size=max(map(len, components), default=0))
        for key in ('density', 'betweenness', 'distance', 'diameter',
                    'centralization', 'two_core', 'transitivity'):
            values[key] = None
    return values


def run_one(archived, scenario, probability, short_duration):
    seed = int(archived['seed'])
    injection_acts = float(archived['injection_acts'])
    network = reproduction.network_for(seed)
    assert network.accepted
    people, edges = network.people, network.edges
    dynamic = scenario == 'dynamic'
    model = create_model(seed, injection_acts, dynamic, probability, short_duration)
    pop = model.pop
    model.params.model.num_pop = len(people)
    (location,) = pop.geography.locations.values()
    (race,) = model.params.classes.races
    multipliers = np.random.default_rng([seed, 7]).exponential(
        reproduction.ACT_MEDIAN_SCALE, len(people)
    )
    agents = []
    for (pid, sex, pwid), multiplier in zip(people, multipliers):
        a = pop.create_agent(location, race, model.time,
                             sex_type=reproduction.SEX_TYPE[sex],
                             drug_type='Inj' if pwid else 'None')
        assert a.id == pid
        a.act_multiplier = float(multiplier)
        for bond in a.partners:
            a.mean_num_partners[bond] = a.target_partners[bond] = 0
            pop.partnerable_agents[bond].discard(a)
        pop.add_agent(a)
        agents.append(a)
    for u, v, tie in edges:
        pop.add_relationship(Relationship(agents[u], agents[v],
                            reproduction.RELATIONSHIP_DURATION, bond_type=tie))
    pop.update_agent_components()
    assert len(pop.relationships) == int(archived['ties'])
    assert all(not a.incar.active for a in agents)
    assert not HIV.agents
    tracker = IncarcerationNetwork(pop)
    months = []
    with TemporaryDirectory() as directory:
        while model.time < MONTHS:
            diagnosed = sum(a.hiv.dx for a in HIV.agents)
            alert = diagnosed >= reproduction.ALERT_DIAGNOSES
            model.calibration.test_frequency = (
                reproduction.TEST_ALERT / reproduction.TEST_BASE if alert else 1.0
            )
            model.time += 1
            model.step(directory)
            if dynamic:
                record = tracker.update(model.time)
            else:
                record = tracker.metrics(model.time)
            assert len(tracker.paused) + record['active_edges'] == len(edges)
            assert record['active_edges'] == pop.graph.number_of_edges()
            if short_duration:
                assert all(a.incar.release_time - a.incar.time in (2, 3)
                           for a in agents if a.incar.active)
            months.append(dict(seed=seed, scenario=scenario, **record,
                               suspended_ties=len(tracker.paused),
                               diagnosed=sum(a.hiv.dx for a in HIV.agents),
                               on_art=sum(a.haart.active for a in HIV.agents)))
            model.reset_trackers()

    assert months[-1]['month'] == MONTHS
    assert model.agent_zero.id == int(archived['ii_id'])
    last = months[-1]
    metrics = final_metrics(pop)
    if not dynamic or probability == 0:
        assert len(pop.relationships) == len(edges)
        assert last['infections'] == int(archived['cases_including_initial'])
        assert all(last[k] == int(archived[k]) for k in ('diagnosed', 'on_art'))
        assert all(abs(value - float(archived[k])) < 1e-10 for k, value in metrics.items())

    row = dict(seed=seed, scenario=scenario, injection_acts=injection_acts,
               monthly_probability=probability if dynamic else 0.0,
               duration_setting=('2_or_3_months' if short_duration else 'TITAN_default')
                                if dynamic else 'disabled',
               months=MONTHS, ii_id=model.agent_zero.id,
               cases_including_initial=last['infections'])
    # Unmarked columns are the initial graph. The _t60 columns are measured anew.
    row.update({k: archived[k] for k in metrics})
    row.update({f'{k}_t60': v for k, v in metrics.items()})
    for k in ('diagnosed', 'on_art', 'incarcerated', 'ever_incarcerated',
              'suspended_ties', 'edges_suspended', 'edges_restored'):
        row[k] = last[k]
    return row, months


def run_pair(job):
    archived, probability, short_duration = job
    return [run_one(archived, scenario, probability, short_duration)
            for scenario in ('static', 'dynamic')]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--runs', type=int, default=3)
    p.add_argument('--prob', type=float, default=DEFAULT_PROB,
                   help='Monthly entry probability while free')
    p.add_argument('--short-duration', action='store_true',
                   help='Use 2 or 3 months instead of the TITAN duration distribution')
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--out', type=Path, default=HERE / 'output')
    p.add_argument('--metrics-only', action='store_true',
                   help='Save network_metrics.csv without overwriting monthly.csv')
    args = p.parse_args()
    if not __debug__:
        p.error('Run without -O so the baseline checks are enabled.')
    archive = ROOT / 'reproduction' / 'output'
    with (archive / 'runs.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    with (archive / 'calibration.csv').open(newline='') as f:
        (chosen,) = [float(r['injection_acts']) for r in csv.DictReader(f) if int(r['chosen'])]
    assert all(float(row['injection_acts']) == chosen for row in rows)
    assert len({row['seed'] for row in rows}) == len(rows)
    if not 1 <= args.runs <= len(rows) or not 0 <= args.prob <= 1 or args.workers < 1:
        p.error(f'Use 1 to {len(rows)} runs, positive workers and a probability from 0 to 1.')

    output = args.out
    output.mkdir(parents=True, exist_ok=True)
    names = ['network_metrics.csv'] if args.metrics_only else ['runs.csv', 'monthly.csv']
    if any((output / filename).exists() for filename in names):
        p.error('Results already exist. Use --out with a new directory.')
    jobs = [(row, args.prob, args.short_duration) for row in rows[:args.runs]]
    os.environ.update(PYTHONHASHSEED='0', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    print(f'Monthly entry probability {args.prob:.2%}, injection_acts {chosen}')
    results = []
    with ExitStack() as stack:
        if not args.metrics_only:
            f = stack.enter_context((output / 'monthly.csv').open('x', newline=''))
        pool = stack.enter_context(ProcessPoolExecutor(
            min(args.workers, len(jobs)), mp_context=multiprocessing.get_context('spawn'),
            initializer=reproduction._quiet))
        for i, pair in enumerate(pool.map(run_pair, jobs), 1):
            for row, months in pair:
                if not args.metrics_only:
                    if not results:
                        writer = csv.DictWriter(f, fieldnames=list(months[0]))
                        writer.writeheader()
                    writer.writerows(months)
                results.append(row)
            if i % 10 == 0 or i == len(jobs):
                print(f'Completed {i}/{len(jobs)} networks', flush=True)
    reproduction.write_csv(output / names[0], results)
    print('Saved to', output)


if __name__ == '__main__':
    main()
