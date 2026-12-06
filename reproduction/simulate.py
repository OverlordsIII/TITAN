"""Five-year HIV outbreaks on the reconstructed networks, run in TITAN 3.3.2 (this repository).

Runs consecutive network seeds, keeps networks that pass the authors' filter (agents with a tie
378-462, ties 821-1003) until 1000 are kept, as the authors did with their 2000 runs, and simulates
60 months on each. One value, the median injection acts per partnership per month, is calibrated
to the published Figure S7 histogram on separate seeds. Writes output/calibration.csv and
output/runs.csv.

NETWORK  network.py builds each network; TITAN's own partnering is not used. Every agent is created
  with its sex and PWID status, every tie becomes a TITAN relationship lasting the whole run, and
  each run checks that TITAN's relationships equal the network before and after.

TRANSMISSION, TESTING, TREATMENT  TITAN of 2019-2020 (the base model the paper cites), with the
  paper's stated values and four rules recovered from the published results:
  - 60 monthly steps, no burn-in, no deaths, entries or exits; static network.
  - Initial case: TITAN's agent-zero feature, a random agent with at least 8 partners in ties that
    allow injection, converted at month 1. Figure 4a: the initial infection's degree is an integer
    from 8 to 55 in all 1000 runs.
  - Acute infectivity x4.3 in the month of infection and the next (2019/2020 TITAN: hiv_time 1-2).
    TITAN 3.3.2 counts three months, so hiv.acute.duration is set to 1.
  - Injection on injection and sexual-injection ties: Poisson(m x a) acts per partnership per
    month, at least one (2019/2020 TITAN), 34% of them shared. a is the infected partner's lifelong
    act multiplier, exponential with median 1: the supplement gives the injection frequency as 150
    acts per month with interquartile range 60-300, the quartiles of an exponential distribution
    (62, 150, 300). Spread of this size is required for Figure S7 (19% of runs with 7 or fewer
    cases although every initial case has 8+ partners). m is calibrated to Figure S7.
  - Sex on sexual and sexual-injection ties: Poisson(13) condomless acts per partnership per month
    (TITAN draws the act count twice, as in 2020).
  - Per-act transmission by ART level (2019 code): injection 0.007, sex 0.001 off ART; x0.47 once
    the source is diagnosed.
  - Testing 3.4% per month, 7.3% in months that start with ten or more diagnosed. The paper states
    1.7%, but its 46.7% (share of time with most infected treated, runs under 20 cases) needs at least
    2.3% even if every such run had one case; 3.4% is the 2019 base model's HIVTEST.
  - ART: TITAN's coverage cap, men 41% and women 47% of the diagnosed (the 2019 values, defined
    there as the proportion of diagnosed enrolled on ART); 40.5% adherent (level 5), others level
    1-4. This gives the published 2.9% of time with most infected treated in runs of 20+ cases.
  - Syringe services, partner tracing, PrEP, incarceration and vaccines are off.
  - Responses (--response): "switch" is the paper's 7.3% testing after the alert (default);
    "ring" tests at --test-base until the alert, then
    3.4% plus 50% / 20% / 8% a month for people 1 / 2 / 3 ties from anyone diagnosed (with
    --test-base 0.008, a hidden phase before the alert); "none" keeps testing at --test-base.

TITAN's own code is not edited: HIV.get_transmission_probability, HAART.initiate and
Injection.get_num_acts are replaced at import time; TITAN.make_agent_zero is wrapped to record the
initial case, and HIV.update_agent to set per-agent testing for the ring response.
check_titan_defaults confirms every other setting relied on.
"""
import argparse
import csv
import io
import logging
import multiprocessing
import os
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from copy import deepcopy
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np
import yaml
from scipy.sparse.csgraph import shortest_path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO))  # this repository's titan package, not an installed copy
sys.path.insert(0, str(HERE))
import network as net  # noqa: E402
import titan  # noqa: E402
from titan import utils  # noqa: E402
from titan.agent import Agent, Relationship  # noqa: E402
from titan.distributions import poisson  # noqa: E402
from titan.exposures import HIV  # noqa: E402
from titan.features.haart import HAART  # noqa: E402
from titan.interactions.injection import Injection  # noqa: E402
from titan.model import TITAN  # noqa: E402
from titan.parse_params import create_params  # noqa: E402

assert Path(titan.__file__).resolve().is_relative_to(REPO), titan.__file__

MONTHS = 60
TEST_BASE, TEST_ALERT, ALERT_DIAGNOSES = 0.034, 0.073, 10
RING = (0.50, 0.20, 0.08)  # ring response: monthly testing at 1, 2, 3 ties from a diagnosed person
RESPONSES = ("switch", "ring", "none")  # switch: 7.3% testing after the alert
SHARED_FRACTION, SEX_ACTS = 0.34, 13.0
ART_CAP = {"HM": 0.41, "HF": 0.47}
ART_ADHERENT = 0.405
ZERO_MIN_PARTNERS = 8
ACT_MEDIAN_SCALE = 1 / np.log(2)  # exponential multiplier with median 1
TRANSMISSION_2019 = {
    "injection": {0: 0.007, 1: 0.007, 2: 0.0056, 3: 0.0028, 4: 0.0014, 5: 0.0002},
    "sex": {0: 0.001, 1: 0.001, 2: 0.0008, 3: 0.0004, 4: 0.0002, 5: 0.0001},
}
DX_REDUCTION_2019 = 0.53  # 2019 params.py cal_RR_Dx
ACUTE_FACTOR = 4.3

N_KEEP = 1000
PEOPLE_RANGE, TIES_RANGE = net.PEOPLE_RANGE, net.TIES_RANGE
INITIAL_GRID = (2.5, 3.0, 3.5, 4.0, 4.5, 5.0)
GRID_STEP, GRID_DECIMALS = 0.05, 2
CALIBRATION_SEED, EVALUATION_SEED = (
    10_000_000,
    1,
)  # network/run seeds start here (TITAN: 0 = random)
NETWORK_STREAM = 440
RELATIONSHIP_DURATION = MONTHS + 1
SEX_TYPE = {"M": "HM", "F": "HF"}
BOND_ACTS = {"Sex": ["sex"], "Inj": ["injection"], "SexInj": ["sex", "injection"]}
TIE_COLUMNS = {"Sex": "sex", "Inj": "inj", "SexInj": "sexinj"}
S7 = np.loadtxt(HERE / "data" / "figure_s7.csv", delimiter=",", skiprows=1)
S7_EDGES = np.r_[S7[:, 0], S7[-1, 1]]
S7_COUNTS = S7[:, 2]


# ---------------------------------------------------------------- 2019/2020 rules
def _transmission_2019(self, model, interaction, partner, num_acts):
    """Probability that this (infected) agent infects partner over num_acts acts."""
    haart = self.agent.haart
    p = TRANSMISSION_2019[interaction][haart.level if haart.active else 0]
    if self.get_acute_status(
        model.time
    ):  # hiv.acute.duration = 1: month of infection and next
        p *= ACUTE_FACTOR
    if self.dx:
        p *= 1 - DX_REDUCTION_2019
    return utils.total_probability(p, num_acts)


_titan_initiate = HAART.initiate


def _initiate_2019(self, rand_gen, haart_params, init_or_prob):
    """TITAN's ART start, plus the 2019 adherence level: 5 if adherent, else uniform 1-4."""
    _titan_initiate(self, rand_gen, haart_params, init_or_prob)
    self.level = 5 if self.adherent else rand_gen.randint(1, 4)


def _injection_acts(cls, model, rel):
    """Shared injection acts this month: max(1, Poisson(m x a)), a the infected partner's multiplier."""
    a1, a2 = rel.agent1, rel.agent2
    if a1.hiv.active == a2.hiv.active:  # no transmission possible this month
        return 0
    source = a1 if a1.hiv.active else a2
    mean = model.params.demographics.white.sex_type[source.sex_type].injection.num_acts
    acts = max(
        1,
        poisson(
            model.np_random,
            mean * model.calibration.injection.act * source.act_multiplier,
        ),
    )
    shared = acts
    for _ in range(acts):
        if model.run_random.random() > SHARED_FRACTION:
            shared -= 1
    return shared


HIV.get_transmission_probability = _transmission_2019
HAART.initiate = _initiate_2019
Injection.get_num_acts = classmethod(_injection_acts)

_titan_make_agent_zero = TITAN.make_agent_zero


def _make_agent_zero(self):
    before = set(HIV.agents)
    _titan_make_agent_zero(self)
    (self.agent_zero,) = set(HIV.agents) - before


TITAN.make_agent_zero = _make_agent_zero

_titan_hiv_update = HIV.update_agent


def _hiv_update(self, model):
    """TITAN's monthly HIV update; the ring response sets some agents' testing rate this month."""
    frequency = getattr(model, "ring_frequency", {}).get(self.agent.id)
    if frequency is None:
        return _titan_hiv_update(self, model)
    month = model.calibration.test_frequency
    model.calibration.test_frequency = frequency
    _titan_hiv_update(self, model)
    model.calibration.test_frequency = month


HIV.update_agent = _hiv_update


# ---------------------------------------------------------------- parameters
@lru_cache(maxsize=None)
def base_params(injection_acts, test_base=TEST_BASE):
    """The Scott County setting with the paper's Methods and the recovered rules."""
    strata = {}
    for sex, share in [("HM", 0.577), ("HF", 0.423)]:
        strata[sex] = {
            "ppl": share,
            "injection": {"num_acts": injection_acts, "unsafe_prob": SHARED_FRACTION},
            "drug_type": {
                group: {
                    "ppl": fraction,
                    "hiv": {"init": 0.0, "dx": {"prob": test_base}},
                    "haart": {"cap": ART_CAP[sex], "adherence": {"prob": ART_ADHERENT}},
                }
                for group, fraction in [("Inj", 0.847), ("None", 0.153)]
            },
            "safe_sex": {bond: {"prob": 0.0} for bond in ("Sex", "Inj", "SexInj")},
        }
    sex_frequency = {
        "type": "distribution",
        "distribution": {
            "dist_type": "poisson",
            "vars": {1: {"value": SEX_ACTS, "value_type": "float"}},
        },
    }
    overlay = {
        "model": {"time": {"num_steps": MONTHS, "burn_steps": 0, "steps_per_year": 12}},
        "features": {
            "agent_zero": True,
            "static_network": True,
            "exit_enter": False,
            "timeline_scaling": False,
            "syringe_services": False,
            "partner_tracing": False,
        },
        "agent_zero": {
            "num_partners": ZERO_MIN_PARTNERS,
            "interaction_type": "injection",
            "start_time": 1,
            "fallback": False,
        },
        "hiv": {"acute": {"duration": 1}},
        "partnership": {
            "sex": {"frequency": {"Sex": sex_frequency, "SexInj": sex_frequency}}
        },
        "demographics": {"white": {"sex_type": strata}},
        "outputs": {"reports": [], "logging": {"level": "ERROR"}},
        "haart": {"use_cap": True},
    }
    with TemporaryDirectory() as directory:
        filename = Path(directory) / "cohort.yml"
        filename.write_text(yaml.safe_dump(overlay))
        with redirect_stdout(io.StringIO()):
            return create_params(
                "scott", str(filename), directory, error_on_unused=True
            )


def make_model(seed, injection_acts, test_base=TEST_BASE):
    """An empty TITAN model (no agents, so TITAN forms no ties) with seeded generators."""
    params = deepcopy(base_params(injection_acts, test_base))
    params.model.num_pop = 0
    params.model.seed.ppl = seed
    params.model.seed.run = seed + 1_000_000_000
    Agent.next_agent_id = 0
    Relationship.next_rel_id = 0
    random.seed(seed)
    np.random.seed(seed % 2**32)
    return TITAN(params)


def check_titan_defaults(params, test_base=TEST_BASE):
    """Fail if a TITAN setting relied on above is not the one in use."""
    f = params.features
    assert f.static_network and f.haart and f.agent_zero
    assert not (
        f.exit_enter
        or f.prep
        or f.incar
        or f.syringe_services
        or f.partner_tracing
        or f.timeline_scaling
        or f.high_risk
        or f.vaccine
    )
    assert params.model.time.burn_steps == 0 and params.model.time.num_steps == MONTHS
    assert {
        b: list(v.acts_allowed) for b, v in params.classes.bond_types.items()
    } == BOND_ACTS
    assert (
        params.hiv.acute.infectivity == ACUTE_FACTOR and params.hiv.acute.duration == 1
    )
    assert params.hiv.dx.risk_reduction.injection == 0 and params.haart.use_cap
    z = params.agent_zero
    assert (
        z.num_partners,
        z.interaction_type,
        z.start_time,
        z.fallback,
        z.exposure,
    ) == (ZERO_MIN_PARTNERS, "injection", 1, False, "hiv")
    c = params.calibration
    assert c.injection.act == c.sex.act == c.haart.coverage == 1.0
    for sex in ("HM", "HF"):
        stratum = params.demographics.white.sex_type[sex]
        assert stratum.safe_sex.Sex.prob == stratum.safe_sex.SexInj.prob == 0.0
        assert stratum.injection.unsafe_prob == SHARED_FRACTION
        for group in stratum.drug_type.values():
            assert group.hiv.init == 0 and group.hiv.dx.prob == test_base
            assert (
                group.haart.cap == ART_CAP[sex]
                and group.haart.adherence.prob == ART_ADHERENT
            )
            assert group.haart.discontinue == 0  # ART level never changes once assigned
            assert (
                group.haart.adherence.discontinue == group.haart.adherence.become == 0
            )
    for bond in ("Sex", "SexInj"):
        frequency = params.partnership.sex.frequency[bond].distribution
        assert frequency.dist_type == "poisson" and frequency.vars[1].value == SEX_ACTS


# ---------------------------------------------------------------- network measures
def network_metrics(graph, components):
    """Table 2 measures of the main component (and the number of components)."""
    largest = graph.subgraph(max(components, key=len)).copy()
    n = len(largest)
    degrees = np.array([d for _, d in largest.degree()])
    adjacency = nx.to_scipy_sparse_array(largest, format="csr", dtype=float)
    adjacency.indices = adjacency.indices.astype(np.int32)
    adjacency.indptr = adjacency.indptr.astype(np.int32)
    distances = shortest_path(adjacency, method="D", directed=False, unweighted=True)
    mean_distance = float(distances.sum() / (n * (n - 1)))
    # Each shortest path contributes one unit per interior vertex, so this is the mean
    # normalized betweenness of a connected graph.
    return dict(
        components=len(components),
        main_size=n,
        density=nx.density(largest),
        betweenness=(mean_distance - 1) / (n - 2),
        distance=mean_distance,
        diameter=int(distances.max()),
        centralization=float((degrees.max() - degrees).sum() / ((n - 1) * (n - 2))),
        two_core=sum(k == 2 for k in nx.core_number(largest).values()) / n,
        transitivity=nx.transitivity(largest),
    )


def typed_degree(edges, node):
    counts = dict.fromkeys(net.TIE_TYPES, 0)
    for a, b, tie in edges:
        if node in (a, b):
            counts[tie] += 1
    return counts


def initial_case_row(main_graph, ii, edges, sex):
    """Figure 4 and related measures of the initial infection in the main component."""
    n = main_graph.number_of_nodes()
    distances = nx.single_source_shortest_path_length(main_graph, ii)
    try:
        eigenvector = nx.eigenvector_centrality(main_graph, max_iter=1000)[ii]
    except nx.PowerIterationFailedConvergence:
        eigenvector = float("nan")
    core = nx.core_number(main_graph)[ii]
    degree = typed_degree(edges, ii)
    return dict(
        ii_id=ii,
        ii_sex=sex,
        ii_degree=main_graph.degree(ii),
        ii_degree_centrality=main_graph.degree(ii) / (n - 1),
        ii_betweenness=nx.betweenness_centrality(main_graph)[ii],
        ii_closeness=nx.closeness_centrality(main_graph, u=ii),
        ii_eigenvector=eigenvector,
        ii_eccentricity=max(distances.values()),
        ii_mean_distance=sum(distances.values()) / (n - 1),
        ii_core_number=core,
        ii_two_core=int(core == 2),
        **{f"ii_{TIE_COLUMNS[t]}_degree": degree[t] for t in net.TIE_TYPES},
    )


def titan_edges(pop):
    return sorted(
        (min(r.agent1.id, r.agent2.id), max(r.agent1.id, r.agent2.id), r.bond_type)
        for r in pop.relationships
    )


# ---------------------------------------------------------------- one run
@lru_cache(maxsize=None)
def _steps():
    return net.load_steps()


def network_for(seed):
    """The run's network and whether the authors' filter keeps it."""
    return net.build(np.random.default_rng([seed, NETWORK_STREAM]), _steps())


def ring_frequency(graph, test_base):
    """Testing multipliers this month for people 1-3 ties from anyone diagnosed."""
    diagnosed = {a.id for a in HIV.agents if a.hiv.dx}
    distance = nx.multi_source_dijkstra_path_length(graph, diagnosed, cutoff=len(RING))
    return {i: max(TEST_BASE, RING[d - 1]) / test_base for i, d in distance.items() if d}


def simulate(job):
    """One run on an accepted network: TITAN agents and ties, agent zero, 60 months."""
    seed, injection_acts, describe, response, test_base = job
    assert response in RESPONSES
    network = network_for(seed)
    assert network.accepted
    people, edges = network.people, network.edges
    model = make_model(seed, injection_acts, test_base)
    check_titan_defaults(model.params, test_base)
    model.params.hiv.dx.risk_reduction.sex = (
        0.0  # 2019: diagnosis does not change condom use
    )
    pop = model.pop
    assert pop.all_agents.num_members() == 0 and not pop.relationships
    model.params.model.num_pop = len(people)
    (location,) = pop.geography.locations.values()
    (race,) = model.params.classes.races
    multipliers = np.random.default_rng([seed, 7]).exponential(
        ACT_MEDIAN_SCALE, len(people)
    )
    agents = []
    for (pid, sex, pwid), mult in zip(people, multipliers):
        agent = pop.create_agent(
            location,
            race,
            model.time,
            sex_type=SEX_TYPE[sex],
            drug_type="Inj" if pwid else "None",
        )
        assert agent.id == pid
        agent.act_multiplier = float(mult)
        for bond in agent.partners:  # switch TITAN's own partner targets off
            agent.mean_num_partners[bond] = agent.target_partners[bond] = 0
            pop.partnerable_agents[bond].discard(agent)
        pop.add_agent(agent)
        agents.append(agent)
    for a, b, tie in edges:
        pop.add_relationship(
            Relationship(agents[a], agents[b], RELATIONSHIP_DURATION, bond_type=tie)
        )
    pop.update_agent_components()
    expected = sorted((min(a, b), max(a, b), tie) for a, b, tie in edges)
    assert titan_edges(pop) == expected and pop.graph.number_of_edges() == len(edges)

    graph = net.to_graph(network)
    components = [c for c in nx.connected_components(graph) if len(c) > 1]
    main = max(components, key=len)
    row = dict(
        seed=seed, people=sum(map(len, components)), ties=graph.number_of_edges()
    )
    assert net.accepted(row["people"], row["ties"])
    if describe:
        row.update(network_metrics(graph, components))

    assert len(HIV.agents) == 0
    alert_month = treated_major = diagnosed_major = 0
    with TemporaryDirectory() as directory:
        while model.time < MONTHS:
            diagnosed = sum(a.hiv.dx for a in HIV.agents)
            alert = diagnosed >= ALERT_DIAGNOSES
            switch = alert and response == "switch"  # the alert is recorded either way
            ring = alert and response == "ring"
            model.calibration.test_frequency = (
                TEST_ALERT / test_base if switch else TEST_BASE / test_base if ring else 1.0
            )
            model.ring_frequency = ring_frequency(graph, test_base) if ring else {}
            model.time += 1
            if alert and not alert_month:
                alert_month = model.time
            model.step(directory)
            model.reset_trackers()
            infected = len(HIV.agents)
            treated_major += sum(a.haart.active for a in HIV.agents) > infected / 2
            diagnosed_major += sum(a.hiv.dx for a in HIV.agents) > infected / 2
    ii = model.agent_zero.id
    assert ii in main and people[ii][2]
    assert model.time == MONTHS and len(pop.all_agents.members) == len(people)
    assert titan_edges(pop) == expected
    row.update(
        months=model.time,
        cases_including_initial=len(HIV.agents),
        ii_id=ii,
        majority_treated_months=treated_major,
        majority_diagnosed_months=diagnosed_major,
        response=response,
        test_base=test_base,
    )
    if not describe:
        return row
    typed = {t: sum(1 for *_, u in edges if u == t) for t in net.TIE_TYPES}
    main_typed = {
        t: sum(1 for a, _, u in edges if u == t and a in main) for t in net.TIE_TYPES
    }
    row.update(
        injection_acts=injection_acts,
        isolated=len(people) - row["people"],
        pwid=sum(p[2] for p in people),
        male=sum(p[1] == "M" for p in people),
        ii_act_multiplier=agents[ii].act_multiplier,
        **{f"ties_{TIE_COLUMNS[t]}": typed[t] for t in net.TIE_TYPES},
        **{f"main_ties_{TIE_COLUMNS[t]}": main_typed[t] for t in net.TIE_TYPES},
        **initial_case_row(graph.subgraph(main).copy(), ii, edges, people[ii][1]),
        diagnosed=sum(a.hiv.dx for a in HIV.agents),
        alert_month=alert_month,
        on_art=sum(a.haart.active for a in pop.all_agents),
    )
    return row


def accepted_seeds(start, count):
    """The first `count` seeds from `start` whose networks pass the filter, and the pass rate."""
    seeds, tried = [], 0
    with ProcessPoolExecutor(
        min(16, os.cpu_count() or 1), mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        while len(seeds) < count:
            block = list(
                range(start + tried, start + tried + 2 * (count - len(seeds)) + 16)
            )
            for s, ok in zip(block, pool.map(_passes, block, chunksize=16)):
                tried += 1
                if ok:
                    seeds.append(s)
                    if len(seeds) == count:
                        break
    return seeds, count / tried


def _passes(seed):
    return network_for(seed).accepted


# ---------------------------------------------------------------- calibration
def s7_chi2(cases):
    """Pearson chi-square of the runs' histogram on the Figure S7 bins against Figure S7."""
    counts, _ = np.histogram(np.clip(cases, None, S7_EDGES[-1] - 1e-9), bins=S7_EDGES)
    expected = S7_COUNTS * len(cases) / S7_COUNTS.sum()
    return float(((counts - expected) ** 2 / expected).sum())


def summarize(acts, cases, step):
    cases = np.asarray(cases, dtype=float)
    return dict(
        round=step,
        injection_acts=acts,
        runs=len(cases),
        s7_chi2=s7_chi2(cases),
        median_cases=float(np.median(cases)),
        mean_cases=float(cases.mean()),
        sd_cases=float(cases.std(ddof=1)),
        below_20_share=float((cases < 20).mean()),
        min_cases=int(cases.min()),
        max_cases=int(cases.max()),
    )


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _quiet():
    logging.disable(logging.WARNING)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--runs", type=int, default=N_KEEP)
    parser.add_argument("--calibration-runs", type=int, default=2000)
    parser.add_argument("--workers", type=int, default=min(16, os.cpu_count() or 1))
    parser.add_argument(
        "--acts", type=float, help="skip calibration and use this value"
    )
    parser.add_argument("--out", type=Path, default=HERE / "output")
    parser.add_argument(
        "--response",
        choices=RESPONSES,
        default="switch",
        help="after ten diagnoses: raise testing (switch), "
        "test by distance from diagnosed people (ring; --test-base 0.008 adds a hidden phase), or nothing",
    )
    parser.add_argument(
        "--test-base", type=float, default=TEST_BASE, help="routine monthly testing"
    )
    args = parser.parse_args()
    scenario = (args.response, args.test_base)
    args.out.mkdir(parents=True, exist_ok=True)
    _quiet()
    os.environ["PYTHONHASHSEED"] = "0"  # inherited by the spawned workers
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    calibration_seeds, calibration_rate = accepted_seeds(
        CALIBRATION_SEED, args.calibration_runs
    )
    seeds, pass_rate = accepted_seeds(EVALUATION_SEED, args.runs)
    print(f"Filter pass rate {pass_rate:.3f} (authors 1163/2000 = 0.582)", flush=True)
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(
        args.workers, mp_context=context, initializer=_quiet
    ) as pool:

        def cases_at(acts):
            jobs = [(s, acts, False, *scenario) for s in calibration_seeds]
            return [
                r["cases_including_initial"]
                for r in pool.map(simulate, jobs, chunksize=4)
            ]

        calibration = []
        if args.acts is None:
            points = {}
            for acts in INITIAL_GRID:
                calibration.append(
                    summarize(acts, cases_at(acts), len(calibration) + 1)
                )
                points[acts] = calibration[-1]["s7_chi2"]
                print(f"Calibration {calibration[-1]}", flush=True)
            # refine around the best grid value in GRID_STEP increments
            best = min(points, key=points.get)
            for acts in np.round(
                np.arange(best - 0.4, best + 0.4 + 1e-9, GRID_STEP), GRID_DECIMALS
            ):
                acts = float(acts)
                if acts in points or acts <= 0:
                    continue
                calibration.append(
                    summarize(acts, cases_at(acts), len(calibration) + 1)
                )
                points[acts] = calibration[-1]["s7_chi2"]
                print(f"Calibration {calibration[-1]}", flush=True)
            # the chi-square curve is flat near its minimum: take the vertex of a quadratic fitted to
            # the grid values within 0.25 of the lowest one, and run the calibration seeds there too
            best = min(points, key=points.get)
            near = sorted(x for x in points if abs(x - best) <= 0.25 + 1e-9)
            a, b, _ = np.polyfit(near, [points[x] for x in near], 2)
            vertex = round(
                float(np.clip(-b / (2 * a), near[0], near[-1])) if a > 0 else best,
                GRID_DECIMALS,
            )
            if vertex not in points:
                calibration.append(
                    summarize(vertex, cases_at(vertex), len(calibration) + 1)
                )
                points[vertex] = calibration[-1]["s7_chi2"]
                print(f"Calibration {calibration[-1]}", flush=True)
            chosen = next(r for r in calibration if r["injection_acts"] == vertex)
            for r in calibration:
                r["chosen"] = int(r is chosen)
            acts = chosen["injection_acts"]
            print(f"Calibration selected {chosen}", flush=True)
        else:
            acts = args.acts
        jobs = [(s, acts, True, *scenario) for s in seeds]
        runs = list(pool.map(simulate, jobs, chunksize=4))
    final = summarize(acts, [r["cases_including_initial"] for r in runs], 0)
    print(f"Evaluation {final}", flush=True)
    if calibration:
        write_csv(args.out / "calibration.csv", calibration)
    write_csv(args.out / "runs.csv", runs)


if __name__ == "__main__":
    main()
