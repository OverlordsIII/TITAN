"""Five-year HIV outbreaks on the supplement's networks, run in TITAN 3.3.2 (this repository).

Calibrates one value, injection acts per partnership per month, to the published median of 156
cases, then runs 1,000 cohorts on separate seeds. Writes output/calibration.csv and
output/runs.csv.

NETWORK  network.py builds each network from the supplement's rules. TITAN's population and
  partnering are not used: the model starts empty, every agent of the network is created with
  its sex and PWID status, and every tie becomes a TITAN relationship that lasts the whole run
  (static network). Each run checks that TITAN's relationships equal the network before and after.

TRANSMISSION  Section 2.2 of the paper, with the details of its base model (TITAN, August 2019,
  commit 5157906), which the paper cites for transmission, testing and treatment:
  - 60 monthly steps, no burn-in, baseline prevalence 0, no deaths, entries or exits.
  - Initial case: a random PWID in the main component, infected at the first step.
  - Injection: Poisson(num_acts) acts per partnership per month on injection and
    sexual-and-injection ties, 34% of them shared. Counting per partnership follows the 2019
    code. Section 2.2.5 describes 35 acts per person shared equally among partners, but that
    reading gives a far wider outbreak distribution than Figure S7. num_acts is calibrated.
  - Sex: Poisson(13) condomless acts per partnership per month on sexual and
    sexual-and-injection ties.
  - Per-act transmission (2019 code): injection 0.007 and sex 0.001 from an untreated source,
    lower by ART adherence level (TRANSMISSION_2019). x4.3 for two months after infection.
    x0.47 once the source is diagnosed, for both routes.
  - Testing: 1.7% per month, 7.3% in every month that starts with ten or more diagnosed.
  - ART (2019 code): each month a diagnosed agent starts ART with probability 0.41 (men) or
    0.47 (women); 40.5% become adherent (level 5), the rest get a level from 1 to 4.
    TITAN 3.3.2's Scott County setting caps ART at 0% of the diagnosed, but the paper reports
    treated agents.
  - Syringe services, partner tracing, PrEP, incarceration and vaccines are off.

TITAN's own code is not edited. HIV.get_transmission_probability and HAART.initiate are replaced
at import time by the 2019 rules below. check_titan_defaults confirms every other setting relied on.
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
from titan.exposures import HIV  # noqa: E402
from titan.features.haart import HAART  # noqa: E402
from titan.model import TITAN  # noqa: E402
from titan.parse_params import create_params  # noqa: E402

assert Path(titan.__file__).resolve().is_relative_to(REPO), titan.__file__

MONTHS = 60
TEST_BASE, TEST_ALERT, ALERT_DIAGNOSES = 0.017, 0.073, 10  # Section 2.2.6
SHARED_FRACTION, SEX_ACTS = 0.34, 13.0  # Section 2.2.5
ART_2019 = {
    "HM": 0.41,
    "HF": 0.47,
    "adherence": 0.405,
}  # 2019 params.py HAARTprev, HAARTadh
# Per-act transmission by the source's ART level: 0 off ART, 1-4 non-adherent, 5 adherent
# (2019 params.py NeedleTrans and SexTrans; sex is the same for men and women).
TRANSMISSION_2019 = {
    "injection": {0: 0.007, 1: 0.007, 2: 0.0056, 3: 0.0028, 4: 0.0014, 5: 0.0002},
    "sex": {0: 0.001, 1: 0.001, 2: 0.0008, 3: 0.0004, 4: 0.0002, 5: 0.0001},
}
DX_REDUCTION_2019 = 0.53  # 2019 params.py cal_RR_Dx

TARGET_STATISTIC, TARGET = "median_cases", 156  # Section 3.2
CALIBRATION_TOLERANCE = (
    10  # stop once neighbouring grid values bracket 156 within 10 cases
)
INITIAL_GRID = (3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0)
MAX_GRID_VALUES, GRID_DECIMALS = 16, 2
CALIBRATION_SEED, EVALUATION_SEED = 10000, 20000
NETWORK_STREAM = 440  # second word of the network generator's seed sequence
RELATIONSHIP_DURATION = MONTHS + 1
SEX_TYPE = {"M": "HM", "F": "HF"}
BOND_ACTS = {"Sex": ["sex"], "Inj": ["injection"], "SexInj": ["sex", "injection"]}
TIE_COLUMNS = {"Sex": "sex", "Inj": "inj", "SexInj": "sexinj"}


# ---------------------------------------------------------------- 2019 transmission rules
def _transmission_2019(self, model, interaction, partner, num_acts):
    """Probability that this (infected) agent infects partner over num_acts acts."""
    haart = self.agent.haart
    p = TRANSMISSION_2019[interaction][haart.level if haart.active else 0]
    if self.get_acute_status(model.time):
        p *= self.agent.location.params.hiv.acute.infectivity
    if self.dx:
        p *= 1 - DX_REDUCTION_2019
    return utils.total_probability(p, num_acts)


_titan_initiate = HAART.initiate


def _initiate_2019(self, rand_gen, haart_params, init_or_prob):
    """TITAN's ART start, plus the 2019 adherence level: 5 if adherent, else uniform 1-4."""
    _titan_initiate(self, rand_gen, haart_params, init_or_prob)
    self.level = 5 if self.adherent else rand_gen.randint(1, 4)


HIV.get_transmission_probability = _transmission_2019
HAART.initiate = _initiate_2019


# ---------------------------------------------------------------- parameters
@lru_cache(maxsize=None)
def base_params(injection_acts):
    """The Scott County setting with the paper's Methods and the 2019 ART enrolment."""
    strata = {}
    for sex, share in [("HM", 0.577), ("HF", 0.423)]:
        strata[sex] = {
            "ppl": share,
            "injection": {"num_acts": injection_acts, "unsafe_prob": SHARED_FRACTION},
            "drug_type": {
                group: {
                    "ppl": fraction,
                    "hiv": {"init": 0.0, "dx": {"prob": TEST_BASE}},
                }
                for group, fraction in [("Inj", 0.847), ("None", 0.153)]
            },
            "safe_sex": {bond: {"prob": 0.0} for bond in ("Sex", "Inj", "SexInj")},
        }
        for group in strata[sex]["drug_type"].values():
            group["haart"] = {
                "enroll": {
                    "enroll_0": {"prob": ART_2019[sex], "start": 0, "stop": 999}
                },
                "adherence": {"prob": ART_2019["adherence"]},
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
            "agent_zero": False,
            "static_network": True,
            "exit_enter": False,
            "timeline_scaling": False,
            "syringe_services": False,
            "partner_tracing": False,
        },
        "partnership": {
            "sex": {"frequency": {"Sex": sex_frequency, "SexInj": sex_frequency}}
        },
        "demographics": {"white": {"sex_type": strata}},
        "outputs": {"reports": [], "logging": {"level": "ERROR"}},
        "haart": {"use_cap": False},
    }
    with TemporaryDirectory() as directory:
        filename = Path(directory) / "cohort.yml"
        filename.write_text(yaml.safe_dump(overlay))
        with redirect_stdout(io.StringIO()):
            return create_params(
                "scott", str(filename), directory, error_on_unused=True
            )


def make_model(seed, injection_acts):
    """An empty TITAN model (no agents, so TITAN forms no ties) with seeded generators."""
    params = deepcopy(base_params(injection_acts))
    params.model.num_pop = 0
    params.model.seed.ppl = seed
    params.model.seed.run = seed + 1000000
    Agent.next_agent_id = 0
    Relationship.next_rel_id = 0
    random.seed(seed)
    np.random.seed(seed)
    return TITAN(params)


def check_titan_defaults(params):
    """Fail if a TITAN setting relied on above is not the one in use."""
    f = params.features
    assert (
        f.static_network
        and f.haart
        and not (
            f.exit_enter
            or f.agent_zero
            or f.prep
            or f.incar
            or f.syringe_services
            or f.partner_tracing
            or f.timeline_scaling
            or f.high_risk
            or f.vaccine
        )
    )
    assert params.model.time.burn_steps == 0 and params.model.time.num_steps == MONTHS
    assert {
        b: list(v.acts_allowed) for b, v in params.classes.bond_types.items()
    } == BOND_ACTS
    assert params.hiv.acute.infectivity == 4.3 and params.hiv.acute.duration == 2
    assert params.hiv.dx.risk_reduction.injection == 0 and not params.haart.use_cap
    c = params.calibration
    assert c.injection.act == c.sex.act == c.haart.coverage == 1.0
    for sex in ("HM", "HF"):
        stratum = params.demographics.white.sex_type[sex]
        assert stratum.safe_sex.Sex.prob == stratum.safe_sex.SexInj.prob == 0.0
        assert stratum.injection.unsafe_prob == SHARED_FRACTION
        for group in stratum.drug_type.values():
            assert group.hiv.init == 0 and group.hiv.dx.prob == TEST_BASE
            assert group.haart.enroll.enroll_0.prob == ART_2019[sex]
            assert group.haart.adherence.prob == ART_2019["adherence"]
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
    adjacency = nx.to_scipy_sparse_matrix(largest, format="csr", dtype=float)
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
    """Figure 4: characteristics of the initial infection in the main component."""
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


# ---------------------------------------------------------------- one cohort
@lru_cache(maxsize=None)
def _steps():
    return net.load_steps()


def simulate(job):
    """One cohort: accepted network, TITAN agents and ties, initial case, 60 months."""
    seed, injection_acts, describe = job
    network = net.build_accepted_network(
        np.random.default_rng([seed, NETWORK_STREAM]), _steps()
    )
    people, edges = network.people, network.edges
    model = make_model(seed, injection_acts)
    check_titan_defaults(model.params)
    model.params.hiv.dx.risk_reduction.sex = (
        0.0  # 2019: diagnosis does not change condom use
    )
    pop = model.pop
    assert pop.all_agents.num_members() == 0 and not pop.relationships
    model.params.model.num_pop = len(people)
    (location,) = pop.geography.locations.values()
    (race,) = model.params.classes.races
    agents = []
    for pid, sex, pwid in people:
        agent = pop.create_agent(
            location,
            race,
            model.time,
            sex_type=SEX_TYPE[sex],
            drug_type="Inj" if pwid else "None",
        )
        assert agent.id == pid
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
    eligible = sorted(pid for pid in main if people[pid][2])
    ii = model.run_random.choice(eligible)  # a random PWID in the main component
    if describe:
        ii_row = initial_case_row(graph.subgraph(main).copy(), ii, edges, people[ii][1])

    assert len(HIV.agents) == 0
    alert_month = majority_treated = 0
    with TemporaryDirectory() as directory:
        while model.time < MONTHS:
            diagnosed = sum(a.hiv.dx for a in HIV.agents)
            alert = diagnosed >= ALERT_DIAGNOSES
            model.calibration.test_frequency = TEST_ALERT / TEST_BASE if alert else 1.0
            model.time += 1
            if alert and not alert_month:
                alert_month = model.time
            if model.time == 1:
                agents[ii].hiv.convert(model)
            model.step(directory)
            model.reset_trackers()
            treated = sum(a.haart.active for a in HIV.agents)
            majority_treated += treated > len(HIV.agents) / 2
    assert model.time == MONTHS and len(pop.all_agents.members) == len(people)
    assert titan_edges(pop) == expected
    row.update(
        months=model.time,
        cases_including_initial=len(HIV.agents),
        majority_treated_months=majority_treated,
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
        network_attempts=network.attempts,
        **{f"ties_{TIE_COLUMNS[t]}": typed[t] for t in net.TIE_TYPES},
        **{f"main_ties_{TIE_COLUMNS[t]}": main_typed[t] for t in net.TIE_TYPES},
        **ii_row,
        diagnosed=sum(a.hiv.dx for a in HIV.agents),
        alert_month=alert_month,
        on_art=sum(a.haart.active for a in pop.all_agents),
    )
    return row


# ---------------------------------------------------------------- calibration
def summarize(acts, cases, step):
    cases = np.asarray(cases, dtype=float)
    return dict(
        round=step,
        injection_acts=acts,
        runs=len(cases),
        mean_cases=float(cases.mean()),
        se_mean=float(cases.std(ddof=1) / np.sqrt(len(cases))),
        median_cases=float(np.median(cases)),
        sd_cases=float(cases.std(ddof=1)),
        below_20_share=float((cases < 20).mean()),
        min_cases=int(cases.min()),
        max_cases=int(cases.max()),
    )


def next_grid_value(points):
    """Next num_acts to try given {num_acts: median cases}, or None once calibrated.

    Outside the bracket: halve the smallest value or add half of the largest. Inside: take the
    adjacent pair bracketing 156 with the smallest larger gap and stop when both lie within the
    tolerance; otherwise interpolate linearly (to 156, or to half the tolerance on the loose
    side), keeping inside the middle 80% of the pair.
    """
    xs = sorted(points)
    ms = [points[x] - TARGET for x in xs]
    if min(ms) > 0:
        return round(xs[0] / 2, GRID_DECIMALS)
    if max(ms) < 0:
        return round(xs[-1] * 1.5, GRID_DECIMALS)
    pairs = [i for i in range(len(xs) - 1) if ms[i] * ms[i + 1] <= 0]
    i = min(pairs, key=lambda k: (max(abs(ms[k]), abs(ms[k + 1])), xs[k]))
    (x1, m1), (x2, m2) = (xs[i], ms[i]), (xs[i + 1], ms[i + 1])
    loose1, loose2 = abs(m1) > CALIBRATION_TOLERANCE, abs(m2) > CALIBRATION_TOLERANCE
    if not (loose1 or loose2):
        return None
    aim = 0.0
    if loose1 != loose2:
        aim = np.sign(m1 if loose1 else m2) * CALIBRATION_TOLERANCE / 2
    x = x1 + (x2 - x1) * (aim - m1) / (m2 - m1)
    x = round(
        float(np.clip(x, x1 + 0.1 * (x2 - x1), x2 - 0.1 * (x2 - x1))), GRID_DECIMALS
    )
    return None if x in points or not x1 < x < x2 else x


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
    parser.add_argument("--runs", type=int, default=1000)
    parser.add_argument("--calibration-runs", type=int, default=500)
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    parser.add_argument("--out", type=Path, default=HERE / "output")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    _quiet()
    os.environ["PYTHONHASHSEED"] = "0"  # inherited by the spawned workers
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(
        args.workers, mp_context=context, initializer=_quiet
    ) as pool:

        def cases_at(acts):
            jobs = [
                (CALIBRATION_SEED + i, acts, False)
                for i in range(args.calibration_runs)
            ]
            return [
                r["cases_including_initial"]
                for r in pool.map(simulate, jobs, chunksize=4)
            ]

        calibration, points, pending = [], {}, list(INITIAL_GRID)
        while pending:
            for acts in pending:
                calibration.append(
                    summarize(acts, cases_at(acts), len(calibration) + 1)
                )
                points[acts] = calibration[-1][TARGET_STATISTIC]
                print(f"Calibration {calibration[-1]}", flush=True)
            following = next_grid_value(points)
            pending = (
                [following]
                if following is not None and len(points) < MAX_GRID_VALUES
                else []
            )
        chosen = min(
            calibration,
            key=lambda r: (abs(r[TARGET_STATISTIC] - TARGET), r["injection_acts"]),
        )
        for r in calibration:
            r["chosen"] = int(r is chosen)
        print(f"Calibration selected {chosen}", flush=True)
        jobs = [
            (EVALUATION_SEED + i, chosen["injection_acts"], True)
            for i in range(args.runs)
        ]
        runs = list(pool.map(simulate, jobs, chunksize=4))
    final = summarize(
        chosen["injection_acts"], [r["cases_including_initial"] for r in runs], 0
    )
    print(f"Evaluation {final}", flush=True)
    write_csv(args.out / "calibration.csv", calibration)
    write_csv(args.out / "runs.csv", runs)


if __name__ == "__main__":
    main()
