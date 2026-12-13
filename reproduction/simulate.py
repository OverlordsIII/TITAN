"""Five-year HIV outbreaks on the reconstructed networks, run in TITAN 3.3.2 (this repository).

Runs consecutive network seeds, keeps networks that pass the authors' filter (agents with a tie
379-461, ties 821-1003) until 1000 are kept, as the authors did with their 2000 runs, and simulates
each. One value, the injection act scale, is calibrated to the published Figure S7 histogram on
separate seeds. Writes output/calibration.csv and output/runs.csv.

NETWORK  network.py builds each network; TITAN's own partnering is not used. Every agent is created
  with its sex and PWID status, every tie becomes a TITAN relationship lasting the whole run, and
  each run checks that TITAN's relationships equal the network before and after.

TRANSMISSION, TESTING, TREATMENT  --rules authors (default): the rules of the authors' parameter
  file (TITAN_parameters_final_run.yml in their December 2026 release) as TITAN v1.2.2, the code
  base of that file, applies them (see authors_model/README.md):
  - 61 monthly steps (t = 0-60, burn_steps 1), no deaths, entries or exits; static network.
  - Initial case: TITAN's agent-zero feature, a random agent with at least 8 partners in ties that
    allow injection, converted at t = 0.
  - Injection on injection and sexual-injection ties: max(1, Poisson(n x c)) acts per partnership
    per month, n = 75 if the infected partner is a man and 5 if a woman, c the act scale (0.21 in
    the file; calibrated here); each act shared with probability 0.17 (infected man) or 0.321
    (infected woman). Per-act risk 0.006, x1 / 1 / 0.8 / 0.4 / 0.2 / 0.03 at ART levels 0-5.
  - Sex on sexual and sexual-injection ties: Poisson(Poisson(13)) acts, condoms in 10% (infected
    man) or 20% (infected woman) of them; once diagnosed the condom share becomes p(1 - 0.3(1 - p))
    (v1.2.2's formula). Per-act risk by the uninfected partner's role: receptive 0.0138 (men) or
    0.0011 (women), insertive 0.0004 (men) or 0.0011 (women), 0.00745 if both partners are
    versatile; a versatile partner takes the role opposite the other's. Roles: men versatile or
    insertive, women versatile or receptive, 50/50. x0.94 / 0.8 / 0.4 / 0.2 / 0 at ART levels
    1-5; x0.3 once the infected partner is diagnosed.
  - Acute infectivity x4.3 in the month of infection and the next (v1.2.2: hiv_time 1-2; TITAN
    3.3.2's hiv.acute.duration is set to 1 for the same months).
  - Testing 2.02% (men) or 2.0% (women) a month. Partner tracing for diagnoses at t = 2-59 from
    the 11th diagnosis in the population on: each partner not yet diagnosed is traced with
    probability 0.08 and, once infected, diagnosed with probability 0.947 in the next month
    (v1.2.2 keeps the trace of an uninfected partner until it is infected).
  - ART: started at diagnosis while fewer than 70% of the diagnosed of the same sex are on ART;
    level 5 (adherent) with probability 0.4, else 1-4 at random; never stopped.

  --rules inferred: the rules this reproduction inferred from the published results before the
  authors' files were released (60 steps from month 1; per-person exponential injection-act
  multiplier; 34% shared; 2019 per-act risks; 13 condomless sex acts; testing 3.4%, 7.3% from the
  10th diagnosis; ART capped at 41% / 47% of the diagnosed, 40.5% adherent). Results in
  output/inferred/.

TITAN's own code is not edited: the interactions' act counts, HIV's transmission probability,
diagnosis and HAART's start are replaced at run time (install); TITAN.make_agent_zero is wrapped to
record the initial case. check_titan_defaults confirms every other setting relied on.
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
from titan.interactions.sex import Sex  # noqa: E402
from titan.model import TITAN  # noqa: E402
from titan.parse_params import create_params  # noqa: E402

assert Path(titan.__file__).resolve().is_relative_to(REPO), titan.__file__

MONTHS = 60  # TITAN's num_steps; the authors' rules add a burn step, t = 0
RULE_SETS = ("authors", "inferred")
RULES = os.environ.get("REPRODUCTION_RULES", "authors")  # set by main() for the workers
ACUTE_FACTOR = 4.3
ZERO_MIN_PARTNERS = 8
SEX_ACTS = 13.0

# the authors' parameter file (key in TITAN_parameters_final_run.yml)
AUTHORS_ACT_SCALE = 0.21  # calibration.injection.act
AUTHORS_INJECTION_ACTS = {
    "HM": 75.0,
    "HF": 5.0,
}  # demographics.white.<sex>.injection.num_acts
AUTHORS_SHARED = {
    "HM": 0.17,
    "HF": 0.321,
}  # demographics.white.<sex>.injection.unsafe_prob
AUTHORS_INJECTION_RISK = 0.006  # partnership.injection.transmission.base
AUTHORS_INJECTION_ART = {1: 1.0, 2: 0.8, 3: 0.4, 4: 0.2, 5: 0.03}  # .haart_scaling
AUTHORS_CONDOMS = {"HM": 0.1, "HF": 0.2}  # demographics.white.<sex>.safe_sex
AUTHORS_DX_SEX = 0.7  # hiv.dx.risk_reduction.sex (injection: 0)
AUTHORS_ACQUISITION = {  # partnership.sex.acquisition
    "HM": {"versatile": 0.00745, "insertive": 0.0004, "receptive": 0.0138},
    "HF": {"versatile": 0.00745, "insertive": 0.0011, "receptive": 0.0011},
}
AUTHORS_SEX_ART = {
    1: 0.94,
    2: 0.8,
    3: 0.4,
    4: 0.2,
    5: 0.0,
}  # partnership.sex.haart_scaling
AUTHORS_ROLES = {  # demographics.white.<sex>.sex_role.init, equal weights
    "HM": ("versatile", "insertive"),
    "HF": ("versatile", "receptive"),
}
AUTHORS_TESTING = {"HM": 0.0202, "HF": 0.02}  # demographics.white.<sex>.hiv.dx.prob
AUTHORS_ART_CAP, AUTHORS_ART_ADHERENT = (
    0.7,
    0.4,
)  # .haart.prob (with haart_cap), .adherence
AUTHORS_TRACING = dict(  # partner_tracing
    prob=0.08, dx=0.947, start_time=2, stop_time=60, trace_duration=1, diagnoses=11
)

# the rules inferred from the published results (--rules inferred)
TEST_BASE, TEST_ALERT, ALERT_DIAGNOSES = 0.034, 0.073, 10
SHARED_FRACTION = 0.34
ART_CAP = {"HM": 0.41, "HF": 0.47}
ART_ADHERENT = 0.405
ACT_MEDIAN_SCALE = 1 / np.log(2)  # exponential multiplier with median 1
TRANSMISSION_2019 = {
    "injection": {0: 0.007, 1: 0.007, 2: 0.0056, 3: 0.0028, 4: 0.0014, 5: 0.0002},
    "sex": {0: 0.001, 1: 0.001, 2: 0.0008, 3: 0.0004, 4: 0.0002, 5: 0.0001},
}
DX_REDUCTION_2019 = 0.53  # 2019 params.py cal_RR_Dx

N_KEEP = 1000
PEOPLE_RANGE, TIES_RANGE = net.PEOPLE_RANGE, net.TIES_RANGE
GRIDS = (
    {  # calibrated value: initial grid, refinement step and half-width, vertex window
        "authors": dict(
            grid=(0.13, 0.15, 0.17, 0.19, 0.21, 0.23, 0.25, 0.27, 0.29),
            step=0.005,
            refine=0.02,
            near=0.0125,
        ),
        "inferred": dict(
            grid=(2.5, 3.0, 3.5, 4.0, 4.5, 5.0), step=0.05, refine=0.4, near=0.25
        ),
    }
)
GRID_DECIMALS = {"authors": 3, "inferred": 2}
CALIBRATION_SEED, EVALUATION_SEED = (
    10_000_000,
    1,
)  # network/run seeds start here (TITAN: 0 = random)
NETWORK_STREAM = 440
RELATIONSHIP_DURATION = MONTHS + 2
SEX_TYPE = {"M": "HM", "F": "HF"}
BOND_ACTS = {"Sex": ["sex"], "Inj": ["injection"], "SexInj": ["sex", "injection"]}
TIE_COLUMNS = {"Sex": "sex", "Inj": "inj", "SexInj": "sexinj"}
S7 = np.loadtxt(HERE / "data" / "figure_s7.csv", delimiter=",", skiprows=1)
S7_EDGES = np.r_[S7[:, 0], S7[-1, 1]]
S7_COUNTS = S7[:, 2]


# ---------------------------------------------------------------- the authors' rules
def _source(rel):
    """The infected partner, or None unless exactly one partner is infected."""
    a1, a2 = rel.agent1, rel.agent2
    if a1.hiv.active == a2.hiv.active:
        return None
    return a1 if a1.hiv.active else a2


def _authors_injection_acts(cls, model, rel):
    """Shared injection acts: max(1, Poisson(n x c)) acts, each shared by the infected sex's share."""
    source = _source(rel)
    if source is None:
        return 0
    mean = AUTHORS_INJECTION_ACTS[source.sex_type] * model.calibration.injection.act
    acts = max(1, poisson(model.np_random, mean))
    shared = acts
    for _ in range(acts):
        if model.run_random.random() > AUTHORS_SHARED[source.sex_type]:
            shared -= 1
    return shared


def _authors_sex_acts(cls, model, rel):
    """Condomless sex acts: Poisson(Poisson(13)), each protected by the infected sex's share."""
    source = _source(rel)
    if source is None:
        return 0
    acts = poisson(model.np_random, poisson(model.np_random, SEX_ACTS))
    p_safe = AUTHORS_CONDOMS[source.sex_type]
    if rel.agent1.hiv.dx or rel.agent2.hiv.dx:  # v1.2.2's diagnosis adjustment
        p_safe *= 1 - (1 - p_safe) * (1 - AUTHORS_DX_SEX)
    unsafe = acts
    for _ in range(acts):
        if model.run_random.random() < p_safe:
            unsafe -= 1
    return unsafe


def _authors_transmission(self, model, interaction, partner, num_acts):
    """Probability that this (infected) agent infects partner over num_acts acts."""
    agent, haart = self.agent, self.agent.haart
    level = haart.level if haart.active else 0
    if interaction == "injection":
        p = AUTHORS_INJECTION_RISK * (AUTHORS_INJECTION_ART[level] if level else 1.0)
    elif interaction == "sex":
        role = partner.sex_role
        if role == "versatile":  # takes the role opposite the infected partner's
            role = {"insertive": "receptive", "receptive": "insertive"}.get(
                agent.sex_role, "versatile"
            )
        p = AUTHORS_ACQUISITION[partner.sex_type][role]
        if level:
            p *= AUTHORS_SEX_ART[level]
        if self.dx:
            p *= 1 - AUTHORS_DX_SEX
    else:
        return 0.0
    if self.get_acute_status(model.time):  # hiv.acute.duration = 1
        p *= ACUTE_FACTOR
    return utils.total_probability(p, num_acts)


def _authors_hiv_update(self, model):
    """Testing, and the traced partners' diagnosis (v1.2.2 diagnose_hiv)."""
    if not self.active or model.time < model.params.hiv.start_time:
        return
    agent = self.agent
    if not self.dx:
        test = AUTHORS_TESTING[agent.sex_type] * model.calibration.test_frequency
        if model.run_random.random() < test:
            self.diagnose(model)
        elif (
            agent.traced
            and model.run_random.random() < AUTHORS_TRACING["dx"]
            and model.time > agent.trace_time
        ):
            self.diagnose(model)
    if model.time >= agent.trace_time + AUTHORS_TRACING["trace_duration"]:
        agent.traced = False


_titan_diagnose = HIV.diagnose


def _authors_diagnose(self, model):
    """Diagnosis, then partner tracing from the 11th diagnosis in the population on."""
    _titan_diagnose(self, model)
    t = AUTHORS_TRACING
    diagnosed = sum(sum(counts.values()) for counts in HIV.dx_counts.values())
    if t["start_time"] <= model.time < t["stop_time"] and diagnosed >= t["diagnoses"]:
        for partner in self.agent.get_partners():
            if not partner.hiv.dx and model.run_random.random() < t["prob"]:
                partner.traced = True
                partner.trace_time = model.time


def _authors_haart_update(self, model):
    """ART start under the 70% cap; level 5 if adherent, else 1-4; never stopped."""
    agent = self.agent
    if self.active or not agent.hiv.dx:
        return
    race, sex = agent.race, agent.sex_type
    if HAART.counts[race][sex] < AUTHORS_ART_CAP * HIV.dx_counts[race][sex]:
        self.active = self.ever = True
        self.adherent = model.run_random.random() < AUTHORS_ART_ADHERENT
        self.level = 5 if self.adherent else model.run_random.randint(1, 4)
        self.add_agent(agent)


# ---------------------------------------------------------------- the inferred rules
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


_TITAN_METHODS = {
    (HIV, "get_transmission_probability"): HIV.get_transmission_probability,
    (HIV, "update_agent"): HIV.update_agent,
    (HIV, "diagnose"): HIV.diagnose,
    (HAART, "initiate"): HAART.initiate,
    (HAART, "update_agent"): HAART.update_agent,
    (Injection, "get_num_acts"): Injection.__dict__["get_num_acts"],
    (Sex, "get_num_acts"): Sex.__dict__["get_num_acts"],
}
OVERRIDES = {
    "authors": {
        (HIV, "get_transmission_probability"): _authors_transmission,
        (HIV, "update_agent"): _authors_hiv_update,
        (HIV, "diagnose"): _authors_diagnose,
        (HAART, "update_agent"): _authors_haart_update,
        (Injection, "get_num_acts"): classmethod(_authors_injection_acts),
        (Sex, "get_num_acts"): classmethod(_authors_sex_acts),
    },
    "inferred": {
        (HIV, "get_transmission_probability"): _transmission_2019,
        (HAART, "initiate"): _initiate_2019,
        (Injection, "get_num_acts"): classmethod(_injection_acts),
    },
}


def install(rules):
    """Replace TITAN's methods with those of one rule set (the others are TITAN's own)."""
    global RULES
    assert rules in RULE_SETS, rules
    RULES = rules
    for (cls, name), method in _TITAN_METHODS.items():
        setattr(cls, name, OVERRIDES[rules].get((cls, name), method))


install(RULES)

_titan_make_agent_zero = TITAN.make_agent_zero


def _make_agent_zero(self):
    before = set(HIV.agents)
    _titan_make_agent_zero(self)
    (self.agent_zero,) = set(HIV.agents) - before


TITAN.make_agent_zero = _make_agent_zero


# ---------------------------------------------------------------- parameters
@lru_cache(maxsize=None)
def base_params(value, rules):
    """The Scott County setting with the rule set's values; value is the calibrated one."""
    authors = rules == "authors"
    strata = {}
    for sex, share in [("HM", 0.577), ("HF", 0.423)]:
        if authors:  # documentation: the overrides read the AUTHORS_* constants
            injection = {
                "num_acts": AUTHORS_INJECTION_ACTS[sex],
                "unsafe_prob": AUTHORS_SHARED[sex],
            }
            test, cap, adherent = (
                AUTHORS_TESTING[sex],
                AUTHORS_ART_CAP,
                AUTHORS_ART_ADHERENT,
            )
            condoms = AUTHORS_CONDOMS[sex]
        else:
            injection = {"num_acts": value, "unsafe_prob": SHARED_FRACTION}
            test, cap, adherent = TEST_BASE, ART_CAP[sex], ART_ADHERENT
            condoms = 0.0
        strata[sex] = {
            "ppl": share,
            "injection": injection,
            "drug_type": {
                group: {
                    "ppl": fraction,
                    "hiv": {"init": 0.0, "dx": {"prob": test}},
                    "haart": {"cap": cap, "adherence": {"prob": adherent}},
                }
                for group, fraction in [("Inj", 0.847), ("None", 0.153)]
            },
            "safe_sex": {bond: {"prob": condoms} for bond in ("Sex", "Inj", "SexInj")},
        }
    sex_frequency = {
        "type": "distribution",
        "distribution": {
            "dist_type": "poisson",
            "vars": {1: {"value": SEX_ACTS, "value_type": "float"}},
        },
    }
    overlay = {
        "model": {
            "time": {
                "num_steps": MONTHS,
                "burn_steps": 1 if authors else 0,
                "steps_per_year": 12,
            }
        },
        "features": {
            "agent_zero": True,
            "static_network": False,
            "exit_enter": False,
            "timeline_scaling": False,
            "syringe_services": False,
            "partner_tracing": False,  # the authors' tracing is in _authors_diagnose
            # Richard: Here, I changed "static_network": True to False since
            #this allows for the addition of new ties.
        },
        "agent_zero": {
            "num_partners": ZERO_MIN_PARTNERS,
            "interaction_type": "injection",
            "start_time": 0 if authors else 1,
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
    if authors:
        overlay["calibration"] = {"injection": {"act": value}}
        overlay["hiv"]["dx"] = {"risk_reduction": {"sex": AUTHORS_DX_SEX}}
    with TemporaryDirectory() as directory:
        filename = Path(directory) / "cohort.yml"
        filename.write_text(yaml.safe_dump(overlay))
        with redirect_stdout(io.StringIO()):
            return create_params(
                "scott", str(filename), directory, error_on_unused=True
            )


def make_model(seed, value):
    """An empty TITAN model (no agents, so TITAN forms no ties) with seeded generators."""
    params = deepcopy(base_params(value, RULES))
    params.model.num_pop = 0
    params.model.seed.ppl = seed
    params.model.seed.run = seed + 1_000_000_000
    Agent.next_agent_id = 0
    Relationship.next_rel_id = 0
    random.seed(seed)
    np.random.seed(seed % 2**32)
    return TITAN(params)


def check_titan_defaults(params):
    """Fail if a TITAN setting relied on above is not the one in use."""
    authors = RULES == "authors"
    for (cls, name), method in OVERRIDES[RULES].items():
        assert cls.__dict__[name] is method, (cls, name)
    f = params.features
    assert f.haart and f.agent_zero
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
    assert params.model.time.num_steps == MONTHS
    assert params.model.time.burn_steps == (1 if authors else 0)
    assert params.hiv.start_time <= 0
    assert {
        b: list(v.acts_allowed) for b, v in params.classes.bond_types.items()
    } == BOND_ACTS
    assert (
        params.hiv.acute.infectivity == ACUTE_FACTOR and params.hiv.acute.duration == 1
    )
    z = params.agent_zero
    assert (
        z.num_partners,
        z.interaction_type,
        z.start_time,
        z.fallback,
        z.exposure,
    ) == (ZERO_MIN_PARTNERS, "injection", 0 if authors else 1, False, "hiv")
    c = params.calibration
    assert c.sex.act == c.haart.coverage == c.test_frequency == 1.0
    if authors:
        assert params.hiv.dx.risk_reduction.sex == AUTHORS_DX_SEX
        return
    assert params.hiv.dx.risk_reduction.injection == 0 and params.haart.use_cap
    assert c.injection.act == 1.0
    for sex in ("HM", "HF"):
        stratum = params.demographics.white.sex_type[sex]
        assert stratum.safe_sex.Sex.prob == stratum.safe_sex.SexInj.prob == 0.0
        assert stratum.injection.unsafe_prob == SHARED_FRACTION
        for group in stratum.drug_type.values():
            assert group.hiv.init == 0 and group.hiv.dx.prob == TEST_BASE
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


def measure_population_network(pop) -> dict:
    """Compute Table 2 metrics at t = 60 (Last Timestep)"""
    G = nx.Graph()
    for agent in pop.all_agents:
        G.add_node(agent.id)
    for rel in pop.relationships:
        G.add_edge(rel.agent1.id, rel.agent2.id)

    components = [c for c in nx.connected_components(G) if len(c) > 1]
    base = {
        "people": sum(map(len, components)),
        "ties": G.number_of_edges(),
    }
    if components and len(max(components, key=len)) > 2:
        base.update(network_metrics(G, components))
    else:
        base.update(
            components=0, main_size=0, density=0.0, betweenness=0.0,
            distance=0.0, diameter=0, centralization=0.0, two_core=0.0, transitivity=0.0,
        )
    return {f"{k}_t60": v for k, v in base.items()}     
## Richard: This method builds a graph object from TITAN's state. It then calculates all network metrics. This method is called at t=60 so we can compare the starting network metrics to the ending ones.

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


def network_for(seed, closure=0.0, order=None):
    """The run's network and whether the authors' filter keeps it.

    closure and order are the transitivity extension's options (network.build_network); the
    defaults give the reproduction's networks.
    """
    return net.build(
        np.random.default_rng([seed, NETWORK_STREAM]), _steps(), closure, order
    )


def draw_duration(rand_gen, dur_param):
    bins = list(dur_param.bins.values())
    chosen = rand_gen.choices(bins, weights=[b.prob for b in bins], k=1)[0]
    return int(rand_gen.randint(int(chosen.min), int(chosen.max)))
#Richard: This function just allows us to select relationship durations according to the bins. This is how the relationship durations
#are done for new ties, but in order to have initial ties follow the same rule, I needed to add this function used in simulate(job).

def simulate(job):
    """One run on an accepted network: TITAN agents and ties, agent zero, 60 or 61 steps.

    job: (seed, the calibrated value, describe[, closure, order]); the value is the injection act
    scale under the authors' rules and the median injection acts under the inferred rules.
    """
    seed, injection_acts, describe = job[:3]
    authors = RULES == "authors"
    # jobs from ../transitivity add (closure, order) and also record infections by month
    closure, order = job[3:5] if len(job) > 3 else (0.0, None)
    network = network_for(seed, closure, order)
    assert network.accepted
    people, edges = network.people, network.edges
    model = make_model(seed, injection_acts)
    check_titan_defaults(model.params)
    if not authors:
        model.params.hiv.dx.risk_reduction.sex = (
            0.0  # 2019: diagnosis does not change condom use
        )
    pop = model.pop
    assert pop.all_agents.num_members() == 0 and not pop.relationships
    model.params.model.num_pop = len(people)
    (location,) = pop.geography.locations.values()
    (race,) = model.params.classes.races
    if authors:  # no per-person multiplier; sex roles 50/50 within each sex
        multipliers = np.ones(len(people))
        roles = np.random.default_rng([seed, 8]).integers(2, size=len(people))
    else:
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
        if authors:
            agent.sex_role = AUTHORS_ROLES[agent.sex_type][roles[pid]]
            agent.traced, agent.trace_time = False, 0
        #for bond in agent.partners:  # switch TITAN's own partner targets off
            #agent.mean_num_partners[bond] = agent.target_partners[bond] = 0
            #pop.partnerable_agents[bond].discard(agent)
        #Richard: I commented the above for loop out because it switches TITAN's partner seeking behavior off. Since we want to
        #Add new ties as we run the model, getting rid of this a good idea.
        pop.add_agent(agent)
        agents.append(agent)
    for a, b, tie in edges:
        duration = draw_duration(model.run_random, model.params.partnership.duration[tie][race])
        pop.add_relationship(Relationship(agents[a], agents[b], duration, bond_type=tie))
        #Richard: This sets up the initial ties in the network. Where the duration is, it used to just be a static 61, making 
        #all ties last for the whole duration. This allows for ties to dissolve over time. The durations of these ties is
        #chosen according to bins and probabilities in partnership.yml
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
    alert_month = treated_half = treated_major = diagnosed_major = 0
    curve = []
    first = model.time + 1  # t = 0 (authors' rules) or month 1 (inferred rules)
    with TemporaryDirectory() as directory:
        while model.time < MONTHS:
            diagnosed = sum(a.hiv.dx for a in HIV.agents)
            alert = (
                diagnosed >= ALERT_DIAGNOSES
            )  # authors' rules: tracing from the 11th
            if not authors:
                model.calibration.test_frequency = (
                    TEST_ALERT / TEST_BASE if alert else 1.0
                )
            model.time += 1
            if alert and not alert_month:
                alert_month = model.time
            model.step(directory)
            model.reset_trackers()
            infected = len(HIV.agents)
            curve.append(infected)
            treated = sum(a.haart.active for a in HIV.agents)
            treated_half += (
                treated >= infected / 2
            )  # the authors' definition (script 6)
            treated_major += treated > infected / 2
            diagnosed_major += sum(a.hiv.dx for a in HIV.agents) > infected / 2
    ii = model.agent_zero.id
    assert ii in main and people[ii][2]
    assert model.time == MONTHS and len(pop.all_agents.members) == len(people)
    #assert titan_edges(pop) == expected
    #Richard: Commented this out, since this will cause it not to run if the number of edges isn't what it expects, and since
    #the number of edges is variable, this would cause issues.
    row.update(
        months=len(curve),
        cases_including_initial=len(HIV.agents),
        ii_id=ii,
        half_treated_months=treated_half,
        majority_treated_months=treated_major,
        majority_diagnosed_months=diagnosed_major,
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
        **measure_population_network(pop), # Richard: This records the t=60 Table 2 network metrics. When ran, these metrics will appear in the runs.csv output.
    )
    if len(job) > 3:
        row.update(
            closure=closure,
            order="-".join(order or net.ORDER),
            **{f"m{month:02d}": cases for month, cases in enumerate(curve, first)},
        )
    return row


def accepted_seeds(start, count, closure=0.0, order=None):
    """The first `count` seeds from `start` whose networks pass the filter, and the pass rate."""
    seeds, tried = [], 0
    with ProcessPoolExecutor(
        min(16, os.cpu_count() or 1), mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        while len(seeds) < count:
            block = list(
                range(start + tried, start + tried + 2 * (count - len(seeds)) + 16)
            )
            jobs = [(s, closure, order) for s in block]
            for s, ok in zip(block, pool.map(_passes, jobs, chunksize=16)):
                tried += 1
                if ok:
                    seeds.append(s)
                    if len(seeds) == count:
                        break
    return seeds, count / tried


def _passes(job):
    seed, closure, order = job
    return network_for(seed, closure, order).accepted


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
        "--closure",
        type=float,
        default=0.0,
        help="triadic closure probability (transitivity extension)",
    )
    parser.add_argument(
        "--order", help="tie types in formation order, e.g. Sex,SexInj,Inj"
    )
    parser.add_argument(
        "--rules",
        choices=RULE_SETS,
        default="authors",
        help="the authors' parameter file, or the rules inferred before its release",
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    _quiet()
    install(args.rules)
    os.environ["REPRODUCTION_RULES"] = args.rules  # inherited by the spawned workers
    os.environ["PYTHONHASHSEED"] = "0"
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    order = tuple(args.order.split(",")) if args.order else None
    extra = () if args.closure == 0 and order is None else (args.closure, order)
    calibration_seeds, calibration_rate = accepted_seeds(
        CALIBRATION_SEED, args.calibration_runs, args.closure, order
    )
    seeds, pass_rate = accepted_seeds(EVALUATION_SEED, args.runs, args.closure, order)
    print(f"Filter pass rate {pass_rate:.3f} (authors 1112/2000 = 0.556)", flush=True)
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(
        args.workers, mp_context=context, initializer=_quiet
    ) as pool:

        def cases_at(acts):
            jobs = [(s, acts, False, *extra) for s in calibration_seeds]
            return [
                r["cases_including_initial"]
                for r in pool.map(simulate, jobs, chunksize=4)
            ]

        calibration = []
        if args.acts is None:
            points = {}
            grid, decimals = GRIDS[args.rules], GRID_DECIMALS[args.rules]
            for acts in grid["grid"]:
                calibration.append(
                    summarize(acts, cases_at(acts), len(calibration) + 1)
                )
                points[acts] = calibration[-1]["s7_chi2"]
                print(f"Calibration {calibration[-1]}", flush=True)
            # refine around the best grid value in grid["step"] increments
            best = min(points, key=points.get)
            half, step = grid["refine"], grid["step"]
            for acts in np.round(
                np.arange(best - half, best + half + 1e-9, step), decimals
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
            # the grid values within grid["near"] of the lowest one, and run the calibration seeds
            # there too
            best = min(points, key=points.get)
            near = sorted(x for x in points if abs(x - best) <= grid["near"] + 1e-9)
            a, b, _ = np.polyfit(near, [points[x] for x in near], 2)
            vertex = round(
                float(np.clip(-b / (2 * a), near[0], near[-1])) if a > 0 else best,
                decimals,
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
        jobs = [(s, acts, True, *extra) for s in seeds]
        runs = list(pool.map(simulate, jobs, chunksize=4))
    final = summarize(acts, [r["cases_including_initial"] for r in runs], 0)
    print(f"Evaluation {final}", flush=True)
    if calibration:
        write_csv(args.out / "calibration.csv", calibration)
    write_csv(args.out / "runs.csv", runs)


if __name__ == "__main__":
    main()
