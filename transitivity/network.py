"""Scott County contact-tracing networks (Singleton et al. 2021) formed inside TITAN.

Rules stated in the supplement ("Initialization", "Network Formation", "Partnering Algorithm"):

* 440 agents, 57.7% male, 84.7% PWID, nobody with HIV.
* Each PWID draws an injection, a sexual and a sexual-injection partner target from the step
  functions of Figures S1-S3 (data/degree_steps.csv): a bin with its probability, then an integer
  uniformly within the bin. Every non-PWID has one sexual partner target.
* One tie type at a time, agents seek partners in order of their targets, highest first, each
  until its target is met or nobody is eligible. Eligible partners are below their own target for
  that tie type and not yet partnered with the agent; sexual and sexual-injection ties are
  male-female, injection and sexual-injection ties are between PWID.
* A network is kept if 378-462 agents have a tie (420 +/- 10%) and it has 821-1,004 ties
  (913 +/- 10%; the paper's 1,000 networks had 821-1,003).

Not stated, chosen here ("python experiment.py sensitivity" runs the alternatives):
* Every sexual-only tie joins a PWID and a non-PWID (MIXED_SEXUAL_TIES). Non-PWID are in the
  contact-tracing network only as the one sexual partner of a PWID, and pairs of PWID are tied
  sexually through sexual-injection ties. Without this rule, some sexual ties join two non-PWID
  (isolated pairs) and PWID take each other's sexual targets, leaving 10.4 components and a main
  component of 387 people against the paper's 4.1 and 414. (The reproduction on branch
  junyeji/reproduction recovers the same rule from the authors' simulated degree curves.)
* Tie types are formed sexual first, then sexual-injection, then injection (ORDER). Without closure
  the order does not change the network measures; with closure, forming the injection ties (83% of
  all ties) last lets them close triangles through the other ties.
* Agents with equal targets seek partners in random order.

Every partner is picked by TITAN's partnering.select_partner, so TITAN's triadic closure applies:
with probability partnership.network.triadic_closure.prob, an agent who already has partners picks
among the eligible partners of its partners, if there are any. Targets, eligibility and the order
are the same with and without closure; only who is picked changes.
"""
import csv
import io
import sys
from contextlib import redirect_stdout
from copy import deepcopy
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO))  # this repository's titan package
from titan import partnering  # noqa: E402
from titan.agent import Agent, Relationship  # noqa: E402
from titan.exposures import HIV  # noqa: E402
from titan.model import TITAN  # noqa: E402
from titan.parse_params import create_params  # noqa: E402

POPULATION = 440
P_MALE, P_PWID = 0.577, 0.847
TIE_TYPES = ("Sex", "SexInj", "Inj")
ORDER = TIE_TYPES  # formation order
MIXED_SEXUAL_TIES = True  # sexual-only ties join a PWID and a non-PWID
NON_PWID_TARGETS = {"Inj": 0, "SexInj": 0, "Sex": 1}
PEOPLE_RANGE = (378, 462)
TIES_RANGE = (821, 1004)
MONTHS = 60
TIE_DURATION = MONTHS + 1  # ties outlast the run (the network is static anyway)
NETWORK_STREAM = (
    440  # numpy stream for people and targets, separate from TITAN's generators
)
RUN_SEED_OFFSET = 1_000_000_000
STEPS_PATH = HERE / "data" / "degree_steps.csv"
PARAMS_PATH = HERE / "params" / "scott_reduced.yml"
SEX_TYPE = {True: "HM", False: "HF"}


def load_steps(path=STEPS_PATH):
    """Step functions: tie type -> (low, high, probability) arrays, probabilities normalized."""
    rows = {}
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream):
            rows.setdefault(row["tie_type"], []).append(
                (int(row["low"]), int(row["high"]), float(row["probability"]))
            )
    steps = {}
    for tie, bins in rows.items():
        low, high, p = (np.array(column) for column in zip(*sorted(bins)))
        steps[tie] = (low, high, p / p.sum())
    assert set(steps) == set(TIE_TYPES)
    return steps


@lru_cache(maxsize=None)
def base_params():
    """The Scott County setting with params/scott_reduced.yml on top."""
    with TemporaryDirectory() as directory, redirect_stdout(io.StringIO()):
        return create_params("scott", str(PARAMS_PATH), directory, error_on_unused=True)


class Model(TITAN):
    """TITAN, recording which agent the agent-zero feature infects."""

    agent_zero = None

    def make_agent_zero(self):
        before = set(HIV.agents)
        super().make_agent_zero()
        (self.agent_zero,) = set(HIV.agents) - before


def make_model(seed, closure_prob, injection_acts=None):
    """A TITAN model with no agents yet, seeded by `seed`."""
    params = deepcopy(base_params())
    params.model.num_pop = 0  # TITAN creates no agents (and so no ties) itself
    params.model.seed.ppl = seed
    params.model.seed.run = seed + RUN_SEED_OFFSET
    params.partnership.network.triadic_closure.prob = closure_prob
    if injection_acts is not None:
        for stratum in params.demographics.white.sex_type.values():
            stratum.injection.num_acts = injection_acts
    Agent.next_agent_id = 0
    Relationship.next_rel_id = 0
    model = Model(params)
    model.params.model.num_pop = POPULATION
    return model


def draw_people(rng, steps):
    """Sex, PWID status and partner targets (tie type -> array) of the 440 agents."""
    male = rng.random(POPULATION) < P_MALE
    pwid = rng.random(POPULATION) < P_PWID
    targets = {tie: np.full(POPULATION, NON_PWID_TARGETS[tie]) for tie in TIE_TYPES}
    for tie in TIE_TYPES:
        low, high, p = steps[tie]
        chosen = rng.choice(len(p), size=pwid.sum(), p=p)  # a bin by its probability
        targets[tie][pwid] = rng.integers(
            low[chosen], high[chosen] + 1
        )  # uniform in the bin
    return male, pwid, targets


def form_ties(
    model,
    agents,
    targets,
    rng,
    order=ORDER,
    mixed_sexual_ties=MIXED_SEXUAL_TIES,
    highest_first=True,
):
    """The supplement's partnering order; each pick by TITAN's select_partner.

    highest_first=False (lowest target first) is not the paper's rule; it is only used to show
    how much the seeking order shapes the clustering.
    """
    pop, params = model.pop, model.params
    pwid = set(pop.pwid_agents.members)
    for tie in order:
        target = targets[tie]
        partnerable = {a for a, t in zip(agents, target) if t > 0}
        pop.partnerable_agents[tie] = partnerable
        seekers = rng.permutation(np.flatnonzero(target > 0))  # random among equals
        rank = -target[seekers] if highest_first else target[seekers]
        for i in seekers[np.argsort(rank, kind="stable")]:
            agent = agents[i]
            while len(agent.partners[tie]) < agent.target_partners[tie]:
                candidates = partnerable
                if tie == "Sex" and mixed_sexual_ties:
                    candidates = (
                        partnerable - pwid if agent in pwid else partnerable & pwid
                    )
                partner = partnering.select_partner(
                    agent,
                    candidates,
                    pop.sex_partners,
                    pop.pwid_agents,
                    params,
                    pop.pop_random,
                    tie,
                )
                if partner is None:
                    break
                pop.add_relationship(
                    Relationship(agent, partner, TIE_DURATION, bond_type=tie)
                )
                for member in (agent, partner):
                    if len(member.partners[tie]) >= member.target_partners[tie]:
                        partnerable.discard(member)


class Network(NamedTuple):
    model: Model  # TITAN model holding the agents and ties, ready to run
    agents: list  # agents in id order (ids 0-439)
    edges: list  # [(id, id, tie type)]
    people: int  # agents with at least one tie
    ties: int
    accepted: bool


def build(
    seed,
    closure_prob,
    injection_acts=None,
    steps=None,
    order=ORDER,
    mixed_sexual_ties=MIXED_SEXUAL_TIES,
    highest_first=True,
):
    """One network (and its TITAN model) for a seed and triadic closure probability."""
    steps = load_steps() if steps is None else steps
    model = make_model(seed, closure_prob, injection_acts)
    pop = model.pop
    (location,) = pop.geography.locations.values()
    (race,) = model.params.classes.races
    male, pwid, targets = draw_people(
        np.random.default_rng([seed, NETWORK_STREAM]), steps
    )
    agents = []
    for i in range(POPULATION):
        agent = pop.create_agent(
            location,
            race,
            model.time,
            sex_type=SEX_TYPE[bool(male[i])],
            drug_type="Inj" if pwid[i] else "None",
        )
        assert agent.id == i
        for tie in model.params.classes.bond_types:  # replace the setting's own targets
            agent.mean_num_partners[tie] = agent.target_partners[tie] = int(
                targets[tie][i]
            )
            pop.partnerable_agents[tie].discard(agent)
        pop.add_agent(agent)
        agents.append(agent)
    form_ties(
        model,
        agents,
        targets,
        np.random.default_rng([seed, NETWORK_STREAM, 1]),
        order,
        mixed_sexual_ties,
        highest_first,
    )
    pop.update_agent_components()
    edges = sorted(
        (min(r.agent1.id, r.agent2.id), max(r.agent1.id, r.agent2.id), r.bond_type)
        for r in pop.relationships
    )
    people = sum(1 for a in agents if a.has_partners())
    ties = len(edges)
    accepted = (
        PEOPLE_RANGE[0] <= people <= PEOPLE_RANGE[1]
        and TIES_RANGE[0] <= ties <= TIES_RANGE[1]
    )
    return Network(model, agents, edges, people, ties, accepted)
