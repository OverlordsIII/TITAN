"""Network formation for the Singleton et al. (2021) reproduction, independent of TITAN.

Stated in the supplement ("Initialization", "Network Formation", "Partnering Algorithm"):
R1  440 agents; 57.7% male; 84.7% PWID; no HIV at the start.
R2  Each PWID draws an injection, a sexual and a sexual-injection partner target: a bin by its
    probability, then an integer uniformly within the bin. Every non-PWID has one sexual target.
R3  Per tie type, agents seek partners in order of their target, highest first. Each picks a partner
    uniformly among eligible agents still below their own target (sexual and sexual-injection ties
    male-female only; injection and sexual-injection ties PWID only), until its target is met or
    no one is eligible. Then the next tie type. At most one tie per pair.
R4  Networks are kept if the agents with a tie number within 10% of 420 and the ties within 10% of
    913. Results section: 1000 networks with 821-1003 ties.

Inferred from the authors' own simulated networks. The vector Figures S4-S6 contain the realized
injection, sexual and sexual-injection degree counts of the main component for 2000 unfiltered
runs (data/figure_s4_s6_curves.csv). Filtering those 2000 runs to 821-1003 ties and keeping the
first 1000 reproduces the published ties (950, SD 38.5, range 821-1003) and main-component size
(413.7, SD 8.2, range 380-431) exactly, so the curves describe the published network set. They
also show that the targets actually used differ from Figures S2-S3, and fix these rules:
- Injection and sexual bins are the observed counts over 360 PWID (the blue curves of S4-S5), of
  which Figures S1-S2 print three decimals; e.g. the top injection bin is 6/360 = 0.01667, not 0.017.
- SEXINJ: sexual-injection targets follow data/effective_degree_steps.csv (fitted to S6; the
  published S3 step cannot produce the realized counts, e.g. 11.2 agents per network with degree 4
  against at most 2.2 targets).
- SEX_TOP_BIN: the sexual 3-4 bin has probability 0.0011, not 0.011 (S5: 0.2 agents at 3 and at 4;
  0.0011 is 4/3600 where the observed share is 4/360).
- PWID_SEX_PARTNERS: a PWID seeking a sexual tie picks a non-PWID; a non-PWID may pick any
  opposite-sex agent below target. Pairs of PWID are tied sexually only through sexual-injection
  ties. This reproduces S5, the components (4.1, SD 2.3, range 1-16) and the people (421, SD 6.6).
- No redraw of PWID whose three targets are all zero (they stay isolated); main component 413.7.
- The top injection bin is 26-54: no S4 curve exceeds 54 and S4 totals equal S5 totals.
- Tie types are formed injection, sexual-injection, then sexual (the order does not change the
  fit); the PWID share is the same in both sexes; equal targets are ordered at random.
"""
import csv
from pathlib import Path
from typing import NamedTuple

import numpy as np

STEPS_PATH = Path(__file__).resolve().parent / "data" / "effective_degree_steps.csv"

TIE_TYPES = ("Sex", "Inj", "SexInj")
ORDER = ("Inj", "SexInj", "Sex")
OPPOSITE_SEX_ONLY = {"Sex": True, "Inj": False, "SexInj": True}
PWID_ONLY = {"Sex": False, "Inj": True, "SexInj": True}

POPULATION = 440
P_MALE, P_PWID = 0.577, 0.847
NON_PWID_TARGETS = {"Sex": 1, "Inj": 0, "SexInj": 0}
# the authors' filter (their script 3): 379-461 agents with a tie, 821-1003 ties in the whole network
PEOPLE_RANGE, TIES_RANGE = (379, 461), (821, 1003)


def load_steps(path=STEPS_PATH, column="effective"):
    """Step functions: tie type -> [(low, high, probability), ...]."""
    steps = {}
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream):
            steps.setdefault(row["tie_type"], []).append(
                (int(row["low"]), int(row["high"]), float(row[column]))
            )
    for bins in steps.values():
        bins.sort()
    assert set(steps) == set(TIE_TYPES)
    return steps


def _bin_arrays(bins):
    low = np.array([b[0] for b in bins], dtype=np.int64)
    high = np.array([b[1] for b in bins], dtype=np.int64)
    p = np.array([b[2] for b in bins], dtype=float)
    return low, high, p / p.sum()


def draw_population(n, rng):
    """R1: [(person_id, 'M'|'F', pwid), ...] with ids 0..n-1."""
    male = rng.random(n) < P_MALE
    pwid = rng.random(n) < P_PWID
    return [(i, "M" if male[i] else "F", bool(pwid[i])) for i in range(n)]


def draw_targets(people, steps, rng):
    """R2: person_id -> {'Sex': int, 'Inj': int, 'SexInj': int}; all-zero PWID are not redrawn."""
    pwid_ids = [pid for pid, _, pwid in people if pwid]
    drawn = {}
    for tie in TIE_TYPES:
        low, high, p = _bin_arrays(steps[tie])
        chosen = rng.choice(len(p), size=len(pwid_ids), p=p)  # a bin by its probability
        drawn[tie] = rng.integers(
            low[chosen], high[chosen] + 1
        )  # uniform within the bin
    targets = {pid: dict(NON_PWID_TARGETS) for pid, _, pwid in people if not pwid}
    for k, pid in enumerate(pwid_ids):
        targets[pid] = {tie: int(drawn[tie][k]) for tie in TIE_TYPES}
    return {pid: targets[pid] for pid, _, _ in people}


def build_network(people, targets, rng, closure=0.0, order=None):
    """R3: [(id_a, id_b, tie_type), ...] in formation order; id_a seeks, id_b is picked.

    closure: triadic closure probability (the transitivity extension, ../transitivity). With this
    probability an agent who already has partners draws among the eligible partners of its
    partners (ties of any type), if there are any: the rule of TITAN's
    partnership.network.triadic_closure.prob. At 0 (the paper's rule) no extra random number is
    drawn, so the networks are unchanged. order: tie types in formation order (default ORDER).
    """
    ids = [pid for pid, _, _ in people]
    n = len(ids)
    male = np.array([sex == "M" for _, sex, _ in people])
    pwid = np.array([bool(flag) for _, _, flag in people])
    tied = np.zeros((n, n), dtype=bool)  # one tie per pair, across tie types
    edges = []
    for tie in ORDER if order is None else order:
        target = np.array([targets[pid][tie] for pid in ids], dtype=np.int64)
        if PWID_ONLY[tie]:
            target[~pwid] = 0
        degree = np.zeros(n, dtype=np.int64)
        seekers = np.flatnonzero(target > 0)
        base = rng.permutation(seekers)  # random order among equal targets
        for i in base[np.argsort(-target[base], kind="stable")]:
            while degree[i] < target[i]:
                eligible = (degree < target) & ~tied[i]
                eligible[i] = False
                if OPPOSITE_SEX_ONLY[tie]:
                    eligible &= male != male[i]
                if PWID_ONLY[tie]:
                    eligible &= pwid
                if tie == "Sex" and pwid[i]:
                    eligible &= ~pwid  # PWID_SEX_PARTNERS
                candidates = np.flatnonzero(eligible)
                if candidates.size == 0:
                    break
                if closure > 0 and tied[i].any() and rng.random() < closure:
                    closing = np.flatnonzero(eligible & tied[tied[i]].any(axis=0))
                    if closing.size:
                        candidates = closing
                j = candidates[rng.integers(candidates.size)]
                tied[i, j] = tied[j, i] = True
                degree[i] += 1
                degree[j] += 1
                edges.append((ids[i], ids[j], tie))
    return edges


def network_size(edges):
    """(agents with at least one tie, ties) as R4 counts them."""
    pairs = {frozenset((a, b)) for a, b, _ in edges}
    return (len(set().union(*pairs)) if pairs else 0), len(pairs)


def accepted(people, ties):
    return (
        PEOPLE_RANGE[0] <= people <= PEOPLE_RANGE[1]
        and TIES_RANGE[0] <= ties <= TIES_RANGE[1]
    )


class Network(NamedTuple):
    people: list  # [(person_id, 'M'|'F', pwid)], all 440 agents including isolated ones
    targets: dict  # person_id -> {'Sex', 'Inj', 'SexInj'} targets
    edges: list  # [(id_a, id_b, tie_type)]
    accepted: bool  # R4


def build(rng, steps=None, closure=0.0, order=None):
    """One run's network (R1-R3) and whether R4 keeps it."""
    steps = load_steps() if steps is None else steps
    people = draw_population(POPULATION, rng)
    targets = draw_targets(people, steps, rng)
    edges = build_network(people, targets, rng, closure, order)
    return Network(people, targets, edges, accepted(*network_size(edges)))


def to_graph(network):
    """networkx.Graph with every agent, including isolated ones; edge attribute tie_type."""
    import networkx as nx

    graph = nx.Graph()
    for pid, sex, pwid in network.people:
        graph.add_node(pid, sex=sex, pwid=pwid)
    for a, b, tie in network.edges:
        graph.add_edge(a, b, tie_type=tie)
    return graph
