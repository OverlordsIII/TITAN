"""Network formation from the Singleton et al. (2021) supplement, independent of TITAN.

Rules stated in the supplement (sections "Initialization", "Network Formation", "Partnering
Algorithm"):

R1  440 agents. Accepted networks have connected agents within 10% of 420 and ties within 10%
    of 913 (integers: 378-462 and 821-1004); agents without ties are not counted.
R2  57.7% male; 84.7% PWID; baseline HIV prevalence 0.
R3  Each PWID draws an injection (Figure S1), sexual (Figure S2) and sexual-and-injection
    (Figure S3) partner target: a bin by its probability, then an integer uniformly within the
    bin. Every non-PWID has a sexual target of 1 and no other target.
R4  Per tie type, agents seek partners in order of their target, highest first. Each picks a
    partner uniformly among eligible agents still below their own target (sexual ties
    male-female only; injection ties any sex; injection and sexual-and-injection ties PWID only),
    until its target is met or no one is eligible. Then the next tie type.

Details the supplement leaves open, settled on network data only (connected people, ties, tie
types, Table 2 and the published degree curves), before any outbreak was simulated:

- A PWID who draws zero for all three targets draws again (PWID_ALL_ZERO_TARGETS).
- Two non-PWID cannot form a sexual tie (NON_PWID_MAY_PARTNER_NON_PWID). R4 alone would allow
  it, but it leaves too many components and too few connected people.
- The top injection bin is 26-54, not 26-55: none of the authors' 1,996 published simulated
  degree curves has an injection degree above 54 (INJ_TOP_BIN_HIGH).
- Tie types are formed in the order injection, sexual-and-injection, sexual (ORDER).
- The PWID share is 84.7% in both sexes (the supplement gives the overall share only).
- At most one tie per pair; agents with equal targets are ordered at random.

data/input_degree_steps.csv holds the step functions read from the vector Figures S1-S3. Each
probability equals an observed count divided by 360 PWID, rounded to three decimals.
"""
import csv
from pathlib import Path
from typing import NamedTuple

import numpy as np

STEPS_PATH = Path(__file__).resolve().parent / "data" / "input_degree_steps.csv"

TIE_TYPES = ("Sex", "Inj", "SexInj")
ORDER = ("Inj", "SexInj", "Sex")
OPPOSITE_SEX_ONLY = {"Sex": True, "Inj": False, "SexInj": True}
PWID_ONLY = {"Sex": False, "Inj": True, "SexInj": True}

POPULATION = 440
P_MALE, P_PWID = 0.577, 0.847
NON_PWID_TARGETS = {"Sex": 1, "Inj": 0, "SexInj": 0}
PWID_ALL_ZERO_TARGETS = "redraw"
NON_PWID_MAY_PARTNER_NON_PWID = False
INJ_TOP_BIN_HIGH = 54
PEOPLE_RANGE, TIES_RANGE = (378, 462), (821, 1004)  # 420 and 913, +/- 10%


def load_steps(path=STEPS_PATH):
    """Step functions: tie type -> [(low, high, probability), ...], top injection bin 26-54."""
    steps = {}
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream):
            steps.setdefault(row["tie_type"], []).append(
                (int(row["low"]), int(row["high"]), float(row["probability"]))
            )
    for bins in steps.values():
        bins.sort()
    low, _, p = steps["Inj"][-1]
    steps["Inj"][-1] = (low, INJ_TOP_BIN_HIGH, p)
    assert set(steps) == set(TIE_TYPES)
    return steps


def _bin_arrays(bins):
    low = np.array([b[0] for b in bins], dtype=np.int64)
    high = np.array([b[1] for b in bins], dtype=np.int64)
    p = np.array([b[2] for b in bins], dtype=float)
    return low, high, p / p.sum()  # the rounded probabilities sum to 1 +/- 0.001


def draw_population(n, rng):
    """R2: [(person_id, 'M'|'F', pwid), ...] with ids 0..n-1."""
    male = rng.random(n) < P_MALE
    pwid = rng.random(n) < np.where(male, P_PWID, P_PWID)
    return [(i, "M" if male[i] else "F", bool(pwid[i])) for i in range(n)]


def draw_targets(people, steps, rng):
    """R3: person_id -> {'Sex': int, 'Inj': int, 'SexInj': int}."""
    pwid_ids = [pid for pid, _, pwid in people if pwid]
    arrays = {tie: _bin_arrays(steps[tie]) for tie in TIE_TYPES}

    def draw(tie, size):
        low, high, p = arrays[tie]
        chosen = rng.choice(len(p), size=size, p=p)  # a bin by its probability
        return rng.integers(low[chosen], high[chosen] + 1)  # uniform within the bin

    drawn = {tie: draw(tie, len(pwid_ids)) for tie in TIE_TYPES}
    zero = sum(drawn.values()) == 0
    while zero.any():  # PWID_ALL_ZERO_TARGETS = "redraw"
        for tie in TIE_TYPES:
            drawn[tie][zero] = draw(tie, int(zero.sum()))
        zero = sum(drawn.values()) == 0
    targets = {pid: dict(NON_PWID_TARGETS) for pid, _, pwid in people if not pwid}
    for k, pid in enumerate(pwid_ids):
        targets[pid] = {tie: int(drawn[tie][k]) for tie in TIE_TYPES}
    return {pid: targets[pid] for pid, _, _ in people}


def build_network(people, targets, rng):
    """R4: [(id_a, id_b, tie_type), ...]; id_a is the seeking agent, id_b the one picked."""
    ids = [pid for pid, _, _ in people]
    n = len(ids)
    male = np.array([sex == "M" for _, sex, _ in people])
    pwid = np.array([bool(flag) for _, _, flag in people])
    everyone = np.ones(n, dtype=bool)
    tied = np.zeros((n, n), dtype=bool)  # one tie per pair, across tie types
    edges = []
    for tie in ORDER:
        target = np.array([targets[pid][tie] for pid in ids], dtype=np.int64)
        if PWID_ONLY[tie]:
            target[~pwid] = 0
        remaining = target.copy()
        seeking = remaining > 0  # still below target
        base = rng.permutation(n)  # random order among equal targets
        sequence = base[np.argsort(-target[base], kind="stable")]
        for i in sequence:
            if not seeking[i]:
                continue
            allowed = (male != male[i]) if OPPOSITE_SEX_ONLY[tie] else everyone
            if tie == "Sex" and not NON_PWID_MAY_PARTNER_NON_PWID and not pwid[i]:
                allowed = allowed & pwid  # a non-PWID may only pick a PWID
            while remaining[i] > 0:
                eligible = seeking & allowed & ~tied[i]
                eligible[i] = False
                candidates = np.flatnonzero(eligible)
                if candidates.size == 0:
                    break
                j = candidates[rng.integers(candidates.size)]
                tied[i, j] = tied[j, i] = True
                for k in (i, j):
                    remaining[k] -= 1
                    if remaining[k] == 0:
                        seeking[k] = False
                edges.append((ids[i], ids[j], tie))
    return edges


def network_size(edges):
    """(connected people, ties) as R1 counts them."""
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
    attempts: int  # networks drawn until R1 accepted one


def build_accepted_network(rng, steps=None, max_attempts=10_000):
    """R1-R4: redraw population, targets and ties until R1 accepts the network."""
    steps = load_steps() if steps is None else steps
    for attempt in range(1, max_attempts + 1):
        people = draw_population(POPULATION, rng)
        targets = draw_targets(people, steps, rng)
        edges = build_network(people, targets, rng)
        if accepted(*network_size(edges)):
            return Network(people, targets, edges, attempt)
    raise RuntimeError(f"no network accepted in {max_attempts} attempts")


def to_graph(network):
    """networkx.Graph with every agent, including isolated ones; edge attribute tie_type."""
    import networkx as nx

    graph = nx.Graph()
    for pid, sex, pwid in network.people:
        graph.add_node(pid, sex=sex, pwid=pwid)
    for a, b, tie in network.edges:
        graph.add_edge(a, b, tie_type=tie)
    return graph
