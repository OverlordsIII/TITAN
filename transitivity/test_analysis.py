"""Checks of the network rules and measures: python -m pytest transitivity/test_analysis.py"""
import logging
import sys
from pathlib import Path

import networkx as nx
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiment  # noqa: E402
import metrics  # noqa: E402
import network as net  # noqa: E402

logging.disable(logging.WARNING)
SEEDS = (1, 2, 3)


@pytest.fixture(scope="module", params=[0.0, 1.0], ids=["no closure", "full closure"])
def networks(request):
    return [net.build(seed, request.param) for seed in SEEDS]


def test_network_rules(networks):
    for network in networks:
        pop = network.model.pop
        assert len(network.agents) == net.POPULATION
        assert (
            sorted(
                (
                    min(r.agent1.id, r.agent2.id),
                    max(r.agent1.id, r.agent2.id),
                    r.bond_type,
                )
                for r in pop.relationships
            )
            == network.edges
        )
        assert pop.graph.number_of_edges() == network.ties
        pairs = {frozenset((a, b)) for a, b, _ in network.edges}
        assert len(pairs) == network.ties  # one tie per pair
        agents = network.agents
        for a, b, tie in network.edges:
            if tie in ("Sex", "SexInj"):
                assert {agents[a].sex_type, agents[b].sex_type} == {"HM", "HF"}
            if tie in ("Inj", "SexInj"):
                assert agents[a].drug_type == agents[b].drug_type == "Inj"
            if tie == "Sex":  # MIXED_SEXUAL_TIES
                assert {agents[a].drug_type, agents[b].drug_type} == {"Inj", "None"}
        for agent in agents:
            for tie in net.TIE_TYPES:
                assert len(agent.partners[tie]) <= agent.target_partners[tie]
            if agent.drug_type == "None":
                assert agent.target_partners == {"Sex": 1, "SexInj": 0, "Inj": 0}


def test_closure_keeps_people_and_targets():
    for seed in SEEDS:
        open_network, closed_network = net.build(seed, 0.0), net.build(seed, 1.0)
        for a, b in zip(open_network.agents, closed_network.agents):
            assert (a.sex_type, a.drug_type, a.target_partners) == (
                b.sex_type,
                b.drug_type,
                b.target_partners,
            )
        assert open_network.edges != closed_network.edges
        assert (
            metrics.measures(closed_network.edges)["transitivity"]
            > 3 * metrics.measures(open_network.edges)["transitivity"]
        )


def test_deterministic():
    assert net.build(5, 0.5).edges == net.build(5, 0.5).edges
    first, second = experiment.outbreak((5, 0.5, 4.0, True)), experiment.outbreak(
        (5, 0.5, 4.0, True)
    )
    assert first == second


def test_betweenness_identity(networks):
    for network in networks[:2]:
        main = metrics.main_component(metrics.to_graph(network.edges))
        betweenness = np.mean(list(nx.betweenness_centrality(main).values()))
        assert metrics.measures(network.edges)["betweenness"] == pytest.approx(
            betweenness
        )


def test_measures_small_graph():
    # a triangle with a tail, and a separate pair
    edges = [(0, 1), (1, 2), (0, 2), (2, 3), (4, 5)]
    m = metrics.measures(edges)
    assert (m["people"], m["ties"], m["components"], m["main_size"]) == (6, 5, 2, 4)
    assert m["transitivity"] == pytest.approx(3 / 5)  # 1 triangle, 5 connected triples
    assert m["diameter"] == 2 and m["triangles"] == 1
    assert m["distance"] == pytest.approx(8 / 6)
    assert m["centralization"] == pytest.approx((1 + 1 + 0 + 2) / (3 * 2))
    assert m["two_core"] == pytest.approx(3 / 4)


def test_outbreak_row():
    row = experiment.outbreak((1, 0.0, 4.0, True))
    curve = [row[f"m{month:02d}"] for month in range(1, 61)]
    assert (
        curve == sorted(curve) and curve[-1] == row["cases"] >= 1
    )  # nobody recovers or leaves
    assert row["ii_injection_degree"] >= 8
