"""Closure in the reproduction's networks: python -m pytest transitivity/test_reproduction_model.py"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import metrics  # noqa: E402
import reproduction_model as rm  # noqa: E402

net = rm.repro_network
STEPS = net.load_steps()


def build(seed, **options):
    return net.build(np.random.default_rng([seed, rm.NETWORK_STREAM]), STEPS, **options)


def test_loaded_from_reproduction():
    assert Path(net.__file__).resolve().parent == rm.REPRODUCTION


def test_defaults_unchanged():
    for seed in range(1, 21):
        plain = build(seed)
        assert build(seed, closure=0.0, order=rm.REPRODUCTION_ORDER) == plain
        assert build(seed, closure=0.0, order=None) == plain


def test_closure_keeps_people_and_targets():
    for seed in (1, 2, 3):
        plain, closed = build(seed), build(seed, closure=1.0)
        assert plain.people == closed.people and plain.targets == closed.targets
        assert plain.edges != closed.edges
        assert (
            metrics.measures(closed.edges)["transitivity"]
            > 3 * metrics.measures(plain.edges)["transitivity"]
        )
        realized = {}
        for a, b, tie in closed.edges:
            for person in (a, b):
                realized[person, tie] = realized.get((person, tie), 0) + 1
        for (person, tie), count in realized.items():
            assert count <= closed.targets[person][tie]


def test_order():
    late = build(1, order=rm.LATE_ORDER)
    assert [t for *_, t in late.edges][0] == "Sex"  # sexual ties are formed first
    assert sorted(late.edges) != sorted(build(1).edges)
