"""Our extension: pause original partnerships during incarceration and restore them."""
import networkx as nx
from titan.exposures import HIV

class IncarcerationNetwork:
    def __init__(self, pop):
        self.pop = pop
        self.original = {r.id: r for r in pop.relationships}
        self.paused = {}
        self.suspended_count = 0
        self.restored_count = 0
        self.ever_incarcerated = set()

    def update(self, month):
        # TITAN updates incarceration after this month's interaction step.
        # A newly suspended tie cannot transmit at the next step.
        people = list(self.pop.all_agents)
        incarcerated = {a.id for a in people if a.incar.active}
        self.ever_incarcerated.update(incarcerated)
        for rel in list(self.pop.relationships):
            if rel.agent1.id in incarcerated or rel.agent2.id in incarcerated:
                rel.progress(force=True)
                self.pop.remove_relationship(rel)
                self.paused[rel.id] = rel
                self.suspended_count += 1
        for rid, rel in list(self.paused.items()):
            if not rel.agent1.incar.active and not rel.agent2.incar.active:
                rel.bond()
                self.pop.add_relationship(rel)
                del self.paused[rid]
                self.restored_count += 1
        self.pop.update_agent_components()
        active = {r.id: r for r in self.pop.relationships}
        assert not (active.keys() & self.paused.keys())
        assert set(active) | set(self.paused) == set(self.original)
        assert all(rel is self.original[rid] for rid, rel in {**active, **self.paused}.items())
        return self.metrics(month)

    def metrics(self, month):
        people = list(self.pop.all_agents)
        incarcerated = {a.id for a in people if a.incar.active}
        self.ever_incarcerated.update(incarcerated)
        g = nx.Graph()
        g.add_nodes_from(a.id for a in people)
        for rel in self.pop.relationships:
            if not (rel.agent1.incar.active or rel.agent2.incar.active):
                g.add_edge(rel.agent1.id, rel.agent2.id)
        return dict(month=month, infections=len(HIV.agents),
                    incarcerated=len(incarcerated),
                    ever_incarcerated=len(self.ever_incarcerated),
                    active_edges=g.number_of_edges(), transitivity=nx.transitivity(g),
                    largest_component=max((len(c) for c in nx.connected_components(g)), default=0),
                    edges_suspended=self.suspended_count, edges_restored=self.restored_count)
