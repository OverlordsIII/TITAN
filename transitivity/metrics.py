"""Network measures of Table 2 (Singleton et al. 2021), defined as in Supplemental Table S1.

All measures except the number of components describe the main (largest) component.
  components      components with at least two people
  main_size       people in the main component
  density         ties / possible ties
  betweenness     mean normalized betweenness centrality
  distance        mean geodesic distance over all pairs
  diameter        longest geodesic distance
  centralization  degree centralization, sum(max degree - degree) / ((n - 1)(n - 2))
  two_core        share of people whose core number is exactly 2
  transitivity    3 x triangles / connected triples (global clustering)
Also: people with a tie, ties, triangles and the mean local clustering coefficient.

Mean normalized betweenness of a connected graph is (mean distance - 1) / (n - 2): every shortest
path contributes one unit per interior vertex. test_analysis.py checks this against networkx.
"""
import networkx as nx
import numpy as np
from scipy.sparse.csgraph import shortest_path


def to_graph(edges):
    return nx.Graph((a, b) for a, b, *_ in edges)


def main_component(graph):
    return graph.subgraph(max(nx.connected_components(graph), key=len)).copy()


def measures(edges):
    """Table 2 measures (and a few more) of a network given as [(a, b, ...)] ties."""
    graph = to_graph(edges)
    components = [c for c in nx.connected_components(graph) if len(c) > 1]
    main = main_component(graph)
    n = main.number_of_nodes()
    adjacency = nx.to_scipy_sparse_array(main, format="csr", dtype=float)
    adjacency.indices = adjacency.indices.astype(np.int32)
    adjacency.indptr = adjacency.indptr.astype(np.int32)
    distances = shortest_path(adjacency, method="D", directed=False, unweighted=True)
    mean_distance = float(distances.sum() / (n * (n - 1)))
    degrees = np.array([d for _, d in main.degree()])
    triangles = sum(nx.triangles(main).values()) // 3
    return dict(
        people=sum(map(len, components)),
        ties=graph.number_of_edges(),
        components=len(components),
        main_size=n,
        density=nx.density(main),
        betweenness=(mean_distance - 1) / (n - 2),
        distance=mean_distance,
        diameter=int(distances.max()),
        centralization=float((degrees.max() - degrees).sum() / ((n - 1) * (n - 2))),
        two_core=float(np.mean([k == 2 for k in nx.core_number(main).values()])),
        transitivity=nx.transitivity(main),
        triangles=triangles,
        clustering=nx.average_clustering(main),
    )
