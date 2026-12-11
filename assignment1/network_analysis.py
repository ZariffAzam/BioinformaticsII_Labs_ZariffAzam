"""
Task 3 - Analyse the network (NetworkX).
"""
import networkx as nx
import pandas as pd
from scipy.stats import spearmanr

CENTRALITIES = ["degree", "betweenness", "closeness", "eigenvector", "pagerank"]


def generate_network(dataframe: pd.DataFrame, nodes=None) -> nx.Graph:
    """Undirected graph: one node per protein, one edge per STRING interaction.
    The combined score is stored as the edge attribute 'weight' (used for drawing only).
    `nodes` lets you add proteins that have no edge, so all 21 are always present."""
    G = nx.Graph()
    if nodes:
        G.add_nodes_from(nodes)
    for _, r in dataframe.iterrows():
        G.add_edge(r["preferredName_A"], r["preferredName_B"], weight=float(r["score"]))
    return G


def get_centralities(network_graph: nx.Graph) -> pd.DataFrame:
    """The five centralities of Appendix B for every protein (unweighted: an edge either passes
    the 0.7 cut-off or not, so every edge counts the same)."""
    G = network_graph
    data = {
        "degree": nx.degree_centrality(G),            # neighbours / (n-1)
        "betweenness": nx.betweenness_centrality(G),  # share of shortest paths through the node
        "closeness": nx.closeness_centrality(G),      # 1 / mean distance to the others
        "eigenvector": nx.eigenvector_centrality(G, max_iter=1000),
        "pagerank": nx.pagerank(G, weight=None),
    }
    df = pd.DataFrame(data)
    df.insert(0, "n_partners", pd.Series(dict(G.degree())))
    df.index.name = "protein"
    return df.sort_values("degree", ascending=False)


def spearman_table(results: pd.DataFrame, target: str = "conservation") -> pd.DataFrame:
    """Spearman rank correlation of conservation against each centrality."""
    rows = []
    for c in CENTRALITIES:
        rho, p = spearmanr(results[c], results[target], nan_policy="omit")
        rows.append({"centrality": c, "spearman_rho": rho, "p_value": p})
    return pd.DataFrame(rows)
