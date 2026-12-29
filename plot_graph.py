"""Draw the protein network with nodes colored by therapeutic indication."""

import argparse

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

INDICATION_COLORS = {
    "bp": "red",
    "bp;cholesterol": "green",
    "bp;cholesterol;diabetes": "blue",
    "bp;diabetes": "purple",
}


def plot_network(edgelist_file, nodes_file, output_file):
    """Save a drawing of the network, with nodes labeled by UniProt ID."""
    nodes = pd.read_csv(nodes_file)
    accession_to_id = dict(zip(nodes["uniprot_accession"], nodes["uniprot_id"]))
    id_to_indication = dict(zip(nodes["uniprot_id"], nodes["indications"]))

    graph = nx.read_edgelist(edgelist_file)
    graph = nx.relabel_nodes(graph, accession_to_id)

    # Colors must be in the same order as graph.nodes.
    node_colors = [INDICATION_COLORS[id_to_indication[node]] for node in graph.nodes]

    plt.figure(figsize=(8, 8))
    nx.draw_networkx(graph, node_color=node_colors, font_size=8)
    plt.axis("off")
    plt.savefig(output_file, dpi=150)
    plt.close()


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edgelist_file")
    parser.add_argument("nodes_file")
    parser.add_argument("output_file")
    return parser.parse_args()


def main():
    args = parse_args()
    plot_network(args.edgelist_file, args.nodes_file, args.output_file)


if __name__ == "__main__":
    main()
