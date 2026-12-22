import sys
import pandas
import networkx
import matplotlib.pyplot as plt

# Node color for each indication
COLORS = {"bp": "red",
          "bp;cholesterol": "green",
          "bp;cholesterol;diabetes": "blue",
          "bp;diabetes": "purple"}


def plot_graph(edgelist_file, nodes_file, output_file):

    """This function takes in as input an edge_list file, a nodes_file, and an output_file, and draws
     the protein network with nodes labeled by uniprot_id and colored by indication"""

    graph = networkx.read_edgelist(edgelist_file)

    nodes = pandas.read_csv(nodes_file)

    # uniprot_accession -> uniprot_id, and uniprot_id -> indications
    accession_to_id = dict(zip(nodes["uniprot_accession"], nodes["uniprot_id"]))
    id_to_indication = dict(zip(nodes["uniprot_id"], nodes["indications"]))

    # Rename nodes from accessions to uniprot_ids
    graph = networkx.relabel_nodes(graph, accession_to_id)

    # One color per node, in the same order as graph.nodes
    node_colors = [COLORS[id_to_indication[node]] for node in graph.nodes]

    plt.figure(figsize=(8, 8))
    networkx.draw_networkx(graph, node_color=node_colors, font_size=8)
    plt.axis("off")
    plt.savefig(output_file, dpi=150)
    plt.close()


def main():

    if len(sys.argv) != 4:
        print("Usage: python3 plot_graph.py <network_edgelist.txt> <protein_nodes.csv> <output.png>")
        return

    plot_graph(sys.argv[1], sys.argv[2], sys.argv[3])

if __name__ == "__main__":
    main()
