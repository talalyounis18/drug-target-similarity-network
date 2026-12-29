"""Build the protein network by linking pairs with significantly similar ligands."""

import argparse
from itertools import combinations

import pandas as pd

from chemo_utils import bootstrap_pvalue, load_fingerprints, load_protein_ligands

SIGNIFICANCE_LEVEL = 0.05
EDGELIST_FILE = "network_edgelist.txt"


def write_edgelist(drugs_file, targets_file, nodes_file, output_file):
    """Write one `protein_a protein_b` line per significantly similar pair."""
    fingerprints = load_fingerprints(drugs_file)
    protein_ligands = load_protein_ligands(targets_file)
    proteins = pd.read_csv(nodes_file)["uniprot_accession"]

    with open(output_file, "w") as f:
        for protein_a, protein_b in combinations(proteins, 2):
            pvalue = bootstrap_pvalue(
                protein_ligands[protein_a],
                protein_ligands[protein_b],
                fingerprints,
            )
            if pvalue <= SIGNIFICANCE_LEVEL:
                f.write(f"{protein_a} {protein_b}\n")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("drugs_file")
    parser.add_argument("targets_file")
    parser.add_argument("nodes_file")
    return parser.parse_args()


def main():
    args = parse_args()
    write_edgelist(args.drugs_file, args.targets_file, args.nodes_file, EDGELIST_FILE)


if __name__ == "__main__":
    main()
