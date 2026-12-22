import sys
import pandas
import chemoUtils


def main():

    if len(sys.argv) != 4:

        print("Usage: python3 networkgen.py <drugs.csv> <targets.csv> <protein_nodes.csv>")

        return

    #Build the fingerprint lookup, the protein lookup, and the list of proteins to compare
    fingerprints = chemoUtils.fingerprint_lookup(sys.argv[1])
    protein_ligands = chemoUtils.protein_lookup(sys.argv[2])
    proteins = list(pandas.read_csv(sys.argv[3])["uniprot_accession"])

    with open("network_edgelist.txt", "w") as f:

        for i in range(len(proteins)):

            # j starts at i + 1 to avoid self-links and duplicates

            for j in range(i + 1, len(proteins)):

                p = chemoUtils.bootstrap_pvalues(protein_ligands[proteins[i]],
                                                 protein_ligands[proteins[j]],
                                                 fingerprints, 500, 214)

                if p <= 0.05:
                    f.write(f"{proteins[i]} {proteins[j]}\n")

if __name__ == "__main__":

    main()