import chemoUtils
import pandas
import sys
import argparse
import numpy

def main():

    # Options: -n number of iterations (default 500), -r random seed (default 214)
    # Arguments: drugs.csv, targets.csv, protein A, protein B

    parser = argparse.ArgumentParser()
    parser.add_argument("-n", type=int, default=500)
    parser.add_argument("-r", type=int, default=214)
    parser.add_argument("drugs_file")
    parser.add_argument("targets_file")
    parser.add_argument("protein_a")
    parser.add_argument("protein_b")
    args = parser.parse_args()

    #Build the fingerprint lookup and protein lookup

    fingerprints = chemoUtils.fingerprint_lookup(args.drugs_file)
    protein_ligands = chemoUtils.protein_lookup(args.targets_file)

    #Stop with an error message if either protein is not in targets.csv

    for protein in (args.protein_a, args.protein_b):
        if protein not in protein_ligands:
            print(f"Error: {protein} not found in {args.targets_file}")
            sys.exit(1)

    #Compute the bootstrap p-value from n random pairs of ligand sets

    bootstrap_result = chemoUtils.bootstrap_pvalues(protein_ligands[args.protein_a],
                                                    protein_ligands[args.protein_b],
                                                fingerprints, args.n, args.r)

    print(bootstrap_result)

if __name__ == "__main__":
      main()




