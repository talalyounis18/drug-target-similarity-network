"""Print the bootstrap p-value for the ligand similarity of two proteins."""

import argparse
import sys

from chemo_utils import (
    DEFAULT_ITERATIONS,
    DEFAULT_SEED,
    bootstrap_pvalue,
    load_fingerprints,
    load_protein_ligands,
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-n",
        "--iterations",
        type=int,
        default=DEFAULT_ITERATIONS,
        help="number of bootstrap iterations (default: %(default)s)",
    )
    parser.add_argument(
        "-r",
        "--seed",
        type=int,
        default=DEFAULT_SEED,
        help="random seed (default: %(default)s)",
    )
    parser.add_argument("drugs_file")
    parser.add_argument("targets_file")
    parser.add_argument("protein_a", help="UniProt accession")
    parser.add_argument("protein_b", help="UniProt accession")
    return parser.parse_args()


def main():
    args = parse_args()
    fingerprints = load_fingerprints(args.drugs_file)
    protein_ligands = load_protein_ligands(args.targets_file)

    for protein in (args.protein_a, args.protein_b):
        if protein not in protein_ligands:
            sys.exit(f"Error: {protein} not found in {args.targets_file}")

    pvalue = bootstrap_pvalue(
        protein_ligands[args.protein_a],
        protein_ligands[args.protein_b],
        fingerprints,
        n_iterations=args.iterations,
        seed=args.seed,
    )
    print(pvalue)


if __name__ == "__main__":
    main()
