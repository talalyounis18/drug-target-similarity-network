"""Score every drug pair by Tanimoto similarity and plot the score distributions."""

import argparse
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from chemo_utils import load_drug_targets, load_fingerprints, tanimoto_score


def write_pairwise_scores(drugs_file, targets_file, output_file):
    """Write one `drug_a,drug_b,score,shares_target` row per drug pair.

    The file has no header, and `shares_target` is 1 or 0.
    """
    fingerprints = load_fingerprints(drugs_file)
    drug_targets = load_drug_targets(targets_file)

    with open(output_file, "w") as f:
        for drug_a, drug_b in combinations(fingerprints, 2):
            score = tanimoto_score(fingerprints[drug_a], fingerprints[drug_b])
            targets_a = drug_targets.get(drug_a, set())
            targets_b = drug_targets.get(drug_b, set())
            shares_target = int(bool(targets_a & targets_b))
            f.write(f"{drug_a},{drug_b},{score:.6f},{shares_target}\n")


def plot_histogram(scores, title, output_file):
    """Save a histogram of Tanimoto scores to output_file."""
    plt.figure(figsize=(8, 5))
    plt.hist(
        scores,
        bins=np.linspace(0, 1, 51),
        color="#2a78d6",
        edgecolor="white",
        linewidth=0.5,
    )
    plt.title(title)
    plt.xlabel("Tanimoto score")
    plt.ylabel("Number of drug pairs")
    plt.xlim(0, 1)
    plt.tight_layout()
    plt.savefig(output_file, dpi=150)
    plt.close()


def plot_score_histograms(scores_file):
    """Plot the scores of all pairs, target-sharing pairs, and non-sharing pairs."""
    pairs = pd.read_csv(
        scores_file,
        header=None,
        names=["drug_a", "drug_b", "score", "shares_target"],
    )
    shared = pairs[pairs["shares_target"] == 1]
    not_shared = pairs[pairs["shares_target"] == 0]

    plot_histogram(pairs["score"], "All drug pairs", "all_tanimoto.png")
    plot_histogram(
        shared["score"], "Drug pairs sharing a target", "shared_tanimoto.png"
    )
    plot_histogram(
        not_shared["score"],
        "Drug pairs with no shared target",
        "notshared_tanimoto.png",
    )


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("drugs_file")
    parser.add_argument("targets_file")
    parser.add_argument("output_file")
    return parser.parse_args()


def main():
    args = parse_args()
    write_pairwise_scores(args.drugs_file, args.targets_file, args.output_file)
    plot_score_histograms(args.output_file)


if __name__ == "__main__":
    main()
