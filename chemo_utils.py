"""Shared lookups and similarity statistics for the ligand-similarity pipeline."""

from collections import defaultdict

import numpy as np
import pandas as pd

SIMILARITY_THRESHOLD = 0.5
DEFAULT_ITERATIONS = 500
DEFAULT_SEED = 214


def load_fingerprints(drugs_file):
    """Return a dict mapping each drug's db_id to its set of MACCS keys."""
    drugs = pd.read_csv(drugs_file)
    return {row.db_id: set(row.maccs.split()) for row in drugs.itertuples()}


def load_drug_targets(targets_file):
    """Return a dict mapping each db_id to the UniProt accessions it targets."""
    drug_targets = defaultdict(set)
    for row in pd.read_csv(targets_file).itertuples():
        drug_targets[row.db_id].add(row.uniprot_accession)
    return dict(drug_targets)


def load_protein_ligands(targets_file):
    """Return a dict mapping each UniProt accession to the db_ids that bind it."""
    protein_ligands = defaultdict(set)
    for row in pd.read_csv(targets_file).itertuples():
        protein_ligands[row.uniprot_accession].add(row.db_id)
    return dict(protein_ligands)


def tanimoto_score(fingerprint_a, fingerprint_b):
    """Return the Tanimoto coefficient (Jaccard index) of two fingerprint sets."""
    return len(fingerprint_a & fingerprint_b) / len(fingerprint_a | fingerprint_b)


def tanimoto_summary(ligands_a, ligands_b, fingerprints):
    """Return T_summary: the sum of cross-set Tanimoto scores above the threshold."""
    total = 0
    for drug_a in ligands_a:
        for drug_b in ligands_b:
            score = tanimoto_score(fingerprints[drug_a], fingerprints[drug_b])
            if score > SIMILARITY_THRESHOLD:
                total += score
    return total


def bootstrap_pvalue(
    ligands_a,
    ligands_b,
    fingerprints,
    n_iterations=DEFAULT_ITERATIONS,
    seed=DEFAULT_SEED,
):
    """Return the empirical p-value for the similarity of two ligand sets.

    The null distribution comes from random ligand sets of the same sizes, drawn
    with replacement from all drugs. The p-value is the fraction of iterations
    whose T_summary is at least as large as the observed one.
    """
    all_drugs = list(fingerprints)
    observed = tanimoto_summary(ligands_a, ligands_b, fingerprints)

    # Reseeding on every call makes each protein pair's result independent of
    # the order in which pairs are tested.
    np.random.seed(seed)

    n_at_least_observed = 0
    for _ in range(n_iterations):
        random_a = np.random.choice(all_drugs, len(ligands_a), replace=True)
        random_b = np.random.choice(all_drugs, len(ligands_b), replace=True)
        if tanimoto_summary(random_a, random_b, fingerprints) >= observed:
            n_at_least_observed += 1

    return n_at_least_observed / n_iterations
