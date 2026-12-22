import pandas
import numpy

def fingerprint_lookup(filename):
    """This function loads in the drugs.csv file and builds a fingerprint lookup, returning
    as output a dictionary where each key corresponds to the db_id and the corresponding value
    is a set of the bits (fingerprints) that the db_id contains in its molecular structure"""

    # Read in the drugs.csv file

    drugs = pandas.read_csv(filename)

    # Initlaize a fingerprints lookup dictionary

    fingerprints = {}

    # For each drug in the file, input all its fingerprints into a set and add the set to the dictionary

    for row in drugs.itertuples():
        fingerprints[row.db_id] = set(row.maccs.split())

    return fingerprints

def target_lookup(filename):

    """This function loads in the target.csv file and builds a target lookup, returning as output
    a dictionary where the key is the db_id and the corresponding value is a set of the
    'uniprot_accession' numbers for its protein targets"""

    #Load in targets.csv file

    targets = pandas.read_csv(filename)

    #Initialize a drug_targets dictionary

    drug_targets = {}

    #For each 'db_id' entry, add the 'uniport_accession' target to its
    #corresponding set in the dictionary

    for row in targets.itertuples():

        if row.db_id not in drug_targets:

            drug_targets[row.db_id] = set()

        drug_targets[row.db_id].add(row.uniprot_accession)

    return drug_targets

def tanimoto(a, b):

    """This function takes in set a,the fingerprints set for drug A, and
    set b, the fingerprints set for drug B. As output, the function returns the
    Tanimoto coefficient"""

    return len(a & b) / len(a | b)

def protein_lookup(filename):

    """This function loads targets.csv and returns a dictionary where each key
    is a uniprot_accession and the value is the set of db_ids of the drugs that bind
    that protein"""

    targets = pandas.read_csv(filename)

    protein_ligands = {}

    for row in targets.itertuples():

        if row.uniprot_accession not in protein_ligands:

            protein_ligands[row.uniprot_accession] = set()

        protein_ligands[row.uniprot_accession].add(row.db_id)

    return protein_ligands


def t_summary(ligands_a, ligands_b, fingerprints):

    """This function sums the Tanimoto scores above 0.5 over every pair (a, b)
    where a is in ligands_a and b is in ligands_b"""

    total = 0

    for a in ligands_a:

        for b in ligands_b:

            score = tanimoto(fingerprints[a], fingerprints[b])

            if score > 0.5:
                total += score

    return total

def bootstrap_pvalues(ligands_a, ligands_b, fingerprints, n=500, seed=214):

    """This function takes in as input the ligands_a set, the ligands_b set, the fingerprints
     lookup dictionary, the number of bootstrapping iterations and the seed value for the random
     generator. It returns the fraction of n random paris of ligand sets whose T_summary
     value is greater than or equal to the T_summary of ligands_a and ligands_b"""

    all_drugs = list(fingerprints.keys())

    #T_summary for the ligands for the query proteins

    observed = t_summary(ligands_a, ligands_b, fingerprints)

    #Set the seed before the loop

    numpy.random.seed(seed)

    count = 0

    for i in range(n):

        #Generate random sets the same sizes as the query ligand sets

        random_a = numpy.random.choice(all_drugs, len(ligands_a), replace=True)
        random_b = numpy.random.choice(all_drugs, len(ligands_b), replace=True)

        if t_summary(random_a, random_b, fingerprints) >= observed:

            count += 1

    return count/n

