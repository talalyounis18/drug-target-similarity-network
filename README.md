# Drug–Target Similarity Network

Building a protein–protein network from **ligand chemical similarity** alone: two proteins are
linked if the drugs that bind them are more chemically alike than you would expect by chance.

The idea is that a protein is partly characterized by the shapes of the molecules that bind it.
If two proteins have chemically similar ligand sets, they plausibly share binding-site chemistry —
which is a route to predicting off-target effects and to repurposing existing drugs, without any
structural data.

This repository implements the full pipeline from molecular fingerprints to the final network:

1. all-pairs chemical similarity over 1,068 drugs (Tanimoto on MACCS keys),
2. a bootstrap significance test for whether two proteins' ligand sets are unusually similar,
3. network construction over 55 cardiovascular/metabolic drug targets, drawn and colored by
   therapeutic indication.

## Results

### Chemical similarity separates target-sharing drug pairs

Pairwise Tanimoto scores for all 569,778 drug pairs, split by whether the two drugs share at
least one protein target:

| Pair set | Pairs | Mean Tanimoto | Fraction > 0.5 |
|---|---:|---:|---:|
| All pairs | 569,778 | 0.315 | 0.082 |
| Share ≥1 target | 16,457 | 0.418 | 0.282 |
| Share no target | 553,321 | 0.312 | 0.076 |

<p align="center">
  <img src="results/shared_tanimoto.png" width="49%" alt="Tanimoto scores, pairs sharing a target">
  <img src="results/notshared_tanimoto.png" width="49%" alt="Tanimoto scores, pairs sharing no target">
</p>

Drugs that share a target are roughly **3.7× more likely** to exceed a Tanimoto score of 0.5
(28.2% vs 7.6%). The signal is real but far from clean: the two distributions overlap heavily,
and most target-sharing pairs are *not* chemically similar. That is the motivation for the
bootstrap in the next step — single pairwise scores are too noisy to call an edge, so the
network is built on an aggregate statistic over whole ligand sets instead.

### The ligand-similarity network

Running the bootstrap over all 1,485 protein pairs and keeping those with *p* ≤ 0.05 gives a
network of **54 proteins and 287 edges** (density 0.20) that forms a single connected component.
Nodes are colored by indication: blood pressure (red), blood pressure + cholesterol (green),
blood pressure + diabetes (purple), all three (blue).

<p align="center">
  <img src="results/network.png" width="70%" alt="Protein similarity network">
</p>

Edges cluster strongly within indication groups, which is the expected sanity check: proteins
treated by the same class of drugs are reached by chemically similar molecules. The cross-group
edges are the interesting ones — they are where the method suggests shared binding chemistry
across therapeutic areas.

## Method

**Fingerprints and similarity.** Each drug is represented as a set of MACCS structural keys.
The chemical similarity of drugs *a* and *b* is the Tanimoto coefficient — the Jaccard index on
their fingerprint bit sets:

$$T(a, b) = \frac{|F_a \cap F_b|}{|F_a \cup F_b|}$$

**Ligand-set summary statistic.** For two proteins with ligand sets *A* and *B*, similarity is
summarized by the total of all cross-set Tanimoto scores above a 0.5 threshold:

$$T_{\text{summary}}(A, B) = \sum_{a \in A} \sum_{b \in B} T(a, b) \cdot \mathbf{1}\left[ T(a, b) > 0.5 \right]$$

Thresholding matters. Without it, the statistic is dominated by the long tail of low scores that
every pair of large ligand sets accumulates, so it measures set size rather than chemical
similarity.

**Bootstrap significance.** T_summary grows with |A| and |B|, so there is no universal cutoff.
Instead each protein pair gets its own null distribution: draw *n* = 500 random ligand sets of the
same sizes from the full drug set (with replacement), recompute T_summary, and report

$$p = \frac{1}{n} \sum_{i=1}^{n} \mathbf{1}\left[ T^{(i)}_{\text{summary}} \geq T^{\text{obs}}_{\text{summary}} \right]$$

This is a one-sided empirical *p*-value conditioned on set size, which is what makes scores
comparable across protein pairs of very different ligand-set sizes. Protein pairs with *p* ≤ 0.05
become edges.

## Repository layout

```
chemo_utils.py    fingerprint/target lookups, Tanimoto, T_summary, bootstrap
tanimoto.py       all-pairs similarity + the three histograms
pvalue.py         bootstrap p-value for one protein pair
networkgen.py     p-values for all protein pairs -> network_edgelist.txt
plot_graph.py     renders the network, colored by indication
data/             drugs.csv (MACCS keys), targets.csv, protein_nodes.csv
results/          generated figures and edge list
```

## Usage

```bash
pip install -r requirements.txt
```

**All-pairs similarity** (writes one row per drug pair as `drug_a,drug_b,score,shares_target`,
plus the three histograms):

```bash
python3 tanimoto.py data/drugs.csv data/targets.csv output.csv
```

**p-value for a single protein pair** (`-n` iterations, `-r` random seed):

```bash
python3 pvalue.py data/drugs.csv data/targets.csv P21918 P18089
python3 pvalue.py -n 1000 -r 42 data/drugs.csv data/targets.csv P21918 P18089
```

**Build and draw the network:**

```bash
python3 networkgen.py data/drugs.csv data/targets.csv data/protein_nodes.csv
python3 plot_graph.py network_edgelist.txt data/protein_nodes.csv network.png
```

Results are reproducible: the bootstrap seeds NumPy's generator (default 214) before sampling.
`networkgen.py` is the slow step — 1,485 protein pairs × 500 bootstrap iterations, each requiring
a full cross-product of Tanimoto computations.

## Data

- `drugs.csv` — 1,068 drugs with DrugBank IDs, generic names, and MACCS structural keys.
- `targets.csv` — 3,259 drug–target pairs over 1,099 UniProt accessions.
- `protein_nodes.csv` — the 55 proteins used as network nodes, annotated with the indications
  (blood pressure, cholesterol, diabetes) their drugs treat.

Drug and target data derive from [DrugBank](https://go.drugbank.com/); protein identifiers are
[UniProt](https://www.uniprot.org/) accessions.

## License

MIT — see [LICENSE](LICENSE).
