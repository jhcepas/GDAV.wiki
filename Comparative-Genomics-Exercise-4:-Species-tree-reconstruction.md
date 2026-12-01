# Species tree reconstruction: gene trees, supermatrix and ASTRAL

| | |
|---|---|
| **When** | After session 5 (Phylogenomics: gene trees vs. species trees) |
| **Time** | ~60 min, in pairs |
| **You need** | MAFFT, IQ-TREE 3, ASTRAL (ASTER package) and the Python library ete4 (see Setup) |
| **You will learn** | Why gene trees disagree, and how concatenation and summary (coalescent) methods combine them |

## The case

You study a newly discovered genus of extremophilic bacteria, *Thermophilus*: four closely related species
(**A, B, C, D**) and a known external species (**E**) to root the trees. Which of the three species A, B and C
are sisters is under debate:

| Hypothesis | Sister species |
|---|---|
| H1 | A and B |
| H2 | A and C |
| H3 | B and C |

Your colleagues used a clustering-based orthology method and sent you **5 families of single-copy orthologs**
(one protein per species). You will build the species tree in three ways: **gene by gene**, **supermatrix**
(concatenation) and **coalescent summary method** (ASTRAL).

---

## Setup

> **On the course server everything is installed:** `micromamba activate gdav` and go to step 2.

**1. Install the programs** in your own conda environment (Linux, macOS, or Windows with WSL):

```bash
conda activate <your_env>
conda install -c conda-forge -c bioconda mafft "iqtree>=3" aster ete4 brotli-python
mafft --version; iqtree3 --version; astral -h | head -3; python3 -c "import ete4"
```

**2. Get the data**

```bash
git clone https://github.com/jhcepas/GDAV.git          # or `git -C GDAV pull` if you already have it
EX=GDAV/exercises/species_tree
cp $EX/data/gene*.faa .
grep '>' gene1.faa
```

Every file has one protein per species: `Species_A` ... `Species_D` and `Species_E_Outgroup`.

**Helper scripts** in `$EX`:

| Script | What it does |
|---|---|
| `rooted_tree.py tree.nwk` | roots the tree on `Species_E_Outgroup` (ete4) and draws it as text with the support values (`--dist`: branch lengths) |
| `concat_alignments.py gene*.aln` | joins alignments into one supermatrix, matching sequences by species name |

---

## Part A. One tree per gene

**Do:** align each gene and infer its maximum-likelihood tree (LG model, 1000 ultrafast bootstraps).

```bash
for i in 1 2 3 4 5; do
    mafft --auto gene$i.faa > gene$i.faa.aln
    iqtree3 -s gene$i.faa.aln -m LG -B 1000 --seed 12345 -T 1
done
for i in 1 2 3 4 5; do echo "gene $i"; python3 $EX/rooted_tree.py gene$i.faa.aln.treefile; done
```

1. Which hypothesis (H1, H2, H3) does each gene support? How well supported is each A-B-C node?
2. If you had sequenced only **gene 3**, what would you have concluded about *Thermophilus*?
3. Five genes, five well-supported trees, three different answers. Which causes of incongruence from session 5
   could explain it? Which can you rule out from what you see (support, branch lengths, one copy per species)?

---

## Part B. Supermatrix (concatenation)

```bash
python3 $EX/concat_alignments.py gene*.faa.aln > supermatrix.faa      # gene boundaries are printed on screen
iqtree3 -s supermatrix.faa -m LG -B 1000 --seed 12345 -T 1
python3 $EX/rooted_tree.py supermatrix.faa.treefile
```

4. Which topology does the supermatrix recover, and with which support?
5. Why does concatenation give high support to one topology when 2 of the 5 genes contradict it?

---

## Part C. Summary methods: ASTRAL and consensus

Both methods start from the 5 gene trees:

```bash
cat gene*.faa.aln.treefile > all_newicks.txt

astral --input all_newicks.txt --output astral_tree.nw             # ASTRAL: coalescent (handles ILS)
python3 $EX/rooted_tree.py astral_tree.nw

iqtree3 -con -t all_newicks.txt                                      # majority-rule consensus
python3 $EX/rooted_tree.py all_newicks.txt.contree
```

> ASTRAL's support values are **local posterior probabilities** (0-1) computed from how many gene-tree
> quartets agree with each branch. The consensus value is the % of gene trees that contain the group.

6. Do ASTRAL and the consensus recover the same topology as the supermatrix?
7. Compare the support for the A-B-C node: supermatrix vs ASTRAL vs consensus. What does each number measure,
   and which one would you report in a paper?

---

## Closing question: the anomaly zone

Imagine a very large ancestral population and very fast speciations (strong ILS). Then the **most frequent gene
tree can differ from the species tree** (the *anomaly zone*). In that case, which method is theoretically more
robust, **concatenation** or **ASTRAL**? Why?

---

<sub>**Files and versions.** `data/gene1-5.faa`: five single-copy ortholog families (fictional genus). Results on
this page were checked with MAFFT 7.526, IQ-TREE 3.1.4, ASTRAL-IV (ASTER 1.25) and ete4 4.4.0. Other versions can
change support values slightly; the conclusions should not change.</sub>
