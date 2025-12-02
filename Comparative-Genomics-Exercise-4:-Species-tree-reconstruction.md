You can use this environment in the GDAV server to avoid installing all dependencies:

```
eval "$(/home/miniforge3/bin/conda shell.bash hook)" && conda activate gdav23
```



## 1\. Introduction and Biological Context

In this exercise, you will analyze the proteomes of a newly discovered genus of extremophilic bacteria, *Thermophilus sp.*. The dataset consists of four closely related species (**Species A, B, C, and D**) and one known external species (**Species E**) used as an *outgroup* to root the tree.

**The Problem:**
There is a taxonomic debate regarding the evolutionary relationship between species **A, B, and C**. Previous morphological and biochemical studies have yielded contradictory results.

  * **Hypothesis 1:** **A and B** are sister species.
  * **Hypothesis 2:** **A and C** are sister species.
  * **Hypothesis 3:** **B and C** are sister species.

This incongruence is often caused by evolutionary events such as **Horizontal Gene Transfer (HGT)** or **Incomplete Lineage Sorting (ILS)**.

**Your Objective:**
You must reconstruct the phylogeny using three distinct strategies: **Individual Gene Analysis**, **Supermatrix** (Concatenation), and **Coalescence** (ASTRAL), to determine the most likely evolutionary history.

-----

## 2\. Dataset: Protein Sequences

Below are the sequences for 5 Single Copy Ortholog (SCO) genes.

**Instructions:**
Using a clustering-based orthology method, your colleagues have sent you a set of 5 gene families with one-to-one orthologs of the problem species and a known outgroup. Each gene family is saved a fasta file: 
```
/home/compgenomics/sp_tree/gene1.faa
/home/compgenomics/sp_tree/gene2.faa
(...)
/home/compgenomics/sp_tree/gene5.faa
```

-----

## 3\. Workflow Instructions

### Part A: Individual Analysis (Gene Trees)

**1. Multiple Sequence Alignment (MSA)**
Generate an alignment for the first gene. Repeat this step for all 5 genes (`gene1.faa` to `gene5.faa`).

  * *Command:*
    ```bash
    mafft --auto gene1.faa > gene1.faa.aln
    ```

**2. Tree Inference**
Infer the Maximum Likelihood (ML) tree for the alignment. We will force the `LG` model and perform 1000 ultrafast bootstraps. Repeat this for all 5 alignments.

  * *Command:*
    ```bash
    iqtree -s gene1.faa.aln -m LG -bb 1000
    ```
    *This generates a tree file named `gene1.faa.aln.treefile`.*

**3. Visualization and Rooting**
Use `ete3` to root the tree at the correct outgroup (*Species\_E\_Outgroup*) and visualize it directly in your terminal in text mode. Repeat for all 5 trees.

  * *Command:*
    ```bash
    ete3 mod --outgroup Species_E_Outgroup -t gene1.faa.aln.treefile | ete3 view --text
    ```
    *Note: Analyze the topology of A, B, and C in each output.*

### Part B: Supermatrix Approach (Concatenation)

**1. Concatenate Alignments**
Combine the 5 alignments into a single super-alignment file. We have provided a script in the resources folder to perform this task safely (ensuring species names match across files).

  * *Command:*
    ```bash
    python3 /home/compgenomics/sp_tree/concat_alignments.py gene*.faa.aln > supermatrix.faa
    ```

**2. Run Analysis**
Run the phylogenetic analysis on the concatenated file using the LG model.

  * *Command:*
    ```bash
    iqtree -s supermatrix.faa -m LG -bb 1000
    ```

**3. Visualization**
Root and view the resulting supermatrix tree.

  * *Command:*
    ```bash
    ete3 mod --outgroup Species_E_Outgroup -t supermatrix.faa.treefile | ete3 view --text
    ```


### Part C: Supertree & Coalescence Approaches

**1. Preparation**
Concatenate all 5 individual gene trees into a single file to serve as input for the consensus and coalescence tools.

  * *Command:*
    ```bash
    cat gene*.treefile > all_newicks.txt
    ```

**2. Method 1: Coalescence Method (ASTRAL)**
Run **ASTRAL** to estimate the species tree. This method accounts for Incomplete Lineage Sorting (ILS).

  * *Command:*
    ```bash
    astral --input all_newicks.txt --output astral_tree.nw
    ```
  * *Visualize the ASTRAL result (Rooting on Outgroup):*
    ```bash
    ete3 mod --outgroup Species_E_Outgroup -t astral_tree.nw | ete3 view --text
    ```

**3. Method 2: Majority Rule Consensus**
Use IQ-TREE to calculate the consensus tree from your set of gene trees.

  * *Command:*
    ```bash
    iqtree -con -t all_newicks.txt
    ```
    *This creates a file named `all_newicks.txt.contree`.*
  * *Visualize the Consensus result:*
    ```bash
    ete3 mod --outgroup Species_E_Outgroup -t all_newicks.txt.contree | ete3 view --text
    ```

-----

## 4\. Report Questions

Please answer the following questions in your final report:

**1. Discordance Analysis**

  * Compare the individual trees you viewed with `ete3`. Which topology do Genes 1, 2, and 5 support?
  * Which topology does Gene 3 support? Which topology does Gene 4 support?
  * If you had only sequenced **Gene 3**, what would have been your conclusion regarding the evolution of *Thermophilus*?

**2. Supermatrix Evaluation**

  * What is the topology of the concatenated tree?
  * Explain why the concatenation method was able to recover a specific topology with high support, even though 40% of the genes (2 out of 5) supported contradictory histories.

**3. Methodological Comparison (Consensus vs. ASTRAL)**

  * Compare the ascii outputs of `astral_tree.nw` and `all_newicks.txt.contree`. Did the ASTRAL tree topology differ from the Consensus tree?
  * Imagine a scenario where the ancestral population size was very large and speciation events occurred very rapidly (high ILS). In such a case, the "most common gene tree" might mathematically differ from the "true species tree" (a phenomenon known as the **Anomaly Zone**).
      * In the Anomaly Zone, which method is theoretically more robust: **Concatenation** or **ASTRAL**? Explain why.



