# Orthology from gene trees

*Goal 1 is the practical after session 3 (Molecular phylogenetics); Goal 2 after session 4 (Inferring
orthology). About 55 min each, in pairs.*

In Exercise 1 you tried to name the elephant protein G3T0S8 and the zebrafish TPH genes with best reciprocal
hits (BRH), and you found three situations where BRH misleads you: a gene split into fragments, a
duplication in one lineage (tph1a/tph1b; *Ciona* TPH vs TPH1/TPH2) and a gene lost in mammals (th2).
BLAST scores cannot tell you **when** a duplication happened relative to the speciation events. A gene tree
can. Today you build the trees of two gene families with the same four proteomes and read orthology from
them:

- **Goal 1**: the aromatic amino acid hydroxylases (TPH1, TPH2, TH, PAH), the family of Exercise 1.
- **Goal 2**: the p53 family (TP53, TP63, TP73), a tumour suppressor family with a story of its own.

## Setup

**Where to work.** Activate the course environment (see Moodle). You need BLAST+, MAFFT, IQ-TREE 3 and
Python 3. On your laptop you can install
[BLAST+](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/),
[MAFFT](https://mafft.cbrc.jp/alignment/software/) and
[IQ-TREE 3](https://iqtree.github.io/) (single binaries, no root needed). The IQ-TREE 3 program is called
`iqtree3`; if you only have IQ-TREE 2 (`iqtree2`), every option used here works the same.

```bash
mkdir -p ~/compgenomics_ex2 && cd ~/compgenomics_ex2
git clone https://github.com/jhcepas/GDAV.git          # or `cd GDAV && git pull && cd ..` if you already have it
ls GDAV/exercises/orthology_trees/ GDAV/exercises/orthology_trees/queries/
```

**The data** are the proteomes of Exercise 1 (Ensembl release 116, one canonical protein per gene; human,
elephant, zebrafish, *Ciona*), with names `SPECIES|gene_symbol|protein_id`:

```bash
gunzip -c GDAV/exercises/orthology_brh/data/4proteomes.faa.gz > 4proteomes.faa
cp GDAV/exercises/orthology_trees/queries/*.faa .
makeblastdb -dbtype prot -in 4proteomes.faa -out 4proteomes.blastdb
```

(If you still have `~/compgenomics_ex1/4proteomes.blastdb` you can use that database instead.)

**Helper scripts** (Python standard library only, in `GDAV/exercises/orthology_trees/`):

- `extract_hits.py hits.tsv 4proteomes.faa`: writes the sequences of all BLAST hits in FASTA.
- `root_tree.py tree.treefile`: roots a tree (midpoint by default, or `--outgroup`) and draws it in the
  terminal with the support values. `--unrooted` draws it without re-rooting, `-o file.nwk` saves the
  rooted tree, `--dist` adds the branch lengths.

To save typing:

```bash
FMT="6 qseqid sseqid pident length qlen slen evalue bitscore"
EX=GDAV/exercises/orthology_trees
```

## Goal 1. The tree of the TPH family (~55 min, after session 3)

**Before you start (2 min, on paper).** From what you learned in Exercise 1, draw the tree you expect for
TPH1, TPH2, TH and PAH in human, elephant, zebrafish and *Ciona*. Where do you expect tph1a and tph1b?
Keep the drawing: you will compare it with the real tree.

### 1.1 Find the homologs

```bash
blastp -task blastp -query HUMAN_TPH2.faa -db 4proteomes.blastdb \
       -evalue 0.001 -outfmt "$FMT" > TPH2_homologs.tsv
cut -f2 TPH2_homologs.tsv
```

1. How many homologs did you find? Is any member of the family of Exercise 1 missing?

### 1.2 Extract the sequences and align them

```bash
python3 $EX/extract_hits.py TPH2_homologs.tsv 4proteomes.faa > TPH2_homologs.faa
mafft --auto TPH2_homologs.faa > TPH2_homologs.aln
```

`--auto` lets MAFFT choose the strategy by the size of the data (read the screen: which one did it use?).

2. Open `TPH2_homologs.aln` (`less -S`). What is the main difference with the FASTA input? How long is the
   alignment (all sequences now have the same length) compared to the proteins (444-500 aa)?
3. Find the two elephant fragments of Exercise 1 (`ENSLAFG00000007862` = G3T0S8, and
   `ENSLAFG00000030056`). Which part of the alignment does each one cover? Do they overlap? What will a
   tree program be able to say about how these two fragments are related to each other?

### 1.3 Infer the tree with IQ-TREE

```bash
iqtree3 -s TPH2_homologs.aln -m MFP -B 1000 --seed 12345 -T 1
```

- `-m MFP`: ModelFinder tests the substitution models and keeps the best one (BIC).
- `-B 1000`: 1000 ultrafast bootstrap replicates (UFBoot) to measure support.
- `--seed 12345 -T 1`: fixed random seed and one thread, so that everybody gets the same tree.

It takes about 30 s. The tree is in `TPH2_homologs.aln.treefile` (Newick); the report in
`TPH2_homologs.aln.iqtree`.

4. Which model was chosen (`grep "Best-fit model" TPH2_homologs.aln.iqtree`)? Look at the table
   *List of models sorted by BIC scores* in the `.iqtree` file: how much worse is plain `LG+G4`, the
   model used in this exercise in previous years? The chosen model has an insect in its name: does that
   mean something is wrong with our vertebrate proteins?
5. IQ-TREE warned that some sequences have more than 50% gaps. Which ones, and why?

### 1.4 Look at the tree, unrooted

```bash
python3 $EX/root_tree.py TPH2_homologs.aln.treefile --unrooted
```

The numbers at the internal nodes are UFBoot support values (%). A clade with **UFBoot ≥ 95** is
considered well supported (lower values mean "do not trust this grouping yet").

6. IQ-TREE drew the tree from the first sequence of the alignment. Is this tree rooted? Can you say, from
   this drawing, whether TPH2 is "older" than TPH1?

### 1.5 Root the tree: outgroup vs midpoint

To read duplications and speciations you need a root. Two options from session 3:

```bash
# outgroup: the TH and PAH genes (paralogs that split from TPH long before vertebrates)
python3 $EX/root_tree.py TPH2_homologs.aln.treefile \
        --outgroup 'TH,th,PAH,pah,ENSCING00000006533' -o TPH_outgroup.nwk
# midpoint: halfway along the longest path between two leaves
python3 $EX/root_tree.py TPH2_homologs.aln.treefile --dist -o TPH_midpoint.nwk
```

(`ENSCING00000006533` is the *Ciona* PAH-like gene of Exercise 1, which has no gene symbol. The two branches
just below the root show the same support value: in the unrooted tree they are one single branch.)

7. Why is it legitimate to use TH and PAH as the outgroup of the TPH genes? What would you need to root the
   **whole** family (TH vs PAH vs TPH)?
8. Midpoint: which two leaves define the longest path (first lines of the output)? Look at their branch
   lengths with `--dist`. What do these two sequences have in common, and why are their branches so long?
9. Compare the two rooted trees. Do they agree on the history of the TPH genes? Do they agree on the
   order of the TH, PAH and TPH splits? Which assumption of midpoint rooting could fail here?

### 1.6 Read orthology from the tree

Use the outgroup-rooted tree for the TPH genes. For every internal node ask: do the two sides share a
species (**duplication**) or not (**speciation**)?

10. What is the evolutionary relationship between `DANRE|tph1a` and `DANRE|tph1b`? When did the event that
    separated them happen? Is the node well supported? (Compare with your answer in Exercise 1.)
11. What is the relationship between human `TPH1` and `TPH2`? Did their duplication happen before or after
    the split between fish and mammals? Before or after the split from *Ciona*?
12. What are the zebrafish ortholog(s) of human TPH1? And of human TPH2? Which kind of orthology
    (one-to-one, one-to-many) is each?
13. Where is the *Ciona* TPH? What is its relationship with human TPH1 and TPH2? How much support does its
    position have? In Exercise 1, BRH paired it with TPH1 only: does the tree agree? Imagine instead that
    *Ciona* TPH were inside the TPH1 clade: what would that imply about when TPH1/TPH2 duplicated, and
    about *Ciona*?
14. Where are the two elephant fragments? According to the species rule, the node joining
    `LOXAF|ENSLAFG00000007862` with (human TPH1 + `LOXAF|ENSLAFG00000030056`) is a duplication in the
    elephant. Do you believe it? Look at its support and at your answer to question 3.
15. How many duplication events can you identify in the whole tree? List them and date each one roughly
    (before bilaterians? early vertebrates? teleost fishes? elephant?). Which ones are real?
16. How many orthologous groups can you define **at the level of bony vertebrates** (zebrafish + mammals)?
    And at the level of **chordates** (including *Ciona*)?
17. Compare with the tree you drew at the start. What did you get right, and what surprised you?

Optional: open `TPH_outgroup.nwk` in [iTOL](https://itol.embl.de) (Upload, paste the tree) to see it with
branch lengths.

## Goal 2. The p53 family (~55 min, after session 4)

p53 (gene *TP53*) is "the guardian of the genome": it stops the cell cycle or triggers apoptosis after DNA
damage, and it is mutated in about half of human cancers. Humans have two relatives, TP63 and TP73.

**Prediction (1 min).** How many genes of this family do you expect in each of the four species? Write it
down.

Repeat the protocol of Goal 1 with the human TP53 protein:

```bash
blastp -task blastp -query HUMAN_TP53.faa -db 4proteomes.blastdb \
       -evalue 0.001 -outfmt "$FMT" > TP53_homologs.tsv
python3 $EX/extract_hits.py TP53_homologs.tsv 4proteomes.faa > TP53_homologs.faa
mafft --auto TP53_homologs.faa > TP53_homologs.aln
iqtree3 -s TP53_homologs.aln -m MFP -B 1000 --seed 12345 -T 1          # ~1 min
python3 $EX/root_tree.py TP53_homologs.aln.treefile -o TP53_midpoint.nwk
```

(If you cannot run MAFFT or IQ-TREE, the alignments and trees are in `GDAV/exercises/orthology_trees/backup/`.)

### 2.1 The homologs

1. How many homologs per species? Compare with your prediction. Anything unusual?
2. IQ-TREE warns that 14 sequences have more than 50% gaps. Which ones? Look at the lengths
   (`awk '/^>/{n=$0; next}{print length($0), n}' TP53_homologs.faa`): what do TP63 and TP73 have that TP53
   lacks?

### 2.2 Duplications, speciations and orthologous groups

3. Label every internal node of the midpoint-rooted tree as duplication (D) or speciation (S) with the
   species-overlap rule. How many duplications are there? When did each one happen?
4. *Ciona* has two genes (`p53/p73-a` and `ENSCING00000002175`). Did they arise before or after the split
   from vertebrates? What is their orthology relationship with human TP53, TP63 and TP73 (one-to-one,
   one-to-many, many-to-many)?
5. How many orthologous groups do you find at the level of bony vertebrates? And at the level of chordates?
6. What is the orthology relationship between human TP53 and the elephant genes? Is there a one-to-one
   ortholog?

### 2.3 Anything unusual? (the elephant)

7. Look at the elephant part of the tree. How many copies are there, and how well supported is the order
   in which they duplicated (compare the UFBoot values with those of the TP63 and TP73 clades)? Which of
   the copies is the "original" TP53 gene, i.e. the one that shares the gene structure (several exons)
   with human TP53? Hint: Ensembl shows the canonical elephant TP53 (`ENSLAFG00000007483`) with 10 exons
   over ~5.6 kb, and `ENSLAFG00000027820` with 7 "exons" separated by "introns" of 1 to 12 bp over 1.1 kb.
8. The extra elephant copies are **retrogenes**: a TP53 mRNA was reverse-transcribed and inserted back into
   the genome, several times, so the copies have no introns. What do the 1-12 bp "introns" of the Ensembl
   gene models tell you about these copies? Would you call all of them "protein-coding TP53 genes" in a
   paper?
9. *Dilemma.* Elephants have a very low cancer mortality despite their size and life span (Peto's
   paradox). A journalist asks you: "is it because elephants have 12 p53 genes?". What can the tree tell
   you, and what can it **not** tell you? (A real study: Abegglen et al. 2015 *JAMA*; Sulak et al. 2016
   *eLife*.)

### 2.4 Trees vs BRH, rooting, and databases

10. Use BLAST as in Exercise 1 to find the best reciprocal hits of human TP53 in the elephant, and of the
    *Ciona* `p53/p73-a` gene in human:
    ```bash
    grep -A 1 -F 'CIOIN|p53/p73-a|' 4proteomes.faa > CIOIN_p53.faa
    blastp -task blastp -query CIOIN_p53.faa -db 4proteomes.blastdb -evalue 0.001 -outfmt "$FMT" \
           | python3 GDAV/exercises/orthology_brh/coverage.py - --best
    grep -A 1 'HUMAN|TP63|' 4proteomes.faa > HUMAN_TP63.faa
    blastp -task blastp -query HUMAN_TP63.faa -db 4proteomes.blastdb -evalue 0.001 -outfmt "$FMT" \
           | python3 GDAV/exercises/orthology_brh/coverage.py - --best
    ```
    Which human gene is the BRH of `p53/p73-a`? Write the "ortholog" BRH would report, and what the tree
    says. How many of the elephant TP53 genes would BRH have recovered?
11. Root the tree in two other ways and count the duplications again:
    ```bash
    python3 $EX/root_tree.py TP53_homologs.aln.treefile --outgroup 'TP63,tp63,TP73,tp73'
    python3 $EX/root_tree.py TP53_homologs.aln.treefile --outgroup 'ENSLAFG00000027820'
    ```
    Does the number of duplications change? Does any orthology conclusion change (look at *Ciona*)? Which
    root do you believe, and why? (You can also upload `TP53_midpoint.nwk` to [iTOL](https://itol.embl.de)
    and re-root it by clicking on a branch.)
12. Check your answers with a database (session 4): open the orthologues of human TP53 in Ensembl Compara
    ([ENSG00000141510](https://www.ensembl.org/Homo_sapiens/Gene/Compara_Ortholog?g=ENSG00000141510)) and
    look for the elephant, zebrafish and *Ciona* rows. Do the orthology types agree with your tree?

## Closing question

In two or three lines: what does a gene tree give you that BRH did not, and which **new** ways of being
wrong did today's trees show you? (Think of question 14 of Goal 1 and question 11 of Goal 2.)

## Files and versions

- Proteomes: Ensembl **release 116** (`GDAV/exercises/orthology_brh/data/4proteomes.faa.gz`, see Exercise 1).
- Queries: human TPH2 (ENSP00000329093) and human TP53 (ENSP00000269305, identical to UniProt P04637).
- Scripts, versions and checksums:
  [`exercises/orthology_trees/`](https://github.com/jhcepas/GDAV/tree/master/exercises/orthology_trees).
- Results in this page were obtained with BLAST+ 2.17.0, MAFFT 7.526 (`--auto` chose L-INS-i) and
  IQ-TREE 3.1.4 (`-m MFP -B 1000 --seed 12345 -T 1`). Other versions or another number of threads can give
  slightly different branch lengths and support values; the conclusions should not change. If one of your
  support values differs by a few points from your neighbour's, that is expected: UFBoot is a resampling
  method.
- *Ciona* in Ensembl ("*Ciona intestinalis*", KH assembly) corresponds to the species now called
  *Ciona robusta*.
