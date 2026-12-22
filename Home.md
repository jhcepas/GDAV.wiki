# Practical sessions

## Comparative Genomics (2026/27)

Each exercise is listed in the order it is done during the course.

### Reading genomes in the light of evolution

- **[Annotation detective](Annotation-detective)** — Trace where a protein's name actually comes from, and
  decide how much of a database annotation you would be willing to write in your own paper.
- **[Orthology by reciprocal BLAST](Orthology-by-reciprocal-BLAST)** — Call orthologs with best reciprocal
  hits on real proteomes, and find the three situations where that criterion misleads you.
- **[Orthology from gene trees](Orthology-from-gene-trees)** — Build a gene tree, root it, and read
  duplications, speciations and orthologs directly from its topology.
- **[Species tree reconstruction](Species-tree-reconstruction)** — Find out why gene trees disagree, and
  compare what concatenation and coalescent methods make of the disagreement.

### Function, structure and the unknown

- **[Remote homology by structure](Remote-homology-by-structure)** — Judge the confidence of a predicted
  structure, then find homologs that sequence search cannot reach.
- **[Unknown microbial sequences from metagenomes](Unknown-microbial-sequences-from-metagenomes)** — Two
  uncharacterised proteins with no name and no organism: work out what they are, and what your evidence
  does not establish.
- **[Functional annotation of unknown sequences](Functional-annotation-of-unknown-sequences)** — Combine
  online resources to say what a protein is, where it comes from, and how sure you are.

### Metagenomics

- **[Taxonomic profiling of metagenomes](Taxonomic-profiling-of-metagenomes)** — Run a marker-gene
  profiler, read its output, and work out what a taxonomic profile can and cannot tell you.
- **[Comparing microbial communities](Comparing-microbial-communities)** — Measure diversity between two
  groups of samples, and discover that the obvious test for "which species differ" gets it badly wrong.
- **[From reads to MAGs](From-reads-to-MAGs)** — Run a shotgun pipeline end to end, from quality control to
  reconstructed genomes, measuring at every step how much of a known truth you recovered.

## Software

Install the tools in your own conda environment — each page says how — or use the shared environments on the
course server:

| Environment | For |
|---|---|
| `gdav` | BLAST, MAFFT, IQ-TREE, ete4 (the orthology and phylogeny exercises) |
| `structures` | HMMER, BLAST+, Foldseek, TM-align |
| `metagenomics` | mOTUs 4.1, bwa, vsearch, seqkit |
| `commstats` | R, ALDEx2, vegan |
| `metapipe` | fastqc, fastp, megahit, prodigal, kraken2, metabat2, checkm2 |

```bash
micromamba activate <environment>
```
