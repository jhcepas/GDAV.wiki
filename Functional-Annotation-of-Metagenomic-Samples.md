> **⚠️ 2025/26 VERSION — not yet updated** for this year's course (old server paths and environments). It will be updated before its session: do not start it yet.

# Functional Annotation of Metagenomic Samples

## What are functional annotations?

We can extract more than just taxonomical information from metagenomic
samples. Since we are sequencing all the DNA in them, we can also
recover the gene repertoire of the species, and from them their
functions.

We need first to assemble the reads into contigs (we already did this
with `plass` in the previous session), and later run gene predictions
on the contigs. After calculating the set of genes present in a
sample, we can start gathering insights about their function.

Knowing the functions of these genes (i.e. building functional
profiles) allows us to understand the metabolic potential of microbes
in a sample (i.e. "what they do").

## Annotation approaches

There are two main types of gene annotation approaches. The most
widely used, and which provides better resolution, consists of
propagating the function of characterized genes to their homologs in
the sample -- if a gene from our sample is significantly similar to a
gene with known function, it will likely retain its function.

If a gene has no homolog with known function, a second approach for
understanding its possible role consists on running ab initio
predictions on the sequence.

### a) Homology based predictions

There are a number of tools which allow to scan the genes in you data
against databases of genes with known function. The most widely used
are:

- Prokka: it is a complete annotation tookit (also runs gene
  predictions). Prokka automates the process of locating open reading
  frames (ORFs) and RNA regions on contigs, translating ORFs to
  protein sequences, searching for protein homologs and producing
  standard output files. For gene finding and translation, Prokka
  makes use of the program Prodigal. Homology searching (via BLAST and
  HMMER) is then performed using the translated protein sequences as
  queries against a set of public databases
- CARD database: continuously curated datbase of AMR genes
- UniProt/Swiss-Pro: manually curated, non-reduntant
- RefSeq
- Pfam
- TIGRFAMS
- Custom Prokka databases
- EggNOG-mapper: maps genes against the eggNOG database and annotates
  genes with information from different sources (i.e. KEGG, OGs, ...).
  It runs fast and is scalable to metagenomes.


### a) Ab initio

When genes do not have known homologs, it is useful to get information
from their sequences, which give an idea of their possible role. There
are different software that allow to calculate different features from
proteins:

- IUPred: predicts disordered regions.
- SignalP, LipoP, Phobius: predict signal peptides, indicating whether the protein is targeted to the extracellular space.
- TMHMM, Tmpred: predicts transmembrane domains, indicating whether the protein is targeted to the membrane.


## Guided Exercise

#### Tool needed

- Prokka
- EggNOG-mapper

#### Annotation with Prokka

After assembling the reads into contigs, the next natural step to do
is the functional annotation of the data, i.e. finding the genes and
getting their functional annotation. For such purpose, here we will
use Prokka, which calculates gene predictions and subsequently
performs homology searches for functionally annotating the genes.

```bash
$ cd  # go to your home diretory
$ conda activate roary
$ # run prokka
$ for x in /home/compgenomics/funtional_annotation/*.fna; do \
      prokka --kingdom Bacteria --prefix `basename $x` \
             --outdir ./prokka_output/`basename $x`.prokka $x; \
  done
```

##### Prokka produces different output files, including:

- .faa, Amino Acid sequence translated from CDS
- .gff, a standardised, tab-delimited, format for genome annotations
- .gbk, a genbak file, which is a more detailed description of nucleotide sequences and the genes encoded in these.
- .txt, stats summary


##### Question: How many coding regions were found in TARA-RED-00089-Stage2 genome?


##### Question: How many of the coding regions were given an enzyme identifier in TARA-RED-00089-Stage2? Were all of them given a COG identifier?

In the downstream analyses we will quantify and compare the abundance
of enzymes, metabolic pathways, and COGs in the different samples. In
order to do this, we will first extract lists of the genes with enzyme
and COG IDs from the GFF file:


```bash
$ grep "eC_number=" TARA-RED-00089-Stage2.fna.gff | \
      cut -f9 | cut -f1,2 -d ';' | sed 's/ID=//g' | \
      sed 's/;eC_number=/\t/g' > TARA-RED-00089-Stage2.fna.gff.ec
```

Then we extract COG identifiers:

```bash
$ egrep "COG[0-9]{4}" TARA-RED-00089-Stage2.fna.gff | \
      sed 's/ID=\(\w\+\).*\(COG[0-9]\+\).*/\1\t\2/g'| \
      cut -f9,10 > TARA-RED-00089-Stage2.fna.gff.cog
```


#### Annotation with EggNOG-mapper

Prokka generated a .gff file which contains functional annotation of each protein/RNA, but, as you notice from the last exercise, that information is categorized and needs secondary parsing to get the results. To specifically annotate genes, it may be  more suited to use EggNOG-mapper (https://github.com/eggnogdb/eggnog-mapper/wiki/eggNOG-mapper-v2-*refactor*), which returns a tab-separated file with functional information gathered from different resources (more than Prokka).

#### Execute eggnog-mapper on our sample

```bash
$ emapper.py -i prokka_output/TARA-RED-00089-Stage2.fna.prokka/TARA-RED-00089-Stage2.fna.faa \
      --output TARA-RED-00089-Stage2 -m diamond --cpu 6 --override
```


##### Output files

- Seed orthologs (prefix.seed_orthologs) file, a file with the results from the search phase. Therefore, each row represents a query hit against a target eggNOG sequence.
- Annotations (prefix.annotations) file, a file with the results from the annotation phase. Therefore, each row represents the annotation reported for a given query.
- Orthologs (prefix.orthologs) file, a file with the list of orthologs found for each query. This file is created only if using the --report_orthologs option.
- HMM hits (prefix.hmm_hits) file, a file with the results from the search phase, using hmm_mapper or emapper -m hmmer, which reports query-HMM target pairs, including the e-value and score of the hit, the starting and ending positions of the hit, as well as the query covered by the alignment to the HMM hit.


#### Annotations file fields

* 1 query_name
* 2 seed_eggNOG_ortholog
* 3 seed_ortholog_evalue
* 4 seed_ortholog_score
* 5 eggNOG OGs
* 6 narr_og_name
* 7 narr_og_cat
* 8 narr_og_desc
* 9 best_og_name
* 10 best_og_cat
* 11 best_og_desc
* 12 Preferred_name
* 13 GOs
* 14 EC
* 15 KEGG_ko
* 16 KEGG_Pathway
* 17 KEGG_Module
* 18 KEGG_Reaction
* 19 KEGG_rclass
* 20 BRITE
* 21 KEGG_TC
* 22 CAZy
* 23 BiGG_Reaction
* 24 PFAMs


#### Question: How many of the coding regions were given an enzyme identifier in TARA-RED-00089-Stage2 from eggnog-mapper annotations? which protein has the most GO and KEGG annotations?
