# Functional Annotation of Metagenomic Samples

## What are functional annotations?

Metagenomic samples do not only carry taxonomic information. Because we are sequencing all the DNA from the samples, we also recover the gene repertoire of the microbes. Knowing the functions of this genes (ie. building functional profiles) allows to understand the metabolic potential of the microbes in the sample (ie. "what they do"). 

After assembling reads into genomic bins , we predict genes with taxonomic annotation in order to know "who are they", we also need function annotations to know "what do they do" 

- To a microbiologist, function might refer to phenotypes that they study and observe in the lab, like antimicrobial resistance
- To a cell biologist, function might refer to the network of interactions in which the protein participates or to its locationin a certain cellular compartment
- To a biochemist, function refers to the metabolic process in which a protein is involved or to the reaction catalyzedby an enzyme


Hence, with functional annotations we could know following fucntional informations of target genomes:
- Proteins
    - Domains/Motifs
    - Signal peptides
    - Transmembrane regions
- Non-coding RNA
    - Ribosomes and tRNA
    - CRISPR
    - sRNA
- Operons
- Biological Roles
    - Pathways
    - Gene ontology
- Others
    - Antibiotic resistance
    - Virulence factors


```python

```

## Annotation approaches

### a) Ab initio

Takes advantage of intrinsic characteristicsthat a subset of genes/proteins all contain, based on protein strcutrual features. Hence Ab initio tools rely on highly conserved patterns found in functional motifs and domains

Proteins structure features
- IUPred (predict disorder regions)
- SignalP, LipoP, Phobius (predict signal peptides)
- TMHMM, Tmpred (predict Transmembrane domains) 
- etc..

```python

```

### b) Homology based

Homology based tools boil down to sequence comparisons by alignment, scanning against databases of known genes

- Prokka (designed for prokaryotic genomes, a complete annotations tookit)
- EggNOG-mapper (compare against eggNOG database to gain COG, KEGG, GO, Pfam/SMART information for Pathways and Ontology annotations (masively faster!!))
- Blast (compare sequence to databases of known genomic feature functions)
- Interproscan (compares against a high quality combined redundancy-free database)
- PfamScan (compare sequence to Pfam database using HMMER, to gain protein domain functional annotation)
- etc..

```python

```

#### Tool needed

- Prokka
- EggNOG-mapper 

## Guided Exercise

#### Annotation with Prokka

Now that we assembled the data into contigs the next natural step to do is annotation of the data, i.e. finding the genes and doing functional annotation of those. A range of programs are available for these tasks but here we will use PROKKA, which is essentially a pipeline comprising several open source bioinformatic tools and databases

PROKKA automates the process of locating open reading frames (ORFs) and RNA regions on contigs, translating ORFs to protein sequences, searching for protein homologs and producing standard output files. For gene finding and translation, PROKKA makes use of the program Prodigal. Homology searching (via BLAST and HMMER) is then performed using the translated protein sequences as queries against a set of public databases 
- Small
   - CARD database- continuously curated datbase of AMR genes
- Medium, Domain Specific
   - UniProt/Swiss-Prot, manually curated, non-reduntant
- Large- Protein Families
   - RefSeq
   - Pfam
   - TIGRFAMS
 - as well as custom databases that come with PROKKA.

```python
# enter your home diretory
cd
# run prokka
for x in /home/compgenomics/funtional_annotation/*.fna; do prokka --kingdom Bacteria --prefix `basename $x` --outdir ./prokka_output/`basename $x`.prokka $x; done
```

##### PROKKA produces several types of output, such as:

- .faa, Amino Acid sequence translated from CDS
- .gff, a standardised, tab-delimited, format for genome annotations
- .gbk, a genbak file, which is a more detailed description of nucleotide sequences and the genes encoded in these.
- .txt, stats summary 


```python

```

##### Question: How many coding regions were found in TARA-RED-00089-Stage2 genome? 


```python

```

##### Question: How many of the coding regions were given an enzyme identifier in TARA-RED-00089-Stage2? Were all of them given a COG identifier?

In the downstream analyses we will quantify and compare the abundance of enzymes and metabolic pathways, as well as COGs in the different samples. In order to do this, we will first extract lists of the genes with enzyme and COG IDs from the GFF file


```bash
grep "eC_number=" TARA-RED-00089-Stage2.fna.gff | cut -f9 | cut -f1,2 -d ';'| sed 's/ID=//g'| sed 's/;eC_number=/\t/g' > TARA-RED-00089-Stage2.fna.gff.ec
```

Then we extract COG identifiers:


```bash
egrep "COG[0-9]{4}" TARA-RED-00089-Stage2.fna.gff |sed 's/ID=\(\w\+\).*\(COG[0-9]\+\).*/\1\t\2/g'| cut -f9,10 > TARA-RED-00089-Stage2.fna.gff.cog
```


```python

```

#### Annotation with EggNOG-mapper

After we gained protein sequences translated from Coding Regions, Prokka generated .gff which contains functinal annotation of each proteins/rna, such as COG information, Protein family, etc. But as you notice from the last exercise, those information are categorized and need secondary parse to the result. 

Therefore here we need to specifically annotate the proteins in order to gain more information in downstream analysis, such as COG, KEGG pathway, GO annoations, etc

EggNOG-mapper Tutorial https://github.com/eggnogdb/eggnog-mapper/wiki/eggNOG-mapper-v2-*refactor*

#### Execute eggnog-mapper on our sample


```python
emapper.py -i prokka_output/TARA-RED-00089-Stage2.fna.prokka/TARA-RED-00089-Stage2.fna.faa --output TARA-RED-00089-Stage2 -m diamond --cpu 6 --override
```


```python

```

##### Output files

- Seed orthologs (prefix.seed_orthologs) file, a file with the results from the search phase. Therefore, each row represents a query hit against a target eggNOG sequence.
- Annotations (prefix.annotations) file, a file with the results from the annotation phase. Therefore, each row represents the annotation reported for a given query.
- Orthologs (prefix.orthologs) file, a file with the list of orthologs found for each query. This file is created only if using the --report_orthologs option.
- HMM hits (prefix.hmm_hits) file, a file with the results from the search phase, using hmm_mapper or emapper -m hmmer, which reports query-HMM target pairs, including the e-value and score of the hit, the starting and ending positions of the hit, as well as the query covered by the alignment to the HMM hit.


```python

```

#### Annotations file fields

* 1	query_name
* 2	seed_eggNOG_ortholog
* 3	seed_ortholog_evalue
* 4	seed_ortholog_score
* 5	eggNOG OGs
* 6	narr_og_name
* 7	narr_og_cat
* 8	narr_og_desc
* 9	best_og_name
* 10	best_og_cat
* 11	best_og_desc
* 12	Preferred_name
* 13	GOs
* 14	EC
* 15	KEGG_ko
* 16	KEGG_Pathway
* 17	KEGG_Module
* 18	KEGG_Reaction
* 19	KEGG_rclass
* 20	BRITE
* 21	KEGG_TC
* 22	CAZy
* 23	BiGG_Reaction
* 24	PFAMs


```python

```

#### Question: How many of the coding regions were given an enzyme identifier in TARA-RED-00089-Stage2 from eggnog-mapper annotations? which protein has the most GO and KEGG annotations? 


```python

```

### Enrichment analysis


```python

```

### Data Reference
Graham, E.D., Tully, B.J. Marine Dadabacteria exhibit genome streamlining and phototrophy-driven niche partitioning. ISME J (2020). https://doi.org/10.1038/s41396-020-00834-5