# Orthology by reciprocal BLAST

| | |
|---|---|
| **When** | After session 2 (Homology) |
| **Time** | ~50 min, in pairs |
| **You need** | BLAST+ in your conda environment: `conda install -c conda-forge -c bioconda blast` |
| **You will learn** | How to call orthologs with best reciprocal hits, and when that goes wrong |

## The case

The elephant protein [G3T0S8](https://www.uniprot.org/uniprotkb/G3T0S8) has only a domain name in UniProt.
Your collaborators study serotonin and ask you: **which human gene does it correspond to?**

Humans have four genes in this family:

| Human gene | Makes | Where |
|---|---|---|
| **TPH1** | serotonin | gut, pineal gland |
| **TPH2** | serotonin | brain |
| **TH** | dopamine | brain, adrenal gland |
| **PAH** | tyrosine (from phenylalanine) | liver |

You have BLAST and the proteomes of four species:

| Code | Species |
|---|---|
| `HUMAN` | human |
| `LOXAF` | African elephant |
| `DANRE` | zebrafish |
| `CIOIN` | *Ciona intestinalis*, a chordate without vertebrae |

---

## Setup

**1. Get the data and build the BLAST database**

```bash
git clone https://github.com/jhcepas/GDAV.git
cd GDAV/exercises/orthology_brh
gunzip -c data/4proteomes.faa.gz > 4proteomes.faa      # Ensembl 116, one protein per gene
makeblastdb -dbtype prot -in 4proteomes.faa -out 4proteomes.blastdb
```

**2. Define the output columns** (run this again if you open a new terminal)

```bash
FMT="6 sseqid pident length qlen slen qcovs qstart qend evalue bitscore"
```

| Column | Meaning |
|---|---|
| `sseqid` | hit name, as `SPECIES\|gene\|protein_id` |
| `pident` | % identity in the aligned region |
| `length` | alignment length |
| `qlen` / `slen` | length of the query / of the hit |
| `qcovs` | % of the query covered by the alignment |
| `qstart` / `qend` | where the alignment starts and ends on the query |
| `bitscore` | alignment score: **this is what "best hit" means** |

**3. Three commands you will reuse**

```bash
# search a query against the four proteomes
blastp -task blastp -query queries/LOXAF_G3T0S8.faa -db 4proteomes.blastdb -evalue 0.001 -outfmt "$FMT" > G3T0S8.tsv

# hits of one species (BLAST sorts them: the first line is the best hit)
grep HUMAN G3T0S8.tsv

# extract one sequence to use it as a new query
grep -A 1 'HUMAN|TPH1|' 4proteomes.faa > TPH1.faa
```

---

## Best reciprocal hits (BRH)

> Protein *a* (species A) and protein *b* (species B) are **best reciprocal hits** if
> *b* is the best hit of *a* in species B **and** *a* is the best hit of *b* in species A.

BRH is the simplest way to call orthologs. It silently assumes that:

1. the ortholog is the **most similar** homolog;
2. each species has **one copy** of the gene;
3. both proteins are **complete**.

Today you will test these three assumptions.

---

## Goal 1. Who is G3T0S8?

**Do:** search G3T0S8, take its best human hit, extract it and search it back against the four proteomes.

1. Which is the best human hit, and how far ahead of the second one is it (bit score)?
2. Compare `length`, `qlen` and `slen`. Is anything odd about G3T0S8?
3. Which is the best **elephant** hit of that human protein? Is it a BRH?
4. How can a protein with ~73% identity beat one with ~95% identity?
5. Another elephant protein aligns with very high identity but low coverage.
   - Where do the two elephant proteins align on the human one (`qstart`, `qend`)?
   - Look up *Loxodonta africana* TPH1 in
     [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/?term=TPH1+Loxodonta+africana), annotated on a recent
     assembly. Was the gene really split, or was it the 2009 assembly used by Ensembl?
6. What do you answer your collaborators? Would BRH applied blindly have given the same answer?

---

## Goal 2. Zebrafish has two TPH1

Teleost fishes went through an extra whole-genome duplication after their lineage separated from ours.

**Do:** search `queries/DANRE_tph1a.faa`, then extract `DANRE|tph1b|` and search it too.

1. Is `DANRE|tph1a` a BRH of human TPH1? And `DANRE|tph1b`?
2. On paper, draw the history of tph1a, tph1b and human TPH1 (one speciation, one duplication).
   - What is the relationship of each zebrafish gene to TPH1?
   - What does BRH miss, and why?

---

## Goal 3. Homologs that are not orthologs

1. tph1a hits all four human genes with E-values below 1e-150. Which are orthologs and which are paralogs?
   Does a tiny E-value tell you which?
2. *Ciona* has a single tryptophan hydroxylase (`queries/CIOIN_TPH.faa`).
   - Which human gene does BRH pair it with, and by what margin?
   - TPH1 and TPH2 arose by a duplication in early vertebrates. What is the true relationship of the
     *Ciona* gene to each of them?
3. *(Optional)* Search zebrafish `th2`. Its best human hit is TH: is it a BRH? Mammals lost TH2.
   What does a one-way best hit give you when the true ortholog has been lost?

---

## Optional. E-value and database size

Build a second database with only the 24 proteins of `aaah_family.faa` and search G3T0S8 against it:

```bash
makeblastdb -dbtype prot -in aaah_family.faa -out aaah.blastdb
blastp -task blastp -query queries/LOXAF_G3T0S8.faa -db aaah.blastdb -outfmt "$FMT" | grep 'HUMAN|TPH1|'
```

Which values change for the human TPH1 hit, which do not, and why?

---

## Closing question

Name the **three situations** where BRH misled you today. What extra information would tell you **when**
each duplication happened relative to the speciations? *(→ Session 3 and Exercise 2.)*

---

<sub>Data: Ensembl release 116 proteomes (human GRCh38, elephant loxAfr3, zebrafish GRCz11, *Ciona* KH),
one canonical protein per gene. How they were built: README of
[`exercises/orthology_brh/`](https://github.com/jhcepas/GDAV/tree/master/exercises/orthology_brh).
Results checked with BLAST+ 2.17.0.</sub>
