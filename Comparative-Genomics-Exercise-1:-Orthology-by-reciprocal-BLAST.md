# Orthology by reciprocal BLAST

*Practical after session 2 (Homology). About 50 min, in pairs.*

You are working on the **African elephant** genome (*Loxodonta africana*). One elephant protein,
[G3T0S8](https://www.uniprot.org/uniprotkb/G3T0S8) in UniProt, is called only *"Biopterin-dependent aromatic
amino acid hydroxylase family profile domain-containing protein"*: a domain name, not a gene name. Your
collaborators study serotonin in elephants and need to know **which human gene it corresponds to**. Humans
have four genes of this family, and they do very different things:

| Human gene | Enzyme | Reaction (rate-limiting step of...) | Where |
|---|---|---|---|
| **TPH1** | tryptophan hydroxylase 1 | Trp → 5-hydroxy-Trp (serotonin, melatonin) | gut, pineal gland |
| **TPH2** | tryptophan hydroxylase 2 | Trp → 5-hydroxy-Trp (serotonin) | brain (serotonergic neurons) |
| **TH** | tyrosine hydroxylase | Tyr → L-DOPA (dopamine, noradrenaline, adrenaline) | brain, adrenal gland |
| **PAH** | phenylalanine hydroxylase | Phe → Tyr | liver (mutated in phenylketonuria) |

You only have BLAST and four proteomes: **human**, **elephant**, **zebrafish** (*Danio rerio*) and the
tunicate ***Ciona*** (a chordate without vertebrae, outside the vertebrates).

## Setup

**Where to work.** The course server has BLAST+ installed (access details in Moodle). You can also run
it on your laptop with [BLAST+](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) (any 2.1x
version).

```bash
mkdir -p ~/compgenomics_ex1 && cd ~/compgenomics_ex1
git clone https://github.com/jhcepas/GDAV.git          # or `git pull` if you already have it
ls GDAV/exercises/orthology_brh/ GDAV/exercises/orthology_brh/queries/
```

**The data.** `4proteomes.faa` contains the four proteomes from **Ensembl release 116**, **one protein per
gene** (the Ensembl canonical isoform). Every sequence name has three fields:
`SPECIES|gene_symbol|protein_id`, for example `HUMAN|TPH1|ENSP00000508368`. Species codes:
`HUMAN`, `LOXAF` (elephant), `DANRE` (zebrafish), `CIOIN` (*Ciona*). Genes without an official symbol
carry their Ensembl gene ID instead (e.g. `LOXAF|ENSLAFG00000007862|ENSLAFP00000006601`, which is G3T0S8).

The file comes with the repository, compressed (`data/4proteomes.faa.gz`, 25 MB). Uncompress a copy into
your working folder, keeping the original:

```bash
gunzip -c GDAV/exercises/orthology_brh/data/4proteomes.faa.gz > 4proteomes.faa
cp GDAV/exercises/orthology_brh/queries/*.faa .
grep -c '>' 4proteomes.faa                    # 82853 proteins
```

(Without git you can download the `.gz` and the `queries/` files from the
[repository folder](https://github.com/jhcepas/GDAV/tree/master/exercises/orthology_brh). If you only have
the small file `aaah_family.faa`, with all members of this family in the four species plus a few unrelated
proteins, copy it as `4proteomes.faa` and run every command unchanged: you get the same hits, only the
E-values change, see the optional part. How the data were built from Ensembl: `get_data.sh` and the README
of the folder; you do not need to run it.)

Each sequence is on a single line, so `grep -A 1 'HUMAN|TPH1|' 4proteomes.faa` prints its header and
sequence.

## Before you start: best reciprocal hits (BRH)

A BLAST search tells you which proteins are **similar** (and, with a good E-value, **homologous**). It does
not tell you which homolog is the **ortholog**: the one that comes from the same gene in the last common
ancestor of the two species (session 2).

The simplest shortcut is the **best reciprocal hit** (also called *reciprocal best hit*):

> Protein *a* (species A) and protein *b* (species B) are best reciprocal hits if *b* is the best hit of *a*
> among all proteins of B, **and** *a* is the best hit of *b* among all proteins of A.

- **Why reciprocal?** A one-way best hit always exists, even when the true ortholog was lost or is missing
  from the genome: the best remaining hit is then a paralog. Asking for the hit in both directions removes
  many of these false calls.
- **What it assumes**: that, among all homologs, the ortholog is the most similar one; that each species
  has (at most) one copy; and that both proteins are complete and correctly predicted.
- **"Best"** = highest **bit score** (equivalently, lowest E-value within one search). Percent identity is
  not used to rank: 95% identity over 30 residues is weaker evidence than 75% over 400. In this exercise you
  will discover when these assumptions fail.

BLAST output format used throughout:

```bash
FMT="6 qseqid sseqid pident length qlen slen evalue bitscore"
```

Coverage is not reported by these columns: compute it as `length / qlen` (query coverage) and
`length / slen` (subject coverage). The helper `coverage.py` does it for you and can also keep the best hit
per species (it removes the self-hit):

```bash
python3 GDAV/exercises/orthology_brh/coverage.py hits.tsv           # all hits + qcov% and scov%
python3 GDAV/exercises/orthology_brh/coverage.py hits.tsv --best    # best hit per species
```

(Coverage can exceed 100% by a few points: the alignment length includes gaps.)

### Step 0. Make the BLAST database

```bash
makeblastdb -dbtype prot -in 4proteomes.faa -out 4proteomes.blastdb
```

## Goal 1. Who is G3T0S8 in human? (~15 min)

**1.1 Forward search.** Search the elephant protein against the four proteomes:

```bash
blastp -task blastp -query LOXAF_G3T0S8.faa -db 4proteomes.blastdb \
       -evalue 0.001 -outfmt "$FMT" > G3T0S8.tsv
python3 GDAV/exercises/orthology_brh/coverage.py G3T0S8.tsv
```

1. How many significant hits are there, and how many in human? Are all of them homologs of G3T0S8? What
   does that tell you about the size of this family in vertebrates?
2. Which is the best human hit? How much better is it than the second best human hit (bit score,
   identity)?
3. Look at `qlen`, `slen` and the coverage columns. Is anything odd about G3T0S8 itself?

**1.2 Reverse search.** Extract the best human hit and search it back:

```bash
grep -A 1 'HUMAN|<symbol>|' 4proteomes.faa > best_human_hit.faa
blastp -task blastp -query best_human_hit.faa -db 4proteomes.blastdb \
       -evalue 0.001 -outfmt "$FMT" > best_human_hit.tsv
grep LOXAF best_human_hit.tsv | python3 GDAV/exercises/orthology_brh/coverage.py -
```

4. Which is the best **elephant** hit of the human protein? Is G3T0S8 a best reciprocal hit of it?
5. Compare the elephant hits: bit score, identity, coverage of the query and of the subject. Why does a
   protein with ~73% identity beat one with ~95% identity in bit score?
6. One more elephant protein aligns with very high identity but low coverage. Where do G3T0S8 and that
   protein align on the human protein? Find out with:
   ```bash
   blastp -task blastp -query best_human_hit.faa -db 4proteomes.blastdb -evalue 0.001 \
          -outfmt "6 sseqid pident qstart qend sstart send" | grep LOXAF
   ```
   What do you think happened to this gene in the elephant genome assembly?
7. **Decision.** Your collaborators ask: *"is G3T0S8 the elephant TPH1, TPH2, or something else?"* What do
   you answer, and how sure are you? Would you have given the same answer if you had applied BRH blindly?
   What would you check in the elephant genome to be sure?
8. **Check it.** The proteomes come from the 2009 elephant assembly. Search *Loxodonta africana* TPH1 in
   [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/?term=TPH1+Loxodonta+africana), which also annotates the
   recent chromosome-level assembly. How many genes, exons and amino acids does TPH1 have there? Was the
   gene really split, or was it the assembly?

## Goal 2. Zebrafish has two TPH1 (~12 min)

Teleost fishes, like the zebrafish, went through an extra **whole-genome duplication** (the teleost
genome duplication, more than 300 million years ago) after their lineage separated from ours.

```bash
blastp -task blastp -query DANRE_tph1a.faa -db 4proteomes.blastdb \
       -evalue 0.001 -outfmt "$FMT" > tph1a.tsv
python3 GDAV/exercises/orthology_brh/coverage.py tph1a.tsv --best
```

1. What is the best human hit of tph1a? Use the human TPH1 search of Goal 1 (or run it now) to check the
   reverse direction: is tph1a–TPH1 a best reciprocal hit?
2. Repeat the forward search with zebrafish **tph1b** (`grep -A 1 'DANRE|tph1b|' 4proteomes.faa > DANRE_tph1b.faa`).
   What is its best human hit? Is tph1b–TPH1 a best reciprocal hit?
3. So, according to BRH, tph1b has **no** human ortholog. Do you believe it? How are tph1a, tph1b and
   human TPH1 related (draw the duplication and the speciation)? Use the session 2 vocabulary
   (in-paralogs, co-orthologs, ohnologs).
4. Look at the bit scores of human TPH1 against tph1a and against tph1b. Would you trust the small
   difference between them to decide which one is "the real ortholog"? What property of BRH makes it miss
   one of the two?

## Goal 3. Homologs that are not orthologs (~10 min)

**3.1 Second hits.** Go back to `tph1a.tsv` and list all human hits:

```bash
grep HUMAN tph1a.tsv | python3 GDAV/exercises/orthology_brh/coverage.py -
```

1. All four human genes are significant hits of tph1a, with E-values below 1e-150. Are they all homologs?
   Are they all orthologs? Which ones are paralogs of tph1a, and when did each paralog arise (before or
   after the split between fish and mammals)?
2. A colleague writes in a paper: *"zebrafish tph1a shares 56% identity with human PAH and is therefore
   its ortholog"*. What is wrong with this reasoning?

**3.2 One gene in *Ciona*.** *Ciona* has a single tryptophan hydroxylase (`CIOIN|ENSCING00000003462|...`).

```bash
blastp -task blastp -query CIOIN_TPH.faa -db 4proteomes.blastdb \
       -evalue 0.001 -outfmt "$FMT" > CIOIN_TPH.tsv
grep HUMAN CIOIN_TPH.tsv | python3 GDAV/exercises/orthology_brh/coverage.py -
blastp -task blastp -query HUMAN_TPH2.faa -db 4proteomes.blastdb \
       -evalue 0.001 -outfmt "$FMT" > TPH2.tsv
grep -h CIOIN best_human_hit.tsv TPH2.tsv | python3 GDAV/exercises/orthology_brh/coverage.py -
```

3. What is the best human hit of the *Ciona* TPH? Is it a best reciprocal hit? By how much does it beat the
   second human hit?
4. What is the best *Ciona* hit of human TPH2? So BRH links *Ciona* TPH to TPH1 only. If TPH1 and TPH2
   arose by a duplication in early vertebrates, after the split from tunicates, what is the true
   orthology relationship between the *Ciona* gene and the two human genes? Would you write in a paper
   that the *Ciona* gene "is the TPH1 ortholog"?

**3.3 (Optional) A gene lost in mammals.** Zebrafish has two tyrosine hydroxylases, `th` and `th2`.
Search `th2` (extract it with `grep -A 1 'DANRE|th2|'`) and then human TH. Is `th2` a best reciprocal hit
of human TH? Its best human hit is TH: does that make it the TH ortholog? Think about what a one-way
best hit gives you when the true ortholog has been **lost** in one of the species.

## Optional. E-value depends on the database (~5 min)

```bash
makeblastdb -dbtype prot -in GDAV/exercises/orthology_brh/aaah_family.faa -out aaah_family.blastdb
blastp -task blastp -query LOXAF_G3T0S8.faa -db aaah_family.blastdb \
       -evalue 0.001 -outfmt "$FMT" > G3T0S8_family.tsv
head -3 G3T0S8.tsv G3T0S8_family.tsv
```

1. Compare the G3T0S8 → human TPH1 line in both searches. What changes and what does not? By what factor
   does the E-value change? Compare it with the ratio between the sizes of the two databases
   (`blastdbcmd -db <db> -info`).
2. Why would it be a mistake to compare E-values obtained in searches against different databases (for
   example, your result today vs. a result from a paper that searched UniProt)?

## Closing question

Write down, in two or three lines, the rule you would use to call orthologs from BLAST alone, and the three
situations of today where that rule failed or would have misled you. What extra information would
let you see **when** each duplication happened relative to the speciation events? (Session 3: molecular
phylogenetics. In Exercise 2 you will build the tree of this family.)

## Files and versions

- Proteomes: Ensembl **release 116** (human GRCh38, elephant loxAfr3, zebrafish GRCz11, *Ciona* KH), one
  canonical protein per gene, primary assembly only (`data/4proteomes.faa.gz`). How they were built
  (optional, to reproduce): `get_data.sh` and
  `build_proteome.py` in
  [`exercises/orthology_brh/`](https://github.com/jhcepas/GDAV/tree/master/exercises/orthology_brh) (see
  its README).
- Results in this page were obtained with BLAST+ 2.17.0. Other versions may give slightly different
  E-values and bit scores, but the same hits and conclusions.
- *Ciona* in Ensembl ("*Ciona intestinalis*", KH assembly) corresponds to the species now called
  *Ciona robusta*.
