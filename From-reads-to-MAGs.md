# Exercise 9. From reads to MAGs

| | |
|---|---|
| **Time** | ~75 min, in pairs (plus an optional part 7) |
| **You need** | The course server: `micromamba activate metapipe`; reads, databases and precomputed results are already there |
| **You will learn** | To run a shotgun metagenomics pipeline end to end on one sample, and to measure what each step recovers against a composition you actually know |

A greenhouse trial with tomato plants. Half of the plots were treated with a commercial
**biofertiliser** (condition `C0`); in the other half the treatment was not applied and a
**root disease** broke out (condition `C1`). Someone sequenced the rhizosphere soil of five
plots per condition: 400,000 Illumina PE150 read pairs each. You are the bioinformatician,
and the agronomist wants to know **what changed in the soil**.

There is one unusual thing about these samples: they are **simulated**. Twenty-six genomes
went in, at proportions that are written down in a file. So after every step you can ask the
question you can never ask with real data: *how much of the truth did I just recover?*

| Part | Tools | Question | Time |
|---|---|---|---|
| 1 | `fastqc`, `fastp` | is the run usable? what do we throw away? | 8 min |
| 2 | `motus` | who is in there, and how well do we see them? | 14 min |
| 3 | `megahit`, `seqkit` | what can you assemble, and what can you not? | 12 min |
| 4 | `prodigal` | genes on broken contigs, and one organism that does not read the genetic code like us | 10 min |
| 5 | `metabat2`, `checkm2`, `skani` | which genomes can we actually reconstruct? | 12 min |
| 6 | precomputed eggNOG | what changed between the two conditions? | 6 min |
| 7 | `bakta` | annotate the genome you just recovered (optional) | 10 min |

Parts 1 to 4 you run yourself on one sample. Parts 5 and 6 explore results that are already
computed: a co-assembly of the ten samples, its binning and its annotation do not fit in a class
(or in 10 GB of RAM). **Read part 2 before you start**: its first command takes four minutes and
only a few of you can run it at once, so you launch it and then do part 1 while it works.

Everything runs in the terminal, except the two QC reports of part 1, which are web pages.

## Set up (2 min)

```bash
micromamba activate metapipe                       # fastqc, fastp, megahit, prodigal, kraken2, ...
export P=/opt/gdav/data/metagenomics/pipeline      # reads, databases, precomputed results
export TRUTH=$P/truth                              # the real composition of the samples
mkdir -p ~/metapipe && cd ~/metapipe               # work here: $P is read-only
ls $P            # reads  truth  db  precomputed  scripts
```

`export` gives a short name to a long path: after it, `$P` means that directory. These names only
exist in the terminal where you typed them: **if you open a new terminal, run these lines again**.
You have **4 cores and 10 GB of RAM**: always pass `-t 2` / `--threads 2` unless the text says otherwise.

Pick one sample of each condition and keep them for the whole exercise:

```bash
export A=C0.R0        # healthy soil
export B=C1.R0        # diseased soil
```

## Part 1. Is the run usable? (8 min)

```bash
fastqc -t 2 --outdir . $P/reads/$A.1.fq.gz $P/reads/$A.2.fq.gz
fastp -i $P/reads/$A.1.fq.gz -I $P/reads/$A.2.fq.gz \
      -o $A.1.fq.gz -O $A.2.fq.gz -w 2 \
      --detect_adapter_for_pe --trim_poly_g --cut_tail \
      -j $A.fastp.json -h $A.fastp.html
```

Open `C0.R0.1_fastqc.html`, `C0.R0.2_fastqc.html` and `C0.R0.fastp.html` in your browser (copy them to your laptop
with `scp`, or open them from the shared folder your teacher gives you). A MultiQC report of all ten
samples is already made: `$P/precomputed/qc/multiqc_raw/multiqc_report.html`.

**Questions**

1. Look at *Per base sequence quality* for read 1 and read 2 of the same sample. Both come from the
   same fragments of DNA. Why is read 2 worse, and why does the quality fall along the read?
2. *Adapter Content* is flagged. What is an adapter doing **inside** a read? What does that tell you
   about the length of those DNA fragments? (`fastp`'s log says how many reads it trimmed.)
3. `fastp` discards very few reads here. Is that good news? Which of these would make you refuse to
   analyse a real run: 70 % duplicates, Q20 falling below 25 at cycle 60, 40 % adapter content?

## Part 2. Who is in there? (14 min)

**Start this first.** `motus` takes about 4 minutes on a full sample and only a few of you can run
it at a time, so launch it now and do part 1 while it works. Open a second terminal for part 1, or
run it in the background with `&`.

**mOTUs** maps the reads to ~10 universal single-copy **marker genes** and counts how many copies of
each it sees. Those markers are about 0.1 % of a genome, so mOTUs throws away almost all of your
data on purpose. In exchange it gets abundances that are corrected for genome size and comparable
between samples, and an explicit **unassigned** fraction for the organisms it cannot name. You met
it in [Taxonomic profiling of metagenomes](Taxonomic-profiling-of-metagenomes); here it runs against
its full database, 124,300 species.

```bash
micromamba deactivate && micromamba activate metagenomics
cd ~/metapipe

# gdav-motus is a wrapper that queues your run: one needs 9 GB of RAM
gdav-motus profile -f $P/reads/$A.1.fq.gz -r $P/reads/$A.2.fq.gz -n $A -t 2 -o $A.motus

micromamba deactivate && micromamba activate metapipe
grep -c . $A.motus                     # how many lines it reports at all
grep unassigned $A.motus
python3 $P/scripts/compare_profile.py $A.motus $A     # score it against the truth
```

`compare_profile.py` compares the profile with the composition that was actually simulated, and
prints what was found, what was missed and what was invented.

**Questions**

4. How many species were really in the sample, how many did mOTUs report, and how far off are the
   abundances? Would you have been able to tell a good profile from a bad one without the truth
   table?
5. Look at the third column of the profile: those are counts of marker-gene inserts, and they run
   from 2 to 15 per species. Work out roughly how many reads of this sample can possibly hit a
   marker gene at all. (The markers are ~10 kb of a 5 Mb genome, and part 3 will give you the depth
   per genome.) Is this sample deep enough for mOTUs, and what would you change to make it so?
6. Several lines say `Unknown Serratia`, `Unknown Azospirillum`, `Unknown Brevundimonas`: the genus
   is right and the species is not named. `compare_profile.py` scores those as misses *and* as
   false positives, which is harsh. What is mOTUs actually telling you with those lines, and why is
   that more honest than putting a species name on them?
7. The two *Candidatus* Gracilibacteria and the two fungi are missing, and they are missing for two
   different reasons. Work out which is which. Which of the two reasons would also apply to a real
   soil sample, and which one is a property of the tool? Keep this in mind for parts 3 and 5: the
   Gracilibacteria are the organisms this dataset reconstructs **best**.
8. Two species are reported under a name that is not in the truth table (*Neorhizobium rhizoryzae*,
   and NCBI now calls *Rhizobium tropici* *Martinezella tropici*). The script resolves them for you.
   What happened, and what does it mean for a table of abundances you published two years ago?

### The other way of counting: k-mers

A different family of profilers assigns **every read** by exact k-mer matching against a database of
whole genomes, instead of looking only at marker genes. `kraken2` does that, and `bracken` then
redistributes the reads that only got as far as a genus. It is fast and it uses all of your data,
and the price is that it will confidently name anything that shares k-mers with something in the
database. This same experiment was profiled against **PlusPFP** (~100 GB: all of RefSeq bacteria,
archaea, viruses, protozoa, fungi and plants), at two values of `--confidence`:

```bash
for c in 0.0 0.3; do
  echo -n "confidence $c -> species reported: "
  tail -n +2 $P/precomputed/_csic/04.taxonomic_profiling/kraken_braken_confidence_$c/bracken/${A}_report_species.txt | wc -l
  head -1 $P/precomputed/_csic/04.taxonomic_profiling/kraken_braken_confidence_$c/k2_reports/${A}_report.txt
done
```

9. The sample contains 23 species. Kraken2 reports **335** at `--confidence 0.0` and **30** at
   `0.3`. Where do the extra ones come from, and what does `--confidence` actually do? Which number
   would you put in a paper, and what would you have to say about the threshold?
10. Put the two approaches side by side. mOTUs reported a handful of taxa from 0.1 % of your reads;
    Kraken2 reported hundreds from all of them. Which failure would you rather explain to a
    reviewer: a species you missed, or a species you reported that was never there? Does the answer
    change if you are looking for a pathogen in a clinical sample?

## Part 3. What can you assemble? (12 min)

Assemble the whole sample. Predict first: this is 120 Mbp of sequence from a community of 23
genomes, none of which you have ever seen separately.

```bash
megahit -1 $A.1.fq.gz -2 $A.2.fq.gz -o asm -t 2 --min-contig-len 500 --k-list 27,47,67,87
seqkit stats -a asm/final.contigs.fa
```

This takes about **6 minutes**. Start it and read the questions while it runs.

**Questions**

11. How many contigs, what total length, what N50, what is the longest contig? A bacterial genome is
   5-7 Mb. How much of *one* genome did you reconstruct? Look at the GC content too, and keep it in
   mind for question 12: the rhizobia are around 60 % GC.
12. Before explaining it, work out the depth. The truth table and the genome sizes give it directly:

   ```bash
   python3 $P/scripts/expected_coverage.py $A 400000
   ```

   Which organism gets the most coverage, and why is it not the most abundant one? What coverage do
   you need to assemble a bacterial genome, roughly?
13. **What would happen if you had fewer reads?** Predict first, from the coverages you just
    computed: if the sequencing run had delivered 150,000 pairs instead of 400,000, would the
    assembly be about a third smaller, or something else? Write down your guess, then find out.
    It costs 16 seconds at 50,000 pairs.

    ```bash
    seqkit head -n 50000 $A.1.fq.gz -o small.1.fq.gz
    seqkit head -n 50000 $A.2.fq.gz -o small.2.fq.gz
    megahit -1 small.1.fq.gz -2 small.2.fq.gz -o asm_small -t 2 \
            --min-contig-len 500 --k-list 27,47,67,87
    seqkit stats -a asm_small/final.contigs.fa asm/final.contigs.fa
    ```

    Compare the total length and the longest contig with your full assembly. Is the relationship
    between reads and assembly linear? Explain what you see in terms of coverage per genome and of
    what a de Bruijn assembler needs in order to extend a contig. What does this tell you about how
    to plan the sequencing depth of a metagenomics experiment, and why "we will just sequence a bit
    less and see" is a bad idea?

## Part 4. Genes on broken contigs (10 min)

```bash
prodigal -p meta -i asm/final.contigs.fa -a genes.faa -f gff -o genes.gff -q
grep -c '^>' genes.faa                       # genes predicted
grep -c 'partial=00' genes.faa               # genes with both ends inside a contig
seqkit stats genes.faa
```

**Questions**

14. What fraction of your genes is **complete**? A real bacterial protein averages about 300 aa:
    what is the average length of yours? What does that do to a functional annotation based on
    full-length similarity?

Now the organism that does not read the genetic code the way *E. coli* does. You need to know which
contigs are whose, so look each contig up against the 25 genomes that were simulated. This is not
taxonomic profiling: it is a lookup in a list of known answers, which is only possible because this
dataset is simulated. `kraken2` is simply a fast way to do it, with a small database built from
those 25 genomes and nothing else.

```bash
kraken2 --db $P/db/k2_gdav --use-names --threads 2 asm/final.contigs.fa \
        --output contigs.k2out --report contigs.k2report
cut -f3 contigs.k2out | sort | uniq -c | sort -rn | head
grep Gracilibacteria contigs.k2out | cut -f2 > grac.ids
seqkit grep -f grac.ids asm/final.contigs.fa > grac.fa

for g in 11 25; do
  prodigal -p single -g $g -i grac.fa -a g$g.faa -o /dev/null -q
  echo -n "table $g: $(grep -c '^>' g$g.faa) genes, "
  seqkit stats g$g.faa | tail -1 | awk '{print "average length " $7 " aa"}'
done
```

(`-p single` trains one model on these contigs and uses the table you ask for. `-p meta`, which you
used above, picks among pre-trained models by itself and had already chosen the right one, which
is why you have to force the table to see the effect.)

15. Table 11 is the standard bacterial code; in table 25 the stop codon TGA codes for glycine. Which
    one gives longer proteins on these contigs, and by how much? If you had annotated this genome
    with the standard code and no one had warned you, what would you have concluded about it?
    How could a tool *detect* the right table without being told? (You will see two tools do exactly
    that in part 5.)

## Part 5. Which genomes can we reconstruct? (12 min)

Your assembly of one sample was not contiguous enough to recover a genome. The way out is to
**co-assemble**: pool the reads of all ten samples, so that an organism present in all of them
reaches ten times the depth it had in any one. That co-assembly is precomputed
(`$P/precomputed/coassembly/megahit/`), and it has an N50 of 6.8 kb and a longest contig of 1.33 Mb,
against the ~900 bp N50 you got. The price is that the eight *Rhizobium* species, 90-95 % identical
to each other, collapse into chimeric contigs.

Binning then groups contigs that belong to the same genome, using their composition (k-mer profile)
and their **coverage across samples**: contigs of the same organism rise and fall together. This was
run on the co-assembly, with the ten samples mapped back onto it, and then every bin was checked with
**CheckM2** (completeness and contamination from single-copy marker genes) and compared with the
genomes that really went into the samples (**skani**, ANI).

```bash
ls $P/precomputed/binning/metabat | wc -l            # how many bins came out
python3 $P/scripts/bin_report.py $P/precomputed/binning
```

Each line is one bin: its size, CheckM2 **completeness** and **contamination**, the source genome it
matches best, the ANI to it, how much of the **bin** aligns to that genome (`ofBin`), how much of the
**source genome** the bin covers (`ofGen`), and which of the 25 simulated genomes its contigs look
up to (the same lookup as in part 4, not a profiler).

**Questions**

16. How many bins came out, and how many of the 25 microbial genomes are represented? Which groups of
    the experiment are missing entirely? Put the winners next to `expected_coverage.py $A 400000` and
    next to the genome sizes: what do the organisms that gave a good bin have in common, and why do
    the two fungi and the tomato give none?
17. Take `bin.17` (*Methanococcus*) and `bin.3` (*Pseudomonas*). Both match their source genome at
    ~100 % **ANI**, but one of them is a usable MAG and the other is not. Which number tells you
    that, and why is ANI useless here? Does CheckM2 agree with `ofGen`? (Compare the two columns over
    the whole table: this is a rare chance to check a completeness estimate against the truth.)
18. Now `bin.6`: 6,020 contigs, 31.7 Mb, CheckM2 says **94 % complete and 97 % contaminated**, and
    Kraken2 splits its contigs among several *Rhizobium* species. What is a **chimeric bin**, and why
    do the eight *Rhizobium* species of this experiment produce one? Could a binner have avoided it,
    with this data? Where do `bin.1` and `bin.7` (also *Rhizobium*) fit in that story?
19. MIMAG calls a MAG **high quality** at > 90 % complete and < 5 % contamination, **medium quality**
    at ≥ 50 % and < 10 %. Classify the 18 bins. How many would you be willing to deposit in a
    database, and what would you say about `bin.6` in the methods of a paper?
20. `bin.12` and `bin.16` are the two Gracilibacteria, and CheckM2 reports
    `Translation_Table_Used = 4` for them
    (`$P/precomputed/binning/checkm2/quality_report.tsv`). In an earlier run of this experiment the
    bins were classified with **GTDB-Tk**, which also reported table 4
    (`$P/precomputed/_csic/08.MAG_phylogenetic_analysis/all_gtdbtk.summary.csv`) and placed that bin
    to the species while it could only place the *Rhizobium* bin to the genus. Using your answers to
    15 and 18, explain both results.

## Part 6. What changed between the two conditions? (6 min)

The contigs of an earlier run of this experiment were annotated with **eggNOG-mapper**
(`$P/precomputed/_csic/06.gene_pred_and_func_annotation/`). Nitrogen fixation is done by the *nif*
genes, and the biofertiliser of this trial is a mixture of rhizobia.

```bash
E=$P/precomputed/_csic/06.gene_pred_and_func_annotation
for s in C0.R0 C0.R1 C1.R0 C1.R1; do
  echo -n "$s  nif genes: "
  grep -v '^#' $E/$s/$s.emapper.annotations | cut -f9 | grep -cE '^nif'
done
```

> **This comparison is deliberately crude.** Counting annotation lines in two samples is not a
> differential abundance analysis: the assemblies have different sizes, so the denominators are not
> the same; nothing is rarefied or normalised; there is no statistics of any kind, no replicates
> used even though we have five per condition, and no multiple-testing correction. Treat the two
> numbers as a hint that something is worth looking at, never as a result.

21. The difference is large. Is it a difference in **function** or a difference in **who is there**?
    How would you tell the two apart with the data you already produced in parts 2 and 5? And what
    would you tell the agronomist?
22. List everything that is wrong with the way those numbers were obtained, and say how you would
    do it properly. Three things to get you started: what is the denominator of "43 *nif* genes",
    what do the five replicates per condition buy you that two samples do not, and what would you
    need to correct for if you tested all the functions in the annotation instead of just *nif*?
23. A better question than "does this function change" is **"do the organisms that carry this
    function change"**. You already have what you need: the profiles of part 2 give you the
    abundance of every species in the ten samples, and part 5 tells you which bins carry which
    genes. Sketch that analysis. Why does it answer the agronomist's question, when counting
    annotation lines does not?

## Part 7. Annotate the genome you recovered (optional, 10 min)

In part 4 you predicted genes on 700 bp contigs and got fragments. `bin.17` is a different animal:
1.69 Mb of *Methanococcus* in 14 contigs, 99.7 % complete. That is a **genome**, and it deserves a
genome annotation pipeline rather than a bare gene caller.

**Bakta** does the whole job: gene calling, functional assignment against curated protein clusters,
plus tRNAs, rRNAs, ncRNAs, CRISPR arrays and origins of replication. You will need it for the
final project, so this is the place to meet it.

```bash
micromamba deactivate && micromamba activate bakta       # its own environment
mkdir -p ~/metapipe/mag && cd ~/metapipe/mag

bakta --db $BAKTA_DB --threads 2 --prefix bin17 --output . \
      $P/precomputed/binning/metabat/bin.17.fa
cat bin17.txt                                            # the summary
```

It takes about 4 minutes and 2.7 GB. `bin17.tsv` has one line per feature, `bin17.faa` the proteins,
`bin17.gff3` the coordinates.

**Questions**

24. Compare the summary with what you know is true. *Methanococcus maripaludis* has a 1.66 Mb genome
    with about 1,800 protein-coding genes. How many CDSs did Bakta call, at what coding density, and
    how many tRNAs and rRNAs? Is this a genome you would be willing to deposit?
25. Now look at the **hypothetical** count. Compare it with the number of genes that got a name.
    Then compare the average protein length here with the one you measured in part 4 on your own
    contigs. Which of the two numbers improved because the *assembly* is better, and which one
    depends on the *database*?
26. Bakta annotates bacteria and archaea with the same pipeline, and this bin is an archaeon. Look
    for the genes of methanogenesis (`grep -i methyl-coenzyme bin17.tsv`, `grep -i mcr bin17.tsv`).
    Did it find them? What would you check before claiming in a paper that this MAG is a methanogen?

## If you have time

* Measure part 3 instead of arguing about it. `metaquast.py` aligns your contigs to reference
  genomes and reports the fraction of each one you recovered (~30 s):

  ```bash
  metaquast.py -t 2 -o quast asm/final.contigs.fa \
    -r $P/truth/genomes/GCA_004563595.2.fna,$P/truth/genomes/GCA_002761215.1.fna,$P/truth/genomes/GCA_000092045.1.fna,$P/truth/genomes/GCA_002945325.1.fna
  cat quast/summary/TSV/Genome_fraction.tsv
  ```

  (the two Gracilibacteria, *Rhizobium etli* and *Methanococcus maripaludis*). Put the four numbers
  next to the coverages of question 12. Never give MetaQUAST the tomato genome: it is 840 Mb.
* Repeat parts 1-3 with a `C1` sample and compare the profiles of the two conditions.
* Look at `$P/precomputed/binning/coassembly_depth.tsv`: plot the coverage of a few contigs across
  the ten samples and see the differential-coverage signal that MetaBAT2 uses.
