# Taxonomic profile of metagenomic samples (mOTUs)

| | |
|---|---|
| **When** | After session 8 (Metagenomics I: introduction and who is there) |
| **Time** | ~40 min, in pairs |
| **You need** | The course server: `micromamba activate metagenomics` (mOTUs 4.1). Reads, database and precomputed profiles are already there |
| **You will learn** | To run a marker-gene profiler, read its output, turn counts into relative abundances, and see what a profile can and cannot tell you |

## The case

You have joined a laboratory that studies the human gut. Before you are given real patient samples, your
supervisor hands you five stool metagenomes and asks a simple question: **who is in each of them?**

The five samples are **simulated**, and that is deliberate. We wrote down how many cells of each of 65 real
human gut species every sample contains, and generated shotgun reads from the real marker genes of those
species. Everything downstream is real: you will profile those reads with **mOTUs 4.1 against the complete
database** (124,300 species, 9 GB), exactly as you would profile a patient. The difference is that at the end
of the class we can tell you what was really in the tube — and you can measure how much of it you found.

| Sample | What your supervisor tells you |
|---|---|
| `mock_even` | a mock community: 20 species mixed in the laboratory in equal amounts |
| `gut_healthy` | stool from a healthy adult |
| `gut_healthy_shallow` | the same stool sample, sequenced on a cheaper run |
| `gut_antibiotic` | stool from the same person after a course of antibiotics |
| `gut_bloom` | stool from another healthy adult |

---

## Setup

```bash
micromamba activate metagenomics           # mOTUs 4.1, bwa, samtools, seqkit
export META=/opt/gdav/data/metagenomics    # ex6/reads, ex6/profiles, toy/, motus4.1_isolates.tsv
export EX=$META/scripts                    # profile_summary.py (course repository: exercises/taxonomic_profiling)
mkdir -p ~/ex6 && cd ~/ex6                 # work here: /opt/gdav/data is read-only
```

`export` gives a short name to a long path; **in a new terminal, run these lines again**.

> **One run at a time.** `motus profile` against the full database takes **about 1.5 minutes and 9 GB of RAM**
> (3 to 4 minutes when several of you run at once).
> That is most of your share of the server, so run it through `gdav-motus`, which lets only three of them run at
> a time and makes the rest wait instead of being killed. Do not launch several profiles at the same time, and do
> not profile all five samples. You will run one or two yourself and use the precomputed profiles
> (`$META/ex6/profiles/`) for the rest. They were computed with exactly the commands below.

---

## Part A. Run mOTUs (10 min)

Look at the reads first. They are ordinary single-end 150 nt reads.

```bash
zcat $META/ex6/reads/gut_healthy.fastq.gz | head -4
seqkit stats $META/ex6/reads/*.fastq.gz          # how many reads does each sample have?
```

**Q1.** `gut_healthy` and `gut_healthy_shallow` are the same community. Looking only at this table, what is the
difference between them, and what do you expect that to do to the profile?

Now profile one sample. Pick `gut_healthy` (or `mock_even` if you want the fastest one):

```bash
gdav-motus profile -s $META/ex6/reads/gut_healthy.fastq.gz -n gut_healthy -t 4 -o gut_healthy.motus
```

- `-s` single-end reads, `-n` the name that will appear in the column header, `-t` threads
- `gdav-motus` is a wrapper around `motus` that queues the runs of the whole class. Call `motus` directly and you
  skip the queue: with 36 of you on one machine that is how a run gets killed halfway through.
- The output is **counts** (inserts mapped to marker genes), which is what the statistics of session 9 need;
  relative abundances you can always compute from them.

While it runs, read the output of `motus profile -h`. **Q2.** mOTUs maps the reads against ~3.4 million marker
gene sequences, not against whole genomes. Why does a profiler use ten single-copy genes per species instead of
the complete genomes?

When it finishes:

```bash
head -5 gut_healthy.motus                        # the header records the version and the database
grep -c "" gut_healthy.motus                     # one line per mOTU in the database...
awk -F'\t' 'NR>2 && $3>0' gut_healthy.motus | wc -l    # ...and this many were actually seen
```

**Q3.** The file has ~124,000 lines but only a few dozen have a count above zero. Is that a problem? What would
you report in a paper: the number of lines, or the number of non-zero lines?

---

## Part B. Read the profile (15 min)

`profile_summary.py` turns counts into relative abundances and prints the top taxa:

```bash
python3 $EX/profile_summary.py gut_healthy.motus --top 15
```

Now compare several samples side by side, using the precomputed profiles:

```bash
P=$META/ex6/profiles
python3 $EX/profile_summary.py $P/mock_even.motus $P/gut_healthy.motus $P/gut_healthy_shallow.motus --top 15
```

**Q4.** `mock_even` contains 20 species in **equal** amounts. Does the profile say so? Look at the relative
abundances: are they all the same? If not, what could make a species that is equally abundant in the tube give
more or fewer reads?

**Q5.** Compare `gut_healthy` with `gut_healthy_shallow` (the same community, 20× fewer reads).
 - Which number changes more: the relative abundance of the **dominant** species, or the **number of species
   detected**?
 - If you were comparing two patients and one had been sequenced ten times deeper, which of the two numbers
   would you trust?

Now the two altered guts:

```bash
python3 $EX/profile_summary.py $P/gut_healthy.motus $P/gut_antibiotic.motus $P/gut_bloom.motus --top 20
```

**Q6.** In `gut_antibiotic`, which species take over? Does the profile tell you whether the others *died*, or
only that they are now a smaller share of the reads? What extra measurement would settle it?

**Q7.** `gut_bloom` differs from `gut_healthy` in **one** species only: *Akkermansia muciniphila* is 20 times
more abundant. Look at the other species in the table. Did they change? Write down what you see — this is the
observation session 9 is built on.

---

## Part C. What a profile cannot tell you (10 min)

mOTUs knows a species only if that species has marker genes in the database. Many of those species have never
been grown in a laboratory: they were assembled from metagenomes (MAGs, session 10).

```bash
python3 $EX/profile_summary.py $P/gut_healthy.motus --top 20 --isolates $META/motus4.1_isolates.tsv
```

**Q8a.** The summary now prints a line "species with no isolate". What does it say for this sample, and why?
(Look at `$EX/species.tsv`: these communities were built out of 65 **named, cultured** species. In that sense
they are not a realistic gut at all.)

Now ask the same question of the database instead of the sample:

```bash
awk -F'\t' 'NR>1 {n++; if ($3 == 0) z++} END {printf "%d of %d mOTUs have no isolate genome (%.1f%%)\n", z, n, 100*z/n}' \
    $META/motus4.1_isolates.tsv
```

**Q8b.** What fraction of the species mOTUs can detect has never been cultured? What do you actually know about
one of those species — its name, its genome, its physiology? And what does that imply about the species your
simulated samples did *not* contain?

Finally, look at the fraction of the counts that mOTUs could not assign to any species (`unassigned` in the
summary).

**Q9.** You find 3% unassigned in one patient and 25% in another. Give two completely different explanations,
one technical and one biological. How would you tell them apart?

---

## Hand in

One file with your answers to Q1–Q9 (Q8 has two parts), and the output of the command you used for Q7.

> **Next:** the same 65 species, but now 20 people — 10 controls and 10 patients with colorectal cancer. In
> [Exercise 7](Comparative-Genomics-Exercise-7:-Comparing-taxonomic-profiles-among-samples) you decide which
> species differ between the two groups, and find out how easy it is to get that wrong.
