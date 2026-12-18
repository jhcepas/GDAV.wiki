# Comparing taxonomic profiles among samples (diversity, compositionality, ALDEx2)

| | |
|---|---|
| **When** | After session 9 (Metagenomics II: comparing microbial communities) |
| **Time** | ~60 min, in pairs |
| **You need** | The course server: `micromamba activate metagenomics` and `micromamba activate commstats` (R + ALDEx2). Profiles are precomputed |
| **You will learn** | To measure alpha and beta diversity, to see what sequencing depth does to them, and to find out which species really differ between two groups — twice, with two methods that disagree |

## The case

You are the bioinformatician of a hospital. A clinician brings you stool metagenomes from **10 patients with
colorectal cancer and 10 controls**, already profiled with mOTUs 4.1, and asks the question everyone asks:

> *"Which bacteria are different in my patients? I want a biomarker."*

Your job is to answer, and to know how much your answer is worth. The samples are the same 65 human gut
species of [Exercise 6](Comparative-Genomics-Exercise-6:-Taxonomic-profile-of-metagenomic-samples), and they
are simulated, so at the end of the class you will be told exactly which species really changed. Until then,
you only have what a real analyst has: the counts and the metadata.

---

## Setup

```bash
micromamba activate metagenomics
export META=/opt/gdav/data/metagenomics
export EX=$META/scripts
export P=$META/ex6/profiles/merged.motus       # all 25 samples in one table
export M=$EX/metadata.tsv                      # sample, group, relative sequencing depth
mkdir -p ~/ex7 && cd ~/ex7
```

```bash
head -3 $M
cut -f1,2 $P | head -3                         # mOTU id and taxonomy, then one column per sample
```

**Q1.** Before computing anything, look at the metadata. The `depth` column is the relative sequencing effort
of each sample. Compute the mean for each group:

```bash
awk 'NR>1 {s[$2]+=$3; n[$2]++} END {for (g in s) printf "%-10s %.2f\n", g, s[g]/n[g]}' $M
```

What do you notice? Is this biology? Write down one way this could have happened in a real hospital study, and
one thing it might do to your results.

---

## Part A. Alpha diversity (15 min)

```bash
python3 $EX/diversity.py $P --metadata $M
```

The script prints richness (how many species), Shannon and Simpson (how evenly the reads are spread) and
Pielou's evenness, for every sample, and then compares the two groups with a permutation test.

**Q2.** Which group has more species, and is the difference significant? Now look at Shannon and at evenness
in the same table: do they tell the same story as richness, or a different one? A community can lose
diversity in two different ways — say which one these patients show.

**Q3.** Look at the `counts` row at the bottom of the comparison. Could the difference in Q2 be explained by
something other than the patients' guts? Say exactly which number makes you suspicious.

Now give every sample the same sequencing effort and repeat:

```bash
python3 $EX/diversity.py $P --metadata $M --rarefy min
```

**Q4.** What happened to the richness comparison — to the size of the difference *and* to its p-value? Which
of the two runs would you put in the report to the clinician, and why? Note that the conclusion you would
have written from the first run is not the same one you would write now.

**Q5.** Rarefying throws away most of the reads of the deepest samples. Some authors argue that is wasteful and
that you should model the counts instead ([McMurdie & Holmes 2014](https://doi.org/10.1371/journal.pcbi.1003531)).
Given what you just saw, when is rarefaction worth the waste?

---

## Part B. Beta diversity (15 min)

```bash
python3 $EX/diversity.py $P --metadata $M --beta bray --pcoa
python3 $EX/diversity.py $P --metadata $M --beta jaccard --pcoa
python3 $EX/diversity.py $P --metadata $M --beta aitchison --pcoa
```

- **Bray-Curtis** compares relative abundances, **Jaccard** only which species are present, **Aitchison** is the
  Euclidean distance between centred log-ratios (CLR): the compositional distance of session 9.
- PERMANOVA asks whether the distance between groups is bigger than the distance within them.

**Q6.** Do the two groups separate on the PCoA? Compare the three distances: which one separates them best, and
which one is most affected by the depth difference you found in Q1? (Hint: which of the three depends only on
presence/absence?)

**Q7.** The PERMANOVA p-value is small. A colleague writes in the draft: *"the gut microbiome composition is
significantly altered in colorectal cancer"*. What is wrong, or at least incomplete, about that sentence given
what you know about this dataset?

```bash
python3 $EX/diversity.py $P --metadata $M --beta aitchison --rarefy min --pcoa
python3 $EX/diversity.py $P --metadata $M --beta jaccard   --rarefy min
```

**Q8.** Compare the PERMANOVA pseudo-F of each distance before and after rarefying (you have the un-rarefied
numbers from Q6). Did rarefying change the beta-diversity *conclusion* as much as it changed the
alpha-diversity one? Which distance lost the most, and why would a log-ratio distance care less about depth
than a count of species does?

---

## Part C. Which species differ? (25 min)

Now the question the clinician actually asked. Run both answers at once:

```bash
micromamba activate commstats                       # R 4.5, ALDEx2, vegan
Rscript $EX/differential_abundance.R $P $M da_results.tsv
```

The script does two things with the same counts:

1. the **naive** analysis: turn the counts into percentages and test every species (Wilcoxon, BH correction);
2. **ALDEx2** ([Fernandes *et al.* 2014](https://doi.org/10.1186/2049-2618-2-15)), which works on centred
   log-ratios and on 128 Monte-Carlo draws from the Dirichlet distribution of the counts, and reports an
   **effect size** as well as a p-value.

**Q9.** Read the three lines the script prints at the end. How many species does each method call significant,
out of how many tested? Write both numbers down before you look at anything else — the difference is the whole
point of this exercise.

```bash
sort -t$'\t' -k6 -g da_results.tsv | head -20      # by naive q-value
column -t -s$'\t' da_results.tsv | head -20        # by ALDEx2 q-value (the file is already sorted)
```

**Q10.** The naive test calls almost every species in the table. Pick three of the species it calls that
ALDEx2 does **not**, and look at their `mean_pct_g1` and `mean_pct_g2`: they really are a smaller percentage
in the patients. So is the naive test lying? What would have to be true of the patients' guts for *that many*
species to have genuinely decreased at once? (Think about what happened to every species other than
*Akkermansia* in Q7 of Exercise 6.)

**Q11.** Look at the top of the ALDEx2 table. Which species are enriched in the patients? Look them up: are any
of them known from the colorectal cancer literature? (One of them should look familiar from session 8.)

**Q12.** ALDEx2 reports an `aldex_effect` as well as a q-value, and here **every** species it calls has
|effect| > 1. The naive test calls many more with effects near zero. Which of the two lists would you rather
defend in a paper, and why? What is ALDEx2 likely to be *missing* in exchange for that caution — what kind of
real change would slip past it? (Remember Nearing *et al.* 2022 from session 9.)

**Q13.** Write the two sentences you would send to the clinician: one saying what you found, one saying what
this study cannot establish. Keep them short enough to go in an email.

---

## Hand in

One file with the answers to Q1–Q13, and `da_results.tsv`.

> At the end of the session you will be given the **true composition** of the 20 samples: which species really
> changed, by how much, and which ones did not change at all. Compare it with your answers to Q9–Q11 before
> you read anyone else's.
