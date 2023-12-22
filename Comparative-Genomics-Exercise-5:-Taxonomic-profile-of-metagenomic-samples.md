# Taxonomic profile of metagenomic samples

### Alpha and beta diversities

Metagenomic samples come from sequencing simultaneously all the DNA
present in a sample, and usually contain thousands of sequences coming
from different microbial species. Usually, the first approach for
characterizing a metagenomic sample is to describe which species are
present and in which abundance (ie. to build a taxonomic profile of
the sample).

[mOTUs](https://motu-tool.org/tutorial.html) is a program widely used
for measuring the abundance of different microbial species in
metagenomic samples. They have built a database with marker genes for
more than 7700 microbial species, against which the software maps the
reads from the samples and counts the number of reads matching every
marker gene from each species. mOTUS output is a tab-separated file
with the name of the screened species and their abundance in the
sample. mOTUS can tell us the relative abundance (abundance of each
species normalized by the total abundance in the sample) or the
absolute abundance (number of reads mapped to each reference species;
`-c` flag when calling mOTUs). You can also change the taxonomic level
of your screening with the -k flag (eg. `-k phylum` will only measure
the number of reads assigned to each phylum, not to each species).

Taxonomic profiles are constantly used for comparing samples with
different origins and locating species enriched under some
circumstances. For instance, they have been widely used to locate taxa
enriched in samples from colorectal cancer patients compared to
samples from control patients. We will run mOTUs on three human gut
samples: two from control patients and one from a CRC patient.

```console
motus profile -s /home/compgenomics/metagenomics/data/ERR688359.fastq.gz -o CTR.motus -t 20
motus profile -s /home/compgenomics/metagenomics/data/ERR688435.fastq.gz -o CRC.motus -t 20
motus profile -s /home/compgenomics/metagenomics/data/ERR688360.fastq.gz -o CTR_1.motus -t 20
```

We can learn many things from our samples from the mOTUs output. For
instance, we can measure the *alpha diversity* (microbial diversity
within the sample). There are several alpha diversity
measurements. The simplest one consists of counting the total number
of species present in the sample, which we can do directly on the
mOTUs output.

```console
$ perl -F"\t" -lane 'print if $F[1]>0' CTR.motus | wc -l
```

There are some more advanced which also incorporate the relative
abundances (eg. Shannon index, you can see how it behaves here:
https://demonstrations.wolfram.com/ShannonDiversityIndexInPopulationEcology/)
or the phylogenetic structure (Faith’s PD) into the diversity
estimate.

The microbial composition of several samples can also help us to
understand how different two or more samples are (*beta
diversity*). The most widely used beta diversity estimate is Bray
Curtis, which takes into account the abundances of the species in the
different samples. We will calculate the beta diversity across our
three samples.

```console
$ ls *.motus > paths_motus.txt
$ python /home/compgenomics/metagenomics/scripts/alpha_diversity.py paths_motus.txt
```

Although this is a toy example, you can already see that the CTR
samples are more similar to each other than to the CRC sample.

### Exercise 1

Run mOTUs on `/home/compgenomics/metagenomics/data/sample.fastq`. How many species do you detect?

### Phylogenetic relations of the taxa present in the sample

We will keep on describing the taxonomic diversity of the
samples. After describing which species are present, another common
analysis consists on building a phylogenetic tree of the species
present. This allows to know the evolutionary relations of the species
in the sample, and also reveals taxa not included in the mOTUS
database.

Before doing that, we need to assemble the reads from the sample into
longer sequences. For that purpose, we will use
[plass](https://github.com/soedinglab/plass). Plass is a recent
assembling approach which translates the reads into peptide sequences
before the assembly step, increasing the accuracy and number of genes
predicted compared to other methods. It is also handy because it gives
you protein sequences directly, not needing to predict them from the
contigs after the assembly.

```console
$ plass assemble /home/compgenomics/metagenomics/data/plass_example.fastq.gz assembly.faa tmp
```

Plass provide us with the protein sequences assembled from our
sample. Now we are ready to locate the sequences of the marker
genes. For locating bacterial marker genes we will use
[FetchMG](https://github.com/motu-tool/fetchMGs). FetchMG contains hmm
profiles for 40 genes which we assume are present in all bacteria in a
single copy per genome. The program maps the hmm profiles against your
query sequences and retrieves the sequences matched. With those
sequences, we can already build a tree.

```console
$ /home/compgenomics/metagenomics/soft/fetchMGs/fetchMGs.pl \
      -m extraction -o fetchmg_results -p \
      -x /home/compgenomics/metagenomics/soft/fetchMGs/bin/ \
      assembly.faa
```

This takes a while to run. The results will be in
`/home/compgenomics/metagenomics/fetchmg_results/`.

The most accurate approach for building a high quality tree would be
to concatenate the alignment of the 40 COGs. However, we will take a
simpler approach and build it with only one of the COGs. We will use
MAFFT and FastTree to generate the alignment and the tree.

```console
$ mafft fetchmg_results/COG0525.faa >  COG0525.alg.faa
$ fasttree COG0525.alg.faa > COG0525.tree
```

### Exercise 2

Assemble `/home/compgenomics/metagenomics/data/sample.fastq` using
plass. How many sequences do you predict?

### Exercise 3

Find the marker genes in
`/home/compgenomics/metagenomics/data/sample.fastq` with fetchMG.
What’s the marker with more hits? Use it to build a tree.
