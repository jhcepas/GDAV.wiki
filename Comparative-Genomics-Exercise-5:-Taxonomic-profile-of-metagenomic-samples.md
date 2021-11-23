# Taxonomic profile of metagenomic samples

Metagenomic samples come from sequencing simultaneously all the DNA present in a sample. They usually contain millions of genes coming from very different microbial species. It is very useful to know the taxonomic profile of the samples (which species are present and in which abundance). Taxonomic profiles are constantly used for comparing samples (eg. human guts of healthy and unhealthy individuals, ocean water with different temperatures, etc.). In fact, now we are able to predict with good accuracy very relevant features from the samples only by their taxonomic diversity (eg. whether samples come from the gut of healthy or colorectal cancer (CRC) patients).

mOTUs (https://motu-tool.org/tutorial.html) measures the abundance of different microbial species in metagenomic samples. They have a database with marker genes for >7700 microbial species, against which it maps the reads from the samples and counts the number of reads matching every marker gene from each species. mOTUS output is a tab-separated file with the name of the screened species and their abundance in the sample. mOTUS can tell us the relative abundance (abundance of each species normalized by the total abundance in the sample) or the absolute abundance (number of reads mapped to each reference species; ```-c``` flag when calling mOTUs). You can also change the rank taxonomic level of your screening with the -k flag (eg. ```-k phylum``` will only measure the number of reads assigned to each phylum, not to each species). We will run mOTUs on three human gut samples: two from control patients and one from a CRC patient. 

```
motus  profile -s /home/compgenomics/metagenomics/data/ERR688359.fastq.gz -o CTR.motus -t 20
```

We can learn plenty of things from our samples from the mOTUs output. For instance, we can measure the alpha diversity (microbial diversity within the sample). There are several beta diversity measurements. The simplest one consists of counting the total number of species present in the sample. There are some more advanced which also incorporate the relative abundances (eg. Shannon index, you can see how it behaves here: https://demonstrations.wolfram.com/ShannonDiversityIndexInPopulationEcology/) or the phylogenetic structure (Faith’s PD) into the diversity estimate. The microbial composition of a sample can also help us to understand how different two or more samples are (beta diversity). The most widely used beta diversity estimate is Bray Curtis, which takes into account the abundances of the species in the different samples. We will calculate the alpha diversity of our three samples and their beta diversity. 

```
perl -F"\t" -lane 'print if $F[1]>0' CTR.motus | wc -l
find | grep motus > paths_motus.txt
python /home/compgenomics/metagenomics/scripts/alpha_diversity.py paths_motus.txt
```

The CTR samples are more similar to each other than to the CRC sample.If we had a higher number of samples, a next step would be to see whether samples with similar origins have similar microbial compositions. For instance, we could create a machine learning model and train it with the microbial composition of CRC and control patients.

### Exercise 1

Run mOTUs on ```/home/compgenomics/metagenomics/data/sample.fastq```. How many species do you detect?

We will keep on describing the taxonomic diversity of the samples. We already know which species are present, and we could take the names and use them for instance for building a phylogenetic tree. A more standard way to do this, which also reveals sepecies not included mOTUs database, is to manually extract the marker genes from the samples and build the tree with the original sequences.

Before doing that, we need to assemble the reads from the sample into longer sequences. For that purpose, we will use plaas (https://github.com/soedinglab/plass). Plaas is a recent assembling approach which translates the reads into peptide sequences before the assembly step, increasing the accuracy and number of genes predicted compared to other methods. It is also handy because it gives you protein sequences directly, not needing to predict them from the contigs after the assembly. 

```
plass assemble data/plass_example.fastq.gz assembly.faa tmp
```

Plaas provide us with the protein sequences assembled from our sample. Now we are ready to locate the sequences of the marker genes. For locating bacterial marker genes we will use  FetchMG (https://github.com/motu-tool/fetchMGs). FetchMG contains hmm profiles for 40 genes which we assume are present in all bacteria in a single copy per genome. The program maps the hmm profiles against your query sequences and retrieves the sequences matched. With those sequences, we can already build a tree. 

```
/home/compgenomics/metagenomics/soft/fetchMGs/fetchMGs.pl -m extraction -o fetchmg_results -p -x soft/fetchMGs/bin/ assembly.faa
```

The most accurate approach for building a high quality tree would be to concatenate the alignment of the 40 COGs. However, we will take a simpler approach and build it with only one of the COGs. We will use MAFFT and FastTree to generate the alignment and the tree.

```
mafft  fetchmg_results/COG0525.faa >  COG0525.alg.faa
fasttree COG0525.alg.faa > COG0525.tree
```

### Exercise 2: 

Assemble ```/home/compgenomics/metagenomics/data/sample.fastq``` using plaas; how many sequences do you predict?

### Exercise 3: 

Find the marker genes with fetchMG; what’s the marker with more hits? Use it to build a tree.
