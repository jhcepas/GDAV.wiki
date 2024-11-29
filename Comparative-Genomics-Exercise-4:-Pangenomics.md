# Environment:

Login into the GDAV server

```sh
$ ssh youruser@IP
```

Activate the Roary environment

```sh
$ conda activate gdav23
```

Create a directory in your home folder called `pangenomics`:

```sh
$ mkdir pangenomics
```

and enter the directory

```sh
$ cd pangenomics
```

All the files needed for this exercise are copied in the GDAV server
at `/home/compgenomics/pangenomics/`. Make sure you can see them and
take a few seconds to understand what they contain:

```sh
$ ls /home/compgenomics/pangenomics/
```

## Tools needed

(Already installed in the GDAV server.)

- DIAMOND
- MMSeqs2
- Prokka
- Roary

# Guided Exercise

Find how many gene families could be considered part of the
core-pangenome of the six problem genomes provided.

### Calculate ANI between two genomes 

Using a the following online tool at https://www.ezbiocloud.net/tools/ani calculate ANI between two genomes from `/home/compgenomics/pangenomics/genome_assemblies/`

Are they the same species? 

Now calculate ANI between any of your genomes and the genome located at `/home/compgenomics/pangenomics/other_genomes/another_genome.fna`

- are they from microorganisms in the same species/genus/family rank? 

### Identify Open Reading Frames using Prokka.

You can do it in bash with:

```sh
$ for x in /home/compgenomics/pangenomics/genome_assemblies/*.fna; do \
      prokka --kingdom Bacteria --prefix `basename $x` \
             --outdir prokka/`basename $x`.prokka $x; \
  done
```

Prokka will take a few minutes to complete. If you want to continue
with the next steps, you can access Prokka's results from
`/home/compgenomics/pangenomics/prokka`

- How many proteins (coding sequences) are detected in each genome?


### Cluster proteins into families

Let's first concatenate all proteins into a single fasta file:

```sh
$ cat /home/compgenomics/pangenomics/prokka/GCA*/*.faa > all_proteins.faa
```

Next, we create a database in MMSeqs2 format (similar to a BLAST database):

```sh
$ mmseqs createdb all_proteins.faa all_proteins.db
```

Run a protein clustering with min coverage of 30% and min identity of 20%.
You can check [MMSeqs2 documentation](https://github.com/soedinglab/MMseqs2/wiki#clustering).

```sh
$ mmseqs cluster -c 0.3 --min-seq-id 0.2 all_proteins.db clustering.db tmp
```

- Look up the MMseqs documentation and think about the different coverage modes.
- Discuss differences. How would you address a clustering of metagenomics sequences?

Convert the clustering into tab delimited format (TSV):

```sh
$ mmseqs createtsv  all_proteins.db all_proteins.db clustering.db clustering.tsv
```

- How many cluster did you get?
- How many singletons?
- How many families could be considered part of the core genome?

- What's the effect of varying the cut-offs of identity and coverage? Try different parameters (i.e. 75% identity)
- How would you improve our (very simplistic) pangenome pipeline?

## Phylogenetic classification of your problem genomes

Using everything you have learned so far, try to build a phylogenetic tree that allows you to determine whether all your problem genomes belong to the same species (i.e. they are strains) and is such species. To do so, you can use a set of reference close relative species genomes available at `/home/compgenomics/pangenomics/other_proteomes.faa`


The produce should include: 
- identify a cluster of good marker core homologous genes for your genomes
- blast those sequences against the `other_proteomes.faa`
- retrieve homologous sequences from other proteomes 
- build an alignment and a tree
- visualize tree and interpret it.  
