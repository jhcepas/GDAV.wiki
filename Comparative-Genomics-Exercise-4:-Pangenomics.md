# Environment:

Login into the GDAV server

`ssh youruser@IP`

Activate the Roary environment

`conda activate roary` 

Create a directory in your home folder called `pangenomics`

`mkdir pangenomics`

and Enter the directory 

`cd pangenomics`

All the files needed for this exercise are copied in the GDAV server at `/home/compgenomics/pangenomics/`. Make sure you can see them and take a few seconds to understand what they contain: 

```
ls  /home/compgenomics/pangenomics/
```

## Tools needed
(already installed in the GDAV server)

- DIAMOND
- MMSeqs2
- Prokka
- Roary

# Guided Exercise

Find how many gene families could be considered part of the core-pangenome of the six genomes provided. 

### Identify Open Reading Frames using Prokka. 


```
for x in /home/compgenomics/pangenomics/genome_assemblies/*.fna; do prokka --kingdom Bacteria --prefix `basename $x` --outdir prokka/`basename $x`.prokka $x; done
```

Prokka will take a few minutes to complete. If you want to continue with the next steps, you can access Prokka results from `/home/compgenomics/pangenomics/prokka`

- How many proteins (coding sequences) are detected in each genome?


### Cluster proteins into families


Let's first concatenate all proteins into a single fasta file

```
cat /home/compgenomics/pangenomics/prokka/GCA*/*.faa > all_proteins.faa
```


Next, we create a database in MMSeqs2 format (similar to a BLAST database)

```
mmseqs createdb  all_proteins.faa  all_proteins.db
```

Run a protein clustering with min coverage of 30% and min identity of 20%
Read documentation [here](https://github.com/soedinglab/MMseqs2/wiki#clustering) 

```
mmseqs cluster -c 0.3 --min-seq-id 0.2 all_proteins.db clustering.db tmp
```

- Look up the MMseqs documentation and think about the different coverage modes. 
- Discuss differences. How would you address a clustering of metagenomics sequences/

Convert the clustering into tab delimited format (TSV). 
```
mmseqs createtsv  all_proteins.db all_proteins.db clustering.db clustering.tsv
```

- How many cluster did you get?
- How many singletons
- How many families could be considered part of the core genome? (i.e. ) 

- What's the effect of varying the cut-offs of identity and coverage? Try different parameters (i.e. 75% identity)
- How would you improve our (very simplistic) pangenome pipeline? 

## Running Roary

Run Roary for pangenome detection
```
mkdir roary
cd roary/
roary -f pangeome -v -e -n ../prokka/GCA*/*.gff

```











