# Comparative Genomics Exercise 1: Orthology inference

## Preparing and checking the environment:

Login into the GDAV server

`ssh youruser@IP`

Create a directory in your home folder called compgenomics_ex1

`mkdir compgenomics_ex1`

and Enter the directory 

`cd compgenomics_ex1`

All the files needed for this exercise are copied in the GDAV server at `/home/compgenomics/ex1/`. Make sure you can see them and take a few seconds to understand what they contain: 

```
ls  /home/compgenomics/ex1/
$ ls /home/compgenomics/ex1/
4proteomes.faa    -> all protein sequences from 4 species: human, elefant, Zebrafish and Ciona intestinalis. 
G3T0S8_LOXAF.faa  -> protein sequence of the elefant gene called G3T0G8
TPH1A_rerio.faa   ->  protein sequence of the Zebrafish gene called TPH1A
scripts/          ->  a directory with ad hoc programs and scripts`
```

## Running the exercise

### Goal 1
Using just BLAST reciprocal searches, could you identify which is the human ortholog of the Loxodonta protein G3T0S8? (remember that the protein sequence of G3T0S8 is available in `/home/compgenomics/ex1/G3T0S8_LOXAF.faa`)

### Protocol

1. Make a blast database containing the 4 input proteomes (Human, Danio rerio, Ciona intestinalis, and Loxodonta africana) and name the database as “4proteomes.blastdb’. All proteomes are already merged into a single FASTA file `/home/compgenomics/ex1/4proteomes.faa`

```
$ makeblastdb -dbtype prot -in /home/compgenomics/ex1/4proteomes.faa -out 4proteomes.blastdb
```

You should now see something like this in your exercise home folder: 
```
(base) [test@gdav compgenomics_ex1]$ ls -l
total 48604
-rw-rw-r--. 1 test test  7434160 oct 15 15:58 4proteomes.blastdb.phr
-rw-rw-r--. 1 test test   683920 oct 15 15:58 4proteomes.blastdb.pin
-rw-rw-r--. 1 test test 41649539 oct 15 15:58 4proteomes.blastdb.psq
```
2.  Find all homologs of the sequence in file G3T0S8_LOXAF.faa 
```
$ blastp -task blastp -query /home/compgenomics/ex1/G3T0S8_LOXAF.faa -db 4proteomes.blastdb -outfmt 6 -evalue 0.001
```


Questions so far: 
How many homologs of G3T0S8 are in HUMAN?

Which is the closest one?

Are they orthologs?

Obtain the sequence of the closest homolog of G3T0S8_LOXAF in HUMAN and save it a new file called G3T0S8_best_human_hit.faa

There are many different ways to do this. You can open the FASTA file containing all proteomes, search by the sequence name and extract it manually, or you can (as you should) do it from the command line. 

$ grep [HUMAN_homolog_in_blast_result] all_species.parsed.fasta -A1 > G3T0S8_best_human_hit.faa

Now, BLAST G3T0S8_best_human_hit.faa against the same databases. 

$ blastp -task blastp -query [HUMAN_seq_file] -db 4proteomes.blastdb -outfmt 6 -evalue 0.001

Questions: 

Are they reciprocal hits?
Are they orthologous?


Repeat previous steps (same analysis) with the sequence in file TPH1A_rerio.faa (Danio rerio homolog), and answer 

What are the homologs in human? 

What is the ortholog in human based on reciprocal blast?

What could you tell about the gene TPH1B in Danio rerio?






Orthology calling using Phylogeny

Extract all homologs of the TPH1 sequences using the provided script extract_seqs_from_blast_result.py

$ blastp -task blastp -query TPH1_HUMAN.faa -db all_species.parsed.fasta -outfmt 6 -evalue 0.001 > blast_result


Install Biopython if not available already: 
$ sudo -s
$ conda install biopython


$ python extract_seqs_from_blast_result.py blast_result all_species.parsed.fasta > all_homologs.faa


Align sequences in a multiple sequence alignment

$ ./clustalo -i all_homologs.faa > all_homologs.alg

Make a phylogenetic tree

$ ./iqtree -s all_homologs.alg

Visualize tree (*.treefile) in http://etetoolkit.org/treeview/ Could you explain the co-orthology scenario of Danio rerio and Loxodonta sequences? 

Visualize tree and alignment. Could you guess what’s happening with Loxodonta homologs?
Comparative Genomics Exercise 2
(Fine-grained phylogenetic detection of orthologs and paralogs)

Find homologs of human protein TP53 in the same 4 species from exercise 1 (Human, D.rerio, C.intestinalis, L.affricana). Tip: blast the sequence and filter by evalue. 

>P53_HUMAN_TP53
MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAP
PQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRH
KKLMFKTEGPDSD

Extract the sequences of all homologs and build a phylogenetic tree with them. Visualize the tree using http://etetoolkit.org/treeview or http://itol.embl.de 
Could you identify duplication and speciation events?
How many putative orthologous groups can you identify?  
Is there anything unusual in the evolution of this gene family?

Is the tree rooted? Where would you root it? 

Upload the tree into http://itol.embl.de and explore rooting options. Does it change the inference of duplication events?


Advanced tip: Handling phylogenetic trees programmatically using ete3

#Install ete3
$ sudo -s
$ conda install -c etetoolkit ete3 ete_toolchain
$ exit
 
# Start ipython terminal and load the tree
$ ipython 
> from ete3 import Tree
> tree = Tree(“myTreefile.treefile”)
> print(tree)
> tree.show()







Comparative Genomics exercise 3
(Comparative and Functional resources)

Ocean metagenomic sequencing revealed what seems to be a marker gene sequence for which we still don’t know much. Using online bioinformatics resources and databases, answer the following questions:

Observed ocean sequence: 
>OM-RGC.v2.025549130
MKTRSRLAQKTQTKSPKLIFATERELSRWQNPVILAHDKAATMAAIASLNVSAVFGKKAPVKKAPVKKTGAKKAPVRKSSGGKRQGNIGPNRTLWNGWDSNPEPPSYLDGTLPGDAGFDPAGLSKPVEYLQFELDSLNQSAAINPIGGVIGKLKKVDNKPTERTIVVRT

Has the sequence any homolog? 
In your opinion, would you say this is a known gene or a novel sequence? 
Any hint on its function? Metabolic pathways? 
Does the sequence has any known domain?
Does it look like a prokaryotic or eukaryotic sequence?


The sequence was observed in a dataset with only bacterial organisms. 

How would you proceed to guess which is the closest organisms having this sequence?


Comparative Genomics exercise 4
Three animal lineages are known to have neurons:

?


Do neurons on those animals communicate using the same molecular mechanisms? 

To answer that question, we have identified 6 essential genes for fast chemical neurotransmission: 


Homology searches yielded a patchy pattern where some of those genes are indeed present in the three lineages with neurons



Group Exercise: Perform a phylogenetic analysis of each of the gene families involved, and discuss results. (Protein sequences and additional info for each gene families can be downloaded from file ‘CompGenomics_3.2.tar.gz’. 

Comparative Genomics exercise 5.1
Browse genomes to identify functional clusters

Go to Ensembl-bacteria database and Investigate the following gene: D082_33220

Is there any enrichment in the functional context of gene neighbours?
How would you provide confidence/support for such cluster?
Is there any protein-protein interaction inferred from gene content or neighbourhood? (Use stringdb.org)

Comparative Genomics exercise 5.2

Genomic neighbourhood example.

341 fungal genomes have been analyzed to find gene clusters (consecutive genes in the same genomic region). (Download gene_cluster.tar.gz dataset from Moodle)

Download fungal_trees.tar.gz from Moodle. The file includes 3 scenarios where fungal gene clusters have been analyzed. A script called view.py is included, which allows visualizing each scenario. For instance:

$ python view.py CF_000896

Let’s discuss each case:

CF_000896

CF_009288

CF_009061



Comparative Genomics exercise 4.1(training)
Programmatic analysis of phylogenetic trees. 
Download CompGenomics_ex4.tar.gz and follow jupyter notebook. 

Comparative Genomics exercise 4.2 (optional) 
Species tree reconstruction using supermatrix and supertree approaches.
Download CompGenomics_ex5.tar.gz and follow jupyter notebook. 



