# Environment:

Login into the GDAV server

`ssh youruser@IP`

Create a directory in your home folder called `compgenomics_ex1`

`mkdir compgenomics_ex2`

and Enter the directory 

`cd compgenomics_ex2`

All the files needed for this exercise are copied in the GDAV server at `/home/compgenomics/4proteomes/`. Make sure you can see them and take a few seconds to understand what they contain: 

```
ls  /home/compgenomics/4proteomes/
$ ls /home/compgenomics/4proteomes/
4proteomes.faa    -> all protein sequences from 4 species: human, elefant, Zebrafish and Ciona intestinalis. 
G3T0S8_LOXAF.faa  -> protein sequence of the elefant gene called G3T0G8
TPH1A_rerio.faa   ->  protein sequence of the Zebrafish gene called TPH1A
TPH2_human.faa    -> protein sequence of Human TPH2 
scripts/          ->  a directory with ad hoc programs and scripts`
```

## Tools needed
(already installed in the GDAV server)

- BLAST+
- IQ-Tree
- MAFFT
- BioPython
- scripts/extract_seqs_from_blast_result.py


# Exercise

## Goal 1

Reconstruct the phylogeny of all TPH2 proteins in the 4 target proteomes, and interpret the tree to identify orthologs. 

### 1. Identify TPH homologs
As in exercise 1, use BLAST to identify all significant hits of the query protein `TPH2_human.faa` in the 4proteomes dataset. 

Tip: You can reuse the BLAST database of exercise 1 and use a command similar to:

```
$ blastp -task blastp -query /home/compgenomics/ex1/TPH2_human.faa -db ~/compgenomics_ex1/4proteomes.blastdb -outfmt 6 -evalue 0.001 > TPH2_homologs.blastout
```

### 2. Extract all homologs in FASTA format

Extract all homologs of the TPH2 sequences using the script provided in `/home/compgenomics/ex1/scripts/extract_seqs_from_blast_result.py`. 

```
$ python /home/compgenomics/ex1/scripts/extract_seqs_from_blast_result.py TPH2_homologs.blastout /home/compgenomics/ex1/4proteomes.faa > TPH2_homologs.faa
```

### 3. Multiple Sequence Alignment (MSA)
Before inferring a phylogenetic tree, homologous sequences need to be aligned. There are multiple programs to do it: ClustalOmega, MAFFT, MUSLE, etc. Here, we will use MAFFT, which has a very simple command line. 

```
$ mafft TPH2_homologs.faa > TPH2_homologs.alg
```

Check the content of the output (saved in TPH2_homologs.alg). What's the main difference compared to the input FASTA file?

### 4. Phylogenetic Reconstruction
Similarly to MSA programs, there are many software to build phylogenetic trees: RAXML, IQ-TREE, PhyML, FastTree, MrBayes, PhyloBayes, etc. Here we will use IQ-Tree, which uses a Maximum Likelihood approximation. 

You only need to provide the MSA file as input, and some parameters defining how exhaustive should be the inference. To get a fast result, the following arguments are recommended (avoiding the step of model testing, which is very slow).

```
$ iqtree -s TPH2_homologs.alg -m LG
```


### 5. Visualize tree

Main IQ-Tree output is the file ending with the `.treefile` extension. The tree file is in (https://en.wikipedia.org/wiki/Newick_format)[Newick Format]. 

You can use the command line tool `ete3` to display the directly in the terminal: 

```
$ ete3 view --text -t TPH2_homologs.alg.treefile 

   /-A0A0R4ILE6_DANRE_tph2
  |
  |                  /-A0A2R8RPJ0_DANRE_th
  |               /-|
  |              |  |   /-TY3H_HUMAN_TH
  |            /-|   \-|
  |           |  |      \-G3U1E7_LOXAF_TH
  |         /-|  |
  |        |  |   \-Q1LWZ5_DANRE_th2
  ...
```

Alternatively, you can print the content of the file directly in the terminal and upload it into any of the online tree visualization server: 

(http://etetoolkit.org/treeview/)[ETE Toolkit]
(http://itol.embl.de)[iTOL]

```
(base) [test@gdav compgenomics_ex1]$ cat TPH2_homologs.alg.treefile
(A0A0R4ILE6_DANRE_tph2:0.1569529552,((((((A0A2R8RPJ0_DANRE_th:0.1691238474,(TY3H_HUMAN_TH:0.0948740448,G3U1E7_LOXAF_TH:0.0029792591):0.1650475760):0.1199391051,Q1LWZ5_DANRE_th2:0.2677490061):0.1777782555,F6Y7Q5_CIOIN_th:0.6635049990):0.1857915246,((Q7SYH6_DANRE_pah:0.1268193193,(PH4H_HUMAN_PAH:0.0286218563,G3TIW0_LOXAF_PAH:0.0484238279):0.1868643900):0.1008085275,F6PGY3_CIOIN_ENSCING00000006533:0.2231501212):0.1540074119):0.1180491276,F6UB18_CIOIN_LOC100049066:0.6025050994):0.1467516247,((F1R1D3_DANRE_tph1a:0.0944646472,Q6IWP4_DANRE_tph1b:0.1418489692):0.0571925364,((TPH1_HUMAN_TPH1:0.0000028777,G3UBE5_LOXAF_ENSLAFG00000030056:0.1342566642):0.0305475019,G3T0S8_LOXAF_ENSLAFG00000007862:0.0261417079):0.1204085782):0.0617355282):0.1239003379,(TPH2_HUMAN_TPH2:0.0185318728,G3SPB9_LOXAF_TPH2:0.0093203511):0.0859838737);
```

### Questions: 

- 
- 
- 



## Goal 2

Repeat the same protocol to find all homologs of the P53 sequence in the 4 target proteomes, build a phylogeny, and identigy orthologs. 
```
>P53_HUMAN_TP53
MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAP
PQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRH
KKLMFKTEGPDSD
```

### Questions:
1. Could you identify duplication and speciation events?
2. How many putative orthologous groups can you identify?  
3. Is there anything unusual in the evolution of this gene family?
4. Is the tree rooted? Where would you root it? 
5. Upload the tree into http://itol.embl.de and explore rooting options. Does it change the inference of duplication events?


 