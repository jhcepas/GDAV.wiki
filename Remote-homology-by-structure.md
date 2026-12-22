# Remote homology by structure

| | |
|---|---|
| **When** | After session 7 (Structures and AI: homology beyond sequence) |
| **Time** | ~50 min, alone or in pairs |
| **You need** | The course server: `micromamba activate structures` (HMMER, BLAST+, Foldseek, TM-align); data and databases are already there |
| **You will learn** | To read the confidence of a predicted structure (pLDDT, PAE, MSA depth), cut a domain, find remote homologs with Foldseek and compare a ligand pocket with TM-align |

<sub>Exercise prepared by Catalina.</sub>

You are studying how bacteria sense their environment. In the genome of *Oceanospirillum
sanctuarii* there is a **methyl-accepting chemotaxis protein** (MCP, RefSeq
[WP_086479194](https://www.ncbi.nlm.nih.gov/protein/WP_086479194), 684 aa). MCPs are modular: a
C-terminal **signalling domain**, very conserved and easy to annotate, and an N-terminal
**ligand-binding domain** (LBD) that decides *what* the bacterium responds to. A reviewer asks about the
LBD of this protein: *"what is this domain, and what does it bind?"*

```
N ── [ LBD 1-228 ] ──── ? ──── HAMP ── [ MCP signalling domain ] ── C
       unknown                                  easy to annotate
```

| Part | Tools | Question | Time |
|---|---|---|---|
| 1 | `hmmscan`, `blastp` | does the sequence tell us what the LBD is? | 8 min |
| 2 | `model_confidence.py` | are the predicted structures reliable? do two predictors agree? | 12 min |
| 3 | `foldseek` | does the structure find homologs that the sequence missed? | 10 min |
| 4 | `TMalign`, `pocket_compare.py` | is the ligand pocket of the homolog conserved? | 12 min |
| 5 | discussion | homology, function, and what we can claim | 5 min |

Everything runs in the terminal and prints its results there.

## Set up (3 min)

```bash
micromamba activate structures             # hmmer, blast, foldseek, tmalign
export DATA=/opt/gdav/data/structures      # input files and the three Python scripts
export DB=$DATA/db                         # databases: Pfam-A.hmm, swissprot (BLAST), pdb (Foldseek)
ls $DATA      # query_MCP.faa  query_model_*  8dik_A.pdb  *.py  db/

mkdir -p ~/remhom && cd ~/remhom           # work here: /opt/gdav/data is read-only
```

`export` gives a short name to a long path: after it, `$DATA` means `/opt/gdav/data/structures`. These names
only exist in the terminal where you typed them: **if you open a new terminal, run these lines again**.
You have **2 cores and 6 GB of RAM**: always use `--cpu 2` or `--threads 2`. The protein has no UniProt
entry, so it is not in AlphaFold DB: its structure was predicted for this exercise (part 2).

## Part 1. What does the sequence say?

```bash
# Pfam domains of the whole protein (--cut_ga: Pfam's own curated threshold per family);
# the table of domains is written to MCP.pfam.domtbl, the rest of the output is not needed
hmmscan --cut_ga --cpu 2 --domtblout MCP.pfam.domtbl $DB/Pfam-A.hmm $DATA/query_MCP.faa > /dev/null
grep -v '^#' MCP.pfam.domtbl | awk '{print $1, $2, "i-Evalue="$13, "from="$20, "to="$21}'

# BLAST of the LBD (-query_loc 1-228: only residues 1-228 of the protein) against Swiss-Prot
# (E-value 10 on purpose: we want to see what is near the noise)
blastp -query $DATA/query_MCP.faa -query_loc 1-228 -db $DB/swissprot -evalue 10 -max_target_seqs 10 -num_threads 2 \
       -outfmt "6 sseqid pident length qstart qend evalue stitle" | column -t -s $'\t' | cut -c1-150
```

**How to read it.** `hmmscan` (about 20 s): one line per Pfam domain found, with its E-value and
its first and last residue in the protein. `blastp`: one line per hit, with columns: hit, % identity,
alignment length, first and last residue of the LBD that align, E-value, description of the hit.

**Questions**

1. Which Pfam domains does the protein have, and where? Is there anything in the LBD (1-228)?
2. What is the best BLAST hit of the LBD (identity, alignment length, E-value)? Where does it fall in the
   twilight-zone scale (> 40 %, 20-35 %, < 20 %)? Now look further down the list, at the hits with ~20 %
   identity: are they homologs or chance hits? Can the sequence alone tell you?

## Part 2. Is the model reliable? Where is the LBD?

The structure of the whole protein was predicted with two methods:

| File | Method | What it uses |
|---|---|---|
| `query_model_colabfold.pdb` | ColabFold 1.6.3 (AlphaFold2) | a multiple sequence alignment (MSA) of homologs, i.e. co-evolution. `_pae.json` is its PAE, `.a3m` its MSA |
| `query_model_esmfold2.cif` | ESMFold2 | a protein language model: only the sequence of the protein, no alignment |

Reminder: **pLDDT** (0-100) is the confidence of the model in each residue; **PAE** (Å) is the expected
error in the position of one residue when the model is aligned on another one, so it tells you whether
two parts of the protein are placed correctly *relative to each other*.

### 2a. Do the two predictors agree?

```bash
python3 $DATA/model_confidence.py $DATA/query_model_esmfold2.cif --compare $DATA/query_model_colabfold.pdb
```

**How to read it.** Two histograms, one per model, with the same residue axis: each bar is the mean
pLDDT of 20 residues, and the dotted rows mark the thresholds 90 (very high), 70 (high) and 50 (low).
Below them, a table gives the same means as numbers and their difference. (If you see strange symbols
instead of bars, add `--ascii`.)

**Questions**

3. Do the two models agree on the LBD? Where do they differ most, and which method is more confident
   there? Why could a method based on an alignment and one based on a language model disagree?

### 2b. Read the ColabFold model: pLDDT, MSA and PAE

```bash
python3 $DATA/model_confidence.py $DATA/query_model_colabfold.pdb --pae $DATA/query_model_colabfold_pae.json \
        --msa $DATA/query_model_colabfold.a3m
```

**How to read it.** From top to bottom:

- **pLDDT histogram**, as in 2a.
- **Segments**: the protein cut where the confidence crosses 70 or 50, with residue numbers and the mean
   pLDDT of each piece. This is the list you will use in 2c.
- **MSA depth**: how many sequences of the alignment have an amino acid at each position, along the
   whole protein (each bar is the mean of a few consecutive residues; same residue axis as the pLDDT).
   Log scale: a bar reaches the highest number on the left that it is equal to or above.
- **PAE map**: rows and columns are residues (numbers on the axes). Darker = lower expected error. A dark
   square on the diagonal is a rigid domain; light or blank between two squares means that their relative
   position is unknown.

**Questions**

4. The MSA of ColabFold has 13,632 sequences. Which regions of the protein are covered by thousands of
   them, and which by only a few? Compare with the pLDDT that ColabFold gives to residues ~180-200 and
   ~200-260. Does a confident prediction always need many sequences?
5. Look at residues ~200-260: their confidence in each model, and their sequence
   (`grep -v '>' $DATA/query_MCP.faa | cut -c200-260`). What kind of amino acids are they? Where could a
   segment like this be, physically, in a bacterial cell, and what would surround it there? Both methods
   predict the chain alone, with nothing around it.

### 2c. Find the boundaries of the LBD

For the structure search (part 3) we need the LBD **alone**: only the part that is folded and rigid.
Flexible tails or the segment of question 5 would add noise to the search. Find the real boundaries in four steps; in all commands, `START-END`
stands for two residue numbers that you choose, e.g. `30-150`.

1) **Step 1. First guess from the pLDDT.** In the *Segments* list of 2b, find the confident piece (mean
pLDDT > 70) that lies close to the N-terminal region. Its first and last residues are your first guess.

2) **Step 2. Look at the edges residue by residue.** `--detail` prints the pLDDT of every residue in a range.
Look around both ends of your first guess and decide where the confidence really rises and drops:

```bash
python3 $DATA/model_confidence.py $DATA/query_model_colabfold.pdb --detail START-END
```

3) **Step 3. Check that your range is one rigid domain, with the PAE.** `--domains` takes one or more ranges,
separated by commas and without spaces. Each range gets a letter (A, B, ...) on the axes of the PAE map,
and the script prints the **mean PAE inside each range** (diagonal of the table) and **between ranges**
(off the diagonal). You can test several candidates at once; keep `1-228` as a reference:

```bash
python3 $DATA/model_confidence.py $DATA/query_model_colabfold.pdb --pae $DATA/query_model_colabfold_pae.json \
        --domains START-END,START-END,1-228 | sed -n '/^PAE:/,$p'     # sed: show only the PAE part
```

*Worked example* (with `--domains 1-228,229-684`, not the answer):

```
Mean PAE (A) between regions (row = aligned on, column = scored)
                     1-228     229-684
  1-228                9.7        18.8
  229-684             15.9        12.0
```

- Diagonal, 9.7 Å for 1-228: how rigid the range is **on its own**. One well-defined domain gives
  < 5 Å, so 1-228 still contains flexible parts.
- Off the diagonal, 18.8 and 15.9 Å: how well the position of one range is known **relative to the
  other**. High values: the model does not know where 1-228 sits relative to 229-684.

Your range is good when its diagonal value is **below ~5 Å and** it still covers the whole confident
piece of step 1 (a range that is too short is also rigid, but leaves part of the domain out). Each range has its own line of letters above
the map (and its own column on the left), so overlapping ranges are all visible.

4) **Step 4. Cut the domain** out of the ColabFold model. The boundaries do not need to be exact: ±10
residues give the same result in parts 3 and 4.

```bash
python3 $DATA/model_confidence.py $DATA/query_model_colabfold.pdb --trim START-END -o query_LBD.pdb
```

**Questions**

6. Which boundaries did you choose, and what was the mean PAE inside your range? What kind of residues are
   the last ~25 residues of 1-228 (`grep -v '>' $DATA/query_MCP.faa | cut -c200-228`), and why are they
   not part of the folded LBD?
   Can you trust how the LBD is placed relative to the rest of the protein?

## Part 3. What does the structure say?

```bash
foldseek easy-search query_LBD.pdb $DB/pdb LBD.foldseek.tsv tmp_foldseek --threads 2 --format-mode 4 \
  --format-output "target,evalue,prob,fident,qtmscore,ttmscore,qcov,tcov,theader" > /dev/null
head -16 LBD.foldseek.tsv | column -t -s $'\t' | cut -c1-200
grep -n -i 8dik LBD.foldseek.tsv | head -3      # where is 8dik in the list?
```

The search takes about 30 s. The first line of the table is the header; each line after it is one hit,
best first:

| Column | Meaning |
|---|---|
| `evalue` | hits expected by chance with this score in a database this size (as in BLAST) |
| `prob` | probability that query and target are homologous |
| `fident` | fraction of identical residues in the **structural** alignment |
| `qtmscore`, `ttmscore` | TM-score normalised by the query, by the target. > 0.5: usually the same fold |
| `qcov`, `tcov` | fraction of query / target covered |

Target names look like `8dik-assembly1_A`: PDB entry `8dik`, chain `A`.

**Questions**

7. What is the best hit? Is it significant, and does it cover the whole LBD? Do the top hits share a
   protein family? At what position is `8dik`? Are the proteins that BLAST found at ~20 % identity (part 1)
   in the same family as the Foldseek hits? Why can structure confirm homology where sequence is
   ambiguous?

## Part 4. Superpose and compare the pocket

**Background.** `8dik` is the PAS domain of the *Escherichia coli* aerotaxis receptor **Aer**, with its
**FAD** cofactor bound (`$DATA/8dik_A.pdb`, chain A). Aer does not bind a molecule from outside the cell:
its FAD senses the redox state of the cell (energy taxis). In the paper of the structure
([Maschmann *et al.* 2022, *J Biol Chem*](https://doi.org/10.1016/j.jbc.2022.102598); read the abstract)
the authors highlight three residues: **Arg115**, whose side chain contacts the N5 atom of the
isoalloxazine ring of FAD, and **His53** and **Asn85**, which interact with the flavin and could pass the
signal on to the protein surface.

TM-align superposes our model on it; `pocket_compare.py` then uses that alignment to compare the residues
that **touch** FAD in 8dik (≤ 4 Å, *contact*) and those that **line the pocket** (≤ 6 Å) with the aligned
residues of our LBD, and checks whether FAD, placed in our model, would clash with it.

```bash
TMalign query_LBD.pdb $DATA/8dik_A.pdb -m tm_matrix.txt > tmalign.txt
sed -n '/^Aligned length/,$p' tmalign.txt
python3 $DATA/apply_matrix.py tm_matrix.txt query_LBD.pdb > query_LBD_superposed.pdb
python3 $DATA/pocket_compare.py tmalign.txt query_LBD_superposed.pdb $DATA/8dik_A.pdb
```

**How to read it.** `tmalign.txt`: *Chain_1* is our LBD and *Chain_2* is 8dik. *Aligned length*, *RMSD* (Å)
and *Seq_ID* (fraction of identical residues among the aligned ones) are on one line; then two TM-scores,
normalised by the length of each chain; at the end, the alignment in three lines (our LBD, a line where
`:` marks residue pairs closer than 5 Å after the superposition, 8dik).

`pocket_compare.py`: for each residue of 8dik near FAD (columns 1-2: residue and its distance to FAD), the
aligned residue of our LBD (columns 4-5: residue and its distance to FAD placed in our model), with `|` =
identical and `:` = similar amino acid in between, and the shell (*contact* ≤ 4 Å, *pocket* ≤ 6 Å). Below
the table: the % identical and similar in each shell, and the residues of our LBD that would clash with
FAD (atoms closer than 2.5 Å).

**Questions**

8. What are the TM-score and the RMSD? Same fold? Compare the sequence identity of the structural
   alignment (`Seq_ID`) with the BLAST identity to Aer in part 1. Would that identity alone have convinced
   you of homology?
9. Compare the identity of the whole domain, of the pocket and of the contact residues. What does the
   difference suggest?
10. Find Arg115, His53 and Asn85 of Aer in the pocket table. Are they conserved in our LBD? Which query
   residues would clash with FAD, and is the residue of Aer at those positions smaller or larger? Can you
   conclude that our LBD binds FAD, and that it works like Aer? What would you check next?

## Part 5. Discussion

11. The best sequence hit of this LBD was in the twilight zone. What did the structure add to what the
   sequence told you? Would you annotate this protein as "Aer" (aerotaxis receptor)? What can you claim
   about its homology, and what about its **function**? If the identity had been 15 %, which of the
   methods of today would still have found the relationship?

**Optional (homework)**

12. Propose two computational checks and two experiments to test "this LBD binds FAD".
13. Aer senses the redox state of the cell through its FAD. If our LBD binds FAD, could the receptor do the
    same? What would you need to show it?
14. The pocket was compared on a predicted model without ligand. What must you check in the model before
    trusting the comparison? Which pitfalls of the lecture apply?

---

<sub>**Files and versions.** Input files and scripts are also in the course repository,
[`exercises/remote_homology_structure`](https://github.com/jhcepas/GDAV/tree/master/exercises/remote_homology_structure).
Databases on the course server (`$DB`): Pfam-A 39.0, UniProtKB/Swiss-Prot 2026_04 and the Foldseek PDB100 database of
2025-01-01 (`$DB/VERSIONS.txt`). Software: HMMER 3.4, BLAST+ 2.17.0, Foldseek 10.941cd33, TM-align 20170708.</sub>
