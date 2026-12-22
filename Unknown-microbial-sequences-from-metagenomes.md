# Exercise 6. Unknown microbial sequences from metagenomes

| | |
|---|---|
| **Time** | ~50 min, in pairs |
| **You need** | The course server: `micromamba activate structures` (HMMER, BLAST+, Foldseek, TM-align); databases are already there |
| **You will learn** | To say what an unknown protein is, how sure you are, and what the evidence does **not** let you claim |

## The case

Two proteins were recovered from genomes assembled from environmental metagenomes. Nobody has studied
them. They reach you with no name, no organism and no accession, just `secret_seq1` and `secret_seq2`,
and the question is the one you will be asked for the rest of your career:

> *"What is this protein, and how sure are you?"*

These sequences are unpublished. Treat them as confidential: do not post them anywhere, and do not submit
them to a public server that stores what you send it.

## The data

```bash
micromamba activate structures
ls /opt/gdav/data/newprots/
```

| File | What it is |
|---|---|
| `secret_seqs.faa` | the two protein sequences |
| `secret_seqs.fna` | the same two, as nucleotides |
| `seq1.pdb`, `seq2.pdb` | a predicted structure for each |

Work in your own directory (`mkdir -p ~/newprots && cd ~/newprots`); `/opt/gdav/data` is read-only.

## What to do

Nobody is going to tell you which tools to run. You have met all of them in this course, and choosing is
the exercise. A good answer uses more than one kind of evidence and says where the different kinds agree
and where they do not.

Worth settling for each sequence:

1. **What family is it in**, and how strong is that assignment? Report the actual numbers, not an impression.
2. **How similar is it to the closest protein anyone has ever characterised experimentally?** Put that
   number next to what you know about the twilight zone.
3. **Is the catalytic machinery intact?** Find it and say where it is.
4. **Does the structure tell you anything the sequence does not?** One of the two has a region that the
   sequence-based tools leave unannotated. Find it and work out what it is.
5. **Where would this protein be in the cell?** Look at the first thirty residues.

## What you should be able to say

Come to the discussion ready to defend three things:

- What you think each protein is, and which of the two you are more confident about.
- The evidence, with numbers (E-values, identities, coverages, scores) and the tool and database version
  that produced each one.
- **One sentence on what your evidence does not establish**, and the experiment that would settle it.

> A family name in a database is a hypothesis someone else made, and a family can be *named* after one
> activity while containing enzymes that do something else. Report what you found, not what the name
> promises.
