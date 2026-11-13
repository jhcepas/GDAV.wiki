# Annotation detective

*Challenge after session 1 (Comparative genomics). About 30-40 min, alone or in pairs.*

You have sequenced the genome of a soil *Streptomyces*. The annotation pipeline calls one of its genes
**"beta-lactamase"**, and a reviewer of your paper asks: *"what is the evidence that this protein
degrades beta-lactam antibiotics?"* Before answering, you look at how UniProt itself names proteins.

Five UniProtKB entries, all with "beta-lactamase" somewhere in their story:

| Case | Accession | Organism | Name in UniProtKB |
|---|---|---|---|
| A | [P62593](https://www.uniprot.org/uniprotkb/P62593) | *Escherichia coli* | Beta-lactamase TEM |
| B | [A0A1D7VNM5](https://www.uniprot.org/uniprotkb/A0A1D7VNM5) | *Streptomyces lydicus* | Beta-lactamase (EC 3.5.2.6) |
| C | [A0A086MRT6](https://www.uniprot.org/uniprotkb/A0A086MRT6) | *Streptomyces mutabilis* | Beta-lactamase |
| D | [A0ABN4E3A6](https://www.uniprot.org/uniprotkb/A0ABN4E3A6) | *Streptomyces lividans* TK24 | Metallo-beta-lactamase domain-containing protein |
| E | [Q16775](https://www.uniprot.org/uniprotkb/Q16775) | *Homo sapiens* | Hydroxyacylglutathione hydrolase (glyoxalase II) |

## How to look at the evidence

**On the web (enough to solve the whole challenge).** Open each entry at uniprot.org and look at:
- the **header**: *Status* (reviewed = Swiss-Prot, unreviewed = TrEMBL), *Protein existence* and
  *Annotation score*; the *Publications* tab gives the number of papers;
- **Names & Taxonomy**: next to each name and EC number there is an evidence label. Click it to see the
  evidence code and its source. *Imported* = copied from the original sequence submission;
  *Automatic Annotation* = UniProt's automatic rules (ARBA, UniRule); *InterPro Annotation* = derived from a
  domain match; *N publication(s)* = manual annotation from the literature (click to see whether it is
  experimental);
- **Function**: catalytic activity and function, each with its own evidence label;
- **Family & Domains**: InterPro, Pfam and PANTHER families (what the protein most likely is);
- for reviewed entries, also *Structure* (PDB entries) and *PTM / Processing* features.

**On the server.** The script in the course repository prints the same information for all entries:

```bash
git clone https://github.com/jhcepas/GDAV.git
cd GDAV/exercises/annotation_detective
python3 annotation_evidence.py --file entries.tsv            # live UniProt data
python3 annotation_evidence.py --offline --file entries.tsv  # snapshot of UniProt release 2026_04
```

Evidence codes come from the Evidence & Conclusion Ontology (ECO). The most important ones here:
*experimental evidence* (manual), *match to sequence model* (automatic rules or curator-checked motifs),
*match to InterPro member signature* (a domain was found), and *imported information* (copied from the
original sequence submission). See [UniProt evidence help](https://www.uniprot.org/help/evidences).

## Task

For each case fill in a table with: database section (Swiss-Prot or TrEMBL), annotation score,
protein existence level, the evidence behind the **name** (code + source), the evidence behind the
**EC number / catalytic activity** (if any), number of publications, and the InterPro families.

## Questions

1. Which of the five proteins has **experimental** evidence for its activity? Where in the entry is that
   evidence (it is not always next to the name)?
2. B and C are both called "Beta-lactamase" in TrEMBL. **Who** gave each of them its name? Which of the
   two names would you trust more, and why?
3. D is called "Metallo-beta-lactamase domain-containing protein". Where does the name come from? What do
   its InterPro families suggest that it really does? Is the name wrong, or just uninformative?
4. E has the same fold as D (metallo-beta-lactamase fold) but a very different activity. What does that
   tell you about naming proteins after a domain?
5. You must name protein C in your genome paper. What would you call it, and what additional evidence
   would you look for before calling it a beta-lactamase?
6. A new genome is annotated automatically by similarity to protein C. Draw the chain of evidence behind
   the new annotation. How many steps are there between it and a real experiment?
7. *(Optional)* A and B belong to one InterPro family; C, D and E to another, unrelated fold. Can the
   same activity appear in two unrelated protein folds? We come back to this in session 2.
