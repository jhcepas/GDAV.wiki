# Functional annotation of unknown sequences

| | |
|---|---|
| **When** | After session 6 (Comparative and functional genomics resources) |
| **Time** | ~50 min, in pairs, then discussion |
| **You need** | A web browser. Optional: the command-line fallback on the course server (below) |
| **You will learn** | To combine online resources (BLAST, InterPro, UniProt, KEGG, taxonomy) to say what a protein is, where it comes from, and how sure you are |

Four protein sequences, four detective cases. For each one, **write down the evidence**, not only the answer: which
resource, which hit, which E-value or identity, which domain coordinates.

The sequences are in [`exercises/functional_annotation/sequences.faa`](https://github.com/jhcepas/GDAV/blob/master/exercises/functional_annotation/sequences.faa)
of the course repository (and below).

## Resources

| Question | Where to go first |
|---|---|
| Homologs, closest known protein, organism | [UniProt BLAST](https://www.uniprot.org/blast), [NCBI BLASTp](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins), [HMMER phmmer](https://www.ebi.ac.uk/Tools/hmmer/) (taxonomy filter) |
| Domains and families (with coordinates) | [InterPro / InterProScan](https://www.ebi.ac.uk/interpro/search/sequence/), HMMER hmmscan (Pfam) |
| Pathways | [KEGG](https://www.kegg.jp/) (gene and pathway pages) |
| Functional annotation by orthology | [eggNOG-mapper](http://eggnog-mapper.embl.de/) |

> **If the web services are slow** (36 students querying at once can hit their fair-use limits), use the
> course server, where everything is installed:
> ```bash
> micromamba activate gdav
> git clone https://github.com/jhcepas/GDAV.git          # or `git -C GDAV pull`
> cp GDAV/exercises/functional_annotation/sequences.faa .
> D=/opt/gdav/data/annotation                             # Pfam-A and Swiss-Prot, ready to use
> hmmscan --cut_ga --domtblout domains.tsv $D/Pfam-A.hmm sequences.faa > /dev/null
> grep -v '^#' domains.tsv | awk '{print $4, $1, $13, $18"-"$19}' | column -t      # query, domain, i-Evalue, coordinates
> blastp -query sequences.faa -db $D/swissprot -evalue 1e-5 -max_target_seqs 5 \
>        -outfmt "6 qseqid sseqid pident length qlen slen evalue stitle" | column -t -s $'\t' | cut -c1-200
> ```
> Swiss-Prot only contains reviewed proteins: for the less known sequences you will still need UniProt/NCBI online.

---

## Case 1. Two bacterial proteins

```
>Seq1
MNESVARVFDRILRGLGLKTLNAQFLLSYALMFGLAACASVALYLSMSISPETINVAGAQRMLSQKMAREALQLRLGAGDPKALAATIAQYERSAADLDAGNAERNVSRMGAPEIAAQRQKVAQIWGRYRAMLDQVAQPASQVDLRGFSQYSTELLGELNNLVSLMSARADSVQHTQMWIAFGCLLAILVLVVLGRQFGLAPLMRQLRGLEVALTEVGAANFTHALAAGHADNEIGRIVAGYERMRQDVSGLLANVKRSAAETDKDVAEALEQALGAGDQVARQHQDLDQVATAMNEMSATVAEVARHANHAAHSTRDAAALAHEGRRLVEHASSQTGALAEELEQTALALNTLHQHAGSVGQVLTVISSIAEQTNLLALNAAIEAARAGEAGRGFAVVADEVRSLANRTQQSTQEIQGLIEQLQDGANDAVAAMRGSASHAQSNLVEADSAAQALGRIVATVEELDGLNQQIATAAEEQSQVAQDIDRNITNVSGLSEQAHEGTAAVLSANQRVKEHMAGLRVVLGRFRT
>Seq2
MSMDISDFYQTFFDEADELLADMEQHLLVLQPEAPDAEQLNAIFRAAHSIKGGAGTFGFSVLQETTHLMENLLDEARRGEMQLNTDIINLFLETKDIMQEQLDAYKQSQEPDAASFDYICQALRQLALEAKGETPSAVTRLSVVAKSEPQDEQSRSQSPRRIILSRLKAGEVDLLEEELGHLTTLTDVVKGADSLSAILPGDIAEDDITAVLCFVIEADQITFETVEVSPKISTPPVLKLAAEQAPTGRVEREKTTRSNESTSIRVAVEKVDQLINLVGELVITQSMLAQRSSELDPVNHGDLITSMGQLQRNARDLQESVMSIRMMPMEYVFSRYPRLVRDLAGKLGKQVELTLVGSSTELDKSLIERIIDPLTHLVRNSLDHGIELPEKRLAAGKNSVGNLILSAEHQGGNICIEVTDDGAGLNRERILAKAASQGLTVSENMSDDEVAMLIFAPGFSTAEQVTDVSGRGVGMDVVKRNIQKMGGHVEIQSKQGTGTTIRILLPLTLAILDGMSVRVADEVFILPLNAVMESLQPREADLHPLAGGERVLEVRGEYLPIVELWKVFNVAGAKTEATQGIVVILQSGGRRYALLVDQLIGQHQVVVKNLESNYRKVPGISAATILGDGSVALIVDVSALQAINREQRMANTAA
```

1. What is each protein? From which organism?
2. Are they multidomain proteins? Which domains, and where (coordinates)?
3. Do they belong to the same pathway (check KEGG)? Could they work **together** in the same cell?
4. Some domain searches also report weak hits to proteins such as "SNARE" or "perilipin" for Seq1. Would you
   believe them? Why?

---

## Case 2. A sequence from the ocean

The Ocean Microbial Reference Gene Catalog (OM-RGC v2, *Tara* Oceans) contains genes predicted from metagenomes
of the prokaryote-enriched size fraction of seawater. This one has no annotation in the catalogue:

```
>OM-RGC.v2.025549130
MKTRSRLAQKTQTKSPKLIFATERELSRWQNPVILAHDKAATMAAIASLNVSAVFGKKAPVKKAPVKKTGAKKAPVRKSSGGKRQGNIGPNRTLWNGWDSNPEPPSYLDGTLPGDAGFDPAGLSKPVEYLQFELDSLNQSAAINPIGGVIGKLKKVDNKPTERTIVVRT
```

1. Does the sequence have homologs? Is it a known gene or a novel sequence?
2. Any hint on its function? Metabolic pathway?
3. Does it have a known domain? How much of the protein does the domain (or the best hit) cover?
4. Does it look prokaryotic or eukaryotic? Which is the closest organism?
5. The catalogue was supposed to contain prokaryotic genes. How can this sequence be there? A few bacterial
   genomes in UniProt also contain similar sequences: what do you think of those hits?

---

## Case 3. A protein from a fungal pathogen

The following protein was predicted from a high-quality genome assembly of *Talaromyces marneffei*, a dimorphic
fungus that causes talaromycosis, a life-threatening infection in immunocompromised patients:

```
>unknown_Talaromyces_marneffei_protein
MSYGSKKWQDWVLDEDEALPLIEHAYKRGINTWDTADTYSHGLLSEEILGKALKKYSIPRHRVVILTKCYFGVTDEPNDGKLPPISACNRNDGDWVNRVGLSRKHIFDAVDASVKRLGTYIDVLQIHRLDRETPREEIMKALNDVVESGKVRYIGASTMAAWEFQTLQNIAARNGWHQFISMQYHNLLAREEEREMIPYCLDSGGGLIPWSSMARGVLARPWGSRSSVRENTDATLQLLVRSRETEADKAIVVRVEEIAKKKKNISMAQVAIAWVLSHPKENPILGLSSKERIDEAVAAIKVQLTPEEIKYLEEPYRPKALTALER
```

1. Which protein family is it? Which is its best characterised homolog (Swiss-Prot)?
2. Which organisms have the most similar sequences, and how similar? (Tip: HMMER phmmer or BLAST with a taxonomy
   filter; look at the identity, not only the order of the hits.)
3. How similar is it to the proteins of *T. marneffei* itself and of other *Talaromyces* species?
4. What is your hypothesis about the origin of this sequence? List the possible explanations and the evidence
   for and against each one. What would you check before publishing it as a *T. marneffei* gene?

---

## Closing question

In the three cases, what did the **name** of the sequence (its label in a database, catalogue or genome) tell you,
and what did the **evidence** tell you?

---

<sub>Sequences: `exercises/functional_annotation/sequences.faa`. Course server fallback databases: Pfam-A (current
release, `hmmpress`ed) and UniProtKB/Swiss-Prot (BLAST database) in `/opt/gdav/data/annotation`; the versions are in
`Pfam.version` and `reldate.txt` there.</sub>
