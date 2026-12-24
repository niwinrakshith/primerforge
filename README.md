# PrimerForge

**New here? Read [USER_GUIDE.md](USER_GUIDE.md). Mac: double-click `start.command`.**

Primer and probe design for any organism and any gene, with in-silico PCR
against many strains of the target and its closest relatives. Internal lab
tool. Bacteria, fungi, parasites, viruses, phages and resistance genes all go
through the same pipeline.

Two modes:

- **qPCR** — primer pair plus hydrolysis probe, 70–150 bp amplicon
- **Conventional** — primer pair only, 100–800 bp amplicon

Two ways in: a web app with a plain-language box, or the command line.

## Setup (once)

```bash
bash setup.sh
conda activate primerforge
```

Installs BLAST and MAFFT from bioconda, plus `primer3-py` and `streamlit`.
If BLAST is already on your PATH, `pip install -r requirements.txt` is enough.

## Use

**Web app**

```bash
streamlit run app.py
```

Then type what you want, for example:

- `qPCR for Helicobacter pylori glmM gene`
- `conventional PCR for the urease gene of H. pylori` — a description; it asks which urease gene
- `qPCR for SARS-CoV-2 N gene`
- `primers for T4 phage major capsid protein`
- `Plasmodium falciparum 18S rRNA qpcr`
- `qPCR for Candida auris` — no gene, so a specific region is found for you
- `qpcr primers for Enterobacteriaceae panel - blandm, blakpc, oxa-48like, ctx-m`
- `RT-qPCR for human GAPDH` — mRNA, across an exon junction
- `qPCR for mouse Il6 mRNA, SYBR green`
- `16S metabarcoding of soil bacteria, MiSeq 2x300` — one pair for a whole group
- `how well does 515F/806R cover Bifidobacterium`
- `universal primers for insects, COI`
- `site-directed mutagenesis S450L in my plasmid` — then upload it
- `insert a FLAG tag after residue 5`
- `delete residues 100-120 from my construct`
- `ARMS primers for rs1801133` — SNP genotyping, allele-specific primers
- `detect rpoB S450L in M. tuberculosis` — a resistance mutation
- `genotype Factor V Leiden, two tubes`
- `sequencing primers to cover my whole plasmid` — then upload it
- `primer walk over the insert, 700 bp reads`
- `clone my gene into pET-28a with an N-terminal His tag` — then upload both files
- `Gibson cloning of GFP into pUC19`
- `colony PCR to check my insert in pET-28a` — then upload the plasmid file
- `qPCR for KanR in my plasmid`

It shows how it read your request before running, and every setting stays
editable under **Settings**. There is no API key and no model call: the prompt
is parsed by rule, so the same wording always gives the same run and it works
offline.

**Command line**

```bash
python run.py --target "Helicobacter pylori" --gene glmM
python run.py --target "H. pylori" --gene urease --gene-choice ureB
python run.py --target SARS-CoV-2 --gene N
python run.py --target 573 --sequence my_target.fasta --mode qpcr
python run.py --target "Candida auris"                      # no gene
```

| Flag | Default | What it does |
|---|---|---|
| `--gene` | — | gene name, locus tag, or product text. Omit to search for a region |
| `--sequence` | — | FASTA file or raw sequence to target |
| `--targets N` | 50 | target genomes, picked to be diverse (capped by size for big genomes) |
| `--degenerate` | `auto` | IUPAC bases: `auto` (only when plain primers miss strains), `never`, `always` |
| `--gene-choice` | — | which gene, when `--gene` matches several |
| `--mode` | `qpcr` | `qpcr`, `sybr` (no probe) or `conventional` |
| `--walk FILE` | — | sequencing walk over this sequence; with `--region`, `--read-len`, `--one-strand`, `--no-standard-primers` |
| `--clone` | off | cloning primers; with `--insert`, `--vector`, `--method`, `--tag`, `--tag-position`, `--enzymes` |
| `--rt` | off | RT-qPCR: design on the gene's mRNA (exon junctions) |
| `--variant` | — | one transcript variant (NM_...) |
| `--plasmid FILE` | — | plasmid GenBank/FASTA; with `--job`, `--feature`, `--insert-len` |
| `--relatives N` | 6 | close relative species used as non-targets |
| `--also-exclude ...` | — | extra non-target organisms by name or taxid |
| `--sets N` | 5 | candidate sets to design |
| `--window N` | 400 | window size for the automatic region search |
| `--out DIR` | `reports` | where the HTML and CSV go |

Output: a ranked summary in the terminal or browser, an HTML report with
figures, a CSV you can paste into an oligo order, and the full
`runs/<timestamp>/result.json`.

## What it does

One pipeline for every request:

```
prompt -> questions -> genomes -> gene copies -> alignment -> conservation mask
       -> Primer3 -> (IUPAC if needed) -> in-silico PCR -> rank -> report
```

1. **Organism.** Any name NCBI Taxonomy knows, including shorthand:
   `H. pylori`, `T4 phage`, `SARS-CoV-2` are resolved through NCBI's own name
   suggestions.
2. **Genomes, chosen to be diverse.** Up to 50, spread across countries,
   years and studies (for viruses also lineages), so 50 genomes are not one
   outbreak 50 times. Complete genomes first; drafts only if too few exist.
   Large genomes get fewer (a download budget of ~600 Mb). Viruses with
   millions of records (SARS-CoV-2) use recent releases plus the reference.
3. **The gene.** By name (`glmM`), description (`urease subunit beta`,
   `major capsid protein`), older names (`ureC` = glmM in H. pylori) or
   interchangeable words (`capsid` = `head` in phage annotations). When
   several genes match, it stops and asks which. If the RefSeq annotation
   lacks the gene (common for eukaryote rRNA), the submitter's GenBank
   annotation is tried.
4. **Every copy, in every genome.** The gene from the annotated genome is
   BLASTed against all target genomes, so unannotated copies are found and
   multi-copy targets (IS6110: 1–27 per genome) are handled.
5. **Alignment.** MAFFT aligns the distinct copies; each position gets the
   share of copies that agree with the consensus.
6. **Design.** Primer3, with positions that vary in >5% of copies masked so
   no oligo sits on them (relaxed to 10%, then 20%, only if nothing fits).
7. **IUPAC, only when needed** (below).
8. **In-silico PCR** against every target genome and every non-target.
9. **Non-targets.** The closest relatives: half the slots for the nearest
   cousins (same species complex first), half for the best-sequenced species
   of the genus; sister genera when the genus has too few (Salmonella ->
   E. coli, Klebsiella, Citrobacter ...). Plus a host and anything you name.
   Genomes over 200 Mb (human) cannot be downloaded; the report says so.

## Specific to the target, not just conserved in it

Conserved stretches of a gene are often conserved in its relatives too (18S
across all *Plasmodium*). So when the best set amplifies a relative:

1. the same gene is found in every relative's genome and aligned to the target
2. hundreds of Primer3 candidates are drawn
3. each is scored by how many relatives it can tell apart: a difference in a
   primer's last 5 nt, 4+ differences in a primer, or 3+ in the probe
4. the best go through the full in-silico PCR, and a set that keeps the
   relatives out while detecting nearly as many targets is ranked first

For multi-copy genes (18S, 16S, IS6110), a position counts as conserved if
every strain has **at least one** copy carrying it, because one copy is
enough to amplify. *P. falciparum* carries two 18S types that differ from
each other; counted per copy, its species-specific positions looked variable
and were masked away.

## RT-qPCR (mRNA)

Name an organism's gene — `RT-qPCR for human GAPDH`, `qPCR for mouse Il6
mRNA`, `RT-qPCR for Candida albicans ACT1` — and the design is made on the
transcript, not the genome. Common names work (human, mouse, rat, yeast,
zebrafish, CHO ...).

1. The gene comes from NCBI Gene with every transcript variant and its
   genomic locus.
2. Exons are found by aligning each transcript back to the locus; exons too
   short for BLAST are found by exact match (yeast *ACT1* starts with a 9 nt
   exon; human GAPDH has one too).
3. Primers are kept on the parts shared by every variant, unless you name
   one variant (`variant NM_002046.7`).
4. Genomic DNA is excluded in one of two ways, best first:
   - a primer **spans an exon-exon junction** (at least 7 nt on its 5' side,
     4 nt on its 3' side), so it cannot bind genomic DNA at all
   - the primers sit in **different exons**, and the in-silico PCR measures
     what genomic DNA would give
5. Every set is run against the gene's variants, every other transcript of
   the organism (paralogs and transcribed pseudogenes), the gene's own locus
   and, for small genomes, the whole genome.
6. The report says which junction each set uses, which variants it detects
   and the genomic-DNA product size.

**SYBR Green** is a third assay type alongside qPCR-with-probe and
conventional PCR: qPCR-sized products, no probe.

## Finding a run again

Every design lands in its own dated folder, which is useless three
months later. So runs are indexed: give one a name, file it under a
project, star it, and find it again by organism, gene, variant,
plasmid, mode or date.

**Search by primer sequence.** Paste a sequence off a tube you can no
longer place and it finds the run that designed it, matching either
strand and accepting a fragment. Word searches ignore the sequences, so
looking for "cat" does not return half the store.

**Compare two runs.** Oligos are matched by sequence rather than by
name, because the name is regenerated each run and the sequence is what
you ordered. The comparison says what is shared, what went, what came,
which figures moved and by how much, which settings differed, and
finishes with a sentence: the same oligos and the same numbers, the same
oligos with something re-measured, or two different designs.

**Export a project** as one folder: a report, an order sheet and the raw
result per run, one table of every oligo in the project, and a contents
page linking them. If one report cannot be built the run is still
exported with its result and its oligos, and the index says why — a
handover should not quietly lose a run.

The index is a single file beside the runs and is rebuilt from the runs
themselves whenever it is missing, so deleting it loses nothing but the
names people typed.

From the command line:

```
python run.py --list                      what has been designed before
python run.py --find rs1801133            find a run again
python run.py --find GTGYCAGCMGCCGCGGTAA  find it by a primer sequence
python run.py --compare RUN_A RUN_B       what changed between two
python run.py --name RUN --as "V4 assay" --project "CRO panel"
python run.py --export "CRO panel" --out handover/
```

## Ordering and running it

Every report ends with the two things that otherwise get done by hand on
the morning the oligos are needed.

**An order sheet**, laid out for IDT's bulk-input box, Sigma, Eurofins,
or as a plain table, and written as a separate CSV you can upload. Each
oligo gets its own scale and purification rather than one setting for
all: a probe is always HPLC, because unpurified synthesis leaves chains
that carry the reporter but not the quencher and those lift the
background of every well; a 50-mer is HPLC and a 70-mer PAGE; a plain
20-mer is desalted. Two probes in one tube are given different
reporters and the channel to read each in. A degenerate primer is
flagged as a machine mix, and inosine is called what it is — one base
that pairs with all four, not a mixture.

**The bench protocol**, worked out from the design rather than copied
from a template:

- how much TE makes a 100 uM stock from the nmol the tube states, and
  the working dilution under it;
- a master mix table for however many reactions you ask for, with 10%
  over for pipetting, which adds up exactly to the reaction volume;
- the annealing temperature the primers imply — five degrees under the
  lower Tm for Taq, the lower Tm plus three for Q5, as NEB specify — with
  a gradient to try the first time;
- extension time from the real amplicon length;
- the controls that run belongs with, and what to change when it fails.

The protocol knows what kind of reaction it is for. A sequencing walk
gets no master mix, because each primer goes in its own reaction. A
two-tube genotyping assay is told plainly that the two allele-specific
primers must never share a mix, and which oligo goes in which tube.
Mutagenesis gets Q5 cycling and the KLD step; the QuikChange layout gets
DpnI and no ligation.

No prices: they change, they differ by account, and nothing here places
an order.

## The report

Every mode writes the same document, whatever the design was: the
primers, the figures, the checks, then three things that are easy to
lose and hard to reconstruct later.

**Where it came from.** The date, the request exactly as it was typed,
the settings that shaped the run, the commit of PrimerForge that did it,
and the versions of Primer3, BLAST and MAFFT underneath — plus a warning
when the code had uncommitted changes. Only settings that bear on that
kind of run are listed: a mutagenesis report does not claim a sequencer.

**A methods paragraph.** Three to six sentences written from the run's
own numbers, ready to paste into a paper and edit. Each mode has its
own, naming what it actually did — the Q5 report says kinase, ligase and
DpnI, the QuikChange one says DpnI and no ligation.

**An appendix** listing every accession tested, so the coverage figures
can be checked rather than taken on trust.

The whole thing is one HTML file with the stylesheet and the figures
inside it — nothing is fetched from the internet, so it still opens
years later from a shared drive. Print it to PDF from the browser and
the print rules take over: no dark mode, no page-break through a table,
appendices expanded, and link targets spelled out.

## Metabarcoding and universal primers

One primer pair for a whole group rather than one organism. Name the
group and the marker is chosen for you — 16S for bacteria and archaea,
ITS for fungi, COI for animals, 18S for eukaryotes and plankton, rbcL,
matK or trnL for plants — or name the marker yourself.

**The published pairs are measured, not quoted.** Fifteen of them are
catalogued with their source, from 27F/1492R to the Earth Microbiome
Project's 515F/806R, Stoeck's eukaryote V4 pair, White's ITS primers and
Leray's COI window. Each is then run against a real set of sequences for
the group you named — pulled from NCBI genomes, or from a FASTA you
upload (a SILVA, UNITE or BOLD export) — and reported on four counts:

- **coverage**, the share of the group it amplifies with no mismatch in
  the last five bases and at most three anywhere, plus a relaxed figure
  allowing one mismatch near the 3' end;
- **which genera it misses outright**, because a pair at 97% overall can
  still have a blind spot that matters to you;
- **resolution**, the share of sequences whose amplicon differs from
  every other — the ceiling on what the sequencing can tell apart,
  however deep you go;
- **whether it fits the run**, since two 300-base reads cover 600 bases
  and need about 20 of overlap to be merged at all.

16S primers are reported in E. coli numbering, as their names use. The
reference is read out of the E. coli K-12 genome rather than written
into the code, so 515F really is checked against position 515.

**A pair is also designed from the group's own alignment.** Conserved
anchors are found either side of a variable stretch, with IUPAC bases
where the group genuinely varies, and the 3'-most base of every primer
has to be all but invariant. Each candidate is then measured exactly the
way the published ones are. On *Lactobacillaceae* this rediscovers 27F
(with a Y where Lane has an M, which is what that family's sequences
actually say); on a set of fungal ITS sequences it rediscovers ITS3 and
ITS4.

The oligos come out with Illumina's two-step overhangs ready to order,
and heterogeneity spacers if you ask: an amplicon library is the same
base at every position early in the run, which the instrument cannot
focus on, and staggering the start fixes it.

Inosine is handled as the single base it is. jgHCO2198 carries three of
them; counted as N they would make it a 2048-fold mixture rather than
one oligo.

## Site-directed mutagenesis

Making a change, rather than detecting one. Upload the plasmid, say what
you want changed, and get the primers plus the plasmid you will end up
with. The change can be a residue (`S450L`, `Ser450Leu`), a base
(`c.742G>A`), an insertion (`insert FLAG after residue 5`,
`insert GGSGGS after residue 20`), a deletion (`delete residues 100-120`,
`delete bases 300-320`), a truncation (`truncate at 250`) or an alanine
scan across a short stretch.

Two primer layouts are built, and whichever checks out is shown first:

- **Back-to-back** (NEB Q5 style). The primers do not overlap, their 5'
  ends meet, and the whole plasmid amplifies exponentially. NEB ask for at
  least 10 template-matching bases at each 3' end; a substitution of up to
  six bases sits inside the forward primer, anything longer rides on its
  5' end, an insertion past six bases is split over both 5' ends (up to
  about 100 bases in all), and a deletion is made with two ordinary
  primers that flank what is going. Annealing is Tm + 3, as NEB advise.
- **Overlapping** (Agilent QuikChange style). Both primers carry the
  change and anneal to the same stretch: 25-45 bases, the change in the
  middle with 10-15 correct bases either side, and Tm ≥ 78 °C by
  Agilent's own formula, `Tm = 81.5 + 0.41(%GC) - 675/N - %mismatch`. For
  an insertion, N leaves out the inserted bases, because those are in the
  primer but not in the template; for a deletion it does not, because
  that primer is template sequence throughout.

**Nothing is designed on trust.** The new codon is picked for the host
(*E. coli*, human or yeast codon usage) and, among equals, for the fewest
base changes, so the trace is easy to read. Then the design is carried
out in silico: the product is amplified from the real template,
circularised, and compared base for base with the plasmid that was asked
for. The protein is translated before and after, so a frame shift, a lost
residue or an unintended stop cannot slip through — and the natural stop
at the end of the gene is not mistaken for a new one when an in-frame
insertion moves it along.

Before anything is built, the residue is checked against the real
sequence. Ask for `E104K` in TEM-1 and you are told residue 104 is S and
that the glutamates are at 102 and 108 — the β-lactamase Ambler
numbering is not the sequential one — and nothing is designed, because
changing the wrong codon is worse than changing none.

**Screening the colonies.** Every enzyme in the table is tried on the
plasmid before and after, and any that gains or loses a site is reported,
so a single digest can tell the clones apart. When nothing changes, silent
codon changes beside the edit are searched for one that would create a
unique site without touching the protein.

A FASTA upload carries no annotation, so the reading frames are found and
the longest is used for counting residues. The bench steps come with the
design: cycling, the DpnI digest that destroys the template, the KLD step
that closes the circle for the back-to-back layout, and what to sequence.

## SNP genotyping (ARMS)

Name a variant and get primers that tell its two alleles apart. The variant
can be an **rs number** (`rs1801133`), a **well-known name**
(`MTHFR C677T`, `Factor V Leiden`, `sickle cell`), a **mutation in a gene of
an organism** (`rpoB S450L in M. tuberculosis`, `gyrA S83L in E. coli`,
`23S A2143G in H. pylori`), or **your own sequence** with the variant written
in as `[C/T]`.

An allele-specific primer ends on the variant base. On the other allele that
last base cannot pair, and a polymerase extends a 3' mismatch badly, so the
wrong allele stays unamplified — the amplification-refractory mutation system
(Newton 1989). One terminal mismatch is often not enough, so a second,
deliberate mismatch goes at **position −2 from the 3' end**, which is the
third base counting the terminal one as 0 (Ye et al. 2001, *NAR* 29:e88).
The matched allele then carries one mismatch and still amplifies; the other
carries two and does not. Which mismatch to add depends on which bases face
each other, and the two are paired as Ye sets out:

| 3' terminal mismatch | strength | deliberate mismatch added |
|---|---|---|
| G/A, C/T | strong | weak (C/A or G/T) |
| A/A, C/C, G/G, T/T | medium | medium |
| C/A, G/T | weak | strong (G/A or C/T) |

Three formats are designed and checked, and the one that comes out best is
shown first:

- **Tetra-primer ARMS** — two allele-specific inner primers and two outer
  primers in one tube. Each allele gives its own band size and the outer
  pair gives a control band, so one gel lane is a genotype.
- **Two tubes** — one allele-specific primer per tube with a shared partner.
  Chosen automatically when the sequence either side of the variant differs
  so much in GC that one annealing temperature cannot suit both inner
  primers; both allele primers then read from the same side.
- **Allele-specific qPCR** — common primers and one probe per allele, read
  in two channels. Each probe must sit over the variant and be at least 5 °C
  apart between the alleles.

Every design is run through a simulated PCR on all three genotypes, and the
report shows the gel you should see. The checks are: each allele-specific
primer must fire on its own allele and be refractory on the other; no
unexpected band in any lane; every 3' end checked across the whole genome
where the genome is small enough, together with the products those sites
would make. For a microbial variant the assay is then run in silico on up to
20 diverse genomes and its call compared with the base each genome actually
carries.

A coding change is checked against the real protein before anything is
designed: if codon 450 is not a serine, nothing is designed and you are told
where the serines nearby are. Numbering conventions that differ by a fixed
offset are handled — `rpoB S531L` (E. coli numbering) is recognised as
*M. tuberculosis* S450L and the note says so.

## Sequencing walks

Upload a plasmid or an insert and get a set of primers whose Sanger reads
cover it end to end, with a map of what each read reaches.

The read model follows what sequencing cores publish: the first **50 bases**
after a primer are not reliable, so a primer is placed at least that far
before the sequence you need (MGH: "at least 50-60 bases upstream of your
sequence of interest"); peaks stay sharp for about **500 bases** and are
readable out to about **750** (Oregon State CQLS), so 500 good bases is the
default read and you can raise it; consecutive reads overlap by 60 bases.

Primers are 18-24 nt, Tm 55-60 °C, GC 40-60%, preferring a G or C at the 3'
end (GENEWIZ, Karolinska, MGH). Each one is checked to bind **once** in the
whole template, on either strand, because a sequencing primer with a second
site gives a mixed trace. A read is cut short where a run of 8 or more of
the same base sits in its path, since the polymerase slips there and the
trace after it cannot be called (Yale), and the next primer is placed past
the run.

**Standard primers already on the vector** (M13, T7, SP6, BGH, CMV, pGEX,
pBAD) are found in the sequence and used first — they cost nothing and most
labs have them. The map draws them dashed and the table says "already
standard" instead of "order".

Both strands are covered by default, which is what most labs accept as a
verified sequence. Anything that cannot be covered is said plainly: on a
linear template the first ~70 bases cannot be read with a forward primer at
all, because the primer would have to sit before the sequence begins.

## Cloning

Upload the fragment and the destination vector (GenBank keeps the feature
names) or name an organism and gene and let it fetch the fragment. Three
ways to join them:

- **Restriction cloning.** Enzymes are chosen that cut the vector once and
  the insert not at all. The tail carries the site plus the extra bases the
  enzyme needs to cut near the end of a PCR product — 6 bp as a rule, 8 for
  NotI, XbaI and SpeI, following NEB's "cleavage close to the end of DNA
  fragments".
- **Gibson / NEBuilder / In-Fusion.** The tail is the vector's own end,
  18–40 nt, grown until it reaches 48 °C. A frame fix extends the arm with
  the vector's own next bases, so no foreign codon appears at the junction.
- **Golden Gate.** A type IIS site (BsaI, BsmBI, BbsI, SapI) plus a 4 nt
  fusion site, so the enzyme cuts its own site away. The vector's own
  overhangs are read from its two sites; if those sites face the wrong way
  — the digest would take the origin with them — it says so instead of
  designing.

Every design is finished by **building the plasmid it would produce and
reading it back**: the ends are checked base by base, and when the insert is
fused to a tag the construct is translated. The report gives the predicted
protein, the junction peptide, and whether the fusion is in frame at both
ends.

Vectors numbered against their own promoter (pET-28a among them) are turned
round first, so the insert does not go in backwards. Only the annealing part
of each primer is used for its Tm, because the tail does not bind in the
first cycle.

## Plasmids

Upload or paste the plasmid (GenBank keeps feature names; FASTA works too;
from SnapGene or Benchling use *Export → GenBank*). Accession lookup is not
possible from this environment. Circular sequences are handled: each design
is made on a copy rotated to put the region of interest in the middle.

- **Check an insert (colony PCR).** Flanking primers on the vector, with the
  band size on the construct and on the empty vector, both measured in
  silico. If the insert's sequence is in the file, a vector + insert pair
  that gives a band only with the insert in the right orientation. Standard
  primers already on the vector (M13, T7, SP6, BGH, CMV, pGEX, pBAD) are
  listed with their band sizes.
- **Detect the plasmid.** Primers specific to the plasmid, checked against
  the host genome (E. coli by default). Sets on backbone shared by most lab
  plasmids (ori, resistance marker, lac) are flagged and ranked lower.
- **Amplify a feature** named in the file (KanR, lacI, GFP ...).

Resistance markers are recognised by sequence (NCBI AMR catalogue), so an
unlabelled FASTA still shows "blaTEM", "aph(3')-Ia" and so on.

## IUPAC degenerate primers

Tried only when plain primers detect fewer than 95% of the targets (setting:
when needed / never / always). Rules:

- a degenerate base only where a variant is seen in **2 or more** sequences
- **never in the last 5 nt** of a primer's 3' end
- at most **3 positions and 8-fold** per primer; the probe at most **1**
- every variant of a degenerate oligo is tested in the in-silico PCR

A degenerate set is ranked first only when it detects clearly more (2+
points, or reaches 95% where plain could not) without losing specificity.
Plain and degenerate are always listed side by side. Families split into
groups (CTX-M) keep plain group-specific assays, because a broad degenerate
primer would overlap them and cost a tube in a panel.

## In-silico PCR: how a site is judged

- BLAST (`blastn-short`) finds every place each oligo could bind.
- The full site is rebuilt from the genome, including bases BLAST left out of
  its alignment, and the duplex Tm is computed with mismatches
  (nearest-neighbour, at the PCR's salt and primer concentration).
- A primer binds if its last 5 nt match exactly and its Tm drops no more than
  5 °C. A probe binds if its Tm stays 3 °C above the primers'.
- A target is **detected** only if both primers make the right-size product
  and, for qPCR, the probe binds inside it.

## Finding a region with no gene named

A whole-genome alignment of hundreds of genomes is not viable on a laptop, so
this does the same job as a BLAST problem:

1. cut one anchor genome into 400 bp windows, step 200
2. keep windows present in ≥95% of target genomes — *inclusivity*
3. drop windows with any hit in the non-targets — *exclusivity*
4. rank by conservation and usable base composition, spread across the genome

On *C. jejuni*: 8,206 windows scanned, 7,103 present in all targets, 3,585
dropped for hitting a relative, 3,518 unique. About 70 seconds including
design and in-silico PCR.

## Rules are adaptive, and that matters

A fixed 40–60% GC window is the usual default and it fails badly outside
balanced genomes. On *Campylobacter* `hipO` (32.7% GC) it rejects 87% of
candidate primers and makes a 66–70 °C probe impossible — zero designs.

`rules.py` widens the GC window to follow the template, lengthens oligos in
AT-rich sequence so they can reach the target Tm, shortens them in GC-rich
sequence, and relaxes the homopolymer limit at extreme base composition. Every
adjustment is printed and appears in the report.

**All thresholds live in `primerforge/rules.py`.** When a design fails at the
bench, change the number there and re-run. Do not edit thresholds anywhere else.

## Limits, stated plainly

- Specificity is only ever *against the genomes tested*. A strain absent from
  NCBI cannot be checked. The report always says how many were tested.
- These are candidate designs, screened and documented. They are not validated.
  Bench validation is still required.
- Probe design fails more often than primer design. In a very AT-rich target a
  standard hydrolysis probe may not reach primer Tm + 5 °C at all; consider an
  MGB or LNA probe.
- The automatic region search uses one anchor genome. A region absent from the
  anchor but present in other strains will not be found.
- Genomes larger than 200 Mb (human, most plants and animals) are not
  downloaded, so specificity against them is not checked in silico.
- When NCBI holds few genomes of an organism, the coverage figure rests on
  few strains; the report warns when fewer than 10 were available.
- A sequencing walk assumes a good template and a good reaction: real reads
  are shorter from GC-rich or supercoiled DNA, so check the traces you get
  back against the map.
- Cloning checks the construct's sequence and reading frame, not whether the
  protein folds or the host tolerates it.
- Specificity aiming needs the relatives' genomes to contain the gene. If a
  relative is absent from NCBI, it is not checked.
- Metabarcoding coverage is only ever measured against the sequences
  tested. NCBI genomes are a biased sample of any group — the uncultured
  majority is not in them at all — so a figure here is a floor for what
  is known, not an estimate for what is out there. For a real survey,
  measure against SILVA, UNITE or BOLD by uploading them.
- Whole-genome assemblies rarely annotate ITS, so for fungi the FASTA
  route is usually the only one. The tool says so rather than reporting
  a number from two fragments.
- A designed pair has been tested on the group it came from and nothing
  else. It will miss whatever sits outside that group.
- Mutagenesis is checked against the sequence you upload, not against the
  genome it will live in. The primers are confirmed to bind one place in
  that plasmid.
- A single reaction carries one edit. Several changes far apart need
  several rounds, each sequenced before the next.
- Codon usage tables are the common ones for *E. coli*, human and yeast.
  Another host gets the *E. coli* table, which is usually fine for a
  single residue and is not a codon-optimisation tool.
- An insertion is capped at about 100 bases, which is what oligo
  synthesis bears. Anything larger belongs in a cloning step.
- SNP genotyping is not checked against the human genome: it is too large to
  download here, so for a human variant the uniqueness check covers the gene
  only. Run the outer primers through NCBI Primer-BLAST before ordering.
- Allele-specific PCR lives or dies by the annealing temperature. Run a
  gradient and use the highest temperature that still gives the right band;
  that is where the wrong allele stays silent. Include a known heterozygote.
- rRNA position numbering (23S A2143G and the like) often follows *E. coli*
  rather than the organism in hand. If the base at that position is not the
  one you named, nothing is designed and the nearby positions are listed.
- An organism with several rRNA operons can be mutant in some copies and not
  others; a mutant band does not mean every copy is mutant. The report says
  how many copies there are.
- A marker shared across a species complex (IS6110 across the TB complex,
  18S across the ape Plasmodium) will amplify those relatives. The report
  says so; that is biology, not a design fault.

## Tests

```bash
python3 -m pytest tests -q
```

488 tests, offline: no network, no BLAST. They cover the adaptive rules, the
3'-end binding rule, gene lookup, prompt parsing and the figures, including
regressions for every bug found during the build.

## Layout

```
app.py                     web app (streamlit run app.py)
run.py                     command line
primerforge/rules.py       every threshold, and the adaptive logic
primerforge/fetch.py       NCBI taxonomy, diverse genome selection, downloads
primerforge/universal.py   any organism + any gene, or no gene
primerforge/genes.py       find a gene by name or description, collect copies, align
primerforge/degenerate.py  IUPAC degenerate oligos
primerforge/specific.py    aim primers at where relatives differ
primerforge/plasmid.py     plasmid files, circular coordinates, insert checks
primerforge/rna.py         transcripts, exon maps, junction-spanning primers
primerforge/enzymes.py     restriction enzymes, cut geometry, clamp sizes
primerforge/cloning.py     cloning tails, construct simulation, frame checks
primerforge/sequencing.py  Sanger read model, primer walks, coverage
primerforge/snp.py         variants, ARMS primers, allele-specific probes
primerforge/mutate.py      edits, mutagenic primers, the plasmid that results
primerforge/barcode.py     markers, published pairs, coverage, resolution
primerforge/runinfo.py     versions, provenance, the methods paragraph
primerforge/order.py       scale, purification, order sheets, master mixes
primerforge/projects.py    the run index, search, comparison, export
primerforge/conserved.py   automatic region search
primerforge/design.py      Primer3 wrapper, probe post-checks
primerforge/ispcr.py       BLAST in-silico PCR, scoring
primerforge/figures.py     binding map, gel, coverage (inline SVG)
primerforge/report.py      text, HTML and CSV reports
primerforge/prompt.py      plain language to parameters, no API key
primerforge/pipeline.py    orchestration
cache/genomes/             downloaded genomes, reused across runs
runs/<timestamp>/          result.json and BLAST databases
reports/                   HTML and CSV output
```

## Validation done so far

| Test | Expected | Result |
|---|---|---|
| *C. jejuni* `hipO`, qPCR | specific | 5/5 targets, clean against 6 relatives |
| Every mode's report, rendered end to end | one shape for all of them | mutagenesis, walk, SNP and metabarcoding reports all carry the same header, print rules, methods paragraph and appendix |
| A report opened with no internet | must still render | **no script, image, link or font is fetched**; stylesheet and figures are inline, checked by test |
| Master mix arithmetic, every recipe | the parts must fill the tube exactly | components plus template equal the reaction volume to 0.01 ul, and the mix carries 10% over |
| Resuspension volume | 8 nmol to 100 uM | **80 ul**, and the stock checks back out at 100 uM |
| Annealing temperature | Taq under the Tm, Q5 above it | 58 C primers give **53 C for Taq and 61 C for Q5**, which is NEB's own rule |
| A sequencing walk | has no master mix | mix and cycling are empty, and the step says each primer goes in its own reaction |
| Two-tube ARMS | the allele primers must not be pooled | flagged, with the contents of each tube listed separately |
| 95 real runs, indexed from disk | every kind described correctly | all 95 read back with a title and a headline figure; the index rebuilds from the runs alone |
| Search by a primer sequence | finds its run, either strand | found on the forward sequence and on its reverse complement, and from a fragment |
| Two identical reruns, compared | should agree | same oligos, same numbers, reported as complete agreement |
| A design with one primer changed | should say which | 2 shared, 1 gone, 1 new, matched by sequence through a rename |
| A run whose report cannot be built | must still be exported | result and order sheet written, reason given in the contents page |
| Every catalogued 16S primer, against the real E. coli 16S gene | land where their names say | **all six pairs land exactly where E. coli numbering puts them** (27F at 8-27, 515F at 515, 806R ending at 806, 1492R at 1492) |
| Folmer and Leray amplicons, measured on real insect COI | 658 bp and 313 bp between the primers | **658 and 313 exactly**, from 709 bp and 365 bp amplicons less their primers |
| 515F/806R across 30 diverse bacteria | high, with known gaps | 96.7%, **missing *Propionibacterium*** — the documented Actinobacteria gap in the EMP pair |
| 967F/1046R (V6) on *Bifidobacterium* | known to fail on Actinobacteria | **6.7%** — it is unusable there, and says so |
| Folmer vs Leray across *Diptera* | Leray was made because Folmer misses | Folmer **50%** strict (60% relaxed), Leray **70%** — the reason the degenerate version exists |
| 16S resolution on *Bifidobacterium* | V4 cannot separate the species | V4 **46.7%** distinct against 86.7% for near-full-length |
| Primers designed on *Lactobacillaceae* | should find the known anchors | rediscovered **27F**, with a Y where Lane has an M, which is what that family's sequences say |
| Primers designed on fungal ITS sequences | should find the known anchors | rediscovered **ITS3 and ITS4** |
| ITS pulled from fungal genome annotation | refuse rather than guess | refused: the fragments found were 139-151 bp, not a 500-600 bp ITS, so it asks for a UNITE export instead |
| **Agilent's own control primers** (pWhitescript TAA→CAA) run through this code | accepted, mutant correct | accepted; the simulated product carries CAA at residue 9, as the kit intends |
| Our design for that same change | should look like theirs | 31 nt against their 34, same region, same mismatch, Agilent Tm **79.0 °C against their 80.4** — both above the 78 °C rule |
| GFP T64S, FLAG insertion, 11-residue deletion, truncation, 6-base insertion, 21-base deletion | the circle must equal the plasmid asked for | all seven **close to exactly the intended plasmid**, base for base |
| Alanine scan, every third codon of a 240-residue gene | one residue changes, nothing else | 15+ edits, each **exactly one residue different** in the translated protein |
| `E104K` in TEM-1 (Ambler numbering) | refuse, do not guess | refused: residue 104 is S, with the glutamates at 102 and 108 listed |
| pUC19 with no CDS annotated | find the gene | the 286-residue TEM-1 β-lactamase found by reading frame, and `E102K` designed on it |
| Human codon table, checked codon by codon | every codon codes for its listed residue | **found a proline codon filed under leucine**, now fixed |
| **rs1801133** (MTHFR C677T), tetra-primer | matches the published assay | our inner primers have the **same 3' ends and the same deliberate mismatch** as the published set (Al-Qazzaz 2024); ours are shorter at the 5' end |
| Published MTHFR primers, run through our simulator | 407 / 273 / 190 bp | **407 control, 273 for C, 189 for T** — the paper's own table and figure disagree by 3 bp, our arithmetic is self-consistent |
| **rs6025** (Factor V Leiden), tetra-primer | three resolvable bands | 412 control, 172 G, 288 A; every check passes |
| **rpoB S450L**, *M. tuberculosis* | detects rifampicin resistance | 415 / 286 / 163 bp; run on 20 diverse genomes, **19/19 called the allele the genome carries** (16 wild type, 3 mutant); one genome lacked the region intact and was reported, not called |
| `rpoB S531L` (E. coli numbering) | same mutation, renamed | recognised as S450L in *M. tuberculosis* numbering, with a note |
| `rpoB A450L` and `rpoB S500L` | refuse, do not guess | refused, listing where the named residue really sits |
| **gyrA S83L**, *E. coli* | fluoroquinolone resistance | 392 / 268 / 168 bp, all checks pass |
| `23S A2143G` in *H. pylori* | numbering differs between papers | refused with the nearby A positions listed, rather than targeting the wrong base |
| TB tetra-primer, GC-rich side | should notice | inner primers 10 °C apart flagged, and the **two-tube format recommended instead** |
| *C. jejuni* 16S rRNA, conventional | **must** cross-react | amplifies *C. coli* and *C. lari* at the same size, ×3 each (three rRNA operons) — correctly flagged |
| *C. jejuni*, no gene named | finds a unique region | 6 regions, best at 99.7% identity across all targets, clean |
| *K. pneumoniae* `rcsA`, qPCR | unknown | 3/3 targets, cross-reacts with *K. quasipneumoniae* |
| *L. monocytogenes* `hly`, qPCR | specific | 3/3 targets, clean against 4 relatives |

### Day 3: across organism types (strict in-silico PCR)

| Target | Genomes | App's best set | Published assay, same genomes |
|---|---|---|---|
| *H. pylori* `glmM`, qPCR | 50 (26 countries) | **49/50 with IUPAC** (plain 45/50); probe lands on the classic Lu 1999 glmM site | — |
| *Salmonella enterica* `invA`, conv. | 50 | **50/50**; also *S. bongori* (invA is genus-wide) | Rahn 1992: 49/50 |
| *M. tuberculosis* IS6110, conv. | 50 (1–27 copies each) | 50/50; also TB-complex members, as expected | Eisenach 1990: 50/50 |
| SARS-CoV-2 `N`, qPCR | 50 recent, 48 lineages | **50/50**, every oligo perfect; clean vs SARS-CoV-1 and other betacoronaviruses | CDC N1: 44/50 (probe C28311T mismatch in Omicron, forward primer mismatches); N2: 49/50 |
| Phage T4 `major capsid protein`, qPCR | 8 (all in NCBI) | 8/8; also other T4-like phages | — |
| *P. falciparum* 18S rRNA, qPCR | 25 (drafts included) | 25/25, but **also amplifies P. vivax, P. ovale** — see limits | — |
| *Candida auris*, no gene | 30 (20 countries) | 30/30, clean vs 6 *Candidozyma* relatives | — |
| CRO panels (regression) | catalogue alleles | unchanged; VIM now 93/97 with IUPAC (was 91/97) | — |

### Day 4

| Target | App's best set | Published assay, same genomes |
|---|---|---|
| *P. falciparum* 18S, species-specific | **24/25, no product in P. vivax, P. ovale, P. yoelii or the ape parasites** (Day 3: amplified all of them) | Snounou rFAL1/rFAL2: 24/25, none |
| *L. monocytogenes* `hly` (homologs in relatives) | 50/50, no relatives | Rodríguez-Lázaro 2004: 50/50 |
| pET-28a + GFP insert | flanking 989 / 263 bp; orientation pair: band only with the insert the right way round | T7 promoter + terminator: 983 / 257 bp |
| pET-28a, KanR qPCR | inside KanR, no E. coli product | — |
| pUC19 (unlabelled NCBI record) | blaTEM and M13 sites recognised; M13 pair 103 bp empty | — |

### Day 5 (RT-qPCR)

| Target | App's best set | Published primers, same transcripts |
|---|---|---|
| human GAPDH | spans the exon 8–9 junction, 5/5 variants, **no genomic product** | PrimerBank 378404907c1: spans exon 4–5, 5/5 variants, gDNA 284 bp |
| human ACTB | spans exon 5–6, no genomic product | PrimerBank 4501885a1: both primers in one exon, gDNA 250 bp, also amplifies other actins |
| mouse Actb | spans exon 4–5, no genomic product | PrimerBank 6671509a1: different exons, gDNA 241 bp, also amplifies one paralog |
| yeast ACT1 | spans the exon 1–2 junction (9 nt first exon) | — |
| *Candida albicans* ACT1 | spans exon 1–2, no genomic product | — |

### Day 6 (cloning)

| Case | Result |
|---|---|
| GFP into pET-28a, N-terminal His | in frame; protein starts `MGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRGS` then `EF` from the EcoRI site, then the insert — pET-28a's real leader |
| GFP into pET-28a, C-terminal His | stop codons removed; protein ends `…DELYKS` + `LE` (XhoI) + `HHHHHH*` |
| Gibson into pET-28a (NdeI + XhoI) | arms are the vector's own ends; junction reads `…LVPRGSH` + `MVSS…`, the canonical NdeI fusion |
| Golden Gate into a BsaI destination vector | AATG/GCTT overhangs read from the vector; no BsaI site left in the construct; the insert's own ATG not repeated |
| A vector whose BsaI sites face outwards | refused: the digest would remove the origin |
| An insert containing a BsaI site | flagged: domesticate it or use another enzyme |

### Day 7 (sequencing walks)

| Case | Result |
|---|---|
| pET-28a, whole 5369 bp plasmid, both strands | 100% covered, 29 primers, reads wrap the origin; T7 promoter, T7 terminator and a pGEX site on the vector reused |
| The 726 bp GFP insert in a construct, plus 60 bp either side | 100% covered by 4 primers, 3 to order — the T7 promoter primer does the rest |
| A 2.5 kb linear template, forward strand only | 96% covered; the first 90 bases are reported as unreachable from that strand, with the reason |
| A 1 kb AT-only island | reported as a hole rather than filled with primers that would not work |

The 16S case is the control. If a 16S assay came back "clean", the specificity
check would be broken.

## Bugs found and fixed during the build

Worth knowing, because each would have produced quietly wrong output:

1. **Fixed GC windows return nothing outside balanced genomes.** Now adaptive.
2. **Primer3 keeps separate thermodynamic settings for the internal oligo** and
   defaults them to a different DNA concentration. Left alone, every probe is
   scored several degrees low and rejected: 0 valid probes became 1,860.
3. **The taxonomy sibling walk picked junk** — "environmental samples",
   "unclassified Campylobacter" — instead of *C. coli* and *C. lari*.
4. **BLAST truncates a sequence id at the first space**, so non-target species
   names were being lost from the report.
5. **A mismatch near an oligo's end was counted as several.** BLAST stops its
   alignment before it, and the bases beyond were assumed mismatched. CDC N1
   scored 1/50 instead of 44/50. Real flanking bases are now read from the
   genome.
6. **Every *Mycobacterium*, *Corynebacterium*, *Bifidobacterium* relative was
   discarded**, because the junk-name filter matched "bacterium" inside the
   genus name. TB got zero relatives.
7. **"Klebsiella pneumoniae complex" was treated as a species**, and species
   inside complexes were missed.
8. **"Helicobacter glmM" was read as a species name** ("Helicobacter glm").
9. **A matching base was scored as a mismatch.** The mismatch classifier
   complemented the template base before comparing, so a C sitting opposite
   a G was called a mismatch and a C/C mismatch was called a match — which
   chose the wrong deliberate mismatch for every transversion.
10. **An allele-specific primer's own 3' base was left open in the genome
   search**, counting four times as many off-target sites as exist. Only the
   deliberate mismatch is left open now; a primer whose last base cannot
   pair does not extend.
11. **Off-target product sizes were short by the forward primer's length**,
   so the assay's own intended bands were reported as unexpected products.
12. **NCBI's gene FASTA holds the locus on every assembly it annotates**
   (GRCh38 and T2T), so every primer appeared to bind twice.
13. **A proline codon was listed under leucine** in the human codon usage
   table, which would have put the wrong residue in. A test that walks
   every codon of every table against the genetic code caught it.
14. **The natural stop codon was reported as a new one.** An in-frame
   insertion moves the stop along; only a stop the edit cannot account
   for is a fault.
15. **Agilent's N adjustment was applied to deletions as well as
   insertions**, which understated the Tm of a deletion primer by about
   18 °C. Only inserted bases are in the primer but absent from the
   template.
16. **Inosine was written as N in jgHCO2198**, which made a single oligo
   look like a 2048-fold mixture. Inosine pairs with all four bases but
   is one base on one oligo.
17. **ITS pulled from genome annotation gave 139 bp fragments** and the
   coverage of every ITS pair was duly reported as 0%. A length check
   now refuses the set and asks for a UNITE export.
