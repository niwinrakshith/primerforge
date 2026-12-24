# PrimerForge user guide

Describe the assay you need in plain words. PrimerForge finds the target
sequence, designs the oligos, tests them against real genomes by in-silico
PCR, and hands you a report, an order sheet and a bench protocol.

These are candidate designs. They have not been run at the bench.

## Start it

**Mac, one click:** double-click `start.command`. The first run builds the
environment (a few minutes, once). After that it updates the code, starts the
app and opens http://localhost:8501. Close the Terminal window to stop it.

**By hand:**

    conda activate primerforge
    streamlit run app.py

**In a container:** `docker build -t primerforge .` then
`docker run -p 8501:8501 -v "$PWD/runs:/app/runs" primerforge`.

If the browser says "refused to connect", the app is not running. Start it
again and leave the window open.

## The screen

1. **Say what you need.** Type it, or click a template tile. The chip under
   the box shows how PrimerForge read it. If something would change the
   result, it asks (pick an option or "Other").
2. **Settings** (optional). Organism, gene, assay type, how many genomes,
   how many close relatives to test against, IUPAC policy.
3. **Design primers.** Progress streams while it works. Results show a stat
   strip, a hover chart comparing the candidate sets, and one card per set
   with copy-ready oligos, a binding map and per-oligo mismatch detail.

The sidebar holds every run you have made: search it, name it, file it under
a project, compare two, or export a project.

## What to type, mode by mode

| You want | Type something like | You get |
|---|---|---|
| qPCR or PCR for a gene | `qPCR for Helicobacter pylori glmM gene` | Ranked primer/probe sets, inclusivity over target genomes, exclusivity over relatives |
| A gene by what it does | `conventional PCR for the urease gene of H. pylori` | Asks which gene if more than one fits |
| No gene known | `qPCR for Candida auris` | Scans for the most conserved, specific region |
| mRNA | `RT-qPCR for human GAPDH` | Exon-junction assays, genomic DNA check |
| Cloning | `clone my gene into pET-28a with an N-terminal His tag` | Restriction, Gibson or Golden Gate primers, frame check |
| Whole-plasmid sequencing | `sequencing primers to cover my whole plasmid` | Overlapping read plan for both strands |
| Colony PCR | `check the insert in my plasmid` | Insert-spanning pair, expected band sizes |
| SNP genotyping | `ARMS primers for rs1801133` | Tetra-primer, two-tube or allele-specific qPCR |
| Resistance mutation | `detect rpoB S450L in M. tuberculosis` | Allele-specific design, checked across strains |
| Site-directed mutagenesis | `site-directed mutagenesis S450L in my plasmid` | Q5 or QuikChange primers, protein before and after |
| Metabarcoding | `16S metabarcoding of soil bacteria, MiSeq 2x300` | Published pairs measured on your group, or a new pair |

Where a file is needed (plasmid, insert, vector) the page shows an upload box
once it has read your request. GenBank (`.gb`) keeps feature names; FASTA works.

Several genes at once (`panel for blaKPC, blaNDM, blaOXA-48`) are designed as
one multiplex reaction with cross-dimer checks.

## Reading a result

- **Targets detected** is inclusivity: the share of target genomes where both
  primers bind and the probe binds too. Aim for 95% or more; below that,
  consider the IUPAC set.
- **Against non-targets** is exclusivity: whether any close relative gives a
  product. "Cross-reacts" lists which organism and what size.
- **IUPAC degenerate** sets reach more genomes but are a mix. Each exact
  variant is a fraction of the primer concentration.
- **Tm** is shown per oligo; a range means the degenerate variants differ.
- Specificity is only as good as the genomes tested. A strain absent from NCBI
  cannot be checked.

## Ordering and running it

Every result ends with an **order and protocol** panel:

- Order sheets in IDT, Sigma, Eurofins or plain layouts (scale and
  purification chosen per oligo, probe dyes added).
- Resuspension volumes, working dilutions, master mix for your number of
  reactions, annealing temperature and cycling, controls, and a
  troubleshooting list.

Set the number of reactions and the supplier under "Ordering and bench
settings".

## Finding and keeping runs

- **Search** by organism, gene, variant, plasmid, date, or paste a primer
  sequence off a tube (either strand, a fragment is enough).
- **Name this run** to label it, file it under a project and star it.
- **Compare two runs**: shared oligos, what changed, which numbers moved.
- **Export a project**: one folder with each run's report, order sheet and
  raw result, one table of every oligo, and a contents page.

## Command line

    python run.py --target "Helicobacter pylori" --gene glmM --mode qpcr
    python run.py --snp rs1801133
    python run.py --mutate "S450L" --plasmid my.gb --feature rpoB
    python run.py --list
    python run.py --find GTGYCAGCMGCCGCGGTAA
    python run.py --export "CRO panel" --out handover/

`python run.py --help` lists everything. Each run writes an HTML report, a CSV
and an `_order.csv` into `--out`.

## Putting it online

The app is a standard Streamlit app. Any host that can install BLAST+ and
MAFFT will do (`packages.txt` lists them; the `Dockerfile` does it for you).

1. Push the repository to GitHub.
2. On Streamlit Community Cloud choose the repo and `app.py`.
3. **Set a password** under Secrets: `PRIMERFORGE_PASSWORD = "something"`.
   Without it anyone with the link can run designs on your host.

Saved runs on a free host are not permanent. Export a project to keep it.
Designs that need an NCBI download take minutes on the first run and are
cached after.

## When something goes wrong

| Symptom | Fix |
|---|---|
| "BLAST is missing" | `conda install -c bioconda blast mafft` in the environment |
| Nothing designed, reason shown | Read the reason: it names what blocked it (GC, no conserved region, wrong residue) |
| "residue 65 is L, not S" | Numbering differs from your file; it refuses rather than change the wrong codon |
| Design is slow | First run downloads genomes. Lower "Target genomes" in Settings |
| Port in use | `PRIMERFORGE_PORT=8502 ./start.command` |

Questions or odd results: send the run's `result.json`.
