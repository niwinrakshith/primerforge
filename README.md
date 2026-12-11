# PrimerForge

Primer and probe design for any organism, with in-silico PCR against close
relatives. Internal lab tool.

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

- `qPCR with probe for Campylobacter jejuni, hipO gene`
- `conventional PCR for Klebsiella pneumoniae, rcsA gene`
- `qPCR assay specific to Listeria monocytogenes, exclude Listeria innocua`
- `qPCR for Campylobacter jejuni` — no gene, so a specific region is found for you

It shows how it read your request before running, and every setting stays
editable under **Settings**. There is no API key and no model call: the prompt
is parsed by rule, so the same wording always gives the same run and it works
offline.

**Command line**

```bash
python run.py --target "Campylobacter jejuni" --gene hipO --mode qpcr
python run.py --target "Klebsiella pneumoniae" --gene rcsA --mode conventional
python run.py --target 573 --sequence my_target.fasta --mode qpcr
python run.py --target "Listeria monocytogenes" --mode qpcr   # no gene
```

| Flag | Default | What it does |
|---|---|---|
| `--gene` | — | gene name, locus tag, or product text. Omit to search for a region |
| `--sequence` | — | FASTA file or raw sequence to target |
| `--targets N` | 5 | target genomes for the inclusivity check |
| `--relatives N` | 6 | close relative species used as non-targets |
| `--also-exclude ...` | — | extra non-target organisms by name or taxid |
| `--sets N` | 5 | candidate sets to design |
| `--window N` | 400 | window size for the automatic region search |
| `--out DIR` | `reports` | where the HTML and CSV go |

Output: a ranked summary in the terminal or browser, an HTML report with
figures, a CSV you can paste into an oligo order, and the full
`runs/<timestamp>/result.json`.

## What it does

1. Resolves the organism through NCBI Taxonomy and downloads target genomes.
2. Picks non-targets by walking to the parent taxon and taking sibling species,
   ranked by how well sequenced they are. `Candidatus`, `unclassified` and
   `environmental samples` are excluded.
3. Gets the template, one of three ways:
   - **a gene you name** — pulled from the annotation; if the first assembly
     does not annotate it, the others are tried and a failure lists near matches
   - **a sequence you paste**
   - **nothing** — then it finds a region for you (below)
4. Designs primers and probe with Primer3.
5. Runs in-silico PCR by BLAST against both genome sets, pairing binding sites
   by orientation and distance. A site only counts if the primer's 3' end
   matches exactly.
6. Ranks by inclusivity, exclusivity and thermodynamics.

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

## Tests

```bash
python3 -m pytest tests -q
```

28 tests, offline: no network, no BLAST. They cover the adaptive rules, the
3'-end binding rule, gene lookup, prompt parsing and the figures, including
regressions for every bug found during the build.

## Layout

```
app.py                     web app (streamlit run app.py)
run.py                     command line
primerforge/rules.py       every threshold, and the adaptive logic
primerforge/fetch.py       NCBI taxonomy, genomes, gene extraction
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
| *C. jejuni* 16S rRNA, conventional | **must** cross-react | amplifies *C. coli* and *C. lari* at the same size, ×3 each (three rRNA operons) — correctly flagged |
| *C. jejuni*, no gene named | finds a unique region | 6 regions, best at 99.7% identity across all targets, clean |
| *K. pneumoniae* `rcsA`, qPCR | unknown | 3/3 targets, cross-reacts with *K. quasipneumoniae* |
| *L. monocytogenes* `hly`, qPCR | specific | 3/3 targets, clean against 4 relatives |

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
