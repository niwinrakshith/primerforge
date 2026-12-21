"""SNP genotyping: allele-specific (ARMS) primers.

An allele-specific primer ends on the variant base. On the other allele
that last base cannot pair, and a polymerase extends a 3' mismatch badly,
so the wrong allele stays unamplified -- the amplification-refractory
mutation system (Newton 1989).

One terminal mismatch is often not enough, so a second, deliberate
mismatch goes at position -2 from the 3' end (Ye et al. 2001, NAR 29:e88).
Ye counts the terminal base as 0, so -2 is the third base from the end:
their TNF -308 A-allele primer ends ...GCAGGA where the genome reads
...CATGGA, and Primer1's published MTHFR rs1801133 primers change the same
position.
The matched allele then carries one mismatch and still amplifies; the other
carries two and does not. How strongly a mismatch destabilises depends on
which bases face each other, so the two are paired:

    strong  G/A, C/T              -> pair with a weak second mismatch
    medium  A/A, C/C, G/G, T/T    -> pair with a medium second mismatch
    weak    C/A, G/T              -> pair with a strong second mismatch

Three assay formats are built from that:

  * tetra-primer ARMS: two allele-specific inner primers plus two outer
    primers in one tube. Each allele gives its own band size and the
    outer pair gives a control band, so one gel lane is a genotype.
  * simple ARMS: one tube per allele, each with its allele-specific
    primer and a shared opposite primer.
  * allele-specific qPCR: common primers and two probes that differ at
    the variant base, read in two channels.

Positions here are 0-based indices into the context sequence unless a name
says otherwise.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from .cloning import gc, hairpin_dg, rc, self_dimer_dg, tm
from .ispcr import duplex_tm

# ---- primer rules -------------------------------------------------------
INNER_LEN = (17, 32)          # allele-specific primers run long: they carry
INNER_IDEAL = 26              # a mismatch and still need a workable Tm
OUTER_LEN = (18, 26)
TM_RANGE = (56.0, 66.0)
TM_IDEAL = 61.0
GC_RANGE = (35.0, 65.0)
MAX_HOMOPOLYMER = 4
SEARCH = 70                   # how far an outer primer may shift
MIN_SIZE_GAP = 40             # two allele bands must differ by this much
CONTROL_SIZE = 450            # default outer-outer product

# probe rules for allele-specific qPCR
PROBE_LEN = (15, 30)
PROBE_TM = (64.0, 72.0)
MIN_PROBE_DELTA = 5.0         # Tm gap a probe needs between the alleles

COMP = str.maketrans("ACGTN", "TGCAN")

STRONG = {frozenset("GA"), frozenset("CT")}
WEAK = {frozenset("CA"), frozenset("GT")}


class VariantError(RuntimeError):
    """The variant could not be pinned to a sequence."""


def mismatch_class(primer_base: str, template_base: str) -> str:
    """How destabilising the pair is, with the primer facing a template.

    `template_base` is written in the primer's own sense, so the primer
    actually faces its complement: equal bases pair, and the pair named in
    the literature (G/A, C/T ...) is the primer's base with that
    complement.
    """
    a = primer_base.upper()
    t = template_base.upper()
    if a == t:
        return "match"
    pair = frozenset(a + t.translate(COMP))
    if pair in STRONG:
        return "strong"
    if pair in WEAK:
        return "weak"
    return "medium"


WANTED = {"strong": "weak", "weak": "strong", "medium": "medium"}


# ==========================================================================
# What a variant is
# ==========================================================================
@dataclass
class Variant:
    name: str                  # rs1801133, rpoB S450L, ...
    context: str               # the sequence around it, 5'->3'
    pos: int                   # 0-based index of the variant base
    ref: str                   # base on the reference allele
    alt: str                   # base on the variant allele
    organism: str = ""
    gene: str = ""
    source: str = ""           # where the sequence came from
    notes: list = field(default_factory=list)
    extra: dict = field(default_factory=dict)

    def template(self, which: str) -> str:
        base = self.ref if which == "ref" else self.alt
        return self.context[:self.pos] + base + self.context[self.pos + 1:]

    def as_dict(self) -> dict:
        return {"name": self.name, "pos": self.pos, "ref": self.ref,
                "alt": self.alt, "organism": self.organism, "gene": self.gene,
                "source": self.source, "notes": list(self.notes),
                "extra": dict(self.extra),
                "flank_left": self.context[max(0, self.pos - 25):self.pos],
                "flank_right": self.context[self.pos + 1:self.pos + 26],
                "context_len": len(self.context)}


INLINE = re.compile(r"\[\s*([ACGT])\s*/\s*([ACGT])\s*\]", re.I)
CHANGE = re.compile(r"\b([ACGT])\s*(?:>|->|/|to)\s*([ACGT])\b", re.I)
PROTEIN = re.compile(r"\b([A-Z])(\d{1,4})([A-Z*])\b")
NUCPOS = re.compile(r"\b(?:c\.|g\.|position\s+|pos\s+|nt\s+)(\d{1,7})\s*"
                    r"([ACGT])\s*(?:>|->|/)\s*([ACGT])\b", re.I)
RSID = re.compile(r"\brs(\d{3,12})\b", re.I)

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
       "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
       "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
       "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def _clean(seq: str) -> str:
    return re.sub(r"[^ACGTN]", "", seq.upper())


def from_inline(text: str, name: str = "") -> Variant:
    """A pasted sequence with the variant written in, e.g. ...ACG[C/T]TGA..."""
    m = INLINE.search(text)
    if not m:
        raise VariantError("write the variant in the sequence as [C/T]")
    left = _clean(text[:m.start()])
    right = _clean(text[m.end():])
    ref, alt = m.group(1).upper(), m.group(2).upper()
    if not left or not right:
        raise VariantError("the variant needs sequence on both sides: "
                           "about 300 bases either way is enough")
    return Variant(name=name or f"{ref}/{alt} variant",
                   context=left + ref + right, pos=len(left),
                   ref=ref, alt=alt, source="the sequence you gave")


def from_position(seq: str, pos1: int, ref: str, alt: str,
                  name: str = "") -> Variant:
    """A pasted sequence plus '1691 C>T' (1-based position)."""
    s = _clean(seq)
    if not 1 <= pos1 <= len(s):
        raise VariantError(f"position {pos1} is outside the "
                           f"{len(s)} bases you gave")
    have = s[pos1 - 1]
    ref, alt = ref.upper(), alt.upper()
    if have != ref:
        raise VariantError(f"base {pos1} of your sequence is {have}, not "
                           f"{ref}; check the numbering or the strand")
    return Variant(name=name or f"{ref}{pos1}{alt}", context=s, pos=pos1 - 1,
                   ref=ref, alt=alt, source="the sequence you gave")


# ---- dbSNP --------------------------------------------------------------
def _rsid_json(rsid: str) -> dict:
    from . import fetch
    num = rsid.lower().lstrip("rs")
    return fetch._get_json(
        f"https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/{num}")


def _placement(doc: dict) -> dict:
    ps = doc.get("primary_snapshot_data") or {}
    for p in ps.get("placements_with_allele", []):
        if p.get("is_ptlp") and str(p.get("seq_id", "")).startswith("NC_"):
            return p
    for p in ps.get("placements_with_allele", []):
        if str(p.get("seq_id", "")).startswith("NC_"):
            return p
    raise VariantError("dbSNP has no genome placement for this rs number")


def _alt_counts(doc: dict) -> dict:
    """Observed allele counts, so the real alternate allele can be picked."""
    out: dict = {}
    for ann in (doc.get("primary_snapshot_data") or {}).get(
            "allele_annotations", []):
        for f in ann.get("frequency", []):
            base = (f.get("observation") or {}).get("inserted_sequence")
            if base:
                out[base] = out.get(base, 0) + int(f.get("allele_count") or 0)
    return out


def _rsid_gene(doc: dict) -> tuple[str, int, str]:
    for ann in (doc.get("primary_snapshot_data") or {}).get(
            "allele_annotations", []):
        for aa in ann.get("assembly_annotation", []):
            for g in aa.get("genes", []):
                return g.get("locus", ""), int(g["id"]), g.get("orientation", "plus")
    return "", 0, "plus"                   # intergenic: no gene to borrow


_HDR = re.compile(r"^>(\S+):(c?)(\d+)-(\d+)")
FLANK_NEED = 600              # bases wanted either side of the variant
FLANK_GET = 1200              # bases read from the chromosome when short
EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&seq_start={a}&seq_stop={b}&strand=1"
          "&rettype=fasta&retmode=text")


def _from_gene_file(path, g1: int):
    """(sequence, index of g1 in it, accession, strand) from NCBI's gene
    FASTA. The file holds the locus on every annotated assembly; the first
    record is the reference one."""
    first = path.read_text().split("\n>")[0]
    head, _, body = first.partition("\n")
    m = _HDR.match(head)
    if not m:
        raise VariantError("cannot read the gene sequence's coordinates")
    acc, comp = m.group(1), m.group(2) == "c"
    lo, hi = sorted((int(m.group(3)), int(m.group(4))))
    seq = _clean(body)
    if not lo <= g1 <= hi:
        raise VariantError("the variant is outside the gene sequence")
    if comp:
        return seq, hi - g1, acc, "minus"
    return seq, g1 - lo, acc, "plus"


def parse_fasta_text(text: str) -> str:
    lines = [x.strip() for x in text.splitlines()]
    if not lines or not lines[0].startswith(">"):
        raise VariantError("NCBI did not return a sequence")
    return _clean("".join(x for x in lines[1:] if not x.startswith(">")))


def fetch_region(acc: str, a: int, b: int) -> str:
    """Plus-strand bases a..b (1-based, inclusive) of a chromosome."""
    from . import fetch
    a = max(1, a)
    try:
        text = fetch._get(EFETCH.format(acc=acc, a=a, b=b)).decode()
    except Exception as e:                                  # noqa: BLE001
        raise VariantError(
            "this variant needs sequence beyond its gene, and NCBI's "
            f"sequence service could not be reached ({str(e)[:80]}). Paste "
            "about 600 bases either side, with the variant marked as [C/T]")
    seq = parse_fasta_text(text)
    if len(seq) != b - a + 1:
        raise VariantError("NCBI returned a shorter stretch than asked for")
    return seq


def from_rsid(rsid: str, cache, want_alt: str | None = None,
              say=None) -> Variant:
    """A human (or other annotated) variant, from dbSNP plus its gene."""
    from pathlib import Path
    from . import rna

    say = say or (lambda *_: None)
    doc = _rsid_json(rsid)
    if doc.get("primary_snapshot_data") is None:
        merged = doc.get("merged_snapshot_data") or {}
        into = (merged.get("merged_into") or [None])[0]
        raise VariantError(
            f"dbSNP has no current record for rs{rsid.lstrip('rs')}"
            + (f"; it was merged into rs{into}" if into else ""))
    vt = (doc["primary_snapshot_data"].get("variant_type") or "").lower()
    if vt and vt != "snv":
        raise VariantError(f"rs{rsid.lstrip('rs')} is a {vt}, and this "
                           "designs primers for single-base variants only")
    plc = _placement(doc)
    spdis = [a["allele"]["spdi"] for a in plc["alleles"]]
    gpos = spdis[0]["position"]                      # 0-based, plus strand
    gref = spdis[0]["deleted_sequence"]
    alts = [s["inserted_sequence"] for s in spdis
            if s["inserted_sequence"] != gref and len(s["inserted_sequence"]) == 1]
    counts = _alt_counts(doc)
    seen = [a for a in alts if counts.get(a, 0) > 0]
    if want_alt:
        want_alt = want_alt.upper()
        pool = [a for a in alts if a == want_alt] or \
               [a for a in alts if a == want_alt.translate(COMP)]
        if not pool:
            raise VariantError(
                f"{want_alt} is not an allele of this variant; dbSNP lists "
                + "/".join([gref] + alts))
        galt = pool[0]
    elif seen:
        galt = max(seen, key=lambda a: counts.get(a, 0))
    elif alts:
        galt = alts[0]
    else:
        raise VariantError("dbSNP lists no alternate base for this variant")

    locus, gene_id, orient = _rsid_gene(doc)
    g1 = gpos + 1                                    # 1-based, plus strand
    acc = plc["seq_id"]
    seq = idx = None
    strand = "minus" if orient == "minus" else "plus"
    if gene_id:
        try:
            seq, idx, acc, strand = _from_gene_file(rna.download_gene(
                gene_id, Path(cache))["gene"], g1)
        except (VariantError, rna.GeneNotFound):
            seq = None
    if seq is None or idx < FLANK_NEED or len(seq) - idx - 1 < FLANK_NEED:
        # promoter, UTR end or intergenic: the gene sequence alone does not
        # reach far enough either side, so read the chromosome directly
        say(f"  reading {acc}:{g1 - FLANK_GET}-{g1 + FLANK_GET}")
        a = max(1, g1 - FLANK_GET)
        region = fetch_region(acc, a, g1 + FLANK_GET)
        idx = g1 - a
        if strand == "minus":
            region = rc(region)
            idx = len(region) - 1 - idx
        seq = region
    if strand == "minus":
        ref, alt = gref.translate(COMP), galt.translate(COMP)
    else:
        ref, alt = gref, galt
    if seq[idx] != ref:
        raise VariantError(
            f"the base at the mapped position is {seq[idx]}, but dbSNP says "
            f"{ref}; the sequence and the variant do not line up")
    name = "rs" + rsid.lower().lstrip("rs")
    # dbSNP holds human variants only (other species moved to EVA in 2017)
    v = Variant(name=name, context=seq, pos=idx, ref=ref, alt=alt,
                gene=locus, organism="Homo sapiens",
                source=f"{acc} via dbSNP {name}",
                extra={"chromosome_pos": f"{acc}:{g1}",
                       "genomic_change": f"{gref}>{galt}",
                       "gene_strand": strand, "gene_id": gene_id,
                       "allele_counts": counts})
    if strand == "minus":
        v.notes.append(
            f"{locus} is on the minus strand, so the primers read "
            f"{ref}>{alt} where the chromosome reads {gref}>{galt}.")
    rare = [a for a in alts if a != galt and counts.get(a, 0) > 0]
    if rare:
        v.notes.append(
            "dbSNP also reports " + "/".join(rare) + " at this position "
            f"(chromosome strand); this assay is for {gref}>{galt}. Name the "
            "allele, e.g. 'rs... G>T', to design for another.")
    say(f"  {name}: {locus or 'intergenic'} {ref}>{alt}, {len(seq)} bp of "
        "sequence around it")
    return v


# ---- a coding change in a microbial gene --------------------------------
def from_protein_change(organism: str, gene: str, change: str, cache,
                        say=None) -> Variant:
    """e.g. rpoB S450L in M. tuberculosis, from the reference genome."""
    from pathlib import Path
    from . import cloning as cl
    from . import fetch, genes as gn

    say = say or (lambda *_: None)
    m = PROTEIN.fullmatch(change.strip().upper())
    if not m:
        raise VariantError(f"{change!r} is not a change like S450L")
    wt_aa, codon_no, mut_aa = m.group(1), int(m.group(2)), m.group(3)

    tax = fetch.resolve_taxon(organism)
    acc = fetch.reference_accession(tax["tax_id"])
    if not acc:
        raise VariantError(f"no reference genome for {tax['organism_name']}")
    got = fetch.download_genome(acc, Path(cache), want_gff=True)
    if not got.get("gff"):
        raise VariantError(f"{acc} has no annotation to find {gene!r} in")
    feats = gn.features_from_gff(got["gff"])
    cands, _ = gn.gene_candidates_any(feats, gene, tax["organism_name"])
    if not cands:
        raise VariantError(f"{gene!r} is not in the {tax['organism_name']} "
                           "annotation")
    f = cands[0]["features"][0]
    contigs = fetch.read_fasta(got["fasta"])
    contig = contigs.get(f["seqid"]) or next(
        (v for k, v in contigs.items()
         if k.split(".")[0] == f["seqid"].split(".")[0]), None)
    if contig is None:
        raise VariantError(f"contig {f['seqid']} is missing from {acc}")
    contig = contig.upper()
    cds = contig[f["start"] - 1:f["end"]]
    if f["strand"] == "-":
        cds = rc(cds)
    prot = cl.translate(cds)
    if codon_no > len(prot):
        raise VariantError(f"{gene} codes for {len(prot)} residues, so there "
                           f"is no codon {codon_no}")
    have = prot[codon_no - 1]
    used = codon_no
    convention = ""
    if have != wt_aa:
        got_no = _renumber(prot, wt_aa, codon_no, cands[0]["key"],
                           tax["organism_name"])
        if got_no is None:
            near = _nearby(prot, wt_aa, codon_no)
            hint = (f"; {wt_aa} occurs nearby at codon(s) "
                    + ", ".join(map(str, near)) if near else "")
            raise VariantError(
                f"codon {codon_no} of {cands[0]['key']} in "
                f"{tax['organism_name']} is {have}, not {wt_aa}{hint}. "
                "Check the numbering convention; nothing was designed, "
                "because guessing the codon could target the wrong base")
        used, convention = got_no
        have = prot[used - 1]

    off = (used - 1) * 3                     # codon start inside the CDS
    wt_codon = cds[off:off + 3]
    new_codon = _closest_codon(wt_codon, mut_aa)
    if new_codon is None:
        raise VariantError(f"{wt_aa}{used}{mut_aa} needs more than one base "
                           f"change in {gene}, which this cannot design for")
    k = next(i for i in range(3) if wt_codon[i] != new_codon[i])
    # back to coordinates on the contig, which is what the primers see
    if f["strand"] == "-":
        idx = f["end"] - 1 - (off + k)
        ref, alt = wt_codon[k].translate(COMP), new_codon[k].translate(COMP)
    else:
        idx = f["start"] - 1 + off + k
        ref, alt = wt_codon[k], new_codon[k]
    if contig[idx] != ref:
        raise VariantError("the codon does not map back onto the genome; "
                           "the annotation may be unusual here")
    pad = 800
    lo = max(0, idx - pad)
    hi = min(len(contig), idx + pad + 1)
    name = f"{cands[0]['key']} {wt_aa}{used}{mut_aa}"
    v = Variant(name=name, context=contig[lo:hi], pos=idx - lo,
                ref=ref, alt=alt, organism=tax["organism_name"],
                gene=cands[0]["key"],
                source=f"{acc} {f['seqid']}:{idx + 1}",
                extra={"codon": used, "wt_codon": wt_codon,
                       "mut_codon": new_codon, "protein_change":
                       f"{wt_aa}{used}{mut_aa}", "accession": acc,
                       "gene_strand": f["strand"]})
    if used != codon_no:
        v.notes.append(
            f"{wt_aa}{codon_no}{mut_aa} is in {convention}; in "
            f"{tax['organism_name']}'s own numbering it is "
            f"{wt_aa}{used}{mut_aa}, and that is what was designed.")
    if f["strand"] == "-":
        v.notes.append(
            f"{cands[0]['key']} is on the minus strand, so the primers read "
            f"{ref}>{alt} where the gene reads {wt_codon[k]}>{new_codon[k]}.")
    v.notes.append(f"{wt_codon}>{new_codon} at codon {used} "
                   f"({wt_aa}>{mut_aa}).")
    say(f"  {name}: {ref}>{alt} at {f['seqid']}:{idx + 1}")
    return v


# Numbering conventions that differ by a fixed offset. Mtb rpoB is the
# classic case: the rifampicin-resistance region is numbered from E. coli
# rpoB in older papers (S531L) and from Mtb's own protein in the WHO
# catalogue (S450L), 81 codons apart.
OFFSETS = {
    ("rpob", "mycobacterium tuberculosis"): (-81, "E. coli rpoB numbering"),
}


def gene_in_genome(organism: str, gene: str, cache, say=None):
    """(contig sequence, feature, taxon, accession) for one gene."""
    from pathlib import Path
    from . import fetch, genes as gn
    say = say or (lambda *_: None)
    tax = fetch.resolve_taxon(organism)
    acc = fetch.reference_accession(tax["tax_id"])
    if not acc:
        raise VariantError(f"no reference genome for {tax['organism_name']}")
    got = fetch.download_genome(acc, Path(cache), want_gff=True)
    if not got.get("gff"):
        raise VariantError(f"{acc} has no annotation to find {gene!r} in")
    feats = gn.features_from_gff(got["gff"])
    cands, _ = gn.gene_candidates_any(feats, gene, tax["organism_name"])
    if not cands:
        raise VariantError(f"{gene!r} is not in the {tax['organism_name']} "
                           "annotation")
    f = cands[0]["features"][0]
    contigs = fetch.read_fasta(got["fasta"])
    contig = contigs.get(f["seqid"]) or next(
        (v for k, v in contigs.items()
         if k.split(".")[0] == f["seqid"].split(".")[0]), None)
    if contig is None:
        raise VariantError(f"contig {f['seqid']} is missing from {acc}")
    return contig.upper(), f, tax, acc, cands[0]["key"], len(cands[0]["features"])


def from_gene_position(organism: str, gene: str, pos: int, ref: str,
                       alt: str, cache, say=None) -> Variant:
    """A numbered base inside a gene: 23S A2143G, 16S C1402T.

    Numbering runs 5'->3' along the gene as transcribed, which is how
    rRNA mutations are written.
    """
    say = say or (lambda *_: None)
    contig, f, tax, acc, key, n_copies = gene_in_genome(organism, gene, cache,
                                                        say)
    ref, alt = ref.upper(), alt.upper()
    gene_seq = contig[f["start"] - 1:f["end"]]
    if f["strand"] == "-":
        gene_seq = rc(gene_seq)
    if not 1 <= pos <= len(gene_seq):
        raise VariantError(f"{key} is {len(gene_seq)} bases long, so there is "
                           f"no base {pos}")
    if gene_seq[pos - 1] != ref:
        near = [i + 1 for i in range(max(0, pos - 6), min(len(gene_seq),
                                                          pos + 5))
                if gene_seq[i] == ref]
        raise VariantError(
            f"base {pos} of {key} in {tax['organism_name']} is "
            f"{gene_seq[pos - 1]}, not {ref}"
            + (f"; {ref} is at " + ", ".join(map(str, near)) if near else "")
            + ". Numbering of rRNA genes often follows E. coli rather than "
              "this organism, so check which convention the paper used")
    if f["strand"] == "-":
        idx = f["end"] - pos
        ref_c, alt_c = ref.translate(COMP), alt.translate(COMP)
    else:
        idx = f["start"] - 1 + pos - 1
        ref_c, alt_c = ref, alt
    pad = 800
    lo, hi = max(0, idx - pad), min(len(contig), idx + pad + 1)
    name = f"{key} {ref}{pos}{alt}"
    v = Variant(name=name, context=contig[lo:hi], pos=idx - lo,
                ref=ref_c, alt=alt_c, organism=tax["organism_name"],
                gene=key, source=f"{acc} {f['seqid']}:{idx + 1}",
                extra={"accession": acc, "gene_position": pos,
                       "gene_strand": f["strand"], "copies": n_copies})
    if f["strand"] == "-":
        v.notes.append(f"{key} is on the minus strand, so the primers read "
                       f"{ref_c}>{alt_c} where the gene reads {ref}>{alt}.")
    if n_copies > 1:
        v.notes.append(
            f"{tax['organism_name']} carries {n_copies} copies of {key}. "
            "A cell can be heterozygous across copies, so a mutant band "
            "does not mean every copy is mutant.")
    say(f"  {name}: {ref_c}>{alt_c} at {f['seqid']}:{idx + 1}")
    return v


def _renumber(prot: str, wt_aa: str, codon_no: int, gene: str = "",
              organism: str = "") -> tuple[int, str] | None:
    """The same residue under a known alternative numbering, if any."""
    g = gene.lower()
    for (gk, ok), (delta, label) in OFFSETS.items():
        if gk == g and ok in organism.lower():
            n = codon_no + delta
            if 1 <= n <= len(prot) and prot[n - 1] == wt_aa:
                return n, label
    return None


def _nearby(prot: str, aa: str, codon_no: int, span: int = 15) -> list[int]:
    return [n for n in range(max(1, codon_no - span),
                             min(len(prot), codon_no + span) + 1)
            if prot[n - 1] == aa]


def _closest_codon(wt: str, aa: str) -> str | None:
    """The codon for `aa` that is one base away from `wt`, if there is one."""
    from .cloning import CODONS
    best = None
    for codon, res in CODONS.items():
        if res != aa:
            continue
        d = sum(1 for a, b in zip(wt, codon) if a != b)
        if d == 1 and (best is None or codon.endswith(wt[-1])):
            best = codon
    return best


# ==========================================================================
# Allele-specific primers
# ==========================================================================
@dataclass
class ASPrimer:
    name: str
    seq: str                   # as ordered, 5'->3'
    allele: str                # the base it detects
    strand: str                # '+' or '-'
    start: int                 # 0-based start of its footprint in the context
    end: int                   # 0-based index of its 3' base in the context
    tm: float = 0.0
    gc: float = 0.0
    kind: str = "allele-specific"
    mismatch_pos: int | None = None     # 3 = third base from the 3' end
    mismatch_base: str = ""             # what it was changed to
    mismatch_class: str = ""            # of the deliberate mismatch
    terminal_class: str = ""            # of the SNP mismatch, wrong allele
    tm_match: float = 0.0               # against its own allele
    tm_other: float = 0.0               # against the other allele
    warnings: list = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def margin(self) -> float:
        return round(self.tm_match - self.tm_other, 1)

    @property
    def three_prime_base(self) -> str:
        """What the primer ends on: the allele itself for a forward
        primer, its complement for a reverse one."""
        return self.seq[-1]

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("name", "seq", "allele", "strand", "start", "end", "tm", "gc",
              "kind", "mismatch_pos", "mismatch_base", "mismatch_class",
              "terminal_class", "tm_match", "warnings")}
        d["length"] = self.length
        d["three_prime_base"] = self.three_prime_base
        return d


def _site(context: str, start: int, end: int, strand: str) -> str:
    """The template written in a primer's own sense (end is inclusive)."""
    s = context[start:end + 1]
    return s if strand == "+" else rc(s)


def _quality(seq: str) -> tuple[float, float, list]:
    t, g = tm(seq), gc(seq)
    warn = []
    if longest_run(seq) > MAX_HOMOPOLYMER:
        warn.append(f"a run of {longest_run(seq)} identical bases")
    if hairpin_dg(seq) < -3.0:
        warn.append("may form a hairpin")
    if self_dimer_dg(seq) < -6.0:
        warn.append("may form a self-dimer")
    return t, g, warn


def longest_run(seq: str) -> int:
    best = 0
    for m in re.finditer(r"([ACGT])\1*", seq.upper()):
        best = max(best, len(m.group(0)))
    return best


MM_INDEX = -3                 # Ye's "-2": the third base from the 3' end


def _second_mismatch(site: str, want: str) -> tuple[str, str]:
    """A base for Ye's position -2 giving a mismatch of the wanted strength.

    Falls back to the nearest available class, since only three of the four
    bases can sit there and not every class is reachable.
    """
    t = site[MM_INDEX]
    order = {"strong": ["strong", "medium", "weak"],
             "medium": ["medium", "weak", "strong"],
             "weak": ["weak", "medium", "strong"]}[want]
    for cls in order:
        for b in "ACGT":
            if b == t:
                continue
            if mismatch_class(b, t) == cls:
                return b, cls
    return t, "match"


def allele_primer(v: Variant, allele: str, strand: str,
                  length: int) -> ASPrimer | None:
    """One allele-specific primer of a given length, 3' base on the variant."""
    if strand == "+":
        start, end = v.pos - length + 1, v.pos
    else:
        start, end = v.pos, v.pos + length - 1
    if start < 0 or end >= len(v.context):
        return None
    own = v.template("ref" if allele == v.ref else "alt")
    other = v.template("alt" if allele == v.ref else "ref")
    site = _site(own, start, end, strand)
    site_other = _site(other, start, end, strand)
    seq = list(site)
    base, cls = _second_mismatch(site, WANTED[mismatch_class(
        site[-1], site_other[-1])])
    seq[MM_INDEX] = base
    seq = "".join(seq)
    t, g, warn = _quality(seq)
    p = ASPrimer(
        name="", seq=seq, allele=allele, strand=strand,
        start=start, end=end, tm=t, gc=g,
        mismatch_pos=-MM_INDEX, mismatch_base=base, mismatch_class=cls,
        terminal_class=mismatch_class(site[-1], site_other[-1]),
        tm_match=duplex_tm(seq, site), tm_other=duplex_tm(seq, site_other),
        warnings=warn)
    return p


def _range_warnings(p) -> None:
    t = getattr(p, "tm_match", 0.0) or p.tm
    if not TM_RANGE[0] <= t <= TM_RANGE[1]:
        p.warnings.append(f"Tm {t:.1f} C is outside {TM_RANGE[0]:.0f}-"
                          f"{TM_RANGE[1]:.0f} C; the sequence here leaves no "
                          "better choice")
    if not GC_RANGE[0] <= p.gc <= GC_RANGE[1]:
        p.warnings.append(f"GC {p.gc:.0f}% is outside {GC_RANGE[0]:.0f}-"
                          f"{GC_RANGE[1]:.0f}%")


def _score_as(p: ASPrimer) -> float:
    """Lower is better. Tm is judged on the primer's own allele, with the
    deliberate mismatch in place, since that is the duplex that has to form.
    Discrimination is not scored by Tm: a 3' mismatch barely moves the
    duplex Tm; ARMS works because the polymerase cannot extend it."""
    t = p.tm_match
    s = abs(t - TM_IDEAL) * 2.0
    if not TM_RANGE[0] <= t <= TM_RANGE[1]:
        s += 25.0
    if not GC_RANGE[0] <= p.gc <= GC_RANGE[1]:
        s += 20.0
    s += abs(p.length - INNER_IDEAL) * 0.4
    if p.mismatch_class != WANTED.get(p.terminal_class):
        s += 6.0                       # second mismatch not the ideal kind
    s += 8.0 * len(p.warnings)
    return s


def best_allele_primer(v: Variant, allele: str, strand: str) -> ASPrimer | None:
    cands = [p for n in range(INNER_LEN[0], INNER_LEN[1] + 1)
             if (p := allele_primer(v, allele, strand, n))]
    if not cands:
        return None
    best = min(cands, key=_score_as)
    _range_warnings(best)
    return best


# ---- ordinary primers, for the outer pair and for qPCR ------------------
@dataclass
class Plain:
    name: str
    seq: str
    strand: str
    start: int
    end: int
    tm: float = 0.0
    gc: float = 0.0
    kind: str = "outer"
    warnings: list = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.seq)

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("name", "seq", "strand", "start", "end", "tm", "gc", "kind",
              "warnings")}
        d["length"] = self.length
        return d


def _plain_at(context: str, end: int, strand: str, length: int) -> Plain | None:
    if strand == "+":
        start = end - length + 1
    else:
        start, end = end, end + length - 1
    if start < 0 or end >= len(context):
        return None
    seq = _site(context, start, end, strand)
    if "N" in seq:
        return None
    t, g, warn = _quality(seq)
    return Plain(name="", seq=seq, strand=strand, start=start, end=end,
                 tm=t, gc=g, warnings=warn)


def _score_plain(p: Plain, want_end: int, tm_want: float = TM_IDEAL) -> float:
    s = abs(p.tm - tm_want) * 2.0
    if not TM_RANGE[0] <= p.tm <= TM_RANGE[1]:
        s += 25.0
    if not GC_RANGE[0] <= p.gc <= GC_RANGE[1]:
        s += 20.0
    if p.seq[-1] in "GC":
        s -= 2.0
    if p.seq[-2:] in ("GG", "CC", "GC", "CG"):
        s += 2.0
    s += 8.0 * len(p.warnings)
    s += abs((p.end if p.strand == "+" else p.start) - want_end) * 0.15
    return s


def best_plain(context: str, want_end: int, strand: str,
               window: int = SEARCH, unique_in: str | None = None,
               tm_want: float = TM_IDEAL) -> Plain | None:
    cands = []
    for d in range(-window, window + 1):
        for n in range(OUTER_LEN[0], OUTER_LEN[1] + 1):
            p = _plain_at(context, want_end + d, strand, n)
            if p and TM_RANGE[0] - 3 <= p.tm <= TM_RANGE[1] + 3:
                cands.append(p)
    if unique_in:
        cands = [p for p in cands if _sites(unique_in, p.seq[-14:]) == 1] or cands
    if not cands:
        return None
    best = min(cands, key=lambda p: _score_plain(p, want_end, tm_want))
    _range_warnings(best)
    return best


def _sites(template: str, probe: str) -> int:
    n = 0
    for pat in (probe.upper(), rc(probe)):
        i = template.find(pat)
        while i >= 0:
            n += 1
            i = template.find(pat, i + 1)
    return n


# ==========================================================================
# Does a primer extend on this template?
# ==========================================================================
def extends(primer: str, site: str) -> tuple[bool, int]:
    """ARMS rule: the 3' base must pair, and at most one of the last five
    bases may mismatch -- which is the deliberate one. Returns
    (extends, mismatches in the last five bases)."""
    p, s = primer.upper(), site.upper()
    if len(p) != len(s):
        return False, 99
    if p[-1] != s[-1]:
        return False, sum(1 for a, b in zip(p[-5:], s[-5:]) if a != b)
    near = sum(1 for a, b in zip(p[-5:], s[-5:]) if a != b)
    return near <= 1, near


MAX_TOTAL_MISMATCH = 3        # beyond this a site is not a priming site


def binding_sites(template: str, primer: str, strand: str) -> list[int]:
    """Where a primer would prime, as 0-based 3'-base positions.

    A site counts when the ARMS rule lets the primer extend (3' base pairs,
    at most one mismatch in the last five bases) and the whole primer is
    close enough to the template to anneal at all.
    """
    n = len(primer)
    hits = []
    if strand == "+":
        for i in range(n - 1, len(template)):
            site = template[i - n + 1:i + 1]
            ok, _ = extends(primer, site)
            if ok and sum(1 for a, b in zip(primer, site) if a != b) \
                    <= MAX_TOTAL_MISMATCH:
                hits.append(i)
    else:
        for i in range(0, len(template) - n + 1):
            site = rc(template[i:i + n])
            ok, _ = extends(primer, site)
            if ok and sum(1 for a, b in zip(primer, site) if a != b) \
                    <= MAX_TOTAL_MISMATCH:
                hits.append(i)
    return hits


def products(template: str, primers: list, max_size: int = 3000) -> list[dict]:
    """Every product a set of primers would make on one template.

    A forward primer's 3' base sits at the left of its footprint's far end;
    a reverse primer's 3' base is the leftmost base of its own footprint,
    so a product runs from the forward primer's 5' base to the reverse
    primer's 5' base.
    """
    fwd, rev = [], []
    for p in primers:
        for i in binding_sites(template, p.seq, p.strand):
            (fwd if p.strand == "+" else rev).append((i, p))
    out = []
    for i, pf in fwd:
        left = i - len(pf.seq) + 1
        for j, pr in rev:
            if j < i:
                continue
            right = j + len(pr.seq) - 1
            size = right - left + 1
            if size <= 0 or size > max_size:
                continue
            out.append({"size": size, "forward": pf.name, "reverse": pr.name,
                        "start": left + 1, "end": right + 1})
    out.sort(key=lambda d: (d["size"], d["forward"], d["reverse"]))
    return out


def window(v: Variant, half: int = 1200) -> Variant:
    """The variant with only the sequence a design can reach kept."""
    lo = max(0, v.pos - half)
    hi = min(len(v.context), v.pos + half + 1)
    w = Variant(name=v.name, context=v.context[lo:hi], pos=v.pos - lo,
                ref=v.ref, alt=v.alt, organism=v.organism, gene=v.gene,
                source=v.source, notes=list(v.notes), extra=dict(v.extra))
    w.extra["window_offset"] = lo
    return w


# ==========================================================================
# Assay formats
# ==========================================================================
def _name_all(primers: list, v: Variant) -> None:
    tag = v.gene or "SNP"
    for p in primers:
        if p.name:
            continue
        side = "F" if p.strand == "+" else "R"
        if isinstance(p, ASPrimer):
            p.name = f"{tag}-{p.allele}-{side}"
        else:
            p.name = f"{tag}-outer-{side}"


def _pair_cost(a: ASPrimer, b: ASPrimer) -> float:
    return _score_as(a) + _score_as(b) + abs(a.tm_match - b.tm_match) * 2.0


def inner_pair(v: Variant) -> tuple:
    """The two allele-specific primers, one per strand, best way round."""
    options = []
    for ref_strand, alt_strand in (("+", "-"), ("-", "+")):
        a = best_allele_primer(v, v.ref, ref_strand)
        b = best_allele_primer(v, v.alt, alt_strand)
        if a and b:
            options.append((_pair_cost(a, b), a, b))
    if not options:
        return None, None
    _, a, b = min(options, key=lambda t: t[0])
    return a, b


def _is(prod: dict, f, r) -> bool:
    return prod["forward"] == f.name and prod["reverse"] == r.name


def _tetra_sizes(v: Variant, fwd_inner, rev_inner, of, orv) -> dict | None:
    all_p = [fwd_inner, rev_inner, of, orv]
    pr = products(v.template("ref"), all_p)
    pa = products(v.template("alt"), all_p)
    ref_band = next((p["size"] for p in pr
                     if _is(p, fwd_inner, orv) or _is(p, of, rev_inner)), None)
    alt_band = next((p["size"] for p in pa
                     if _is(p, fwd_inner, orv) or _is(p, of, rev_inner)), None)
    ctrl = next((p["size"] for p in pr if _is(p, of, orv)), None)
    if not (ref_band and alt_band and ctrl):
        return None
    return {"ref": ref_band, "alt": alt_band, "control": ctrl}


def tetra_design(v: Variant, control: int = CONTROL_SIZE, say=None) -> dict:
    """Tetra-primer ARMS: four primers, one tube, one lane per genotype."""
    say = say or (lambda *_: None)
    ref_p, alt_p = inner_pair(v)
    if not (ref_p and alt_p):
        return {"ok": False,
                "reason": "no allele-specific primer here tells the two "
                          "alleles apart; the sequence around the variant may "
                          "be too AT-rich or too repetitive"}
    fwd_inner = ref_p if ref_p.strand == "+" else alt_p
    rev_inner = alt_p if ref_p.strand == "+" else ref_p
    # outer primers sit in ordinary sequence and can be tuned; aim them at
    # the inner pair's Tm so one annealing temperature suits all four
    tm_inner = min(TM_RANGE[1], max(TM_RANGE[0],
                                    (ref_p.tm_match + alt_p.tm_match) / 2))
    s = v.pos
    best = None
    for split in (0.38, 0.45, 0.32, 0.52, 0.28):
        left = int(control * split)
        right = control - left
        gap_f = max(20, left - OUTER_LEN[1] - rev_inner.length)
        gap_r = max(20, right - OUTER_LEN[1] - fwd_inner.length)
        of = best_plain(v.context, s - gap_f, "+", unique_in=v.context,
                        tm_want=tm_inner)
        orv = best_plain(v.context, s + gap_r, "-", unique_in=v.context,
                         tm_want=tm_inner)
        if not (of and orv):
            continue
        of.name = orv.name = ""
        _name_all([fwd_inner, rev_inner, of, orv], v)
        sizes = _tetra_sizes(v, fwd_inner, rev_inner, of, orv)
        if not sizes:
            continue
        gap = abs(sizes["ref"] - sizes["alt"])
        cost = abs(gap - 100) + abs(sizes["control"] - control) * 0.5
        if gap < MIN_SIZE_GAP:
            cost += 500
        if best is None or cost < best[0]:
            best = (cost, of, orv, sizes)
    if best is None:
        return {"ok": False,
                "reason": "no outer primers could be placed around the "
                          "variant; try a different product size"}
    _, of, orv, sizes = best
    out = {"ok": True, "format": "tetra",
           "primers": [fwd_inner, rev_inner, of, orv], "sizes": sizes,
           "warnings": []}
    gap_tm = abs(fwd_inner.tm_match - rev_inner.tm_match)
    if gap_tm > 5.0:
        out["warnings"].append(
            f"the two allele-specific primers differ by {gap_tm:.1f} C "
            "because the sequence on one side of the variant is much richer "
            "in G and C; one annealing temperature will not suit both. The "
            "two-tube format reads both alleles from the same side and "
            "avoids this")
        out["tm_gap"] = round(gap_tm, 1)
    if abs(sizes["ref"] - sizes["alt"]) < MIN_SIZE_GAP:
        out["warnings"].append(
            f"the two allele bands are only {abs(sizes['ref'] - sizes['alt'])} "
            "bp apart, which an ordinary agarose gel may not resolve; run a "
            "3% gel, or use the two-tube format")
    say(f"  tetra-primer: {sizes['ref']} bp for {v.ref}, "
        f"{sizes['alt']} bp for {v.alt}, {sizes['control']} bp control")
    return out


def simple_design(v: Variant, amplicon: int = 200, say=None) -> dict:
    """Two tubes: each allele-specific primer with a shared partner."""
    say = say or (lambda *_: None)
    s = v.pos
    best = None
    for strand in ("+", "-"):
        a = best_allele_primer(v, v.ref, strand)
        b = best_allele_primer(v, v.alt, strand)
        if not (a and b):
            continue
        other = "-" if strand == "+" else "+"
        want = s + amplicon if strand == "+" else s - amplicon
        common = best_plain(v.context, want, other, unique_in=v.context)
        if not common:
            continue
        cost = _pair_cost(a, b) + _score_plain(common, want)
        if best is None or cost < best[0]:
            best = (cost, a, b, common)
    if best is None:
        return {"ok": False, "reason": "no allele-specific primer and partner "
                                       "could be placed here"}
    _, a, b, common = best
    tag = v.gene or "SNP"
    a.name = f"{tag}-{a.allele}-{'F' if a.strand == '+' else 'R'}"
    b.name = f"{tag}-{b.allele}-{'F' if b.strand == '+' else 'R'}"
    common.name = f"{tag}-common-{'F' if common.strand == '+' else 'R'}"
    common.kind = "common"
    sizes = {}
    for allele, p in (("ref", a), ("alt", b)):
        got = products(v.template(allele), [p, common])
        sizes[allele] = got[0]["size"] if got else None
    say(f"  two tubes: {sizes['ref']} bp and {sizes['alt']} bp")
    return {"ok": True, "format": "simple", "primers": [a, b, common],
            "tubes": [{"allele": v.ref, "primers": [a.name, common.name],
                       "size": sizes["ref"]},
                      {"allele": v.alt, "primers": [b.name, common.name],
                       "size": sizes["alt"]}],
            "sizes": sizes, "warnings": []}


# ---- allele-specific qPCR ----------------------------------------------
@dataclass
class Probe:
    name: str
    seq: str
    allele: str
    strand: str
    start: int
    end: int
    tm: float = 0.0
    gc: float = 0.0
    kind: str = "probe"
    tm_match: float = 0.0
    tm_other: float = 0.0
    offset: int = 0            # bases between the probe's centre and the SNP
    warnings: list = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def margin(self) -> float:
        return round(self.tm_match - self.tm_other, 1)

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("name", "seq", "allele", "strand", "start", "end", "tm", "gc",
              "kind", "tm_match", "tm_other", "offset", "warnings")}
        d["length"] = self.length
        d["margin"] = self.margin
        return d


def _probe_at(v: Variant, allele: str, strand: str, start: int,
              length: int) -> Probe | None:
    end = start + length - 1
    if start < 0 or end >= len(v.context) or not start <= v.pos <= end:
        return None
    own = v.template("ref" if allele == v.ref else "alt")
    other = v.template("alt" if allele == v.ref else "ref")
    seq = _site(own, start, end, strand)
    if "N" in seq or seq[0] == "G":
        return None
    site_other = _site(other, start, end, strand)
    t, g, warn = _quality(seq)
    centre = (start + end) / 2
    return Probe(name="", seq=seq, allele=allele, strand=strand,
                 start=start, end=end, tm=t, gc=g,
                 tm_match=duplex_tm(seq, seq),
                 tm_other=duplex_tm(seq, site_other),
                 offset=int(abs(v.pos - centre)), warnings=warn)


def best_probe(v: Variant, allele: str) -> Probe | None:
    cands = []
    for strand in ("+", "-"):
        for length in range(PROBE_LEN[0], PROBE_LEN[1] + 1):
            for start in range(v.pos - length + 1, v.pos + 1):
                p = _probe_at(v, allele, strand, start, length)
                if p and PROBE_TM[0] <= p.tm <= PROBE_TM[1] \
                        and p.margin >= MIN_PROBE_DELTA:
                    cands.append(p)
    if not cands:
        return None
    return min(cands, key=lambda p: (p.offset * 2.0 + abs(p.tm - 68.0)
                                     + max(0.0, 10.0 - p.margin) * 2.0
                                     + 8.0 * len(p.warnings)))


def qpcr_design(v: Variant, amplicon: tuple = (70, 160), say=None) -> dict:
    """Common primers and one probe per allele, read in two channels."""
    say = say or (lambda *_: None)
    pr = best_probe(v, v.ref)
    pa = best_probe(v, v.alt)
    if not (pr and pa):
        return {"ok": False,
                "reason": "no probe here separates the two alleles by "
                          f"{MIN_PROBE_DELTA:.0f} C or more; an MGB or LNA "
                          "probe, which this cannot model, may still work"}
    lo, hi = min(pr.start, pa.start), max(pr.end, pa.end)
    best = None
    for gap in range(8, 60, 4):
        f = best_plain(v.context, lo - gap, "+", window=20,
                       unique_in=v.context)
        r = best_plain(v.context, hi + gap, "-", window=20,
                       unique_in=v.context)
        if not (f and r) or f.end >= lo or r.start <= hi:
            continue
        size = r.end - f.start + 1
        if not amplicon[0] <= size <= amplicon[1]:
            continue
        cost = (_score_plain(f, lo - gap) + _score_plain(r, hi + gap)
                + abs(f.tm - r.tm) * 2.0)
        if best is None or cost < best[0]:
            best = (cost, f, r, size)
    if best is None:
        return {"ok": False, "reason": "no primer pair of the right size fits "
                                       "around the probes"}
    _, f, r, size = best
    tag = v.gene or "SNP"
    f.name, r.name = f"{tag}-qF", f"{tag}-qR"
    f.kind = r.kind = "common"
    pr.name, pa.name = f"{tag}-probe-{v.ref}", f"{tag}-probe-{v.alt}"
    warns = []
    top = max(f.tm, r.tm)
    for pb in (pr, pa):
        if pb.tm_match < top + 5.0:
            warns.append(f"{pb.name} is only {pb.tm_match - top:.1f} C above "
                         "the primers (aim for 5 or more); an MGB version "
                         "would raise it")
    say(f"  qPCR: {size} bp amplicon, probes {pr.margin} C and {pa.margin} C "
        "apart between the alleles")
    return {"ok": True, "format": "qpcr", "primers": [f, r],
            "probes": [pr, pa], "sizes": {"amplicon": size},
            "warnings": warns,
            "notes": ["Label the two probes with different reporters (FAM "
                      "and HEX/VIC) and read both channels: signal in both "
                      "means heterozygous."]}


# ==========================================================================
# Does it work? Simulated PCR on the three genotypes
# ==========================================================================
def _lane(v: Variant, primers: list, which: str) -> list[dict]:
    return products(v.template(which), primers)


def _merge(a: list, b: list) -> list:
    seen, out = set(), []
    for p in a + b:
        k = (p["size"], p["forward"], p["reverse"])
        if k not in seen:
            seen.add(k)
            out.append(p)
    return sorted(out, key=lambda d: d["size"])


def genotypes(v: Variant, primers: list) -> dict:
    """What each of the three genotypes gives, as band sizes."""
    ref = _lane(v, primers, "ref")
    alt = _lane(v, primers, "alt")
    return {f"{v.ref}/{v.ref}": ref,
            f"{v.ref}/{v.alt}": _merge(ref, alt),
            f"{v.alt}/{v.alt}": alt}


def cross_check(v: Variant, primers: list) -> list[dict]:
    """For every allele-specific primer: does it fire on the wrong allele?"""
    rows = []
    for p in primers:
        if not isinstance(p, ASPrimer):
            continue
        own = "ref" if p.allele == v.ref else "alt"
        other = "alt" if own == "ref" else "ref"
        site_own = _site(v.template(own), p.start, p.end, p.strand)
        site_other = _site(v.template(other), p.start, p.end, p.strand)
        ok_own, n_own = extends(p.seq, site_own)
        ok_other, n_other = extends(p.seq, site_other)
        rows.append({
            "primer": p.name, "allele": p.allele,
            "fires_on_its_allele": ok_own,
            "fires_on_the_other_allele": ok_other,
            "mismatches_own": n_own, "mismatches_other": n_other,
            "tm_own": p.tm_match})
    return rows


def extra_sites(v: Variant, primers: list, full: str | None = None) -> list[str]:
    """Primers that would also prime somewhere else in the sequence given."""
    seq = (full or v.context).upper()
    notes = []
    for p in primers:
        n = len(binding_sites(seq, p.seq, p.strand))
        if n > 1:
            notes.append(f"{p.name} binds {n} places in the sequence checked, "
                         "not just the variant site; expect extra bands")
    return notes


def probe_lights(v: Variant, probe: Probe, which: str) -> bool:
    """A probe gives signal on a template it matches end to end."""
    site = _site(v.template(which), probe.start, probe.end, probe.strand)
    return site == probe.seq


def verify(v: Variant, assay: dict, full: str | None = None) -> dict:
    """Simulated PCR on wild type, heterozygote and mutant."""
    primers = list(assay["primers"])
    cross = cross_check(v, primers)
    problems = []
    for row in cross:
        if not row["fires_on_its_allele"]:
            problems.append(f"{row['primer']} does not fire on its own allele")
        if row["fires_on_the_other_allele"]:
            problems.append(f"{row['primer']} also fires on the other allele, "
                            "so the two cannot be told apart")
    sizes = assay.get("sizes", {})
    g_ref, g_het, g_alt = (f"{v.ref}/{v.ref}", f"{v.ref}/{v.alt}",
                           f"{v.alt}/{v.alt}")
    lanes: dict = {}
    if assay["format"] == "simple":
        by = {p.name: p for p in primers}
        for tube in assay["tubes"]:
            ps = [by[n] for n in tube["primers"]]
            ref = products(v.template("ref"), ps)
            alt = products(v.template("alt"), ps)
            tag = f"{tube['allele']} tube"
            lanes[f"{g_ref} {tag}"] = ref
            lanes[f"{g_het} {tag}"] = _merge(ref, alt)
            lanes[f"{g_alt} {tag}"] = alt
            want_ref = tube["allele"] == v.ref
            if bool(ref) != want_ref or bool(alt) == want_ref:
                problems.append(f"the {tag} does not give a band for "
                                f"{tube['allele']} only")
    else:
        ref = products(v.template("ref"), primers)
        alt = products(v.template("alt"), primers)
        lanes = {g_ref: ref, g_het: _merge(ref, alt), g_alt: alt}
    if assay["format"] == "tetra":
        want = {g_ref: {sizes["ref"], sizes["control"]},
                g_het: {sizes["ref"], sizes["alt"], sizes["control"]},
                g_alt: {sizes["alt"], sizes["control"]}}
        for g, exp in want.items():
            got = {p["size"] for p in lanes[g]}
            for x in sorted(got - exp):
                problems.append(f"an unexpected {x} bp band in the {g} lane")
            for x in sorted(exp - got):
                problems.append(f"the {x} bp band is missing from the "
                                f"{g} lane")
    channels = {}
    if assay["format"] == "qpcr":
        for g, which in ((g_ref, ("ref",)), (g_het, ("ref", "alt")),
                         (g_alt, ("alt",))):
            channels[g] = [pb.name for pb in assay["probes"]
                           if any(probe_lights(v, pb, w) for w in which)]
        if channels[g_ref] == channels[g_alt]:
            problems.append("both homozygotes light the same probes")
    notes = extra_sites(v, primers, full)
    return {"lanes": {g: [p["size"] for p in ps] for g, ps in lanes.items()},
            "products": lanes, "channels": channels,
            "cross": cross, "problems": problems, "notes": notes,
            "ok": not problems}


def _tail_pattern(p) -> str:
    """The 3' bases a primer must find to prime, as a regex.

    For an allele-specific primer the deliberate mismatch is left open,
    since that base does not pair at the target site either. The
    3'-terminal base is never left open: a primer whose last base cannot
    pair does not extend.
    """
    tail = list(p.seq[-TAIL:])
    if isinstance(p, ASPrimer):
        tail[MM_INDEX] = "N"
    return "".join(tail).replace("N", "[ACGT]")


TAIL = 14                     # 3' bases that must match for a primer to fire


def genome_sites(primers: list, genome: dict) -> dict:
    """Every place in a genome where each primer's 3' end could prime, as
    {primer name: [(contig, 3'-base position, strand)]}."""
    out: dict = {}
    for p in primers:
        pat = _tail_pattern(p)
        fwd = re.compile("(?=(" + pat + "))")
        rev = re.compile("(?=(" + _rc_regex(pat) + "))")
        hits = []
        for contig, seq in genome.items():
            s = seq.upper()
            for m in fwd.finditer(s):
                hits.append((contig, m.start() + TAIL - 1, "+"))
            for m in rev.finditer(s):
                hits.append((contig, m.start(), "-"))
        out[p.name] = hits
    return out


def _rc_regex(pat: str) -> str:
    toks = re.findall(r"\[ACGT\]|[ACGT]", pat)
    return "".join("[ACGT]" if t.startswith("[") else t.translate(COMP)
                   for t in reversed(toks))


def genome_check(primers: list, genome: dict, expect: int = 1,
                 max_size: int = 3000) -> dict:
    """Extra priming sites, and the products they would make together."""
    sites = genome_sites(primers, genome)
    by_name = {p.name: p for p in primers}
    extra = []
    for name, hits in sites.items():
        if len(hits) > expect:
            extra.append({"primer": name, "sites": len(hits)})
    flat = [(name, c, pos, st) for name, hs in sites.items()
            for (c, pos, st) in hs]
    bands = []
    for nf, cf, pf, sf in flat:
        if sf != "+":
            continue
        for nr, cr, pr_, sr in flat:
            if sr != "-" or cr != cf or pr_ < pf:
                continue
            # pf is the forward primer's 3' base, pr_ the reverse primer's
            size = (pr_ + len(by_name[nr].seq) - 1) - \
                   (pf - len(by_name[nf].seq) + 1) + 1
            if 0 < size <= max_size:
                bands.append({"forward": nf, "reverse": nr, "size": size,
                              "contig": cf, "start": pf})
    bands.sort(key=lambda b: b["size"])
    return {"sites": {k: len(v) for k, v in sites.items()},
            "extra": extra, "bands": bands}


def genome_notes(check: dict, wanted: set, probes: tuple = ()) -> list[str]:
    """Plain words for whatever the genome check turned up."""
    notes = []
    for e in check["extra"]:
        kind = "probe" if e["primer"] in probes else "primer"
        notes.append(f"{e['primer']}: its 3' end matches {e['sites']} places "
                     f"in the genome, not one; for a {kind} that is a risk of "
                     "signal from elsewhere")
    seen = set()
    for b in check["bands"]:
        if b["size"] in wanted or b["forward"] in probes or \
                b["reverse"] in probes:
            continue
        k = (b["forward"], b["reverse"], b["size"])
        if k in seen:
            continue
        seen.add(k)
        notes.append(f"{b['forward']} and {b['reverse']} would also make a "
                     f"{b['size']} bp product at {b['contig']}:{b['start']}")
    return notes[:8]


def place(context: str, seq: str, name: str = "", allele: str = "",
          max_mm: int = 3):
    """Find where an existing primer sits, so published or ordered primers
    can be run through the same checks. Returns (strand, start, end) with
    end the 3'-base index for '+' and start the 3'-base index for '-'."""
    seq = _clean(seq)
    n = len(seq)
    best = None
    for strand in ("+", "-"):
        probe = seq if strand == "+" else rc(seq)
        for i in range(0, len(context) - n + 1):
            win = context[i:i + n]
            mm = sum(1 for a, b in zip(win, probe) if a != b)
            if mm <= max_mm and (best is None or mm < best[0]):
                best = (mm, strand, i, i + n - 1)
    if best is None:
        return None
    return best[1], best[2], best[3]


# ==========================================================================
# One call
# ==========================================================================
FORMATS = ("tetra", "simple", "qpcr")


def design(v: Variant, fmt: str = "tetra", control: int = CONTROL_SIZE,
           say=None) -> dict:
    """Design one assay for one variant and check it."""
    say = say or (lambda *_: None)
    w = window(v)
    if fmt == "simple":
        assay = simple_design(w, say=say)
    elif fmt == "qpcr":
        assay = qpcr_design(w, say=say)
    else:
        assay = tetra_design(w, control=control, say=say)
    if not assay.get("ok"):
        return assay
    checked = verify(w, assay, full=v.context)
    assay["check"] = checked
    assay["variant"] = w
    oligos = list(assay["primers"]) + list(assay.get("probes", []))
    assay["oligos"] = [o.as_dict() for o in oligos]
    return assay


# ==========================================================================
# Across strains: does each genome give the band its base predicts?
# ==========================================================================
def _locate(genome: dict, left: str, right: str):
    """Find the variant in a genome by the bases either side of it.
    Returns (local window in the context's orientation, index of the
    variant in it) or None."""
    rx = re.compile(re.escape(left) + "([ACGT])" + re.escape(right))
    rxr = re.compile(re.escape(rc(right)) + "([ACGT])" + re.escape(rc(left)))
    for seq in genome.values():
        s = seq.upper()
        m = rx.search(s)
        if m:
            i = m.start(1)
            lo = max(0, i - 1200)
            return s[lo:i + 1201], i - lo
        m = rxr.search(s)
        if m:
            i = m.start(1)
            lo = max(0, i - 1200)
            win = rc(s[lo:i + 1201])
            return win, len(win) - 1 - (i - lo)
    return None


def strain_survey(v: Variant, assay: dict, genomes: dict) -> dict:
    """Run the assay in silico on each genome and compare its call with
    the base the genome actually carries. genomes: name -> {contig: seq}."""
    from . import fetch  # noqa: F401  (kept for symmetry with callers)
    primers = list(assay["primers"])
    probes = list(assay.get("probes", []))
    rows = []
    for name, genome in genomes.items():
        loc = None
        for k in (20, 14, 10):
            left = v.context[v.pos - k:v.pos]
            right = v.context[v.pos + 1:v.pos + 1 + k]
            loc = _locate(genome, left, right)
            if loc:
                break
        if not loc:
            rows.append({"genome": name, "base": None, "call": None,
                         "bands": [], "agrees": None,
                         "note": "variant region not found intact"})
            continue
        win, i = loc
        base = win[i]
        local = Variant(name=v.name, context=win, pos=i, ref=v.ref,
                        alt=v.alt)
        bands = sorted({p["size"] for p in products(win, primers)})
        call = _call(v, assay, bands, local, probes)
        truth = ("ref" if base == v.ref else "alt" if base == v.alt
                 else "none")
        rows.append({"genome": name, "base": base, "call": call,
                     "bands": bands, "agrees": call == truth,
                     "note": "" if base in (v.ref, v.alt)
                     else f"carries {base}, neither allele"})
    called = [r for r in rows if r["agrees"] is not None]
    return {"rows": rows, "n": len(rows), "n_found": len(called),
            "n_agree": sum(1 for r in called if r["agrees"]),
            "n_ref": sum(1 for r in called if r["base"] == v.ref),
            "n_alt": sum(1 for r in called if r["base"] == v.alt)}


def _call(v: Variant, assay: dict, bands: list, local: Variant,
          probes: list) -> str:
    """What a gel or a probe read would say for one haploid genome."""
    fmt = assay["format"]
    sz = assay.get("sizes", {})
    if fmt == "tetra":
        has_r, has_a = sz["ref"] in bands, sz["alt"] in bands
    elif fmt == "simple":
        by = {p.name: p for p in assay["primers"]}
        has = []
        for tube in assay["tubes"]:
            ps = [by[n] for n in tube["primers"]]
            has.append(bool(products(local.context, ps)))
        has_r, has_a = has
    else:
        lit = [pb for pb in probes
               if _site(local.context, pb.start - (v.pos - local.pos),
                        pb.end - (v.pos - local.pos), pb.strand) == pb.seq] \
            if bands else []
        has_r = any(pb.allele == v.ref for pb in lit)
        has_a = any(pb.allele == v.alt for pb in lit)
    if has_r and not has_a:
        return "ref"
    if has_a and not has_r:
        return "alt"
    if has_r and has_a:
        return "both"
    return "none"


# ==========================================================================
# Names people use for well-known variants
# ==========================================================================
KNOWN = {
    "mthfr c677t": "rs1801133", "mthfr 677c>t": "rs1801133",
    "mthfr a222v": "rs1801133",
    "mthfr a1298c": "rs1801131", "mthfr e429a": "rs1801131",
    "factor v leiden": "rs6025", "fvl": "rs6025", "f5 g1691a": "rs6025",
    "f5 r506q": "rs6025", "factor v g1691a": "rs6025",
    "prothrombin g20210a": "rs1799963", "f2 g20210a": "rs1799963",
    "hfe c282y": "rs1800562", "hfe h63d": "rs1799945",
    "cyp2c19*2": "rs4244285", "cyp2c19*3": "rs4986893",
    "cyp2c9*2": "rs1799853", "cyp2c9*3": "rs1057910",
    "vkorc1 -1639g>a": "rs9923231", "vkorc1 1639": "rs9923231",
    "tnf -308": "rs1800629", "tnf-a -308": "rs1800629",
    "actn3 r577x": "rs1815739",
    "lct -13910": "rs4988235", "lct c-13910t": "rs4988235",
    "sickle cell": "rs334", "hbs": "rs334", "hbb e6v": "rs334",
    "hbb e7v": "rs334",
}
KNOWN_GENE = {
    "rs1801133": "MTHFR", "rs1801131": "MTHFR", "rs6025": "F5",
    "rs1799963": "F2", "rs1800562": "HFE", "rs1799945": "HFE",
    "rs4244285": "CYP2C19", "rs4986893": "CYP2C19", "rs1799853": "CYP2C9",
    "rs1057910": "CYP2C9", "rs9923231": "VKORC1", "rs1800629": "TNF",
    "rs1815739": "ACTN3", "rs4988235": "MCM6", "rs334": "HBB",
}


def known_rsid(text: str) -> str | None:
    low = re.sub(r"\s+", " ", text.lower())
    for k in sorted(KNOWN, key=len, reverse=True):
        if k in low:
            return KNOWN[k]
    return None


def resolve(spec: str = "", sequence: str = "", organism: str = "",
            gene: str = "", cache=None, genome_cache=None,
            say=None) -> Variant:
    """Turn whatever the user gave into one variant on a sequence."""
    say = say or (lambda *_: None)
    spec = spec or ""
    if sequence and INLINE.search(sequence):
        return from_inline(sequence, name=spec.strip()[:40])
    if sequence:
        m = NUCPOS.search(spec) or re.search(
            r"\b(\d{1,7})\s*([ACGT])\s*(?:>|->|/)\s*([ACGT])\b", spec, re.I) \
            or re.search(r"\b([ACGT])(\d{1,7})([ACGT])\b", spec)
        if m:
            g = m.groups()
            if g[0].isdigit():
                pos, ref, alt = int(g[0]), g[1], g[2]
            else:
                ref, pos, alt = g[0], int(g[1]), g[2]
            return from_position(sequence, pos, ref, alt)
        raise VariantError("mark the variant in the sequence as [C/T], or "
                           "give its position, e.g. '412 C>T'")
    rs = RSID.search(spec)
    rsid = ("rs" + rs.group(1)) if rs else known_rsid(spec)
    if rsid:
        ch = CHANGE.search(spec)
        return from_rsid(rsid, cache, want_alt=ch.group(2) if ch else None,
                         say=say)
    m = PROTEIN.search(spec.upper()) if gene else None
    if gene and organism and m:
        wt, no, mut = m.group(1), int(m.group(2)), m.group(3)
        cache2 = genome_cache or cache
        nucleotide = wt in "ACGT" and mut in "ACGT"
        rna_gene = bool(re.search(r"\b(\d{1,2}s|rrn|rrl|rrs)\b", gene.lower()))
        if nucleotide and rna_gene:
            return from_gene_position(organism, gene, no, wt, mut, cache2,
                                      say=say)
        try:
            return from_protein_change(organism, gene, m.group(0), cache2,
                                       say=say)
        except VariantError:
            if not nucleotide:
                raise
            return from_gene_position(organism, gene, no, wt, mut, cache2,
                                      say=say)
    raise VariantError(
        "say which variant: an rs number (rs1801133), a mutation in a gene "
        "of an organism (rpoB S450L in M. tuberculosis), or paste a sequence "
        "with the variant written as [C/T]")


def serial(assay: dict) -> dict:
    """An assay as plain data, for reports and saved runs."""
    keep = {k: v for k, v in assay.items()
            if k not in ("primers", "probes", "variant")}
    return keep


def recommend(assays: dict, asked: str = "auto") -> str | None:
    """Which format to show first."""
    ok = {f: a for f, a in assays.items() if a.get("ok")}
    if asked in ok:
        return asked
    if "tetra" in ok and ok["tetra"]["check"]["ok"] and \
            not ok["tetra"].get("tm_gap"):
        return "tetra"
    for f in ("simple", "tetra", "qpcr"):
        if f in ok and ok[f]["check"]["ok"]:
            return f
    return next(iter(ok), None)
