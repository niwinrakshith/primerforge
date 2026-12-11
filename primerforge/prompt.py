"""Plain-language request -> structured parameters.

No API key and no model call. A primer request has a small, regular shape
("organism, maybe a gene, which assay"), so a parser handles it
deterministically — which also means the same prompt always gives the same
run, and the tool works offline.

`parse()` returns a Parsed with whatever it found and a list of
`uncertain` notes, so the UI can show what it understood before running.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from .fetch import parse_accession_or_sequence

# --------------------------------------------------------------------------
QPCR_WORDS = ("qpcr", "q-pcr", "real time", "real-time", "realtime", "taqman",
              "taq man", "hydrolysis probe", "probe based", "probe-based",
              "quantitative pcr", "rt-qpcr", "with probe", "fluorogenic")
CONV_WORDS = ("conventional", "endpoint", "end point", "end-point", "gel",
              "standard pcr", "normal pcr", "simple pcr", "classic pcr",
              "agarose")

GENE_HINTS = (
    r"\b([A-Za-z][A-Za-z0-9_'-]{1,19})\s+(?:gene|locus)\b",
    r"\b(?:gene|locus|target(?:ing)?|amplif\w+)\s+(?:the\s+)?"
    r"([A-Za-z][A-Za-z0-9_'-]{1,19})\b",
    r"\b([a-z]{3}[A-Z]\d*)\b",            # classic bacterial style: hipO, rcsA
    r"\b(bla[A-Za-z]{2,8}(?:-\d+)?)\b",   # beta-lactamase families
    r"\b(\d{2}S\s+r?RNA)\b",              # 16S rRNA, 23S rRNA
)

STOP = {
    "design", "designs", "designing", "primer", "primers", "primerset",
    "primersets", "set", "sets", "pair", "pairs", "probe", "probes",
    "assay", "assays", "panel", "please", "need", "want", "make", "build",
    "create", "give", "find", "get", "for", "the", "a", "an", "and", "with",
    "without", "using", "use", "against", "from", "some", "any", "my", "our",
    "me", "i", "we", "detect", "detection", "detecting", "identify", "specific",
    "species", "strain", "strains", "genome", "genomes", "region", "regions",
    "conserved", "unique", "qpcr", "pcr", "taqman", "mode", "run", "do",
    "target", "targets", "targeting", "gene", "locus", "sequence", "exclude",
    "excluding", "but", "not", "also", "that", "this", "it", "can", "you",
    "would", "should", "could", "like", "want", "amplify", "amplifies",
    "conventional", "endpoint", "quantitative", "realtime", "real", "time",
    "based", "assay", "gel", "agarose", "standard", "normal", "classic",
    "simple", "fluorogenic", "hydrolysis", "taxid", "txid", "id",
}

# A binomial: Genus species. Also catches "E. coli" style abbreviations.
BINOMIAL = re.compile(
    r"\b([A-Z][a-z]{2,}|[A-Z]\.)\s+([a-z]{3,})(?:\s+(subsp\.|var\.)\s+([a-z]{3,}))?")
GENUS_ONLY = re.compile(r"\b([A-Z][a-z]{4,})\b")
TAXID = re.compile(r"\b(?:taxid|tax id|txid)[:\s]*(\d{2,8})\b", re.I)
COUNT = re.compile(r"\b(\d{1,3})\s*(?:target\s+)?(?:genomes?|assemblies|strains?)\b", re.I)
RELATIVES = re.compile(r"\b(\d{1,2})\s*(?:close\s+)?(?:relatives?|non-?targets?|species)\b", re.I)
AMPLICON = re.compile(r"\b(\d{2,4})\s*(?:to|-|–)\s*(\d{2,4})\s*(?:bp|base)\b", re.I)
EXCLUDE = re.compile(
    r"\b(?:exclude|excluding|not|against|vs\.?|versus|distinguish(?:\s+from)?|"
    r"differentiate\s+from)\s+([A-Z][A-Za-z.\s]{3,60})", re.I)


@dataclass
class Parsed:
    target: str | None = None
    gene: str | None = None
    mode: str = "qpcr"
    n_target_genomes: int | None = None
    n_nontarget_species: int | None = None
    amplicon: tuple | None = None
    extra_nontargets: list = field(default_factory=list)
    sequence: str | None = None
    uncertain: list = field(default_factory=list)

    def summary(self) -> str:
        bits = [f"organism **{self.target or '?'}**"]
        if self.sequence:
            bits.append(f"a pasted sequence ({len(self.sequence)} bp)")
        elif self.gene:
            bits.append(f"gene **{self.gene}**")
        else:
            bits.append("**no gene named** — a specific region will be "
                        "searched for automatically")
        bits.append(f"**{'qPCR with probe' if self.mode == 'qpcr' else 'conventional PCR'}**")
        if self.extra_nontargets:
            bits.append("also excluding " + ", ".join(self.extra_nontargets))
        return "; ".join(bits)


def _clean_species(s: str) -> str:
    s = re.sub(r"\s+", " ", s).strip(" .,;:")
    return s


def parse(text: str) -> Parsed:
    p = Parsed()
    t = (text or "").strip()
    if not t:
        p.uncertain.append("empty request")
        return p

    # a pasted sequence anywhere in the text wins as the template
    seq = parse_accession_or_sequence(t)
    if not seq:
        # also catch one pasted inside a sentence, or as a FASTA block
        best = ""
        for chunk in re.findall(r"[ACGTUNRYKMSWBVDHacgtunrykmswbvdh\s]{40,}", t):
            cand = parse_accession_or_sequence(chunk)
            if cand and len(cand) > len(best):
                best = cand
        seq = best or None
    if seq:
        p.sequence = seq

    low = t.lower()

    # ---- mode
    if any(w in low for w in CONV_WORDS) and not any(w in low for w in QPCR_WORDS):
        p.mode = "conventional"
    elif any(w in low for w in QPCR_WORDS):
        p.mode = "qpcr"
    else:
        p.uncertain.append("assay type not stated — assuming qPCR with probe")

    # ---- organism
    m = TAXID.search(t)
    if m:
        p.target = m.group(1)
        # remove the phrase so "taxid" is not then read as a gene name
        t = TAXID.sub(" ", t)
        low = t.lower()
    else:
        for mm in BINOMIAL.finditer(t):
            cand = _clean_species(f"{mm.group(1)} {mm.group(2)}")
            if mm.group(2) in STOP:
                continue
            p.target = cand
            break
        if not p.target:
            for mm in GENUS_ONLY.finditer(t):
                if mm.group(1).lower() in STOP:
                    continue
                p.target = mm.group(1)
                p.uncertain.append(
                    f"only a genus was given ({p.target}); a species name "
                    "gives a much better specificity test")
                break
    if not p.target:
        # last resort: longest capitalised-ish word that is not a stop word
        words = [w for w in re.findall(r"[A-Za-z][A-Za-z.]{3,}", t)
                 if w.lower() not in STOP]
        if words:
            p.target = max(words, key=len)
            p.uncertain.append(f"guessed the organism as {p.target!r}")
        else:
            p.uncertain.append("no organism found")

    if p.target and p.target.islower() and not p.target.isdigit():
        # NCBI is case-insensitive; the report just reads better capitalised
        p.target = p.target[:1].upper() + p.target[1:]

    # ---- gene
    if not p.sequence:
        for pat in GENE_HINTS:
            for mm in re.finditer(pat, t):
                g = mm.group(1).strip()
                if g.lower() in STOP:
                    continue
                if p.target and g.lower() in p.target.lower():
                    continue
                if len(g) < 2:
                    continue
                p.gene = g
                break
            if p.gene:
                break

    # ---- numbers
    m = COUNT.search(t)
    if m:
        p.n_target_genomes = max(1, min(40, int(m.group(1))))
    m = RELATIVES.search(t)
    if m:
        p.n_nontarget_species = max(0, min(20, int(m.group(1))))
    m = AMPLICON.search(t)
    if m:
        lo, hi = int(m.group(1)), int(m.group(2))
        if lo < hi:
            p.amplicon = (lo, hi)

    # ---- explicit exclusions
    for mm in EXCLUDE.finditer(t):
        chunk = mm.group(1)
        for sp in BINOMIAL.finditer(chunk):
            name = _clean_species(f"{sp.group(1)} {sp.group(2)}")
            if p.target and name.lower() == p.target.lower():
                continue
            if name not in p.extra_nontargets:
                p.extra_nontargets.append(name)

    return p


def to_request(p: Parsed, **overrides):
    """Build a pipeline Request from a Parsed, with UI overrides applied."""
    from .pipeline import Request

    kw = dict(
        target=p.target or "",
        gene=p.sequence or p.gene,
        mode=p.mode,
        extra_nontargets=list(p.extra_nontargets),
    )
    if p.n_target_genomes:
        kw["n_target_genomes"] = p.n_target_genomes
    if p.n_nontarget_species is not None:
        kw["n_nontarget_species"] = p.n_nontarget_species
    kw.update({k: v for k, v in overrides.items() if v is not None})
    return Request(**kw)
