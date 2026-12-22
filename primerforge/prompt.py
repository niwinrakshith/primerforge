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
    r"\b(IS\d{3,5}|ITS\d?)\b",             # insertion sequences, rDNA spacer
    r"\b([A-Za-z][A-Za-z0-9_'-]{0,19})\s+(?:gene|locus)\b",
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

AMR_PREFIX = ("bla", "mcr-", "van", "erm", "tet", "aac(", "aph(", "ant(",
              "sul", "dfr", "qnr", "cfr", "cmy", "fos", "oqx", "mef", "msr")
AMR_BARE = ("ndm", "kpc", "vim", "imp", "oxa", "ctx-m", "ctxm", "shv", "tem",
            "ges", "spm", "gim", "sim", "cmy", "dha", "acc", "fox", "mox",
            "per", "veb", "ampc", "mecа", "meca", "vana", "vanb", "mcr")


def looks_like_amr(token: str) -> bool:
    t = token.lower().replace(" ", "")
    if any(t.startswith(p) for p in AMR_PREFIX):
        return True
    base = re.sub(r"[-_]?(like|family|fam|group|type)$", "", t)
    return any(base.startswith(b) or base == b for b in AMR_BARE)


# A panel header: "Enterobacteriaceae panel - a, b, c"
PANEL_RE = re.compile(
    r"(?:^|[.;,]|\bfor\b|\band\b|\s)\s*([A-Za-z][A-Za-z-]{2,25}"
    r"(?:\s+[A-Za-z-]{2,25})?)\s+panel\s*[-:–]\s*([^.;\n]+)", re.I)

# A binomial: Genus species. Also catches "E. coli" style abbreviations.
BINOMIAL = re.compile(
    r"\b([A-Z][a-z]{2,}|[A-Z]\.)\s+([a-z]{3,})\b(?:\s+(subsp\.|var\.)\s+([a-z]{3,}))?")
GENUS_ONLY = re.compile(r"\b([A-Z][a-z]{4,})\b")
TAXID = re.compile(r"\b(?:taxid|tax id|txid)[:\s]*(\d{2,8})\b", re.I)
COUNT = re.compile(r"\b(\d{1,3})\s*(?:target\s+)?(?:genomes?|assemblies|strains?)\b", re.I)
RELATIVES = re.compile(r"\b(\d{1,2})\s*(?:close\s+)?(?:relatives?|non-?targets?|species)\b", re.I)
AMPLICON = re.compile(r"\b(\d{2,4})\s*(?:to|-|–)\s*(\d{2,4})\s*(?:bp|base)\b", re.I)
EXCLUDE = re.compile(
    r"\b(?:exclude|excluding|not|against|vs\.?|versus|distinguish(?:\s+from)?|"
    r"differentiate\s+from)\s+([A-Z][A-Za-z.\s]{3,60})", re.I)


# A gene described in words: "major capsid protein", "urease subunit beta",
# "18S ribosomal RNA", "shiga toxin". The phrase ends in a head noun.
HEAD_NOUNS = (
    "protein", "subunit", "toxin", "enterotoxin", "cytotoxin", "hemolysin",
    "capsid", "glycoprotein", "nucleoprotein", "polymerase", "transposase",
    "integrase", "terminase", "hemagglutinin", "neuraminidase", "adhesin",
    "invasin", "urease", "synthase", "synthetase", "mutase", "hydrolase",
    "reductase", "oxidase", "kinase", "lyase", "factor", "antigen", "envelope",
    "spike", "porin", "flagellin", "fimbrin", "lipoprotein", "rrna",
    "ribosomal rna", "polyprotein", "lysin", "endolysin", "holin", "tail fiber",
    "portal", "helicase", "primase", "ligase", "protease", "peptidase",
)
_HEAD = "(?:" + "|".join(re.escape(h) for h in
                         sorted(HEAD_NOUNS, key=len, reverse=True)) + ")"
DESC_RE = re.compile(
    r"\b((?:[a-z0-9][a-z0-9'-]*\s+){0,3}" + _HEAD + r"(?:\s+" + _HEAD + r")*"
    r"(?:\s+(?:alpha|beta|gamma|delta|epsilon|\d{1,3}[a-z]?|[a-z]\d{1,3}))?)\b",
    re.I)
ACRONYM = re.compile(r"\b([A-Z]{2,}[A-Za-z]*(?:-[A-Za-z]+)*-\d+[A-Za-z]?)\b")
PHAGE = re.compile(r"\b(?:phage\s+([A-Za-z0-9][A-Za-z0-9-]{0,14})|"
                   r"([A-Za-z0-9][A-Za-z0-9-]{0,14})\s+(?:bacterio)?phage)\b", re.I)


def _description(text: str, organism: str | None) -> str | None:
    """Longest gene description in the text, without filler words."""
    best = None
    org = {w.lower().strip(".") for w in (organism or "").split()}
    for m in DESC_RE.finditer(text):
        words = m.group(1).split()
        while words and (words[0].lower() in STOP or words[0].lower() in org
                         or words[0].lower() in ("of", "in", "from", "on", "virus",
                                                 "phage", "bacteriophage", "a", "b")):
            words.pop(0)
        phrase = " ".join(words)
        if not phrase or phrase.lower() in STOP:
            continue
        if best is None or len(phrase) > len(best):
            best = phrase
    return best


WALK_WORDS = re.compile(
    r"\b(sequenc\w*\s+primers?|primer\s+walk\w*|walk\w*\s+primers?|"
    r"sanger|read\s+through|verify\s+the\s+(?:whole|entire)|"
    r"cover\s+the\s+(?:whole|entire)|sequence\s+(?:the|my)\s+\w+)\b", re.I)
WALK_REGION = re.compile(r"\b(?:over|of|across|covering)\s+(?:the\s+)?"
                         r"(insert|mcs|whole plasmid|entire plasmid|"
                         r"whole sequence|[A-Za-z0-9_.-]{2,20})\b", re.I)
READ_LEN = re.compile(r"(\d{3,4})\s*(?:bp|base|bases)\s*reads?", re.I)

SNP_WORDS = re.compile(
    r"\b(snp|genotyp\w*|allele[- ]specific|arms[- ]pcr|arms\b|tetra[- ]?primer|"
    r"wild[- ]?type\s+(?:vs|versus|and)\s+mutant|point mutation|"
    r"detect\s+the\s+\w*\s*mutation|mutation\s+detection|"
    r"distinguish\s+(?:the\s+)?(?:two\s+)?alleles)\b", re.I)
SNP_FORMAT = (("tetra", r"\btetra[- ]?primer|\bone tube|single tube|four primers\b"),
              ("simple", r"\btwo tubes?|one tube per allele|simple arms\b"),
              ("qpcr", r"\btaqman|probe[- ]based|allele[- ]specific qpcr|"
                       r"two probes|real[- ]time genotyp\w*\b"))
RS_ID = re.compile(r"\brs\d{3,12}\b", re.I)
# a protein change as a standalone token: S450L, E6V. Not H5N1, not T4.
AA_CHANGE = re.compile(
    r"(?<![A-Za-z0-9])([ACDEFGHIKLMNPQRSTVWY])(\d{1,4})"
    r"([ACDEFGHIKLMNPQRSTVWY*])(?![A-Za-z0-9])")
INLINE_VARIANT = re.compile(
    r"([ACGTUNacgtun\s]{20,}\[\s*[ACGTacgt]\s*/\s*[ACGTacgt]\s*\]"
    r"[ACGTUNacgtun\s]{20,})")
NT_CHANGE = re.compile(r"\b(?:c\.|g\.|position\s+|nt\s+)?(\d{1,7})\s*"
                       r"([ACGT])\s*(?:>|->|/)\s*([ACGT])\b", re.I)
BASE_CHANGE = re.compile(r"\b([ACGT])\s*(?:>|->)\s*([ACGT])\b")
RRNA_GENE = re.compile(r"\b(16S|23S|5S|rrl|rrs|rrn[A-H])\b", re.I)

# --- metabarcoding: one pair for a whole group
BARCODE_WORDS = re.compile(
    r"\b(metabarcod\w*|barcod\w*|amplicon sequencing|amplicon survey|"
    r"microbiome|microbiota|community profil\w*|universal primers?|"
    r"edna|environmental dna|16s (?:survey|sequencing|profiling|amplicon)|"
    r"its sequencing|mycobiome)\b", re.I)
MARKER_WORD = (("16S", r"\b16s\b"), ("18S", r"\b18s\b"),
               ("ITS", r"\bits\b|\bits1\b|\bits2\b|mycobiome"),
               ("COI", r"\bco1\b|\bcoi\b|\bcox1\b|folmer|leray"),
               ("rbcL", r"\brbcl\b"), ("matK", r"\bmatk\b"),
               ("trnL", r"\btrnl\b|p6 loop"), ("23S", r"\b23s\b"))
PLATFORM_WORD = (("miseq-2x300", r"2\s*[x×]\s*300|miseq v3"),
                 ("miseq-2x250", r"2\s*[x×]\s*250|miseq v2"),
                 ("nextseq-2x150", r"2\s*[x×]\s*150|nextseq"),
                 ("novaseq-2x250", r"novaseq"),
                 ("iseq-2x150", r"\biseq\b"),
                 ("pacbio", r"pacbio|hifi"),
                 ("nanopore", r"nanopore|minion|oxford"),
                 ("sanger", r"\bsanger\b"))

# --- site-directed mutagenesis
MUT_WORDS = re.compile(
    r"\b(site[- ]directed mutagenesis|mutagenesis|mutagenic|quikchange|"
    r"quick ?change|q5 sdm|introduce (?:a |the )?(?:point )?mutation|"
    r"make (?:a |the )?mutation|mutate|change (?:residue|codon|base)|"
    r"knock in|truncate|alanine scan\w*)\b", re.I)
MUT_EDIT = re.compile(
    r"\b(insert|delete|deletion|remove|truncate|add)\b", re.I)
MUT_METHOD = (("quikchange", r"quik ?change|quick ?change|overlapping"),
              ("q5", r"\bq5\b|back[- ]to[- ]back|non[- ]overlapping|neb"))
HOST_WORD = re.compile(r"\b(e\.? ?coli|human|mammalian|hek|cho|yeast|"
                       r"s\.? cerevisiae|pichia|bl21)\b", re.I)


CLONE_WORDS = re.compile(
    r"\b(clone|cloning|cloned|subclone|sub-clone|express(?:ion)? construct|"
    r"gibson|nebuilder|in-?fusion|golden ?gate|moclo|restriction clon\w*|"
    r"ligat\w+|assembl\w+ into)\b", re.I)
CLONE_INTO = re.compile(r"\b(?:into|in to|in)\s+(?:the\s+)?"
                        r"(p[A-Za-z0-9().+-]{2,}|[A-Za-z0-9().+-]*vector)", re.I)
METHOD_WORDS = (("gibson", r"gibson|nebuilder|in-?fusion|hifi assembl"),
                ("goldengate", r"golden ?gate|moclo|bsai|bsmbi|bbsi|type ?iis"),
                ("restriction", r"restriction|digest|sticky end|ligat"))
# a tag only counts when the request says "tag" or names an end: in
# "clone GFP into pUC19" GFP is the insert, not a tag
TAG_NAME = (r"(his6?|6x ?his|hexahistidine|polyhistidine|gst|mbp|flag|"
            r"strep|myc|sumo|trx|gfp|halo|v5|ha)")
TAG_RE = re.compile(
    r"\b(?:(n|c)[- ]?term(?:inal|inus)?\s+(?:\w+\s+){0,2}?)?" + TAG_NAME +
    r"(?:[- ]?tag)?\b(?:\s*(?:tag\s*)?(?:at|on)\s+the\s+(n|c)[- ]?term\w*)?",
    re.I)
TAG_CONFIRM = re.compile(r"tag|term(?:inal|inus)?|fusion|fuse", re.I)
ENZYME_RE = re.compile(
    r"\b(EcoR[IV]|BamHI|Hind ?III|XhoI|SalI|XbaI|SpeI|NheI|BglII|NcoI|NdeI|"
    r"MluI|AvrII|BspEI|AgeI|BsrGI|ClaI|AflII|EagI|NotI|AscI|PacI|FseI|SbfI|"
    r"PmeI|SwaI|KpnI|SacI|PstI|SphI|ApaI|SmaI|PvuII|StuI|HpaI|DraI|BsaI|"
    r"BsmBI|BbsI|SapI|BspQI|AarI)\b", re.I)

RT_WORDS = re.compile(r"\b(rt-?qpcr|rt-?pcr|reverse transcription|reverse "
                      r"transcriptase|mrna|cdna|transcript|expression|"
                      r"gene expression|transcriptional)\b", re.I)
VARIANT_RE = re.compile(r"\b([NX][MR]_\d+(?:\.\d+)?)\b")
# organisms whose genes are looked up in NCBI Gene by symbol
COMMON_NAME_CANON = {
    "human": "human", "humans": "human", "mouse": "mouse", "mice": "mouse",
    "murine": "mouse", "rat": "rat", "zebrafish": "zebrafish",
    "yeast": "yeast", "drosophila": "Drosophila melanogaster",
    "fruit fly": "Drosophila melanogaster", "worm": "Caenorhabditis elegans",
    "c elegans": "Caenorhabditis elegans", "c. elegans": "Caenorhabditis elegans",
    "chicken": "chicken", "pig": "pig", "porcine": "pig", "cow": "cow",
    "bovine": "cow", "dog": "dog", "canine": "dog", "rhesus": "rhesus",
    "macaque": "macaque", "hamster": "hamster", "cho cell": "hamster",
    "cho cells": "hamster", "arabidopsis": "arabidopsis", "rice": "rice",
    "xenopus": "xenopus", "frog": "frog", "sheep": "sheep", "horse": "horse",
    "rabbit": "rabbit",
}

RT_ORGANISMS = re.compile(
    r"\b(human|humans|mouse|mice|murine|rat|zebrafish|yeast|drosophila|"
    r"fruit fly|c\.? ?elegans|worm|chicken|pig|porcine|cow|bovine|dog|canine|"
    r"rhesus|macaque|hamster|cho cells?|arabidopsis|rice|xenopus|frog|sheep|"
    r"horse|rabbit)\b", re.I)


PLASMID_WORDS = re.compile(
    r"\b(plasmid|vector|colony\s*pcr|insert)\b|\b(p(?:ET|UC|GEX|cDNA|BAD|ACYC|"
    r"BR322|MAL|GEM|Bluescript|LKO|X330|CDH|LVX|ENTR|DONR|DEST|JET)[\w().+-]*)", re.I)
INSERT_LEN = re.compile(r"(\d+(?:\.\d+)?)\s*(kb|bp)\s*(?:long\s*)?insert|"
                        r"insert\s*(?:of|is|size|length)?\s*(?:~|about)?\s*"
                        r"(\d+(?:\.\d+)?)\s*(kb|bp)", re.I)


# a gene symbol as NCBI writes it: GAPDH, ACTB, Il6, Actb, ACT1, Hprt1,
# PF3D7_1246200, CYP3A4. Not an English word, not an assay word.
GENE_SYMBOL = re.compile(
    r"\b([A-Z][A-Z0-9]{1,9}(?:_[A-Z0-9]+)*|[A-Z][a-z]{1,6}\d{1,3}[a-z]?)\b")
MIXED_SYMBOL = re.compile(r"\b([A-Z][a-z]{2,6})\b")
_NOT_SYMBOLS = {"PCR", "RT", "QPCR", "DNA", "RNA", "MRNA", "CDNA", "SYBR",
                "TAQMAN", "NCBI", "FAM", "HEX", "ROX", "BP", "KB", "GC", "TM",
                "AMR", "WGS", "PRIMER", "PROBE", "GENE", "USE", "FOR", "AND",
                "THE", "ALL", "NEW", "ONE", "TWO", "VIC", "CY5", "UTR",
                "ORF", "ATG", "PAM", "PBS", "LOD", "EXPRESSION"}


def _rt_prepass(p: "Parsed", text: str) -> None:
    """Decide early whether this is an mRNA (RT-qPCR) request, and if so
    read the organism and the gene symbol, before the generic heuristics
    mistake the organism's common name for a species."""
    if (p.sequence or p.kind == "amr" or p.clone or p.walk
            or PLASMID_WORDS.search(text)):
        return
    rt_word = RT_WORDS.search(text)
    om = RT_ORGANISMS.search(text)
    organism = None
    if om:
        organism = COMMON_NAME_CANON.get(om.group(0).lower(), om.group(0))
    else:
        bm = BINOMIAL.search(text)
        if bm and bm.group(2) not in STOP:
            organism = _clean_species(f"{bm.group(1)} {bm.group(2)}")
    if not organism:
        return
    org_words = {w.lower() for w in re.split(r"[\s-]+", organism)}

    def ok(g: str) -> bool:
        return not (g.upper() in _NOT_SYMBOLS or g.lower() in STOP
                    or g.lower() in org_words or VARIANT_RE.match(g))

    symbol = next((m.group(1) for m in GENE_SYMBOL.finditer(text)
                   if ok(m.group(1))), None)
    if symbol is None:
        # mouse-style symbols with no digit: Actb, Gapdh, Hprt
        symbol = next((m.group(1) for m in MIXED_SYMBOL.finditer(text)
                       if ok(m.group(1))), None)
    if not (rt_word or (om and symbol)):
        return
    p.rt = True
    p.target = organism
    if symbol:
        p.gene = symbol
        p.genes = [symbol] + [g for g in p.genes if g != symbol]
    vm = VARIANT_RE.search(text)
    if vm:
        p.variant = vm.group(1)


@dataclass
class Parsed:
    target: str | None = None
    gene: str | None = None
    genes: list = field(default_factory=list)      # every gene named
    panels: list = field(default_factory=list)     # [{"name", "genes"}]
    kind: str | None = None                        # species|amr|virus|sequence
    host: str | None = None
    mode: str = "qpcr"
    n_target_genomes: int | None = None
    n_nontarget_species: int | None = None
    amplicon: tuple | None = None
    extra_nontargets: list = field(default_factory=list)
    sequence: str | None = None
    uncertain: list = field(default_factory=list)
    plasmid_job: str | None = None
    insert_len: int | None = None
    clone: bool = False
    walk: bool = False
    walk_region: str | None = None
    walk_strands: str | None = None
    read_len: int | None = None
    clone_method: str | None = None
    vector_name: str | None = None
    tag: str | None = None
    tag_position: str | None = None
    enzymes: list = field(default_factory=list)
    rt: bool = False
    variant: str | None = None
    snp: bool = False
    snp_spec: str | None = None
    snp_format: str | None = None
    barcode: bool = False
    marker: str | None = None
    group: str | None = None
    platform: str | None = None
    barcode_pair: str | None = None
    mutate: bool = False
    mutate_spec: str | None = None
    mutate_method: str | None = None
    host: str | None = None

    def summary(self) -> str:
        bits = []
        if self.kind == "plasmid":
            job = {"insert": "check an insert (colony PCR)",
                   "detect": "detect the plasmid"}.get(self.plasmid_job or "",
                                                       "plasmid primers")
            bits.append(f"plasmid **{self.target}**")
            bits.append(f"**{job}**")
            if self.insert_len:
                bits.append(f"insert **{self.insert_len} bp**")
            bits.append("**qPCR with probe**" if self.mode == "qpcr" else
                        "**qPCR, SYBR Green**" if self.mode == "sybr"
                        else "**conventional PCR**")
            return "; ".join(bits)
        if self.barcode:
            from .barcode import MARKERS
            bits = ["**metabarcoding**"]
            if self.group:
                bits.append(f"across **{self.group}**")
            if self.marker:
                bits.append(f"on **{MARKERS[self.marker]['name']}**")
            if self.barcode_pair:
                bits.append(f"looking at **{self.barcode_pair}**")
            if self.platform:
                from .barcode import PLATFORMS
                bits.append("for **"
                            + PLATFORMS[self.platform]["name"] + "**")
            bits.append("published pairs measured on this group, and a new "
                        "pair designed from it")
            return "; ".join(bits)
        if self.mutate:
            bits = ["**site-directed mutagenesis**"]
            if self.mutate_spec:
                bits.append(f"change **{self.mutate_spec}**")
            bits.append({"q5": "**back-to-back** primers (NEB Q5 style)",
                         "quikchange": "**overlapping** primers "
                                       "(QuikChange style)"}.get(
                             self.mutate_method or "",
                             "**back-to-back** primers, with the "
                             "overlapping layout alongside"))
            if self.host:
                bits.append(f"codons for **{self.host}**")
            return "; ".join(bits)
        if self.snp:
            bits = ["**SNP genotyping**"]
            if self.snp_spec:
                bits.append(f"variant **{self.snp_spec}**")
            if self.gene:
                bits.append(f"gene **{self.gene}**")
            if self.target:
                bits.append(f"in **{self.target}**")
            bits.append({"tetra": "**tetra-primer ARMS** (one tube)",
                         "simple": "**two tubes**, one per allele",
                         "qpcr": "**allele-specific qPCR**"}.get(
                             self.snp_format or "",
                             "**best format for this variant**"))
            return "; ".join(bits)
        if self.walk:
            bits = ["**sequencing primer walk**"]
            bits.append(f"over **{self.walk_region}**" if self.walk_region
                        else "over the **whole sequence**")
            bits.append("**one strand**" if self.walk_strands == "forward"
                        else "**both strands**")
            if self.read_len:
                bits.append(f"**{self.read_len} bp** reads")
            return "; ".join(bits)
        if self.clone:
            bits = [f"clone **{self.gene or 'the pasted fragment'}**"]
            if self.vector_name:
                bits.append(f"into **{self.vector_name}**")
            bits.append({"gibson": "**Gibson assembly**",
                         "goldengate": "**Golden Gate**",
                         "restriction": "**restriction cloning**"}.get(
                             self.clone_method, "best method for the vector"))
            if self.tag:
                bits.append(f"**{(self.tag_position or 'n').upper()}-terminal "
                            f"{self.tag}** fusion")
            if self.enzymes:
                bits.append("with " + ", ".join(self.enzymes))
            return "; ".join(bits)
        if self.rt:
            label = {"qpcr": "RT-qPCR with probe", "sybr": "RT-qPCR, SYBR Green"}.get(
                self.mode, "RT-PCR")
            bits = [f"**{self.gene}** mRNA in **{self.target}**", f"**{label}**"]
            if self.variant:
                bits.append(f"variant **{self.variant}**")
            return "; ".join(bits)
        if self.kind == "amr":
            bits.append("**resistance gene** target")
        elif self.target:
            bits.append(f"organism **{self.target}**")
        else:
            bits.append("organism **?**")
        if self.sequence:
            bits.append(f"a pasted sequence ({len(self.sequence)} bp)")
        elif self.panels:
            for p in self.panels:
                bits.append(f"**{p['name']}**: " + ", ".join(p["genes"]))
        elif len(self.genes) > 1:
            bits.append("genes **" + "**, **".join(self.genes) + "**")
        elif self.gene:
            bits.append(f"gene **{self.gene}**")
        else:
            bits.append("**no gene named** — a specific region will be "
                        "searched for automatically")
        label = {"qpcr": "qPCR with probe", "sybr": "qPCR, SYBR Green"}.get(
            self.mode, "conventional PCR")
        bits.append(f"**{label}**")
        if self.extra_nontargets:
            bits.append("also excluding " + ", ".join(self.extra_nontargets))
        return "; ".join(bits)


def snp_known(text: str) -> str | None:
    from .snp import known_rsid
    return known_rsid(text)


def _words(name: str) -> set:
    return {w.lower().strip(".") for w in re.split(r"[\s-]+", name or "") if w}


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
    if any(w in low for w in ("sybr", "evagreen", "eva green", "no probe",
                              "without probe", "intercalating")):
        p.mode = "sybr"
    elif any(w in low for w in CONV_WORDS) and not any(w in low for w in QPCR_WORDS):
        p.mode = "conventional"
    elif any(w in low for w in QPCR_WORDS):
        p.mode = "qpcr"
    else:
        p.uncertain.append("assay type not stated — assuming qPCR with probe")

    # ---- metabarcoding: one pair for a whole group
    known_pair = _barcode_pair_name(t)
    if BARCODE_WORDS.search(t) or known_pair:
        p.barcode = True
        p.barcode_pair = known_pair
        for name, pat in MARKER_WORD:
            if re.search(pat, t, re.I):
                p.marker = name
                break
        for name, pat in PLATFORM_WORD:
            if re.search(pat, t, re.I):
                p.platform = name
                break
        if known_pair and not p.marker:
            from .barcode import find_pair
            got = find_pair(known_pair)
            if got:
                p.marker = got.marker
        # whatever named the method, the marker, the pair or the machine
        # is not the group, so take those words out before the organism is
        # read off the sentence
        t = _strip_barcode_words(t, known_pair)
        low = t.lower()

    # ---- site-directed mutagenesis: making a change, not detecting one.
    # An edit written out in full ("insert FLAG after residue 5") says so
    # by itself; a bare change ("S450L") could as easily be a variant to
    # detect, so that one needs a mutagenesis word beside it.
    spec, explicit = _mut_spec(t)
    if (explicit or MUT_WORDS.search(t)) and not p.barcode:
        p.mutate = True
        p.mutate_spec = spec
        for name, pat in MUT_METHOD:
            if re.search(pat, t, re.I):
                p.mutate_method = name
                break
        hm = HOST_WORD.search(t)
        if hm:
            p.host = hm.group(1)

    # ---- SNP genotyping: an rs number, a named variant, or a sequence
    # with the variant written in. A coding change (S450L) needs the gene
    # and organism, so it is picked up at the end, once those are known.
    rs = RS_ID.search(t)
    known = snp_known(t)
    inline = INLINE_VARIANT.search(text or "")
    if (rs or known or inline) and not p.mutate and not p.barcode:
        p.snp = True
        if inline:
            p.sequence = re.sub(r"\s+", "", inline.group(1))
        if rs:
            p.snp_spec = rs.group(0).lower()
            bm = BASE_CHANGE.search(t)
            if bm:
                p.snp_spec += " " + bm.group(0)
        elif known:
            p.snp_spec = known
        else:
            nt = NT_CHANGE.search(t)
            p.snp_spec = nt.group(0) if nt else ""
        _snp_format(p, t, low)

    # ---- sequencing walk
    if WALK_WORDS.search(t) and not p.snp and not p.mutate \
            and not re.search(r"\bqpcr|probe\b", low):
        p.walk = True
        rm = WALK_REGION.search(t)
        if rm:
            w = rm.group(1).lower()
            p.walk_region = ("" if w.startswith(("whole", "entire"))
                             else rm.group(1))
        if re.search(r"\bone strand|forward only|single strand", low):
            p.walk_strands = "forward"
        lm = READ_LEN.search(t)
        if lm:
            p.read_len = max(200, min(900, int(lm.group(1))))

    # ---- cloning: the destination vector, the method, the tag
    if CLONE_WORDS.search(t) and not p.walk and not p.snp and not p.mutate:
        p.clone = True
        for name, pat in METHOD_WORDS:
            if re.search(pat, t, re.I):
                p.clone_method = name
                break
        vm = CLONE_INTO.search(t)
        if vm:
            p.vector_name = vm.group(1)
        for tm_ in TAG_RE.finditer(t):
            near = t[max(0, tm_.start() - 24):tm_.end() + 24]
            if not TAG_CONFIRM.search(near):
                continue
            p.tag = tm_.group(2)
            pos = tm_.group(1) or tm_.group(3)
            if not pos:
                tail = t[tm_.end():tm_.end() + 30].lower()
                head = t[max(0, tm_.start() - 24):tm_.start()].lower()
                pos = ("c" if re.search(r"\bc[- ]?term", head + " " + tail)
                       else "n" if re.search(r"\bn[- ]?term", head + " " + tail)
                       else None)
            p.tag_position = (pos or "n").lower()
            break
        p.enzymes = []
        for em in ENZYME_RE.finditer(t):
            name = em.group(1)
            if name.lower() not in [x.lower() for x in p.enzymes]:
                p.enzymes.append(name)
        if p.enzymes and not p.clone_method:
            from . import enzymes as _ez
            e0 = _ez.get(p.enzymes[0])
            p.clone_method = "goldengate" if (e0 and e0.type_iis) else "restriction"

    # ---- RT-qPCR: an organism's gene, designed on its mRNA
    _rt_prepass(p, t)
    if p.rt:
        # keep the organism word out of the gene heuristics below
        t = RT_ORGANISMS.sub(" ", t)
        low = t.lower()

    # ---- organism
    m = TAXID.search(t)
    if m:
        p.target = m.group(1)
        # remove the phrase so "taxid" is not then read as a gene name
        t = TAXID.sub(" ", t)
        low = t.lower()
    elif not p.target:
        for mm in BINOMIAL.finditer(t):
            cand = _clean_species(f"{mm.group(1)} {mm.group(2)}")
            if mm.group(2) in STOP:
                continue
            p.target = cand
            break
        if not p.target:
            pm = PHAGE.search(t)
            if pm:
                core = pm.group(1) or pm.group(2)
                if core.lower() not in STOP:
                    p.target = f"{core} phage"
                    p.kind = "virus"
        if not p.target:
            am = ACRONYM.search(t)
            if am:
                p.target = am.group(1)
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

    if p.target and looks_like_amr(p.target):
        # "qPCR for blaNDM" names a gene, not an organism
        if p.target not in p.genes:
            p.genes.insert(0, p.target)
        p.target = None
        p.kind = "amr"
    if p.target and p.target.islower() and not p.target.isdigit():
        # NCBI is case-insensitive; the report just reads better capitalised
        p.target = p.target[:1].upper() + p.target[1:]

    # ---- panels: "<name> panel - g1, g2, g3"
    if not p.sequence:
        for m in PANEL_RE.finditer(t):
            label = _clean_species(m.group(1))
            words = [w for w in label.split() if w.lower() not in STOP]
            label = " ".join(words) or label
            items = [x.strip(" .") for x in re.split(r"[,/]| and ", m.group(2))
                     if x.strip(" .")]
            items = [x for x in items if x.lower() not in STOP and len(x) > 1]
            if items:
                p.panels.append({"name": label, "genes": items})
                for g in items:
                    if g not in p.genes:
                        p.genes.append(g)

    # ---- every gene-like token, not just the first
    if not p.sequence:
        seen = list(p.genes)
        for pat in GENE_HINTS:
            for mm in re.finditer(pat, t):
                g = mm.group(1).strip()
                if g.lower() in STOP or (len(g) < 2 and not g.isupper()):
                    continue
                if p.target and g.lower() in _words(p.target):
                    continue
                if g not in seen:
                    seen.append(g)
        # any resistance-gene token anywhere, in a list or not
        for tok in re.split(r"[,;/]|\band\b|\s", t):
            tok = tok.strip(" .,")
            if tok and looks_like_amr(tok) and tok not in seen:
                seen.append(tok)
        p.genes = seen

    if p.genes and any(looks_like_amr(g) for g in p.genes):
        p.kind = "amr"
        p.genes = [g for g in p.genes if looks_like_amr(g)] or p.genes
        if p.panels:
            for pl in p.panels:
                pl["genes"] = [g for g in pl["genes"] if looks_like_amr(g)]
            p.panels = [pl for pl in p.panels if pl["genes"]]

    if not p.sequence and p.kind != "amr":
        desc = _description(t, p.target)
        if desc and (not p.genes or all(g.lower() in desc.lower()
                                        or desc.lower().startswith(g.lower())
                                        for g in p.genes)):
            # "urease subunit beta" beats the single word "urease"
            p.genes = [desc]
            p.gene = desc

    if not p.sequence and not p.genes:
        for pat in GENE_HINTS:
            for mm in re.finditer(pat, t):
                g = mm.group(1).strip()
                if g.lower() in STOP:
                    continue
                if p.target and g.lower() in _words(p.target):
                    continue
                if len(g) < 2 and not g.isupper():
                    continue
                p.gene = g
                break
            if p.gene:
                break
    if p.genes and not p.gene:
        p.gene = p.genes[0]

    # ---- numbers
    m = COUNT.search(t)
    if m:
        p.n_target_genomes = max(1, min(50, int(m.group(1))))
    m = RELATIVES.search(t)
    if m:
        p.n_nontarget_species = max(0, min(20, int(m.group(1))))
    m = AMPLICON.search(t)
    if m:
        lo, hi = int(m.group(1)), int(m.group(2))
        if lo < hi:
            p.amplicon = (lo, hi)

    # ---- viruses and phages
    # the optional token after "virus" must look like a type or strain
    # ("virus 1", "virus H1N1", "phage T4"), not the next word of the request
    vm = re.search(
        r"\b([A-Z][A-Za-z]*(?:\s+[A-Za-z]+)*?\s+(?:phage|virus)"
        r"(?:\s+(?=[A-Za-z0-9-]*[0-9A-Z])[A-Za-z0-9-]{1,12})?)", t)
    if vm and not p.kind and not ACRONYM.search(t):
        name = _clean_species(vm.group(1))
        # drop a trailing stop word picked up after the phage name
        parts = name.split()
        while parts and parts[-1].lower() in STOP:
            parts.pop()
        p.target = " ".join(parts)
        p.kind = "virus"
    elif re.search(r"\b(phage|virus|viridae|virales)\b", low) and not p.kind:
        p.kind = "virus"

    # a description may have picked up the tail of the organism name
    # ("Dengue virus 2 envelope protein" -> "envelope protein")
    if p.target and p.gene and " " in p.gene:
        tw = _words(p.target)
        ws = p.gene.split()
        while len(ws) > 1 and ws[0].lower().strip(".") in tw:
            ws.pop(0)
        new_gene = " ".join(ws)
        p.genes = [new_gene if g == p.gene else g for g in p.genes]
        p.gene = new_gene

    # ---- host, for phage and virus assays
    hm = re.search(r"\bhost\s+(?:is\s+|of\s+)?([A-Z][a-z]+\s+[a-z]{3,})", t)
    if hm:
        p.host = _clean_species(hm.group(1))

    # ---- explicit exclusions
    for mm in EXCLUDE.finditer(t):
        chunk = mm.group(1)
        for sp in BINOMIAL.finditer(chunk):
            name = _clean_species(f"{sp.group(1)} {sp.group(2)}")
            if p.target and name.lower() == p.target.lower():
                continue
            if name not in p.extra_nontargets:
                p.extra_nontargets.append(name)

    if p.clone:
        # "clone my gene into pET-28a": those are not gene names
        junk = ("into", "my", "the", "vector", "insert", "gene", "fragment",
                "it", "this", "that", "construct", "plasmid")
        p.genes = [g for g in p.genes if g.lower() not in junk
                   and (not p.vector_name or g.lower() != p.vector_name.lower())]
        p.gene = p.genes[0] if p.genes else None

    if p.rt and not p.gene:
        p.rt = False
        p.uncertain.append("name the gene for an RT-qPCR assay "
                           "(for example: RT-qPCR for human GAPDH)")

    # ---- plasmids: the sequence comes from a file; read the job here
    pm = PLASMID_WORDS.search(t)
    if pm and not p.panels and p.kind != "amr" and not p.clone \
            and not p.walk and not p.snp and not p.mutate:
        p.kind = "plasmid"
        named = PLASMID_WORDS.search(t)
        vec = next((m.group(2) for m in PLASMID_WORDS.finditer(t) if m.group(2)), None)
        p.target = vec or "plasmid"
        low = t.lower()
        if re.search(r"insert|colony|verify|confirm|screen|orientation", low):
            p.plasmid_job = "insert"
        elif re.search(r"\bdetect|presence|quantif|copy number", low):
            p.plasmid_job = "detect"
        m2 = INSERT_LEN.search(t)
        if m2:
            num = float(m2.group(1) or m2.group(3))
            unit = (m2.group(2) or m2.group(4)).lower()
            p.insert_len = int(num * 1000) if unit == "kb" else int(num)
        # a gene named for a plasmid is a feature of it, not an organism gene
        p.uncertain = [u for u in p.uncertain if "organism" not in u.lower()]
        if p.gene and p.gene.lower() in ("insert", "plasmid", "vector"):
            p.gene, p.genes = None, []
        if p.plasmid_job == "insert" and any("assay type not stated" in u for u in p.uncertain):
            p.mode = "conventional"
            p.uncertain = [u for u in p.uncertain if "assay type" not in u]
    _snp_finish(p, t, low)
    if p.barcode:
        p.kind = None
        p.panels = []
        _barcode_group(p, t)
        p.target = p.group
        p.uncertain = [u for u in p.uncertain if "assay type" not in u]
    if p.mutate:
        p.kind = None
        p.panels = []
        p.uncertain = [u for u in p.uncertain if "assay type" not in u]
    return p


GROUP_WORDS = re.compile(
    r"\b(bacteria|archaea|prokaryotes?|fungi|fungal|yeasts?|animals?|"
    r"insects?|arthropods?|fish|invertebrates?|vertebrates?|eukaryotes?|"
    r"protists?|plankton|plants?|algae|microbiome|microbiota|soil|gut|"
    r"water|sediment|diet)\b", re.I)
GROUP_CANON = {"fungal": "fungi", "prokaryote": "bacteria",
               "prokaryotes": "bacteria", "yeasts": "yeast",
               "animals": "animals", "insects": "insects",
               "plants": "plants", "eukaryotes": "eukaryotes",
               "protists": "protists", "microbiota": "bacteria",
               "microbiome": "bacteria", "soil": "bacteria",
               "gut": "bacteria", "water": "bacteria",
               "sediment": "bacteria", "arthropods": "arthropods"}


def _strip_barcode_words(t: str, pair: str | None) -> str:
    """Whatever named the method, the marker, the pair or the machine is
    not the group being surveyed."""
    out = BARCODE_WORDS.sub(" ", t)
    for _, pat in MARKER_WORD:
        out = re.sub(pat, " ", out, flags=re.I)
    for _, pat in PLATFORM_WORD:
        out = re.sub(pat, " ", out, flags=re.I)
    if pair:
        from .barcode import find_pair
        got = find_pair(pair)
        for word in ([got.name, got.fname, got.rname] if got else []):
            out = out.replace(word, " ")
    out = re.sub(r"\b(miseq|novaseq|nextseq|iseq|illumina|pacbio|hifi|"
                 r"nanopore|minion|oxford|sanger|v2|v3)\b", " ", out,
                 flags=re.I)
    out = re.sub(r"\b(primers?|pairs?|coverage|cover|covers|survey|"
                 r"sequencing|run|runs|how well|does|design|designed|"
                 r"across|profiling|amplicon|reads?)\b", " ", out,
                 flags=re.I)
    return re.sub(r"\s{2,}", " ", out).strip()


def _barcode_group(p: "Parsed", t: str) -> None:
    """The group to cover: a named taxon if there is one, else the plain
    word for it (bacteria, fungi, insects)."""
    if p.group:
        return
    gm = GROUP_WORDS.search(t)
    plain = None
    if gm:
        word = gm.group(1).lower()
        plain = GROUP_CANON.get(word, word)
    # a real taxon name beats the plain word: "fungi in soil" is fungi,
    # but "Bifidobacterium" is Bifidobacterium
    taxon = p.target
    if taxon and GROUP_WORDS.fullmatch(taxon or ""):
        taxon = None
    p.group = taxon or plain
    if p.group is None:
        p.uncertain.append("no group named, so bacteria were assumed")
        p.group = "bacteria"


def _barcode_pair_name(t: str) -> str | None:
    """A published pair named outright: 515F/806R, ITS1F, Folmer ..."""
    from .barcode import PAIRS
    low = t.lower()
    for p in PAIRS:
        for name in (p.name, p.fname + "/" + p.rname):
            if name.lower() in low:
                return p.name
    for p in PAIRS:
        for one in (p.fname, p.rname):
            if len(one) >= 4 and re.search(
                    r"(?<![A-Za-z0-9])" + re.escape(one.lower())
                    + r"(?![A-Za-z0-9])", low):
                return p.name
    if re.search(r"\bfolmer\b", low):
        return "LCO1490/HCO2198"
    if re.search(r"\bleray\b", low):
        return "mlCOIintF/jgHCO2198"
    if re.search(r"\bearth microbiome\b|\bemp\b", low):
        return "515F/806R"
    return None


def _mut_spec(t: str) -> tuple:
    """(the change, whether it is an edit that speaks for itself)."""
    from .mutate import (DELETION, DELETION_ONE, INSERTION, NT_CHANGE,
                         PROTEIN_CHANGE, SCAN, STOP_AT, _three_to_one)
    for rx in (SCAN, STOP_AT, INSERTION, DELETION, DELETION_ONE):
        m = rx.search(t)
        if m:
            return m.group(0), True
    m = NT_CHANGE.search(t)
    if m:
        return m.group(0), False
    long_form = _three_to_one(t)
    if long_form:
        return long_form, False
    m = PROTEIN_CHANGE.search(t)
    if m:
        return m.group(0), False
    return None, False


def _snp_format(p: "Parsed", t: str, low: str) -> None:
    for name, pat in SNP_FORMAT:
        if re.search(pat, t, re.I):
            p.snp_format = name
            return
    if re.search(r"\bqpcr|taqman|probe\b", low):
        p.snp_format = "qpcr"


def _snp_finish(p: "Parsed", t: str, low: str) -> None:
    """A coding change such as rpoB S450L, and tidying up after either
    route: for an rs number the gene and organism come from dbSNP, so
    whatever the sentence looked like is dropped."""
    if not p.snp and not p.clone and not p.walk and p.kind != "plasmid":
        aa = AA_CHANGE.search(t)
        rr = RRNA_GENE.search(t)
        if aa and rr and p.target and not p.gene:
            p.gene = rr.group(1)          # 23S A2143G and the like
        # a token like S450L alongside a gene and an organism is a mutation
        # name; nothing else in a primer request looks like that
        if aa and p.gene and p.target and aa.group(0).lower() not in (
                (p.gene or "").lower(), (p.target or "").lower()):
            p.snp = True
            p.snp_spec = aa.group(0)
            _snp_format(p, t, low)
    if not p.snp:
        return
    p.kind = None
    p.panels = []
    if not AA_CHANGE.fullmatch(p.snp_spec or ""):
        p.target = None
        p.gene = None
        p.genes = []
    p.uncertain = [u for u in p.uncertain
                   if "assay type" not in u and "organism" not in u.lower()]


def to_request(p: Parsed, **overrides):
    """Build a pipeline Request from a Parsed, with UI overrides applied."""
    from .pipeline import Request

    kw = dict(
        target=p.target or "",
        gene=p.sequence or p.gene,
        mode=p.mode,
        extra_nontargets=list(p.extra_nontargets),
    )
    if p.kind:
        kw["kind"] = p.kind
    if p.host:
        kw["host"] = p.host
    if p.n_target_genomes:
        kw["n_target_genomes"] = p.n_target_genomes
        kw["n_genomes"] = max(3, min(50, p.n_target_genomes))
    if p.n_nontarget_species is not None:
        kw["n_nontarget_species"] = p.n_nontarget_species
    if p.barcode:
        kw["barcode"] = True
        kw["marker"] = p.marker
        kw["group"] = p.group or p.target
        kw["barcode_pair"] = p.barcode_pair
        kw["rt"] = False
        kw["snp"] = False
        if p.platform:
            kw["platform"] = p.platform
        if p.sequence:
            kw["barcode_fasta"] = p.sequence
    if p.mutate:
        kw["mutate"] = True
        kw["mutate_spec"] = p.mutate_spec
        kw["mutate_method"] = p.mutate_method or "auto"
        kw["host"] = p.host
        kw["rt"] = False
        kw["snp"] = False
        if p.sequence:
            kw["plasmid_text"] = p.sequence
    if p.snp and not p.mutate:
        kw["snp"] = True
        kw["snp_spec"] = p.snp_spec
        kw["snp_format"] = p.snp_format or "auto"
        kw["rt"] = False
        if p.sequence:
            kw["snp_sequence"] = p.sequence
            kw["gene"] = None
    if p.walk:
        kw["walk"] = True
        kw["walk_region"] = p.walk_region
        kw["walk_strands"] = p.walk_strands or "both"
        if p.read_len:
            kw["read_len"] = p.read_len
        kw["rt"] = False
    if p.clone:
        kw["clone"] = True
        kw["clone_method"] = p.clone_method or "auto"
        kw["tag"] = p.tag
        kw["tag_position"] = p.tag_position or ("n" if p.tag else "none")
        kw["enzymes"] = list(p.enzymes)
        kw["rt"] = False
    if p.rt and not p.clone:
        kw["rt"] = True
        kw["variant"] = p.variant
    if p.kind == "plasmid":
        kw["plasmid_job"] = p.plasmid_job or "auto"
        kw["insert_len"] = p.insert_len
        kw["plasmid_feature"] = p.gene
        if any("assay type not stated" in u for u in p.uncertain) and p.plasmid_job == "insert":
            kw["mode"] = "conventional"      # colony PCR is read on a gel
    kw.update({k: v for k, v in overrides.items() if v is not None})
    return Request(**kw)
