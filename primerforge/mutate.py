"""Site-directed mutagenesis: primers that make a change, not find one.

The whole plasmid is amplified with primers that carry the change, the
template is destroyed, and the product is circularised again. Two primer
layouts are in use and both are built here:

  * back-to-back (NEB Q5): the primers do not overlap, their 5' ends meet,
    and amplification is exponential. The change sits in one primer -- in
    the middle for a small substitution, at the 5' end for a long one or
    an insertion. NEB asks for at least 10 bases of template-matching
    sequence at each 3' end, splits an insertion over both 5' ends once it
    passes 6 bases, and makes a deletion with two ordinary primers that
    flank what is being removed. Annealing runs at Tm + 3.

  * overlapping (Agilent QuikChange): both primers carry the change and
    anneal to the same stretch on opposite strands. 25-45 bases, the
    change in the middle with 10-15 correct bases either side, and
    Tm >= 78 C by Agilent's own formula
    Tm = 81.5 + 0.41(%GC) - 675/N - %mismatch, with the mismatch term
    dropped and N excluding the inserted or deleted bases for an indel.

What is designed is then carried out in silico: the product is amplified
from the real template, circularised, and compared base for base with the
sequence that was asked for. If the edit lands in a coding sequence the
protein is translated before and after, so a frame shift or a stop cannot
pass unnoticed.

Positions in this module are 0-based indices into the template unless a
name says otherwise. Edits are described in the user's numbering
(1-based) and converted on the way in.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from . import enzymes as ez
from .cloning import CODONS, gc, hairpin_dg, rc, self_dimer_dg, tm, translate

# ---- back-to-back (Q5) --------------------------------------------------
ANNEAL_MIN = 10               # NEB: at least 10 matching bases at each 3' end
ANNEAL_IDEAL = 22
ANNEAL_MAX = 32
Q5_TM = (60.0, 72.0)
Q5_TM_IDEAL = 66.0
INSERT_SPLIT = 6              # above this, an insertion is split over both
INSERT_MAX = 100              # 50 bases of new sequence per primer

# ---- overlapping (QuikChange) ------------------------------------------
QC_LEN = (25, 45)
QC_LEN_MAX = 60               # Agilent allows longer to reach the Tm
QC_TM_MIN = 78.0
QC_FLANK_MIN = 10             # correct bases either side of the change
QC_FLANK_IDEAL = 13
QC_GC_MIN = 40.0

MAX_HOMOPOLYMER = 4
STOPS = ("TAA", "TGA", "TAG")

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
       "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
       "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
       "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
       "TER": "*", "STOP": "*"}

# Codon usage, as the fraction of that amino acid's codons. Only the hosts
# a lab actually expresses in; everything else falls back to E. coli.
# Kazusa, from the GenBank coding sequences of each organism.
USAGE = {
    "e_coli": {
        "A": {"GCG": .36, "GCC": .27, "GCA": .21, "GCT": .16},
        "R": {"CGT": .38, "CGC": .40, "CGG": .10, "CGA": .06, "AGA": .04,
              "AGG": .02},
        "N": {"AAC": .55, "AAT": .45},
        "D": {"GAT": .63, "GAC": .37},
        "C": {"TGC": .55, "TGT": .45},
        "Q": {"CAG": .65, "CAA": .35},
        "E": {"GAA": .69, "GAG": .31},
        "G": {"GGC": .40, "GGT": .34, "GGG": .15, "GGA": .11},
        "H": {"CAT": .57, "CAC": .43},
        "I": {"ATT": .51, "ATC": .42, "ATA": .07},
        "L": {"CTG": .50, "TTA": .13, "TTG": .13, "CTT": .10, "CTC": .10,
              "CTA": .04},
        "K": {"AAA": .76, "AAG": .24},
        "M": {"ATG": 1.0},
        "F": {"TTT": .57, "TTC": .43},
        "P": {"CCG": .52, "CCA": .19, "CCT": .16, "CCC": .12},
        "S": {"AGC": .28, "TCT": .15, "TCC": .15, "AGT": .15, "TCG": .15,
              "TCA": .12},
        "T": {"ACC": .44, "ACG": .27, "ACT": .17, "ACA": .13},
        "W": {"TGG": 1.0},
        "Y": {"TAT": .57, "TAC": .43},
        "V": {"GTG": .37, "GTT": .26, "GTC": .22, "GTA": .15},
        "*": {"TAA": .64, "TGA": .29, "TAG": .07},
    },
    "human": {
        "A": {"GCC": .40, "GCT": .26, "GCA": .23, "GCG": .11},
        "R": {"AGA": .21, "AGG": .20, "CGG": .21, "CGC": .19, "CGA": .11,
              "CGT": .08},
        "N": {"AAC": .54, "AAT": .46},
        "D": {"GAC": .54, "GAT": .46},
        "C": {"TGC": .55, "TGT": .45},
        "Q": {"CAG": .75, "CAA": .25},
        "E": {"GAG": .58, "GAA": .42},
        "G": {"GGC": .34, "GGA": .25, "GGG": .25, "GGT": .16},
        "H": {"CAC": .59, "CAT": .41},
        "I": {"ATC": .48, "ATT": .36, "ATA": .16},
        "L": {"CTG": .41, "CTC": .20, "TTG": .13, "CTT": .13, "TTA": .07,
              "CTA": .07},
        "K": {"AAG": .58, "AAA": .42},
        "M": {"ATG": 1.0},
        "F": {"TTC": .55, "TTT": .45},
        "P": {"CCC": .33, "CCT": .28, "CCA": .27, "CCG": .11},
        "S": {"AGC": .24, "TCC": .22, "TCT": .19, "AGT": .15, "TCA": .15,
              "TCG": .06},
        "T": {"ACC": .36, "ACA": .28, "ACT": .24, "ACG": .12},
        "W": {"TGG": 1.0},
        "Y": {"TAC": .57, "TAT": .43},
        "V": {"GTG": .47, "GTC": .24, "GTT": .18, "GTA": .11},
        "*": {"TGA": .52, "TAA": .28, "TAG": .20},
    },
    "yeast": {
        "A": {"GCT": .38, "GCC": .22, "GCA": .29, "GCG": .11},
        "R": {"AGA": .48, "AGG": .21, "CGT": .14, "CGA": .07, "CGC": .06,
              "CGG": .04},
        "N": {"AAT": .59, "AAC": .41},
        "D": {"GAT": .65, "GAC": .35},
        "C": {"TGT": .63, "TGC": .37},
        "Q": {"CAA": .69, "CAG": .31},
        "E": {"GAA": .70, "GAG": .30},
        "G": {"GGT": .47, "GGA": .22, "GGC": .19, "GGG": .12},
        "H": {"CAT": .64, "CAC": .36},
        "I": {"ATT": .46, "ATC": .26, "ATA": .27},
        "L": {"TTG": .29, "TTA": .28, "CTA": .14, "CTT": .13, "CTG": .11,
              "CTC": .06},
        "K": {"AAA": .58, "AAG": .42},
        "M": {"ATG": 1.0},
        "F": {"TTT": .59, "TTC": .41},
        "P": {"CCA": .42, "CCT": .31, "CCC": .15, "CCG": .12},
        "S": {"TCT": .26, "TCC": .16, "TCA": .21, "AGT": .16, "TCG": .10,
              "AGC": .11},
        "T": {"ACT": .35, "ACC": .22, "ACA": .30, "ACG": .13},
        "W": {"TGG": 1.0},
        "Y": {"TAT": .56, "TAC": .44},
        "V": {"GTT": .39, "GTC": .21, "GTA": .21, "GTG": .19},
        "*": {"TAA": .47, "TGA": .30, "TAG": .23},
    },
}
HOST_NAMES = {"e. coli": "e_coli", "escherichia coli": "e_coli",
              "coli": "e_coli", "bl21": "e_coli", "dh5a": "e_coli",
              "bacteria": "e_coli", "human": "human", "mammalian": "human",
              "hek": "human", "cho": "human", "homo sapiens": "human",
              "yeast": "yeast", "saccharomyces cerevisiae": "yeast",
              "pichia": "yeast", "s. cerevisiae": "yeast"}

TAGS = {
    "flag": "DYKDDDDK", "3xflag": "DYKDHDGDYKDHDIDYKDDDDK",
    "ha": "YPYDVPDYA", "myc": "EQKLISEEDL", "his": "HHHHHH",
    "6xhis": "HHHHHH", "8xhis": "HHHHHHHH", "his6": "HHHHHH",
    "strep": "WSHPQFEK", "strepii": "WSHPQFEK", "v5": "GKPIPNPLLGLDST",
    "avi": "GLNDIFEAQKIEWHE", "tev": "ENLYFQG", "sortase": "LPETG",
    "gs linker": "GGGGS", "linker": "GGGGS", "ggs linker": "GGSGGS",
}


class EditError(RuntimeError):
    """The change asked for could not be placed on the sequence."""


# ==========================================================================
# What is being changed
# ==========================================================================
@dataclass
class Edit:
    kind: str                  # substitution | insertion | deletion
    start: int                 # 0-based, first base replaced or insertion point
    end: int                   # exclusive; equals start for an insertion
    new: str                   # what goes in (empty for a deletion)
    old: str = ""              # what comes out (empty for an insertion)
    label: str = ""            # S450L, insert FLAG, delete 120-140
    protein: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)

    @property
    def size(self) -> int:
        return len(self.new) - len(self.old)

    def apply(self, seq: str) -> str:
        return seq[:self.start] + self.new + seq[self.end:]

    def as_dict(self) -> dict:
        return {"kind": self.kind, "start": self.start, "end": self.end,
                "new": self.new, "old": self.old, "label": self.label,
                "size": self.size, "protein": dict(self.protein),
                "notes": list(self.notes),
                "position_1based": self.start + 1}


def _clean(seq: str) -> str:
    return re.sub(r"[^ACGTN]", "", (seq or "").upper())


def host_key(name: str | None) -> str:
    low = (name or "").lower().strip()
    for k, v in HOST_NAMES.items():
        if k in low:
            return v
    return "e_coli"


def best_codon(aa: str, host: str = "e_coli", avoid: tuple = ()) -> str:
    """The codon a given host uses most for this residue."""
    table = USAGE.get(host, USAGE["e_coli"]).get(aa.upper())
    if not table:
        raise EditError(f"{aa!r} is not an amino acid this can code for")
    for codon, _ in sorted(table.items(), key=lambda kv: -kv[1]):
        if codon not in avoid:
            return codon
    return max(table, key=table.get)


def codon_for(aa: str, host: str, old_codon: str = "",
              fewest_changes: bool = True) -> str:
    """The codon to put in. Fewest base changes from what is there, and
    the host's commonest among equals: a one-base change is kinder to the
    primer and easier to see on a sequencing trace."""
    table = USAGE.get(host, USAGE["e_coli"]).get(aa.upper())
    if not table:
        raise EditError(f"{aa!r} is not an amino acid")
    if not (fewest_changes and len(old_codon) == 3):
        return best_codon(aa, host)
    def key(c):
        d = sum(1 for a, b in zip(old_codon, c) if a != b)
        return (d, -table[c], c)        # alphabetical breaks a dead heat
    return min(table, key=key)


def synonyms(codon: str) -> list[str]:
    aa = CODONS.get(codon.upper())
    if not aa:
        return []
    return [c for c, a in CODONS.items() if a == aa and c != codon.upper()]


# ---- reading the request -----------------------------------------------
PROTEIN_CHANGE = re.compile(
    r"(?<![A-Za-z0-9])([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})"
    r"([ACDEFGHIKLMNPQRSTVWY*])(?![A-Za-z0-9])")
PROTEIN_LONG = re.compile(
    r"\b(" + "|".join(AA3) + r")\s*(\d{1,5})\s*(" + "|".join(AA3) + r")\b",
    re.I)
NT_CHANGE = re.compile(r"\b(?:c\.|g\.|n\.)?(\d{1,7})\s*([ACGT])\s*"
                       r"(?:>|->|/|to)\s*([ACGT])\b", re.I)
DELETION = re.compile(
    r"\b(?:delete|deletion of|remove|drop)\s+"
    r"(?:residues?|aa|amino acids?|codons?|bases?|bp|nt)?\s*"
    r"(\d{1,6})\s*(?:-|to|\.\.|through|and)\s*(\d{1,6})\b", re.I)
DELETION_ONE = re.compile(
    r"\b(?:delete|deletion of|remove)\s+(?:the\s+)?(\d{1,5})\s*"
    r"(bp|bases?|nt|nucleotides?|residues?|codons?|aa|amino acids?)\s+"
    r"(?:at|from|starting at)\s+(\d{1,6})\b", re.I)
DEL_SYMBOL = re.compile(r"\b(?:delta|\u0394|d)\s*([A-Z]?)(\d{1,5})"
                        r"(?:\s*-\s*(\d{1,5}))?\b")
INSERTION = re.compile(
    r"\b(?:insert|add|append|introduce)\s+(?:an?\s+|the\s+)?"
    r"([A-Za-z0-9]+(?:\s+(?:tag|linker|site))?)\s+"
    r"(?:after|at|before|following)\s+"
    r"(?:residue|codon|position|base|nt)?\s*(\d{1,6})\b", re.I)
STOP_AT = re.compile(r"\b(?:truncate|stop|terminate)\s+(?:at|after)\s+"
                     r"(?:residue|codon|position)?\s*(\d{1,5})\b", re.I)
SCAN = re.compile(r"\b(alanine|ala)\s*scan\w*\s+(?:of\s+)?"
                  r"(?:residues?\s+)?(\d{1,5})\s*(?:-|to|\.\.)\s*(\d{1,5})\b",
                  re.I)


def _three_to_one(text: str) -> str | None:
    m = PROTEIN_LONG.search(text)
    if not m:
        return None
    a, n, b = m.group(1).upper(), m.group(2), m.group(3).upper()
    if a not in AA3 or b not in AA3:
        return None
    return f"{AA3[a]}{n}{AA3[b]}"


# ==========================================================================
# Where it lands on the sequence
# ==========================================================================
@dataclass
class Target:
    """The sequence being edited, and the coding region if there is one."""
    seq: str
    circular: bool = True
    name: str = "template"
    cds_start: int = -1        # 0-based, inclusive
    cds_end: int = -1          # 0-based, exclusive
    cds_strand: str = "+"
    cds_label: str = ""
    features: list = field(default_factory=list)

    @property
    def has_cds(self) -> bool:
        return self.cds_start >= 0 and self.cds_end > self.cds_start

    def cds(self) -> str:
        s = self.seq[self.cds_start:self.cds_end]
        return rc(s) if self.cds_strand == "-" else s

    def protein(self) -> str:
        return translate(self.cds())

    def codon_bounds(self, codon_no: int) -> tuple[int, int]:
        """The 0-based half-open span of one codon, on the template."""
        if not self.has_cds:
            raise EditError("no coding sequence is set, so a codon number "
                            "means nothing here; give a base position "
                            "instead, or name the CDS")
        n = (self.cds_end - self.cds_start) // 3
        if not 1 <= codon_no <= n:
            raise EditError(f"{self.cds_label or 'the CDS'} has {n} codons, "
                            f"so there is no codon {codon_no}")
        off = (codon_no - 1) * 3
        if self.cds_strand == "+":
            return self.cds_start + off, self.cds_start + off + 3
        return self.cds_end - off - 3, self.cds_end - off


def target_from_plasmid(p: dict, feature: str | None = None) -> Target:
    """A parsed plasmid, with one CDS chosen to count codons in."""
    from .plasmid import find_feature
    t = Target(seq=_clean(p["seq"]), circular=p.get("circular", True),
               name=p.get("name", "plasmid"),
               features=list(p.get("features", [])))
    f = None
    if feature:
        f = find_feature(p, feature)
        if f is None:
            raise EditError(
                f"{feature!r} is not a feature of {t.name}; it has "
                + ", ".join(sorted({x['label'] for x in t.features})[:10]))
    else:
        cds = [x for x in t.features if x["type"] == "CDS"]
        if len(cds) == 1:
            f = cds[0]
        elif cds:
            f = max(cds, key=lambda x: (x["end"] - x["start"]) % len(t.seq))
    if f:
        t.cds_start = f["start"] - 1
        t.cds_end = f["end"]
        t.cds_strand = f.get("strand", "+")
        t.cds_label = f["label"]
    return t


def resolve_edit(spec: str, t: Target, host: str = "e_coli",
                 say=None) -> list:
    """Turn what the user asked for into one or more edits."""
    say = say or (lambda *_: None)
    text = (spec or "").strip()
    if not text:
        raise EditError("say what to change, for example 'S450L', "
                        "'c.742G>A', 'insert FLAG after 5' or "
                        "'delete residues 100-120'")

    m = SCAN.search(text)
    if m:
        a, b = int(m.group(2)), int(m.group(3))
        if b < a:
            a, b = b, a
        if b - a + 1 > 40:
            raise EditError("an alanine scan of more than 40 residues is a "
                            "library, not a set of primers; narrow the range")
        prot = t.protein()
        out = []
        for n in range(a, b + 1):
            if n <= len(prot) and prot[n - 1] != "A":
                out.append(_protein_edit(t, prot[n - 1], n, "A", host))
        if not out:
            raise EditError("every residue in that range is already alanine")
        say(f"  alanine scan: {len(out)} changes")
        return out

    m = STOP_AT.search(text)
    if m:
        n = int(m.group(1))
        prot = t.protein()
        if n > len(prot):
            raise EditError(f"the protein is {len(prot)} residues long")
        return [_protein_edit(t, prot[n - 1], n, "*", host,
                              label=f"truncate after {n - 1} "
                                    f"({prot[n - 1]}{n}*)")]

    m = INSERTION.search(text)
    if m:
        return [_insertion_edit(t, m.group(1).strip(), int(m.group(2)), host,
                                text)]

    m = DELETION.search(text)
    if m:
        a, b = int(m.group(1)), int(m.group(2))
        units = "codon" if re.search(r"residues?|aa|amino|codons?", text,
                                     re.I) else "base"
        return [_deletion_edit(t, a, b, units)]
    m = DELETION_ONE.search(text)
    if m:
        n, unit, at = int(m.group(1)), m.group(2).lower(), int(m.group(3))
        units = "codon" if re.match(r"residue|codon|aa|amino", unit) \
            else "base"
        return [_deletion_edit(t, at, at + n - 1, units)]

    nt = NT_CHANGE.search(text)
    if nt:
        return [_nt_edit(t, int(nt.group(1)), nt.group(2).upper(),
                         nt.group(3).upper(), text)]

    pc = PROTEIN_CHANGE.search(text) or None
    long_form = _three_to_one(text)
    if long_form:
        pc = PROTEIN_CHANGE.search(long_form)
    if pc:
        wt, n, mut = pc.group(1), int(pc.group(2)), pc.group(3)
        prot = t.protein()
        if n > len(prot):
            raise EditError(f"{t.cds_label or 'the CDS'} codes for "
                            f"{len(prot)} residues, so there is no "
                            f"residue {n}")
        if prot[n - 1] != wt:
            near = [i + 1 for i in range(max(0, n - 11), min(len(prot),
                                                             n + 10))
                    if prot[i] == wt]
            raise EditError(
                f"residue {n} is {prot[n - 1]}, not {wt}"
                + (f"; {wt} is at " + ", ".join(map(str, near)) if near
                   else "")
                + ". Nothing was designed, because changing the wrong codon "
                  "is worse than changing none")
        return [_protein_edit(t, wt, n, mut, host)]

    raise EditError(
        f"{text!r} is not a change this understands. Try 'S450L', "
        "'Ser450Leu', 'c.742G>A', 'insert FLAG after residue 5', "
        "'delete residues 100-120' or 'truncate at 250'")


def _protein_edit(t: Target, wt: str, n: int, mut: str, host: str,
                  label: str = "") -> Edit:
    a, b = t.codon_bounds(n)
    old = t.seq[a:b]
    old_sense = rc(old) if t.cds_strand == "-" else old
    new_sense = (best_codon("*", host) if mut == "*"
                 else codon_for(mut, host, old_sense))
    new = rc(new_sense) if t.cds_strand == "-" else new_sense
    changed = sum(1 for x, y in zip(old_sense, new_sense) if x != y)
    e = Edit(kind="substitution", start=a, end=b, new=new, old=old,
             label=label or f"{wt}{n}{mut}",
             protein={"codon": n, "wt_aa": wt, "mut_aa": mut,
                      "wt_codon": old_sense, "mut_codon": new_sense,
                      "host": host, "bases_changed": changed})
    e.notes.append(f"{old_sense}>{new_sense} at codon {n} "
                   f"({wt}>{mut}), {changed} base"
                   f"{'s' if changed != 1 else ''} changed")
    if mut == "*":
        e.notes.append("this introduces a stop codon: everything after "
                       f"residue {n - 1} is lost from the protein")
    if t.cds_strand == "-":
        e.notes.append(f"{t.cds_label or 'the CDS'} is on the minus strand, "
                       f"so the plasmid itself changes {old}>{new}")
    return e


def _nt_edit(t: Target, pos1: int, ref: str, alt: str, text: str) -> Edit:
    """A numbered base. Inside a CDS the number is read as c. numbering
    when that fits and the plasmid position does not."""
    cds_based = bool(re.search(r"\bc\.", text))
    idx = None
    if t.has_cds and (cds_based or _fits_cds(t, pos1, ref)):
        if t.cds_strand == "+":
            idx = t.cds_start + pos1 - 1
        else:
            idx = t.cds_end - pos1
        want = ref if t.cds_strand == "+" else rc(ref)
        if not 0 <= idx < len(t.seq) or t.seq[idx] != want:
            idx = None
    if idx is None:
        idx = pos1 - 1
        if not 0 <= idx < len(t.seq):
            raise EditError(f"the sequence is {len(t.seq)} bases long, so "
                            f"there is no base {pos1}")
        if t.seq[idx] != ref:
            raise EditError(
                f"base {pos1} is {t.seq[idx]}, not {ref}. Check the "
                "numbering: a position inside a gene is often counted from "
                "the start codon, not from the start of the plasmid")
    old = t.seq[idx]
    new = alt if (not t.has_cds or t.cds_strand == "+"
                  or idx < t.cds_start or idx >= t.cds_end) else rc(alt)
    if old == new:
        raise EditError(f"base {pos1} is already {alt}")
    e = Edit(kind="substitution", start=idx, end=idx + 1, new=new, old=old,
             label=f"{ref}{pos1}{alt}")
    _annotate_protein(t, e)
    return e


def _fits_cds(t: Target, pos1: int, ref: str) -> bool:
    n = t.cds_end - t.cds_start
    if not 1 <= pos1 <= n:
        return False
    idx = t.cds_start + pos1 - 1 if t.cds_strand == "+" else t.cds_end - pos1
    want = ref if t.cds_strand == "+" else rc(ref)
    return 0 <= idx < len(t.seq) and t.seq[idx] == want


def _annotate_protein(t: Target, e: Edit) -> None:
    """Say what a base change does to the protein, if it is in one."""
    if not t.has_cds or not (t.cds_start <= e.start < t.cds_end):
        return
    before = t.protein()
    after = translate(_cds_of(t, e.apply(t.seq)))
    off = (e.start - t.cds_start if t.cds_strand == "+"
           else t.cds_end - 1 - e.start)
    codon_no = off // 3 + 1
    if codon_no <= min(len(before), len(after)):
        a, b = before[codon_no - 1], after[codon_no - 1]
        e.protein = {"codon": codon_no, "wt_aa": a, "mut_aa": b,
                     "silent": a == b}
        e.notes.append(f"codon {codon_no}: {a}>{b}"
                       + (" (silent)" if a == b else ""))


def _cds_of(t: Target, seq: str) -> str:
    s = seq[t.cds_start:t.cds_end + (len(seq) - len(t.seq))]
    return rc(s) if t.cds_strand == "-" else s


def _insertion_edit(t: Target, what: str, after: int, host: str,
                    text: str) -> Edit:
    """Insert a tag, a linker or plain bases after a residue or a base."""
    key = re.sub(r"\s+", " ", what.lower()).replace(" tag", "")
    protein_units = bool(re.search(r"residue|codon|aa\b|amino", text, re.I)) \
        or key in TAGS
    if key in TAGS:
        aa = TAGS[key]
        new = "".join(best_codon(x, host) for x in aa)
        label = f"insert {what.upper()} ({aa})"
    elif re.fullmatch(r"[ACGT]+", what.upper()):
        new = what.upper()
        label = f"insert {new}"
        protein_units = False
    elif re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", what.upper()):
        aa = what.upper()
        new = "".join(best_codon(x, host) for x in aa)
        label = f"insert {aa}"
    else:
        raise EditError(
            f"{what!r} is not something this knows how to insert. Give "
            "bases (ATGGCC), residues (GGSGGS), or a tag it knows: "
            + ", ".join(sorted(TAGS)[:8]))
    if len(new) > INSERT_MAX:
        raise EditError(f"{len(new)} bases is past what this designs "
                        f"({INSERT_MAX} is the practical limit for oligos); "
                        "clone the fragment in instead")
    if protein_units:
        if not t.has_cds:
            raise EditError("a residue number needs a coding sequence; "
                            "name the CDS, or give a base position")
        _, b = t.codon_bounds(after)
        at = b if t.cds_strand == "+" else t.codon_bounds(after)[0]
        if t.cds_strand == "-":
            new = rc(new)
    else:
        at = after
        if not 0 <= at <= len(t.seq):
            raise EditError(f"position {after} is outside the sequence")
    e = Edit(kind="insertion", start=at, end=at, new=new, old="",
             label=label + f" after {after}")
    if protein_units:
        e.protein = {"after_codon": after, "residues": len(new) // 3,
                     "in_frame": len(new) % 3 == 0}
        if len(new) % 3:
            e.notes.append("this insertion is not a multiple of three, so "
                           "it shifts the reading frame")
    e.notes.append(f"{len(new)} bases inserted")
    return e


def _deletion_edit(t: Target, a: int, b: int, units: str) -> Edit:
    if b < a:
        a, b = b, a
    if units == "codon":
        if not t.has_cds:
            raise EditError("residue numbers need a coding sequence; name "
                            "the CDS, or say 'bp' for base positions")
        s1, _ = t.codon_bounds(a)
        _, e1 = t.codon_bounds(b)
        if t.cds_strand == "-":
            s1, e1 = t.codon_bounds(b)[0], t.codon_bounds(a)[1]
        start, end = s1, e1
        label = f"delete residues {a}-{b}"
    else:
        start, end = a - 1, b
        if start < 0 or end > len(t.seq):
            raise EditError(f"the sequence is {len(t.seq)} bases long")
        label = f"delete bases {a}-{b}"
    old = t.seq[start:end]
    if not old:
        raise EditError("that deletion is empty")
    if len(old) > len(t.seq) // 2:
        raise EditError("that removes more than half the plasmid; "
                        "re-cloning the backbone would be safer")
    e = Edit(kind="deletion", start=start, end=end, new="", old=old,
             label=label)
    e.notes.append(f"{len(old)} bases removed")
    if t.has_cds and t.cds_start <= start < t.cds_end and len(old) % 3:
        e.notes.append("this deletion is not a multiple of three, so it "
                       "shifts the reading frame")
    return e


# ==========================================================================
# Primers
# ==========================================================================
@dataclass
class Oligo:
    name: str
    seq: str                   # as ordered, 5'->3'
    strand: str                # '+' or '-'
    anneal: str = ""           # the template-matching part, 5'->3'
    tail: str = ""             # the part that does not match the template
    role: str = "mutagenic"    # mutagenic | flanking
    tm: float = 0.0            # of the annealing part
    gc: float = 0.0
    warnings: list = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.seq)

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("name", "seq", "strand", "anneal", "tail", "role", "tm", "gc",
              "warnings")}
        d["length"] = self.length
        return d


def around(seq: str, start: int, n: int, circular: bool) -> str:
    """n bases ending just before `start`, wrapping if the plasmid does."""
    if n <= 0:
        return ""
    if start - n >= 0:
        return seq[start - n:start]
    if not circular:
        return seq[:start]
    return (seq[start - n:] + seq[:start]) if start else seq[-n:]


def after(seq: str, start: int, n: int, circular: bool) -> str:
    """n bases beginning at `start`, wrapping if the plasmid does."""
    if n <= 0:
        return ""
    if start + n <= len(seq):
        return seq[start:start + n]
    if not circular:
        return seq[start:]
    return seq[start:] + seq[:start + n - len(seq)]


def agilent_tm(seq: str, mismatches: int = 0, inserted: int = 0) -> float:
    """Agilent's formula for QuikChange primers:
    Tm = 81.5 + 0.41(%GC) - 675/N - %mismatch, with the mismatch term
    dropped for an indel and N not counting the bases being inserted or
    deleted. Only an insertion puts bases in the primer that are not in
    the template, so only an insertion shortens N; the primer for a
    deletion is template sequence throughout."""
    n = len(seq) - inserted
    if n <= 0:
        return 0.0
    g = gc(seq)
    t = 81.5 + 0.41 * g - 675.0 / n
    if mismatches:
        t -= 100.0 * mismatches / len(seq)
    return round(t, 1)


def longest_run(seq: str) -> int:
    best = 0
    for m in re.finditer(r"([ACGT])\1*", seq.upper()):
        best = max(best, len(m.group(0)))
    return best


def _warn(o: Oligo, *, gc_min: float = 40.0) -> Oligo:
    if o.gc < gc_min:
        o.warnings.append(f"GC {o.gc:.0f}% is below {gc_min:.0f}%, which "
                          "makes a mutagenic primer slip")
    if longest_run(o.seq) > MAX_HOMOPOLYMER:
        o.warnings.append(f"a run of {longest_run(o.seq)} identical bases")
    if hairpin_dg(o.seq) < -3.0:
        o.warnings.append("may form a hairpin")
    if self_dimer_dg(o.seq) < -6.0:
        o.warnings.append("may form a self-dimer")
    return o


def _make(name, seq, strand, anneal, tail="", role="mutagenic") -> Oligo:
    o = Oligo(name=name, seq=seq, strand=strand, anneal=anneal, tail=tail,
              role=role, tm=round(tm(anneal or seq), 1),
              gc=round(gc(seq), 1))
    return _warn(o)


def _anneal_len(seq: str, start: int, strand: str, circular: bool,
                want: float = Q5_TM_IDEAL) -> int:
    """How many template bases to take so the annealing part hits the Tm."""
    best, best_cost = ANNEAL_IDEAL, 1e9
    for n in range(ANNEAL_MIN, ANNEAL_MAX + 1):
        s = (after(seq, start, n, circular) if strand == "+"
             else rc(around(seq, start, n, circular)))
        if len(s) < n:
            break
        t = tm(s)
        cost = abs(t - want) * 2 + abs(n - ANNEAL_IDEAL) * 0.2
        if s[-1] in "GC":
            cost -= 1.5
        if not Q5_TM[0] <= t <= Q5_TM[1]:
            cost += 20
        if cost < best_cost:
            best, best_cost = n, cost
    return best


# ---- back-to-back, the Q5 layout ---------------------------------------
def q5_design(t: Target, e: Edit) -> dict:
    """Two primers whose 5' ends meet, amplifying the whole plasmid.

    Substitution: the change sits in the forward primer -- in the middle
    for a small one, at the 5' end once it is long -- and the reverse
    primer runs the other way from the base next to the forward primer's
    5' end. Deletion: two plain primers that flank what goes. Insertion:
    the new bases ride on the 5' end, split over both primers past six.
    """
    seq, circ = t.seq, t.circular
    if e.kind == "deletion":
        fwd_start, rev_start = e.end, e.start
        nf = _anneal_len(seq, fwd_start, "+", circ)
        nr = _anneal_len(seq, rev_start, "-", circ)
        f_an = after(seq, fwd_start, nf, circ)
        r_an = rc(around(seq, rev_start, nr, circ))
        fwd = _make("mut-F", f_an, "+", f_an, role="flanking")
        rev = _make("mut-R", r_an, "-", r_an, role="flanking")
        return {"ok": True, "method": "q5", "primers": [fwd, rev],
                "layout": "the two primers flank the deleted bases and "
                          "their 5' ends meet once it is gone"}

    if e.kind == "insertion":
        new = e.new
        split = len(new) > INSERT_SPLIT
        f_new, r_new = (new, "") if not split else (
            new[len(new) // 2:], new[:len(new) // 2])
        fwd_start, rev_start = e.start, e.start
        nf = _anneal_len(seq, fwd_start, "+", circ)
        nr = _anneal_len(seq, rev_start, "-", circ)
        f_an = after(seq, fwd_start, nf, circ)
        r_an = rc(around(seq, rev_start, nr, circ))
        fwd = _make("mut-F", f_new + f_an, "+", f_an, f_new)
        rev = _make("mut-R", rc(r_new) + r_an, "-", r_an, rc(r_new))
        return {"ok": True, "method": "q5", "primers": [fwd, rev],
                "layout": ("half the new bases sit on each primer's 5' end"
                           if split else
                           "the new bases sit on the forward primer's "
                           "5' end")}

    # substitution
    long_change = len(e.new) > INSERT_SPLIT
    out = None
    if long_change:
        fwd_start, rev_start = e.end, e.start
        nf = _anneal_len(seq, fwd_start, "+", circ)
        nr = _anneal_len(seq, rev_start, "-", circ)
        f_an = after(seq, fwd_start, nf, circ)
        r_an = rc(around(seq, rev_start, nr, circ))
        fwd = _make("mut-F", e.new + f_an, "+", f_an, e.new)
        rev = _make("mut-R", r_an, "-", r_an, role="flanking")
        out = {"ok": True, "method": "q5", "primers": [fwd, rev],
               "layout": "the changed bases sit on the forward primer's "
                         "5' end, as NEB advises above six bases"}
    else:
        best = None
        for lead in range(6, 16):
            f_start = e.start - lead
            if f_start < 0 and not circ:
                continue
            head = around(seq, e.start, lead, circ)
            n3 = _anneal_len(seq, e.end, "+", circ)
            tail3 = after(seq, e.end, n3, circ)
            if len(tail3) < ANNEAL_MIN:
                continue
            f_seq = head + e.new + tail3
            f_an = tail3
            nr = _anneal_len(seq, f_start % len(seq), "-", circ)
            r_an = rc(around(seq, f_start % len(seq), nr, circ))
            fwd = _make("mut-F", f_seq, "+", f_an, head + e.new)
            rev = _make("mut-R", r_an, "-", r_an, role="flanking")
            cost = (abs(fwd.tm - Q5_TM_IDEAL) + abs(rev.tm - Q5_TM_IDEAL)
                    + abs(fwd.tm - rev.tm) * 1.5
                    + abs(lead - 10) * 0.4
                    + 6.0 * (len(fwd.warnings) + len(rev.warnings)))
            if best is None or cost < best[0]:
                best = (cost, fwd, rev, lead)
        if best is None:
            return {"ok": False, "reason": "no back-to-back pair fits around "
                                           "this change"}
        _, fwd, rev, lead = best
        out = {"ok": True, "method": "q5", "primers": [fwd, rev],
               "layout": f"the change sits {lead} bases into the forward "
                         f"primer, with {len(fwd.anneal)} matching bases "
                         "after it"}
    return out


# ---- overlapping, the QuikChange layout --------------------------------
def quikchange_design(t: Target, e: Edit) -> dict:
    """Both primers carry the change and anneal to the same stretch.

    Agilent: 25-45 bases, the change in the middle with 10-15 correct
    bases either side, Tm >= 78 C by their formula, ending on G or C.
    """
    seq, circ = t.seq, t.circular
    if e.kind == "insertion" and len(e.new) > 24:
        return {"ok": False,
                "reason": f"{len(e.new)} bases is too long to carry in the "
                          "middle of an overlapping primer; use the "
                          "back-to-back layout"}
    best = None
    for left in range(QC_FLANK_MIN, 26):
        for right in range(QC_FLANK_MIN, 26):
            head = around(seq, e.start, left, circ)
            tail = after(seq, e.end, right, circ)
            if len(head) < left or len(tail) < right:
                continue
            f_seq = head + e.new + tail
            if not QC_LEN[0] <= len(f_seq) <= QC_LEN_MAX:
                continue
            inserted = len(e.new) if e.kind == "insertion" else 0
            mism = (sum(1 for a, b in zip(e.old, e.new) if a != b)
                    if e.kind == "substitution" else 0)
            t_m = agilent_tm(f_seq, mism, inserted)
            cost = abs(left - QC_FLANK_IDEAL) + abs(right - QC_FLANK_IDEAL)
            if t_m < QC_TM_MIN:
                cost += (QC_TM_MIN - t_m) * 6
            if f_seq[-1] not in "GC":
                cost += 3
            if f_seq[0] not in "GC":
                cost += 2
            if gc(f_seq) < QC_GC_MIN:
                cost += (QC_GC_MIN - gc(f_seq)) * 0.8
            if len(f_seq) > QC_LEN[1]:
                cost += (len(f_seq) - QC_LEN[1]) * 1.2
            if best is None or cost < best[0]:
                best = (cost, f_seq, t_m, left, right, mism, inserted)
    if best is None:
        return {"ok": False, "reason": "no overlapping primer of 25-60 bases "
                                       "fits around this change"}
    _, f_seq, t_m, left, right, mism, inserted = best
    head, tail = f_seq[:left], f_seq[len(f_seq) - right:]
    fwd = _make("qc-F", f_seq, "+", tail, head + e.new)
    rev = _make("qc-R", rc(f_seq), "-", rc(head), rc(tail + e.new))
    for o in (fwd, rev):
        o.role = "mutagenic"
    for o in (fwd, rev):
        o.tm = t_m                      # Agilent's formula, not primer3's
        if t_m < QC_TM_MIN:
            o.warnings.append(f"Tm {t_m} C is below Agilent's 78 C; "
                              "the reaction may still work but the "
                              "back-to-back layout is the safer choice")
        if o.seq[-1] not in "GC":
            o.warnings.append("does not end on G or C")
    return {"ok": True, "method": "quikchange", "primers": [fwd, rev],
            "layout": f"the change sits in the middle, with {left} correct "
                      f"bases before it and {right} after",
            "agilent_tm": t_m, "flanks": (left, right), "overlap": f_seq}


# ==========================================================================
# Carrying it out in silico
# ==========================================================================
def find_anneal(template: str, anneal: str, strand: str,
                circular: bool) -> list[int]:
    """Where a primer's annealing part sits. Returns the 0-based index of
    its 3'-most base on the template, counted on the plus strand."""
    ext = template + (template[:len(anneal)] if circular else "")
    pat = anneal if strand == "+" else rc(anneal)
    out, i = [], ext.find(pat)
    while i >= 0:
        if i < len(template):
            pos = (i + len(pat) - 1) if strand == "+" else i
            out.append(pos % len(template))
        i = ext.find(pat, i + 1)
    return sorted(set(out))


def amplify(t: Target, primers: list) -> dict:
    """The product the two primers make on this template, and the circle
    it becomes after the ends are joined."""
    fwd = next((p for p in primers if p.strand == "+"), None)
    rev = next((p for p in primers if p.strand == "-"), None)
    if not (fwd and rev):
        return {"ok": False, "reason": "need one primer on each strand"}
    seq, L, circ = t.seq, len(t.seq), t.circular
    f_hits = find_anneal(seq, fwd.anneal, "+", circ)
    r_hits = find_anneal(seq, rev.anneal, "-", circ)
    if not f_hits:
        return {"ok": False, "reason": f"{fwd.name} does not match the "
                                       "template"}
    if not r_hits:
        return {"ok": False, "reason": f"{rev.name} does not match the "
                                       "template"}
    f3, r3 = f_hits[0], r_hits[0]
    f5 = (f3 - len(fwd.anneal) + 1) % L
    r5 = (r3 + len(rev.anneal) - 1) % L
    if circ:
        body_len = (r5 - f5) % L + 1
        body = (seq[f5:f5 + body_len] if f5 + body_len <= L
                else seq[f5:] + seq[:f5 + body_len - L])
    else:
        if r5 < f5:
            return {"ok": False, "reason": "the primers point away from "
                                           "each other on a linear template"}
        body = seq[f5:r5 + 1]
    # the product starts with the forward primer in full, tail included,
    # and ends with the reverse primer in full
    core = body[len(fwd.anneal):len(body) - len(rev.anneal)] \
        if len(body) >= len(fwd.anneal) + len(rev.anneal) else ""
    product = fwd.seq + core + rc(rev.seq)
    circle = product                       # blunt ends joined by the ligase
    return {"ok": True, "product": product, "circle": circle,
            "product_len": len(product), "f_sites": len(f_hits),
            "r_sites": len(r_hits), "f3": f3, "r3": r3}


def rotations_match(a: str, b: str) -> bool:
    """Two circular sequences are the same molecule if one is a rotation
    of the other, on either strand."""
    if len(a) != len(b):
        return False
    return b in (a + a) or rc(b) in (a + a)


def rotate_to(a: str, b: str) -> str:
    """b rotated (and flipped if need be) to line up with a."""
    for cand in (b, rc(b)):
        i = (cand + cand).find(a[:30] if len(a) > 30 else a)
        if 0 <= i < len(cand):
            return cand[i:] + cand[:i]
    return b


def verify_overlap(t: Target, e: Edit, primers: list) -> dict:
    """The overlapping layout, checked on its own terms.

    Both primers anneal to the same stretch and both carry the change, so
    neither matches the template outright. What has to hold is that the
    correct sequence either side of the change is exactly the template's,
    that each arm is long enough and lands in one place only, and that
    the two primers are a true pair.
    """
    problems = []
    fwd = next((p for p in primers if p.strand == "+"), None)
    rev = next((p for p in primers if p.strand == "-"), None)
    if not (fwd and rev):
        return {"ok": False, "problems": ["need one primer on each strand"],
                "notes": []}
    if rc(fwd.seq) != rev.seq:
        problems.append("the two primers are not exact complements, which "
                        "this layout needs")
    head = fwd.tail[:len(fwd.tail) - len(e.new)] if e.new else fwd.tail
    tail = fwd.anneal
    want_head = around(t.seq, e.start, len(head), t.circular)
    want_tail = after(t.seq, e.end, len(tail), t.circular)
    if head != want_head or tail != want_tail:
        problems.append("the sequence either side of the change does not "
                        "match the template")
    if len(head) < QC_FLANK_MIN or len(tail) < QC_FLANK_MIN:
        problems.append(f"an arm shorter than {QC_FLANK_MIN} bases will not "
                        "hold while the polymerase starts")
    for arm, name in ((head, "5' arm"), (tail, "3' arm")):
        if arm and len(find_anneal(t.seq, arm, "+", t.circular)) > 1:
            problems.append(f"the {name} matches more than one place in the "
                            "plasmid")
    want = e.apply(t.seq)
    prot = _protein_check(t, e, want)
    problems += prot.pop("problems", [])
    return {"ok": not problems, "problems": problems,
            "notes": prot.pop("notes", []),
            "product_len": len(want), "mutant": want, "same_molecule": True,
            "protein": prot}


def verify(t: Target, e: Edit, primers: list, method: str = "q5") -> dict:
    """Amplify, join the ends, and compare with the sequence asked for."""
    if method == "quikchange":
        return verify_overlap(t, e, primers)
    want = e.apply(t.seq)
    got = amplify(t, primers)
    problems, notes = [], []
    if not got.get("ok"):
        return {"ok": False, "problems": [got.get("reason", "no product")],
                "notes": []}
    circle = got["circle"]
    same = (rotations_match(want, circle) if t.circular
            else want.find(circle) >= 0)
    if not same:
        if len(circle) != len(want):
            problems.append(
                f"the plasmid would come out {len(circle)} bp, not "
                f"{len(want)} bp")
        else:
            problems.append("the product does not match the sequence asked "
                            "for")
    if got["f_sites"] > 1:
        problems.append(f"the forward primer's 3' end matches "
                        f"{got['f_sites']} places in the template")
    if got["r_sites"] > 1:
        problems.append(f"the reverse primer's 3' end matches "
                        f"{got['r_sites']} places in the template")
    prot = _protein_check(t, e, want)
    problems += prot.pop("problems", [])
    notes += prot.pop("notes", [])
    return {"ok": not problems, "problems": problems, "notes": notes,
            "product_len": got["product_len"], "mutant": want,
            "same_molecule": same, "protein": prot}


def _protein_check(t: Target, e: Edit, mutant: str) -> dict:
    """Translate before and after and say what really changed.

    A coding sequence usually ends on a stop codon, and an in-frame
    insertion or deletion moves that stop along. Only a stop that was not
    there before, at a place the edit cannot account for, is a fault.
    """
    out = {"problems": [], "notes": []}
    if not t.has_cds:
        return out
    before = t.protein()
    shift = len(mutant) - len(t.seq)
    new_end = t.cds_end + (shift if e.start < t.cds_end else 0)
    cds = mutant[t.cds_start:new_end]
    if t.cds_strand == "-":
        cds = rc(cds)
    after_p = translate(cds)
    in_cds = t.cds_start <= e.start < t.cds_end
    out.update({"before": before, "after": after_p,
                "length_before": len(before), "length_after": len(after_p),
                "in_cds": in_cds})
    if not in_cds:
        out["notes"].append("the change is outside the coding sequence, so "
                            "the protein is unchanged")
        return out
    if e.size % 3:
        out["problems"].append(
            f"{abs(e.size)} bases {'added' if e.size > 0 else 'removed'} is "
            "not a multiple of three: the reading frame shifts and "
            "everything downstream is lost")
        return out
    wanted_stop = e.protein.get("mut_aa") == "*"
    was = before.find("*")
    now = after_p.find("*")
    moved = was + (e.size // 3) if was >= 0 else -1
    if wanted_stop and now >= 0:
        lost = (was if was >= 0 else len(before)) - now
        out["notes"].append(f"the protein now ends at residue {now}, "
                            f"losing {lost} residues")
    elif now >= 0 and (was < 0 or now < moved):
        out["problems"].append(
            f"a stop codon appears at residue {now + 1}, which truncates "
            "the protein")
    diffs = [(i + 1, a, b) for i, (a, b) in enumerate(zip(before, after_p))
             if a != b]
    out["changes"] = diffs[:12]
    if e.kind == "substitution" and len(diffs) > 1:
        out["problems"].append(
            "more than one residue changes: "
            + ", ".join(f"{a}{i}{b}" for i, a, b in diffs[:4]))
    if e.kind == "substitution" and not diffs:
        out["notes"].append("no residue changes; this edit is silent")
    if e.kind == "insertion" and e.size:
        out["notes"].append(f"the protein grows by {e.size // 3} residues, "
                            f"from {len(before)} to {len(after_p)}")
    if e.kind == "deletion" and e.size:
        out["notes"].append(f"the protein loses {-e.size // 3} residues, "
                            f"from {len(before)} to {len(after_p)}")
    return out


# ==========================================================================
# Screening: a cut site that tells the clones apart
# ==========================================================================
def digest_change(before: str, after: str, circular: bool,
                  only: list | None = None) -> dict:
    """Enzymes whose cutting changes, so a colony can be screened on a gel
    instead of being sequenced first."""
    names = only or list(ez.ENZYMES)
    gained, lost, shifted = [], [], []
    for name in names:
        enz = ez.get(name)
        if not enz or enz.type_iis:
            continue
        a = len(ez.sites(before, enz, circular))
        b = len(ez.sites(after, enz, circular))
        if a == b:
            continue
        (gained if b > a else lost).append(
            {"enzyme": enz.name, "before": a, "after": b})
    for row in gained + lost:
        if min(row["before"], row["after"]) == 0 and \
                max(row["before"], row["after"]) == 1:
            shifted.append(row["enzyme"])
    return {"gained": gained, "lost": lost, "clean": shifted}


def silent_screen_options(t: Target, e: Edit, host: str = "e_coli",
                          limit: int = 4) -> list:
    """Silent codon changes beside the edit that create a unique cut site.

    A new site that is unique in the whole plasmid makes screening a
    single digest: cut, run a gel, and the clones that changed are the
    ones that worked.
    """
    if not t.has_cds or e.kind != "substitution":
        return []
    base = e.apply(t.seq)
    out = []
    span = 5                                     # codons either side
    centre = e.protein.get("codon")
    if not centre:
        return []
    for n in range(max(1, centre - span), centre + span + 1):
        try:
            a, b = t.codon_bounds(n)
        except EditError:
            continue
        here = base[a:b]
        sense = rc(here) if t.cds_strand == "-" else here
        for alt in synonyms(sense):
            cand = rc(alt) if t.cds_strand == "-" else alt
            if cand == here:
                continue
            trial = base[:a] + cand + base[b:]
            d = digest_change(t.seq, trial, t.circular)
            for row in d["gained"]:
                if row["after"] == 1 and row["before"] == 0:
                    out.append({"codon": n, "from": sense, "to": alt,
                                "enzyme": row["enzyme"],
                                "silent": True,
                                "extra_bases": sum(
                                    1 for x, y in zip(sense, alt) if x != y)})
    out.sort(key=lambda r: (r["extra_bases"], abs(r["codon"] - centre)))
    seen, keep = set(), []
    for r in out:
        if r["enzyme"] in seen:
            continue
        seen.add(r["enzyme"])
        keep.append(r)
        if len(keep) >= limit:
            break
    return keep


# ==========================================================================
# One call
# ==========================================================================
METHODS = ("q5", "quikchange")
METHOD_NAME = {"q5": "back-to-back (NEB Q5 style)",
               "quikchange": "overlapping (QuikChange style)"}


def design_one(t: Target, e: Edit, method: str = "q5",
               host: str = "e_coli", screen: bool = True) -> dict:
    build = q5_design if method == "q5" else quikchange_design
    out = build(t, e)
    if not out.get("ok"):
        return {**out, "edit": e.as_dict(), "label": e.label}
    for i, p in enumerate(out["primers"]):
        p.name = f"{e.label.split()[0][:12]}-{'F' if p.strand == '+' else 'R'}"
    checked = verify(t, e, out["primers"], method)
    out["check"] = checked
    out["edit"] = e.as_dict()
    out["label"] = e.label
    out["oligos"] = [p.as_dict() for p in out["primers"]]
    out["digest"] = digest_change(t.seq, checked.get("mutant", t.seq),
                                  t.circular)
    out["screen"] = silent_screen_options(t, e, host) if screen else []
    out["protocol"] = protocol(method, t, e, out)
    return out


def protocol(method: str, t: Target, e: Edit, design: dict) -> list:
    """The bench steps that go with this layout."""
    kb = max(1, round(len(t.seq) / 1000))
    anneal = [p.tm for p in design["primers"] if p.role != "flanking"]
    if method == "q5":
        ta = round(min(p.tm for p in design["primers"]) + 3)
        return [
            f"PCR the whole plasmid: 98 C 30 s; 25 cycles of 98 C 10 s, "
            f"{ta} C 20 s, 72 C {kb * 30} s; 72 C 2 min. "
            "Annealing is the lower primer Tm + 3, which is what NEB "
            "advise for Q5.",
            "KLD: 1 ul product with kinase, ligase and DpnI, 5 min at room "
            "temperature. The kinase phosphorylates the blunt ends, the "
            "ligase closes the circle, and DpnI destroys the methylated "
            "template that came out of the cells.",
            "Transform 5 ul of that into competent cells and plate on the "
            "plasmid's own antibiotic.",
            "Screen: " + _screen_line(design),
            "Sequence across the edit before using the clone.",
        ]
    return [
        f"PCR: 95 C 30 s; 18 cycles of 95 C 30 s, 55 C 1 min, 68 C "
        f"{kb * 60} s. Both primers carry the change and anneal to the same "
        "place, so the reaction amplifies in a line, not exponentially; "
        f"the primers are Tm {anneal[0] if anneal else 0} C by Agilent's "
        "formula.",
        "Add 1 ul DpnI straight to the reaction and leave it 1 h at 37 C. "
        "That cuts the methylated template and leaves the newly made, "
        "unmethylated strands.",
        "Transform 5 ul into competent cells. The nicked circle is "
        "repaired inside the cell, so no ligation step is needed.",
        "Screen: " + _screen_line(design),
        "Sequence across the edit before using the clone.",
    ]


def _screen_line(design: dict) -> str:
    clean = design.get("digest", {}).get("clean") or []
    if clean:
        row = next((r for r in design["digest"]["gained"]
                    if r["enzyme"] == clean[0]), None)
        if row:
            return (f"the edit creates a {clean[0]} site that the parent "
                    "does not have, so a single digest tells the clones "
                    "apart")
        return (f"the edit removes the only {clean[0]} site, so a single "
                "digest tells the clones apart")
    if design.get("screen"):
        s = design["screen"][0]
        return (f"nothing changes a cut site by itself, but a silent "
                f"{s['from']}>{s['to']} at codon {s['codon']} would create a "
                f"unique {s['enzyme']} site to screen on")
    return "colony PCR and sequencing; no cut site changes here"


def design(t: Target, edits: list, method: str = "q5", host: str = "e_coli",
           say=None) -> dict:
    """Every edit asked for, in the layout asked for."""
    say = say or (lambda *_: None)
    order = ([method] if method in METHODS else []) + \
        [m for m in METHODS if m != method]
    results = []
    for e in edits:
        per = {}
        for m in order:
            per[m] = design_one(t, e, m, host)
            say(f"  {e.label} ({METHOD_NAME[m]}): "
                + ("ok" if per[m].get("ok") and per[m]["check"]["ok"]
                   else per[m].get("reason")
                   or "; ".join(per[m]["check"]["problems"])))
        pick = next((m for m in order
                     if per[m].get("ok") and per[m]["check"]["ok"]),
                    next((m for m in order if per[m].get("ok")), None))
        results.append({"label": e.label, "edit": e.as_dict(),
                        "by_method": per, "recommended": pick})
    return {"ok": any(r["recommended"] for r in results), "results": results}


# ==========================================================================
# When the file has no annotation
# ==========================================================================
def find_orfs(seq: str, circular: bool = True, min_aa: int = 80) -> list:
    """Open reading frames, longest first. A FASTA upload carries no
    features, so a residue number has to be anchored somehow."""
    out = []
    ext = seq + seq[:3] if circular else seq
    for strand in ("+", "-"):
        s = ext if strand == "+" else rc(ext)
        for frame in range(3):
            i = frame
            while i + 3 <= len(s):
                if s[i:i + 3] == "ATG":
                    j = i
                    while j + 3 <= len(s):
                        if s[j:j + 3] in STOPS:
                            n = (j + 3 - i) // 3 - 1
                            if n >= min_aa:
                                if strand == "+":
                                    a, b = i, j + 3
                                else:
                                    a = len(s) - (j + 3)
                                    b = len(s) - i
                                out.append({"start": a % len(seq),
                                            "end": b, "strand": strand,
                                            "residues": n,
                                            "label": f"ORF {n} aa"})
                            i = j
                            break
                        j += 3
                    else:
                        break
                i += 3
    out.sort(key=lambda d: -d["residues"])
    keep = []
    for o in out:
        if not any(abs(o["start"] - k["start"]) < 3 and o["strand"] == k["strand"]
                   for k in keep):
            keep.append(o)
    return keep[:12]


def target_from_sequence(seq: str, circular: bool = True,
                         name: str = "sequence", cds: tuple | None = None,
                         min_aa: int = 80) -> Target:
    """A plain sequence, with the longest reading frame used for codon
    numbering unless one is given."""
    t = Target(seq=_clean(seq), circular=circular, name=name)
    if cds:
        t.cds_start, t.cds_end = cds[0], cds[1]
        t.cds_strand = cds[2] if len(cds) > 2 else "+"
        t.cds_label = "the reading frame you gave"
        return t
    orfs = find_orfs(t.seq, circular, min_aa)
    if orfs:
        o = orfs[0]
        t.cds_start, t.cds_end = o["start"], o["end"]
        t.cds_strand = o["strand"]
        t.cds_label = f"the longest reading frame ({o['residues']} aa)"
        t.features = [{"type": "CDS", "label": t.cds_label,
                       "start": o["start"] + 1, "end": o["end"],
                       "strand": o["strand"], "source": "found"}
                      for o in orfs[:1]]
    return t
