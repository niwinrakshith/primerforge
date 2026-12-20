"""Restriction enzymes: recognition, cutting, and how much DNA they need
beyond the site to cut at all.

The clamp figures come from NEB's "Cleavage close to the end of DNA
fragments": the general rule is 6 bp either side of the site, and a few
enzymes still cut poorly with 5 bp (NotI, XbaI, SpeI), so those get 8.

Cut offsets are written as NEB writes them: top is where the top strand is
cut, counted from the first base of the recognition site; bottom likewise on
the other strand. BamHI G^GATCC is (1, 5): a 4 nt 5' overhang. Type IIS
enzymes cut outside their site, so their offsets are larger than the site.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
         "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
         "H": "ACT", "V": "ACG", "N": "ACGT"}
_RC = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def rc(s: str) -> str:
    return s.upper().translate(_RC)[::-1]


@dataclass(frozen=True)
class Enzyme:
    name: str
    site: str                 # recognition sequence, 5'->3'
    top: int                  # top-strand cut, bases from the site's start
    bottom: int               # bottom-strand cut, same frame of reference
    clamp: int = 6            # extra bases a primer tail needs outside the site
    star: bool = False        # known for star activity at high enzyme/low salt
    note: str = ""

    @property
    def palindromic(self) -> bool:
        return rc(self.site) == self.site

    @property
    def overhang_len(self) -> int:
        return abs(self.bottom - self.top)

    @property
    def overhang(self) -> str:
        """'5' (sticky, 5' recessed), '3' or 'blunt'."""
        if self.top == self.bottom:
            return "blunt"
        return "5" if self.bottom > self.top else "3"

    @property
    def type_iis(self) -> bool:
        return self.top > len(self.site) or self.bottom > len(self.site)


# name: site, top, bottom, clamp
_E = [
    # --- common 6-cutters, 5' overhang
    ("EcoRI",  "GAATTC", 1, 5, 6),
    ("BamHI",  "GGATCC", 1, 5, 6),
    ("HindIII", "AAGCTT", 1, 5, 6),
    ("XhoI",   "CTCGAG", 1, 5, 6),
    ("SalI",   "GTCGAC", 1, 5, 6),
    ("XbaI",   "TCTAGA", 1, 5, 8),
    ("SpeI",   "ACTAGT", 1, 5, 8),
    ("NheI",   "GCTAGC", 1, 5, 6),
    ("BglII",  "AGATCT", 1, 5, 6),
    ("NcoI",   "CCATGG", 1, 5, 6),
    ("NdeI",   "CATATG", 2, 4, 6),
    ("MluI",   "ACGCGT", 1, 5, 6),
    ("AvrII",  "CCTAGG", 1, 5, 6),
    ("BspEI",  "TCCGGA", 1, 5, 6),
    ("AgeI",   "ACCGGT", 1, 5, 6),
    ("BsrGI",  "TGTACA", 1, 5, 6),
    ("ClaI",   "ATCGAT", 2, 4, 6),
    ("AflII",  "CTTAAG", 1, 5, 6),
    ("EagI",   "CGGCCG", 1, 5, 6),
    ("NotI",   "GCGGCCGC", 2, 6, 8),
    ("AscI",   "GGCGCGCC", 2, 6, 6),
    ("PacI",   "TTAATTAA", 5, 3, 6),
    ("FseI",   "GGCCGGCC", 6, 2, 6),
    ("SbfI",   "CCTGCAGG", 6, 2, 6),
    ("PmeI",   "GTTTAAAC", 4, 4, 6),
    ("SwaI",   "ATTTAAAT", 4, 4, 6),
    # --- 3' overhang and blunt
    ("KpnI",   "GGTACC", 5, 1, 6),
    ("SacI",   "GAGCTC", 5, 1, 6),
    ("PstI",   "CTGCAG", 5, 1, 6),
    ("SphI",   "GCATGC", 5, 1, 6),
    ("ApaI",   "GGGCCC", 5, 1, 6),
    ("EcoRV",  "GATATC", 3, 3, 6),
    ("SmaI",   "CCCGGG", 3, 3, 6),
    ("PvuII",  "CAGCTG", 3, 3, 6),
    ("StuI",   "AGGCCT", 3, 3, 6),
    ("HpaI",   "GTTAAC", 3, 3, 6),
    ("DraI",   "TTTAAA", 3, 3, 6),
    # --- type IIS, for Golden Gate
    ("BsaI",   "GGTCTC", 7, 11, 6),
    ("BsmBI",  "CGTCTC", 7, 11, 6),
    ("BbsI",   "GAAGAC", 8, 12, 6),
    ("SapI",   "GCTCTTC", 8, 12, 6),
    ("BspQI",  "GCTCTTC", 8, 12, 6),
    ("AarI",   "CACCTGC", 11, 15, 6),
]
ENZYMES: dict[str, Enzyme] = {
    n: Enzyme(n, s, t, b, c) for n, s, t, b, c in _E
}
# names people type; keys are compared with letters and digits only
_ALIAS_RAW = {"bsai hf v2": "BsaI", "bsmbi v2": "BsmBI", "bspqi": "BspQI",
              "ecori hf": "EcoRI", "bamhi hf": "BamHI", "hindiii hf": "HindIII",
              "hind3": "HindIII", "noti hf": "NotI", "kpni hf": "KpnI",
              "saci hf": "SacI", "spei hf": "SpeI", "nhei hf": "NheI",
              "mlui hf": "MluI", "bgl2": "BglII", "bam h1": "BamHI",
              "eco r1": "EcoRI", "xho1": "XhoI", "nde1": "NdeI",
              "not1": "NotI", "sal1": "SalI", "kpn1": "KpnI", "sac1": "SacI",
              "xba1": "XbaI", "spe1": "SpeI", "nco1": "NcoI", "pst1": "PstI",
              "bsa1": "BsaI", "bsmb1": "BsmBI", "bbs1": "BbsI", "sap1": "SapI"}


def _key(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", (name or "").lower())


ALIASES = {_key(k): v for k, v in _ALIAS_RAW.items()}
_BY_KEY = {_key(k): v for k, v in ENZYMES.items()}

GOLDEN_GATE = ("BsaI", "BsmBI", "BbsI", "SapI")


def get(name: str) -> Enzyme | None:
    n = (name or "").strip()
    if n in ENZYMES:
        return ENZYMES[n]
    k = _key(n)
    if k in _BY_KEY:
        return _BY_KEY[k]
    alias = ALIASES.get(k)
    return ENZYMES.get(alias) if alias else None


def _pattern(site: str) -> re.Pattern:
    return re.compile("".join(f"[{IUPAC.get(b, b)}]" for b in site.upper()))


def sites(seq: str, enz: Enzyme, circular: bool = False) -> list[dict]:
    """Every place the enzyme cuts. start is 1-based, strand '+' or '-'.

    For a circular sequence, sites running over the origin are found too.
    cut_top/cut_bottom are 1-based positions of the base BEFORE each nick,
    in the coordinates of the given sequence.
    """
    s = seq.upper()
    L = len(s)
    ext = s + (s[:len(enz.site) + 20] if circular else "")
    out = []
    strands = [("+", enz.site)] if enz.palindromic else [("+", enz.site),
                                                         ("-", rc(enz.site))]
    for strand, pat in strands:
        for m in _pattern(pat).finditer(ext):
            if m.start() >= L:
                continue
            start0 = m.start()
            if strand == "+":
                ct, cb = start0 + enz.top, start0 + enz.bottom
            else:
                end0 = start0 + len(enz.site)        # 0-based, exclusive
                ct, cb = end0 - enz.bottom, end0 - enz.top
            rec = {"enzyme": enz.name, "strand": strand,
                   "start": start0 % L + 1,
                   "end": (start0 + len(enz.site) - 1) % L + 1,
                   "cut_top": (ct - 1) % L + 1 if circular else ct,
                   "cut_bottom": (cb - 1) % L + 1 if circular else cb}
            if any(r["start"] == rec["start"] and r["strand"] == rec["strand"]
                   for r in out):
                continue
            out.append(rec)
    return sorted(out, key=lambda r: (r["start"], r["strand"]))


def count(seq: str, enz: Enzyme, circular: bool = False) -> int:
    return len(sites(seq, enz, circular))


def overhang_seq(seq: str, enz: Enzyme, site: dict, circular: bool = False) -> str:
    """The bases spanning the overhang this cut leaves, read on the top
    strand of the given sequence (empty for a blunt cutter).

    Two cuts can be joined when these read the same on the strands that
    meet, so comparing this string between cuts is what matters, not which
    strand physically carries the extension.
    """
    if enz.overhang == "blunt":
        return ""
    L = len(seq)
    a, b = sorted((site["cut_top"], site["cut_bottom"]))
    if circular:
        n = (b - a) % L
        return "".join(seq[(a + i) % L] for i in range(n))
    return seq[a:b]


def cut_positions(seq: str, enz: Enzyme, circular: bool = False) -> list[int]:
    return [s["cut_top"] for s in sites(seq, enz, circular)]
