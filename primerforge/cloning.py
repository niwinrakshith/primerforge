"""Primers that clone a fragment into a vector.

Three ways to join the pieces:

  restriction   a tail adds a restriction site (plus the extra bases the
                enzyme needs to cut near the end of a PCR product). The
                enzymes are chosen so they cut the vector where you want and
                do not cut the insert.
  gibson        a tail is the last 20-40 nt of the vector end, so the PCR
                product and the linearized vector overlap and are joined by
                Gibson/NEBuilder/In-Fusion.
  goldengate    a tail adds a type IIS site (BsaI, BsmBI ...) and a 4 nt
                fusion site, so the enzyme cuts its own site away.

Every design is finished by building the plasmid it would produce and
reading it back: the junctions are checked base by base, and when the
insert is meant to be fused to a tag the construct is translated to see
that the fusion is in frame and has no stop codon in the way.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import primer3

from . import enzymes as ez
from . import plasmid as pm

rc = ez.rc

TM_ARGS = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.6, "dna_conc": 250.0}
ANNEAL_TM = (58.0, 64.0)
ANNEAL_LEN = (18, 30)
GIBSON_OVERLAP_TM = 48.0
GIBSON_OVERLAP = (18, 40)
CLAMP_CANDIDATES = ("TTGGAA", "AAGGAA", "CAGTAA", "TTCACA", "GATCAA",
                    "AACCAA", "TTGACT", "CATCAT")
_B = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
CODONS = {a + b + c: _AA[i]
          for i, (a, b, c) in enumerate((x, y, z) for x in _B for y in _B
                                        for z in _B)}
START_CODONS = ("ATG", "GTG", "TTG")


THERMO_MAX = 60          # primer3 refuses longer sequences


def _fits(seq: str) -> str:
    """The 3'-most part primer3 will accept: that end does the priming and
    is where a hairpin matters most."""
    s = seq.upper()
    return s if len(s) <= THERMO_MAX else s[-THERMO_MAX:]


def tm(seq: str) -> float:
    return round(primer3.calc_tm(_fits(seq), **TM_ARGS), 1)


def gc(seq: str) -> float:
    s = seq.upper()
    return round(100.0 * (s.count("G") + s.count("C")) / max(1, len(s)), 1)


def translate(seq: str) -> str:
    s = seq.upper()
    return "".join(CODONS.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def hairpin_dg(seq: str) -> float:
    h = primer3.calc_hairpin(_fits(seq), **TM_ARGS)
    return round(h.dg / 1000.0, 2) if h.structure_found else 0.0


def self_dimer_dg(seq: str) -> float:
    d = primer3.calc_homodimer(_fits(seq), **TM_ARGS)
    return round(d.dg / 1000.0, 2) if d.structure_found else 0.0


# --------------------------------------------------------------------------
# The annealing part of a primer: the only part that binds in cycle 1
# --------------------------------------------------------------------------
def anneal_forward(insert: str, start: int = 0,
                   want: tuple = ANNEAL_TM) -> str | None:
    best = None
    for n in range(ANNEAL_LEN[0], ANNEAL_LEN[1] + 1):
        if start + n > len(insert):
            break
        s = insert[start:start + n]
        t = tm(s)
        score = abs(t - sum(want) / 2)
        if s[-1] in "GC":
            score -= 0.5                      # a G or C at the 3' end
        if want[0] <= t <= want[1] and (best is None or score < best[0]):
            best = (score, s)
    if best is None:                          # nothing in range: closest Tm
        cands = [(abs(tm(insert[start:start + n]) - sum(want) / 2),
                  insert[start:start + n])
                 for n in range(ANNEAL_LEN[0], ANNEAL_LEN[1] + 1)
                 if start + n <= len(insert)]
        best = min(cands) if cands else None
    return best[1] if best else None


def anneal_reverse(insert: str, end: int | None = None,
                   want: tuple = ANNEAL_TM) -> str | None:
    end = len(insert) if end is None else end
    s = anneal_forward(rc(insert[:end]), 0, want)
    return s


def pick_clamp(n: int, context: str, avoid: list) -> str:
    """A tail's outermost bases: no new site for the enzymes in use, and as
    little hairpin as possible."""
    best = None
    for c in CLAMP_CANDIDATES:
        cl = (c * 2)[:n]
        probe = cl + context
        if any(ez.count(probe, e) > 1 for e in avoid):
            continue
        if any(ez.count(probe, e) > 0 for e in avoid if e.name not in context_names(context)):
            pass
        score = -hairpin_dg(probe[:40])
        if best is None or score < best[0]:
            best = (score, cl)
    return best[1] if best else ("A" * n)


def context_names(_c: str) -> set:
    return set()


# --------------------------------------------------------------------------
# PCR product and the plasmid a design would produce
# --------------------------------------------------------------------------
def pcr_product(fwd: str, rev: str, template: str) -> str | None:
    """The double-stranded product a tailed primer pair makes."""
    f_anneal = _longest_3p_match(fwd, template)
    r_anneal = _longest_3p_match(rev, rc(template))
    if f_anneal is None or r_anneal is None:
        return None
    fi, flen = f_anneal
    ri, rlen = r_anneal
    start = fi
    end = len(template) - ri                 # 1 past the reverse primer's 5' base
    if end <= start:
        return None
    f_tail = fwd[:len(fwd) - flen]
    r_tail = rev[:len(rev) - rlen]
    return f_tail + template[start:end] + rc(r_tail)


def _longest_3p_match(primer: str, template: str) -> tuple | None:
    """Where the 3' part of a primer binds: (start in template, length)."""
    p, t = primer.upper(), template.upper()
    for n in range(len(p), 11, -1):
        i = t.find(p[-n:])
        if i >= 0 and t.find(p[-n:], i + 1) < 0:
            return i, n
    return None


def circular_excise(seq: str, start: int, end: int) -> str:
    """The circle with start..end (0-based, end exclusive, may wrap) removed,
    written from `end` round to `start`."""
    L = len(seq)
    if start <= end:
        return seq[end:] + seq[:start]
    return seq[end:start]


def build_construct(vector: str, backbone_cut: tuple, insert_frag: str) -> str:
    """vector cut at (a, b) 0-based, insert placed between them."""
    a, b = backbone_cut
    return (vector[:a] + insert_frag + vector[b:]) if a <= b else \
        (insert_frag + vector[b:a])


# --------------------------------------------------------------------------
# Reading frame
# --------------------------------------------------------------------------
@dataclass
class Frame:
    checked: bool = False
    in_frame: bool = False
    tag: str = ""
    protein: str = ""
    junction_n: str = ""
    junction_c: str = ""
    stop_before_insert_end: bool = False
    c_tag: str = ""              # the vector tag a C-terminal fusion reaches
    c_tag_in_frame: bool = False
    note: str = ""


def orf_start_in_vector(p: dict, cut: int, tag_label: str | None = None) -> int | None:
    """Where the vector's own ORF starts, upstream of the cloning site.

    Uses an annotated CDS if there is one, else the last start codon in
    frame with an annotated tag.
    """
    L = len(p["seq"])
    best = None
    for f in p["features"]:
        if f["type"] not in ("CDS", "gene", "misc_feature"):
            continue
        lab = f["label"].lower()
        tagish = any(w in lab for w in TAG_WORDS) or lab.strip() == "atg"
        if tag_label and tag_label.lower() not in lab:
            continue
        if not tag_label and not tagish:
            continue
        if f["strand"] != "+":
            continue
        d = (cut - (f["start"] - 1)) % L
        if d <= 0 or d > 2000:
            continue
        if best is None or d < best[0]:
            best = (d, f)
    if best is None:
        return None
    f = best[1]
    s0 = f["start"] - 1
    seq = p["seq"]
    if seq[s0:s0 + 3].upper() not in START_CODONS:
        # a tag feature may start after the ATG: walk back in frame
        for back in range(0, 60, 3):
            k = (s0 - back) % L
            if seq[k:k + 3].upper() in START_CODONS:
                return k
        return None
    return s0


def trailing_stops(seq: str) -> int:
    """How many stop codons the insert ends with, in its own frame."""
    n = 0
    i = len(seq) - (len(seq) % 3) - 3
    while i >= 0 and CODONS.get(seq[i:i + 3].upper()) == "*":
        n += 1
        i -= 3
    return n


def check_frame(construct: str, orf_start: int, insert_span: tuple,
                tag: str = "", coding_end: int | None = None) -> Frame:
    """Translate from the vector's ATG and see what the fusion looks like."""
    fr = Frame(checked=True, tag=tag)
    prot = translate(construct[orf_start:] + construct[:orf_start])
    stop = prot.find("*")
    fr.protein = prot[:stop + 1] if stop >= 0 else prot
    a, b = insert_span
    offset = (a - orf_start) % len(construct)
    fr.in_frame = offset % 3 == 0
    aa_at = offset // 3
    fr.junction_n = prot[max(0, aa_at - 6):aa_at + 6]
    end_off = (b - orf_start) % len(construct)
    aa_end = end_off // 3
    fr.junction_c = prot[max(0, aa_end - 6):aa_end + 6]
    # the insert's own terminator is expected; a stop before the end of its
    # coding sequence is not
    stop_at = (((coding_end if coding_end is not None else b) - orf_start)
               % len(construct)) // 3
    if stop >= 0 and stop < stop_at:
        fr.stop_before_insert_end = True
    return fr


# --------------------------------------------------------------------------
# Designs
# --------------------------------------------------------------------------
@dataclass
class Design:
    method: str
    forward: dict
    reverse: dict
    enzymes: tuple = ()
    product_len: int = 0
    construct_len: int = 0
    frame: Frame = field(default_factory=Frame)
    warnings: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    score: float = 0.0
    construct: str = ""
    insert_span: tuple = (0, 0)       # the insert's own bases in the construct
    fragment_span: tuple = (0, 0)     # the whole ligated fragment

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("method", "forward", "reverse", "enzymes", "product_len",
              "construct_len", "warnings", "notes", "score", "insert_span",
              "fragment_span")}
        d["frame"] = self.frame.__dict__
        return d


def _oligo(tail: str, anneal: str, role: str) -> dict:
    full = tail + anneal
    long = len(full) > THERMO_MAX
    return {"role": role, "seq": full, "tail": tail, "anneal": anneal,
            "len": len(full), "anneal_len": len(anneal),
            "tm_anneal": tm(anneal), "tm_full": tm(full), "gc": gc(full),
            "hairpin_dg": hairpin_dg(full), "self_dimer_dg": self_dimer_dg(full),
            "thermo_on_3p_only": long}


def _common_warnings(d: Design) -> None:
    for o in (d.forward, d.reverse):
        if o["hairpin_dg"] < -3.0:
            d.warnings.append(f"{o['role']} primer can form a hairpin "
                              f"({o['hairpin_dg']} kcal/mol)")
        if o["self_dimer_dg"] < -6.0:
            d.warnings.append(f"{o['role']} primer can self-dimerise "
                              f"({o['self_dimer_dg']} kcal/mol)")
        if o["len"] > THERMO_MAX:
            d.warnings.append(
                f"{o['role']} primer is {o['len']} nt: order it PAGE-purified; "
                f"hairpin and dimer figures are for its last {THERMO_MAX} nt")
    dt = abs(d.forward["tm_anneal"] - d.reverse["tm_anneal"])
    if dt > 4:
        d.warnings.append(f"annealing Tm differs by {dt:.1f} °C between the "
                          "primers")
    hd = primer3.calc_heterodimer(_fits(d.forward["seq"]),
                                  _fits(d.reverse["seq"]), **TM_ARGS)
    if hd.structure_found and hd.dg / 1000.0 < -9.0:
        d.warnings.append(f"the two primers can pair with each other "
                          f"({hd.dg / 1000.0:.1f} kcal/mol): their tails are "
                          "similar")


# --------------------------------------------------------------------------
# Choosing enzymes
# --------------------------------------------------------------------------
def usable_enzymes(vector: dict, insert: str, only: list | None = None,
                   max_vector_sites: int = 1) -> list[dict]:
    """Enzymes that cut the vector once and the insert not at all."""
    out = []
    names = [n for n in (only or ENZYME_ORDER)]
    for name in names:
        e = ez.get(name)
        if e is None or e.type_iis:
            continue
        v = ez.sites(vector["seq"], e, circular=vector.get("circular", True))
        if not v or len(v) > max_vector_sites:
            continue
        if ez.count(insert, e):
            continue
        out.append({"enzyme": e, "site": v[0], "n_vector": len(v)})
    return out


ENZYME_ORDER = ("NdeI", "NcoI", "EcoRI", "BamHI", "XhoI", "HindIII", "SalI",
                "NotI", "XbaI", "SpeI", "NheI", "BglII", "KpnI", "SacI",
                "PstI", "SphI", "ApaI", "MluI", "AvrII", "AgeI", "BspEI",
                "BsrGI", "AflII", "AscI", "EagI", "ClaI", "SbfI", "PacI",
                "FseI", "EcoRV", "SmaI", "PvuII", "StuI", "PmeI")


def inside(f: dict, pos: int, L: int) -> bool:
    """Is 1-based pos inside feature f (which may wrap the origin)?"""
    return pm.span(f["start"], pos, L) <= pm.span(f["start"], f["end"], L)


def in_mcs(p: dict, pos: int) -> str | None:
    L = len(p["seq"])
    for f in p["features"]:
        if re.search(r"mcs|cloning|polylinker", f["label"], re.I) and \
                inside(f, pos, L):
            return f["label"]
    return None


# --------------------------------------------------------------------------
# A plasmid read in the direction its promoter points
# --------------------------------------------------------------------------
TAG_WORDS = ("his", "tag", "gst", "mbp", "flag", "gfp", "thrombin", "trx",
             "sumo", "strep", "myc", "ha-", "tev", "s-tag", "nusa")
CASSETTE_WORDS = TAG_WORDS + ("promoter", "rbs", "atg", "mcs", "cloning",
                              "terminator", "polylinker")


def flip(p: dict) -> dict:
    """The same plasmid written on the other strand."""
    L = len(p["seq"])
    out = dict(p)
    out["seq"] = rc(p["seq"])
    out["features"] = [
        {**f, "start": L - f["end"] + 1, "end": L - f["start"] + 1,
         "strand": "-" if f["strand"] == "+" else "+"}
        for f in p["features"]]
    if p.get("universal_sites"):
        out["universal_sites"] = [
            {**u, "start": L - u["end"] + 1, "end": L - u["start"] + 1,
             "strand": "-" if u["strand"] == "+" else "+"}
            for u in p["universal_sites"]]
    out["flipped"] = not p.get("flipped", False)
    return out


def oriented(p: dict, tag: str | None = None) -> tuple[dict, bool]:
    """The plasmid written so its expression cassette reads forwards.

    Many vectors (pET-28a among them) are numbered against their own
    promoter, so the tag, the start codon and the cloning site all sit on
    the minus strand. Designing on that strand would put the insert in
    backwards.
    """
    want = [f for f in p["features"]
            if any(w in f["label"].lower() for w in
                   ((tag.lower(),) if isinstance(tag, str) and tag else CASSETTE_WORDS))]
    if not want:
        return p, False
    minus = sum(1 for f in want if f["strand"] == "-")
    plus = sum(1 for f in want if f["strand"] == "+")
    if minus > plus:
        return flip(p), True
    return p, False


def enzyme_pairs(vector: dict, insert: str, only: list | None = None,
                 max_stuffer: int = 400, after: int | None = None) -> list[tuple]:
    """Ordered (upstream, downstream) pairs that open the vector.

    Pairs inside an annotated cloning site come first, then pairs that cut
    out the least vector DNA.
    """
    cand = usable_enzymes(vector, insert, only)
    L = len(vector["seq"])
    pairs = []
    for a in cand:
        for b in cand:
            if a["enzyme"].name == b["enzyme"].name:
                continue
            ca = a["site"]["cut_top"]
            cb = b["site"]["cut_top"]
            gap = (cb - ca) % L
            if gap == 0 or gap > max_stuffer:
                continue
            if a["enzyme"].overhang != "blunt" and \
               a["enzyme"].overhang_len == b["enzyme"].overhang_len and \
               _same_overhang(vector, a, b):
                continue                      # ends would religate together
            if after is not None:
                # with a tag, the insert must land after the start codon and
                # close to it: a site 3 kb downstream is in another part of
                # the plasmid, not in the cloning site
                if not 0 < (ca - after) % L <= 1500:
                    continue
            mcs = bool(in_mcs(vector, ca)) and bool(in_mcs(vector, cb))
            dist = (ca - after) % L if after is not None else 0
            pairs.append((a, b, gap, mcs, dist))
    pairs.sort(key=lambda x: (not x[3], x[4], x[2]))
    return [(a, b) for a, b, _, _, _ in pairs]


def _same_overhang(vector: dict, a: dict, b: dict) -> bool:
    oa = ez.overhang_seq(vector["seq"], a["enzyme"], a["site"],
                         vector.get("circular", True))
    ob = ez.overhang_seq(vector["seq"], b["enzyme"], b["site"],
                         vector.get("circular", True))
    return oa == ob and oa != ""


# --------------------------------------------------------------------------
# Restriction cloning
# --------------------------------------------------------------------------
def _digest_once(seq: str, e: ez.Enzyme) -> dict | None:
    s = ez.sites(seq, e, circular=False)
    return s[0] if len(s) == 1 else None


def downstream_tag(p: dict, after: int) -> dict | None:
    """The first tag-like feature after the cloning site, for a C-terminal
    fusion (pET-28a's second 6xHis, a GFP, a Strep tag ...)."""
    L = len(p["seq"])
    best = None
    for f in p["features"]:
        if f["strand"] != "+" or f["type"] not in ("CDS", "gene", "misc_feature"):
            continue
        if not any(w in f["label"].lower() for w in TAG_WORDS):
            continue
        d = (f["start"] - 1 - after) % L
        if 0 < d < 400 and (best is None or d < best[0]):
            best = (d, f)
    return best[1] if best else None


def restriction_design(insert: str, vector: dict, up: dict, down: dict,
                       tag: str | None = None, drop_stop: bool = False,
                       pad: int = 0, pad_r: int = 0) -> Design | None:
    ea, eb = up["enzyme"], down["enzyme"]
    L = len(vector["seq"])
    af = anneal_forward(insert)
    ins_end = len(insert)
    if drop_stop:
        # a C-terminal fusion needs every terminator gone, and some genes
        # end with two
        ins_end -= 3 * trailing_stops(insert)
    ar = anneal_reverse(insert, ins_end)
    if not af or not ar:
        return None
    pad_f = "A" * pad
    pad_rs = "A" * pad_r
    tail_f = pick_clamp(ea.clamp, ea.site + pad_f + af, [ea, eb]) + ea.site + pad_f
    tail_r = pick_clamp(eb.clamp, eb.site + pad_rs + ar, [ea, eb]) + eb.site + pad_rs
    fwd = _oligo(tail_f, af, "forward")
    rev = _oligo(tail_r, ar, "reverse")
    d = Design(method="restriction", forward=fwd, reverse=rev,
               enzymes=(ea.name, eb.name))
    prod = pcr_product(fwd["seq"], rev["seq"], insert)
    if prod is None:
        return None
    d.product_len = len(prod)
    sa, sb = _digest_once(prod, ea), _digest_once(prod, eb)
    if sa is None or sb is None:
        d.warnings.append("the PCR product is not cut cleanly by both enzymes")
        return d
    frag = prod[sa["cut_top"]:sb["cut_top"]]
    oh_ins_a = ez.overhang_seq(prod, ea, sa)
    oh_vec_a = ez.overhang_seq(vector["seq"], ea, up["site"], True)
    oh_ins_b = ez.overhang_seq(prod, eb, sb)
    oh_vec_b = ez.overhang_seq(vector["seq"], eb, down["site"], True)
    if oh_ins_a != oh_vec_a or oh_ins_b != oh_vec_b:
        d.warnings.append("the ends would not match the cut vector")
        return d
    ca, cb = up["site"]["cut_top"], down["site"]["cut_top"]
    construct = build_construct(vector["seq"], (ca, cb), frag)
    d.construct = construct
    d.construct_len = len(construct)
    # where the insert's own first base lands: the fragment starts part way
    # through the enzyme site, not at the cut
    ins0 = ca + (len(tail_f) - sa["cut_top"])
    d.insert_span = (ins0, ins0 + ins_end)
    d.fragment_span = (ca, ca + len(frag))
    if tag:
        orf = orf_start_in_vector(vector, ca, None if tag is True else tag)
        if orf is not None and orf < ca:
            coding_end = ins0 + ins_end - 3 * trailing_stops(insert[:ins_end])
            d.frame = check_frame(construct, orf, d.insert_span, str(tag),
                                  coding_end=coding_end)
    if drop_stop and d.frame.checked:
        ctag = downstream_tag(vector, cb)
        if ctag is not None:
            shift = len(frag) - ((cb - ca) % L)
            tag_start = ctag["start"] - 1 + shift
            off = (tag_start - orf) % len(construct)
            d.frame.c_tag = ctag["label"]
            d.frame.c_tag_in_frame = (off % 3 == 0)
            aa_tag = off // 3
            if "*" in d.frame.protein[:aa_tag]:
                d.warnings.append("the fusion stops before the vector's "
                                  f"{ctag['label']}")
            elif not d.frame.c_tag_in_frame:
                d.warnings.append(f"the vector's {ctag['label']} would be out "
                                  "of frame")
    _common_warnings(d)
    if ea.overhang == "blunt" or eb.overhang == "blunt":
        d.notes.append("one end is blunt: cloning is not directional there, "
                       "and the vector needs dephosphorylating")
    d.notes.append(f"cut out {(cb - ca) % L} bp of vector between the sites")
    return d


def restriction_designs(insert: str, vector: dict, enzymes: list | None = None,
                        tag: str | None = None, drop_stop: bool = False,
                        max_designs: int = 3, say=None) -> list[Design]:
    say = say or (lambda *_: None)
    vector, flipped = oriented(vector, tag if isinstance(tag, str) else None)
    if flipped:
        say("  the vector is numbered against its own promoter; designing on "
            "the strand that reads with it")
    after = None
    if tag:
        after = orf_start_in_vector(vector, _mcs_centre(vector),
                                    None if tag is True else tag)
        if after is None:
            after = orf_start_in_vector(vector, _mcs_centre(vector), None)
    pairs = enzyme_pairs(vector, insert, enzymes, after=after)
    if not pairs:
        return []
    say(f"  {len({p[0]['enzyme'].name for p in pairs} | {p[1]['enzyme'].name for p in pairs})} "
        f"enzymes cut the vector once and not the insert; "
        f"{len(pairs)} usable pairs")
    out = []
    seen = set()
    for up, down in pairs:
        key = (up["enzyme"].name, down["enzyme"].name)
        if key in seen:
            continue
        seen.add(key)
        best = None
        pads = [(0, 0)] if not tag else [(a, b) for a in (0, 1, 2)
                                         for b in ((0, 1, 2) if drop_stop else (0,))]
        for pad, padr in pads:
            d = restriction_design(insert, vector, up, down, tag, drop_stop,
                                   pad, padr)
            if d is None:
                continue
            if pad:
                d.notes.append(f"{pad} extra base(s) after the forward site "
                               "keep the fusion in frame")
            if padr:
                d.notes.append(f"{padr} extra base(s) after the reverse site "
                               "keep the vector's C-terminal tag in frame")
            if not tag:
                best = d
                break
            ok = (d.frame.checked and d.frame.in_frame
                  and not d.frame.stop_before_insert_end
                  and (not drop_stop or not d.frame.c_tag
                       or (d.frame.c_tag_in_frame and not d.warnings)))
            if ok:
                best = d
                break
            if best is None:
                best = d
        if best is not None:
            best.notes.append("vector coordinates are on the strand that "
                              "reads with the promoter") if flipped else None
            out.append(best)
        if len(out) >= max_designs * 3:
            break
    for d in out:
        d.score = _score(d, tag)
    out.sort(key=lambda d: -d.score)
    return out[:max_designs]


def _mcs_centre(p: dict) -> int:
    L = len(p["seq"])
    for f in p["features"]:
        if re.search(r"mcs|cloning|polylinker", f["label"], re.I):
            return (f["start"] - 1 + pm.span(f["start"], f["end"], L) // 2) % L
    return L // 2


def _score(d: Design, tag=None) -> float:
    s = 100.0
    s -= 4 * len(d.warnings)
    s -= max(0, d.forward["len"] - 45) * 0.4
    s -= max(0, d.reverse["len"] - 45) * 0.4
    for o in (d.forward, d.reverse):
        s -= abs(o["tm_anneal"] - 61.0) * 0.8
        s += min(0.0, o["hairpin_dg"]) * 0.5
    if tag:
        if d.frame.checked and d.frame.in_frame:
            s += 10
            if d.frame.stop_before_insert_end:
                s -= 25
        else:
            s -= 20
        if d.frame.c_tag:
            s += 8 if d.frame.c_tag_in_frame else -15
    if any("blunt" in n for n in d.notes):
        s -= 6
    return round(s, 1)


# --------------------------------------------------------------------------
# Gibson / NEBuilder / In-Fusion
# --------------------------------------------------------------------------
def overlap_length(seq_end: str, want_tm: float = GIBSON_OVERLAP_TM) -> int:
    """How much of the vector end to copy onto the primer."""
    lo, hi = GIBSON_OVERLAP
    for n in range(lo, hi + 1):
        if len(seq_end) >= n and tm(seq_end[-n:]) >= want_tm:
            return n
    return min(hi, len(seq_end))


def linearize(vector: dict, enzymes: list | None, insert: str,
              say=None) -> tuple | None:
    """Where to open the vector: (cut_a, cut_b, description).

    One enzyme opens it at a point; two cut a piece out. Enzymes that also
    cut the insert are still fine for Gibson, because the insert is made by
    PCR and never digested, but a single cutter in the vector is required.
    """
    say = say or (lambda *_: None)
    L = len(vector["seq"])
    if enzymes:
        picked = []
        for n in enzymes:
            e = ez.get(n)
            if e is None:
                continue
            sts = ez.sites(vector["seq"], e, circular=vector.get("circular", True))
            if len(sts) != 1:
                say(f"  {n} cuts the vector {len(sts)} times: not usable to "
                    "open it")
                continue
            picked.append((e, sts[0]))
        if len(picked) == 1:
            c = picked[0][1]["cut_top"]
            return c, c, f"linearized with {picked[0][0].name}"
        if len(picked) >= 2:
            (ea, sa), (eb, sb) = picked[0], picked[1]
            ca, cb = sa["cut_top"], sb["cut_top"]
            if (cb - ca) % L > (ca - cb) % L:
                ca, cb, ea, eb = cb, ca, eb, ea
            return ca, cb, f"cut with {ea.name} and {eb.name}"
    # nothing named: a single cutter inside the cloning site
    for name in ENZYME_ORDER:
        e = ez.get(name)
        sts = ez.sites(vector["seq"], e, circular=vector.get("circular", True))
        if len(sts) == 1 and in_mcs(vector, sts[0]["cut_top"]):
            c = sts[0]["cut_top"]
            return c, c, f"linearized with {e.name} (single cutter in the "
    return None


def gibson_design(insert: str, vector: dict, ca: int, cb: int, how: str,
                  tag: str | None = None, drop_stop: bool = False,
                  pad: int = 0, pad_r: int = 0) -> Design | None:
    L = len(vector["seq"])
    af = anneal_forward(insert)
    ins_end = len(insert) - (3 * trailing_stops(insert) if drop_stop else 0)
    ar = anneal_reverse(insert, ins_end)
    if not af or not ar:
        return None
    # a frame fix extends the arm with the vector's OWN next bases, so no
    # foreign codon is introduced at the junction
    ca = (ca + pad) % L
    cb = (cb - pad_r) % L
    up_end = (vector["seq"] * 2)[L + ca - 60:L + ca] if ca < 60 else vector["seq"][ca - 60:ca]
    down_start = (vector["seq"] * 2)[cb:cb + 60]
    n_up = overlap_length(up_end)
    n_down = overlap_length(down_start[::-1])
    arm_f = up_end[-n_up:]
    arm_r = rc(down_start[:n_down])
    fwd = _oligo(arm_f, af, "forward")
    rev = _oligo(arm_r, ar, "reverse")
    d = Design(method="gibson", forward=fwd, reverse=rev)
    prod = pcr_product(fwd["seq"], rev["seq"], insert)
    if prod is None:
        return None
    d.product_len = len(prod)
    construct = build_construct(vector["seq"], (ca, cb), insert[:ins_end])
    d.construct = construct
    d.construct_len = len(construct)
    d.insert_span = (ca, ca + ins_end)
    d.fragment_span = d.insert_span
    d.notes.append(how)
    tm_up, tm_down = tm(arm_f[:n_up]), tm(down_start[:n_down])
    d.notes.append(f"homology arms: {n_up} nt (Tm {tm_up} °C) and "
                   f"{n_down} nt (Tm {tm_down} °C)")
    for side, t_, n_ in (("upstream", tm_up, n_up), ("downstream", tm_down, n_down)):
        if t_ < GIBSON_OVERLAP_TM:
            d.warnings.append(
                f"the {side} homology arm reaches only {t_} °C at {n_} nt "
                f"(aim for {GIBSON_OVERLAP_TM:.0f} °C): that region is very "
                "AT-rich, so open the vector elsewhere if assembly is poor")
    if tag:
        orf = orf_start_in_vector(vector, ca, None if tag is True else tag)
        if orf is not None and orf < ca:
            coding_end = d.insert_span[1] - 3 * trailing_stops(insert[:ins_end])
            d.frame = check_frame(construct, orf, d.insert_span, str(tag),
                                  coding_end=coding_end)
            if drop_stop:
                ctag = downstream_tag(vector, cb)
                if ctag is not None:
                    shift = (d.fragment_span[1] - d.fragment_span[0]) - ((cb - ca) % L)
                    off = (ctag["start"] - 1 + shift - orf) % len(construct)
                    d.frame.c_tag = ctag["label"]
                    d.frame.c_tag_in_frame = (off % 3 == 0)
                    if "*" in d.frame.protein[:off // 3]:
                        d.warnings.append("the fusion stops before the "
                                          f"vector's {ctag['label']}")
                    elif not d.frame.c_tag_in_frame:
                        d.warnings.append(f"the vector's {ctag['label']} would "
                                          "be out of frame")
    _common_warnings(d)
    return d


def gibson_designs(insert: str, vector: dict, enzymes: list | None = None,
                   tag: str | None = None, drop_stop: bool = False,
                   max_designs: int = 3, say=None) -> list[Design]:
    say = say or (lambda *_: None)
    vector, flipped = oriented(vector, tag if isinstance(tag, str) else None)
    if flipped:
        say("  the vector is numbered against its own promoter; designing on "
            "the strand that reads with it")
    lin = linearize(vector, enzymes, insert, say)
    if lin is None:
        return []
    ca, cb, how = lin
    say(f"  {how}")
    out = []
    pads = [(0, 0)] if not tag else [(a, b) for a in (0, 1, 2)
                                     for b in ((0, 1, 2) if drop_stop else (0,))]
    for pad, padr in pads:
        d = gibson_design(insert, vector, ca, cb, how, tag, drop_stop, pad, padr)
        if d is None:
            continue
        if pad or padr:
            d.notes.append(f"the junction was shifted by {pad or padr} base(s) "
                           "of the vector's own sequence to keep the fusion "
                           "in frame")
        out.append(d)
        ok = (not tag) or (d.frame.checked and d.frame.in_frame
                           and not d.frame.stop_before_insert_end
                           and (not drop_stop or not d.frame.c_tag
                                or d.frame.c_tag_in_frame))
        if ok:
            break
    for d in out:
        d.score = _score(d, tag)
    out.sort(key=lambda d: -d.score)
    return out[:max_designs]


# --------------------------------------------------------------------------
# Golden Gate
# --------------------------------------------------------------------------
DEFAULT_OVERHANGS = ("AATG", "GCTT")       # MoClo coding-sequence fusion sites


def vector_overhangs(vector: dict, e: ez.Enzyme) -> dict | None:
    """What a type IIS destination vector presents once its dropout is cut.

    A destination vector carries two sites that point outwards, so the
    digest removes the dropout together with both recognition sites. The
    piece between the two cuts that contains both sites is the dropout; the
    insert takes its place.
    """
    sts = ez.sites(vector["seq"], e, circular=vector.get("circular", True))
    if len(sts) != 2:
        return {"error": f"the vector has {len(sts)} {e.name} site(s); a "
                         "destination vector has exactly two"}
    L = len(vector["seq"])
    s1, s2 = sts
    keep = [f for f in vector.get("features", [])
            if re.search(r"\bori\b|origin|rep_origin|ampr|kanr|cmr|specr|tetr|"
                         r"resistance", f["label"], re.I)
            or f["type"] == "rep_origin"]
    cands = []
    for a, b in ((s1, s2), (s2, s1)):
        ca, cb = a["cut_top"], b["cut_top"]
        arc = (cb - ca) % L
        if arc == 0:
            continue
        reach = len(e.site) + abs(e.bottom) + 4
        if ((a["start"] - 1) - ca) % L > reach or (cb - (b["end"] - 1)) % L > reach:
            continue
        if not all((((x["start"] - 1) - ca) % L) < arc for x in (a, b)):
            continue
        # the part that is cut out must not carry the plasmid's origin or
        # its selection marker: that piece is the backbone, which stays
        lost = [f["label"] for f in keep
                if (((f["start"] - 1) - ca) % L) < arc]
        cands.append({"bad": bool(lost), "arc": arc, "ca": ca, "cb": cb,
                      "a": a, "b": b, "lost": lost})
    cands.sort(key=lambda c: (c["bad"], c["arc"]))
    if not cands:
        return {"error": f"the two {e.name} sites point into the backbone, so "
                         "digestion would leave them behind; this is not a "
                         "destination vector for this enzyme"}
    c = cands[0]
    if c["bad"]:
        return {"error": f"cutting with {e.name} would remove "
                         f"{', '.join(c['lost'])} from the vector: its sites "
                         "face the wrong way for a destination vector"}
    if c["arc"] > L / 2:
        return {"error": f"cutting with {e.name} would remove {c['arc']} bp of "
                         f"a {L} bp plasmid, more than half of it: its sites "
                         "face the wrong way for a destination vector"}
    return {"left": ez.overhang_seq(vector["seq"], e, c["a"], True),
            "right": ez.overhang_seq(vector["seq"], e, c["b"], True),
            "cut_a": c["ca"], "cut_b": c["cb"], "dropout": c["arc"],
            "ambiguous": len(cands) > 1}


def goldengate_designs(insert: str, vector: dict | None, enzyme: str = "BsaI",
                       overhangs: tuple | None = None, tag: str | None = None,
                       drop_stop: bool = False, max_designs: int = 1,
                       say=None) -> list[Design]:
    say = say or (lambda *_: None)
    e = ez.get(enzyme)
    if e is None or not e.type_iis:
        return []
    n_ins = ez.count(insert, e)
    oh = tuple(overhangs) if overhangs else None
    ca = cb = None
    vector_note = None
    if vector is not None:
        vector, flipped = oriented(vector, tag if isinstance(tag, str) else None)
        got = vector_overhangs(vector, e)
        if got and got.get("error"):
            vector_note = got["error"]
            say("  " + got["error"])
        elif got:
            if not overhangs:
                oh = (got["left"], got["right"])
                say(f"  the vector's own {e.name} sites give overhangs "
                    f"{oh[0]} and {oh[1]}")
            ca, cb = got["cut_a"], got["cut_b"]
            say(f"  the dropout it replaces is {got['dropout']} bp")
    if oh is None:
        oh = DEFAULT_OVERHANGS
        say(f"  using the standard {oh[0]}/{oh[1]} fusion sites")
    # a fusion site ending in ATG supplies the start codon (MoClo AATG), so
    # the insert's own ATG would otherwise be duplicated
    skip = 3 if (oh[0].upper().endswith("ATG")
                 and insert[:3].upper() == "ATG") else 0
    af = anneal_forward(insert, skip)
    ins_end = len(insert) - (3 * trailing_stops(insert) if drop_stop else 0)
    ar = anneal_reverse(insert, ins_end)
    if not af or not ar:
        return []
    clamp = pick_clamp(e.clamp, e.site, [e])
    tail_f = clamp + e.site + "A" + oh[0]
    tail_r = clamp + e.site + "A" + rc(oh[1])
    fwd = _oligo(tail_f, af, "forward")
    rev = _oligo(tail_r, ar, "reverse")
    d = Design(method="goldengate", forward=fwd, reverse=rev, enzymes=(e.name,))
    if vector_note:
        d.warnings.append(vector_note)
    if skip:
        d.notes.append(f"the {oh[0]} fusion site supplies the start codon, so "
                       "the insert's own ATG is not repeated")
    prod = pcr_product(fwd["seq"], rev["seq"], insert)
    if prod is None:
        return []
    d.product_len = len(prod)
    sts = ez.sites(prod, e)
    if len(sts) != 2:
        d.warnings.append(f"the product carries {len(sts)} {e.name} sites, "
                          "not the two the tails add")
    if n_ins:
        d.warnings.append(f"the insert already contains {n_ins} {e.name} "
                          f"site(s): remove them (domesticate) before Golden "
                          "Gate, or use another enzyme")
    cuts = sorted(s["cut_top"] for s in sts) if len(sts) == 2 else []
    if cuts:
        lo = min(sts, key=lambda s: s["cut_top"])
        hi = max(sts, key=lambda s: s["cut_top"])
        frag_a = min(lo["cut_top"], lo["cut_bottom"])
        frag_b = min(hi["cut_top"], hi["cut_bottom"])
        frag = prod[frag_a:frag_b]
        got_f = ez.overhang_seq(prod, e, lo)
        got_r = ez.overhang_seq(prod, e, hi)
        if got_f != oh[0] or got_r != oh[1]:
            d.warnings.append(f"the cut product would present {got_f}/{got_r}, "
                              f"not {oh[0]}/{oh[1]}")
        d.notes.append(f"after {e.name} the insert carries {oh[0]} and "
                       f"{oh[1]} overhangs; the enzyme sites are cut away")
        if ca is not None and vector is not None:
            construct = build_construct(vector["seq"], (ca, cb), frag)
            d.construct = construct
            d.construct_len = len(construct)
            ins0 = ca + (len(tail_f) - frag_a)
            d.insert_span = (ins0, ins0 + ins_end - skip)
            d.fragment_span = (ca, ca + len(frag))
            if tag:
                orf = orf_start_in_vector(vector, ca, None if tag is True else tag)
                if orf is not None and orf < ca:
                    d.frame = check_frame(construct, orf, d.insert_span, str(tag))
    _common_warnings(d)
    d.score = _score(d, tag)
    return [d]
