"""IUPAC degenerate oligos, used only where plain oligos miss strains.

Rules (from the lab, applied in this order):
  * a variant gets a degenerate base only if it is seen in >= 2 sequences,
    so one odd sequence does not widen the primer for everyone
  * never in the last 5 nt of a primer's 3' end: the polymerase needs those
    to match exactly, and a degenerate 3' end primes poorly
  * at most 3 degenerate positions and 8-fold total per primer
  * the probe stays plain if possible, at most 1 degenerate position

What a variant could not be covered by is reported, not hidden.
"""
from __future__ import annotations

import itertools

import primer3

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
         "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
         "H": "ACT", "V": "ACG", "N": "ACGT"}
CODE = {frozenset(v): k for k, v in IUPAC.items()}
_COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "-": "-", "N": "N"}
_RC = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")

LIMITS = {
    "primer": {"max_positions": 3, "max_fold": 8, "protect_3p": 5},
    "probe": {"max_positions": 1, "max_fold": 2, "protect_3p": 0},
}


def rc(s: str) -> str:
    return s.upper().translate(_RC)[::-1]


def is_degenerate(seq: str) -> bool:
    return any(b not in "ACGT" for b in seq.upper())


def fold(seq: str) -> int:
    n = 1
    for b in seq.upper():
        n *= len(IUPAC.get(b, "ACGT"))
    return n


def expand(seq: str, cap: int = 256) -> list[str]:
    """Every plain sequence a degenerate oligo stands for."""
    pools = [IUPAC.get(b, "ACGT") for b in seq.upper()]
    out = []
    for combo in itertools.product(*pools):
        out.append("".join(combo))
        if len(out) >= cap:
            break
    return out


def tm_range(seq: str) -> tuple[float, float]:
    tms = [primer3.calc_tm(v, mv_conc=50.0, dv_conc=3.0, dntp_conc=0.8,
                           dna_conc=250.0) for v in expand(seq, 64)]
    return round(min(tms), 1), round(max(tms), 1)


# --------------------------------------------------------------------------
def _oligo_span(role: str, o: dict) -> tuple[int, int]:
    """Template interval [lo, hi) an oligo covers, from Primer3 coordinates."""
    if role == "reverse":
        return o["start"] - o["len"] + 1, o["start"] + 1
    return o["start"], o["start"] + o["len"]


def _oligo_bases(row: str, role: str, lo: int, hi: int) -> str:
    """The oligo-sense sequence a given aligned row presents at this site."""
    s = row[lo:hi]
    if role == "reverse":
        return "".join(_COMP.get(b, "N") for b in reversed(s))
    return s


def degenerate_oligo(role: str, o: dict, rows: list, min_count: float = 2,
                     limits: dict | None = None) -> dict:
    """Add IUPAC bases to one oligo where real variants sit.

    rows: [(row, weight)], each row the sequence of one distinct copy over
    the consensus positions ('-' where it has a gap).
    """
    kind = "probe" if role == "probe" else "primer"
    lim = dict(LIMITS[kind], **(limits or {}).get(kind, {}))
    lo, hi = _oligo_span(role, o)
    base = o["seq"].upper()
    L = len(base)
    # weight of every base seen at every oligo position (oligo sense)
    seen = [dict() for _ in range(L)]
    for row, w in rows:
        site = _oligo_bases(row, role, lo, hi)
        if len(site) != L:
            continue
        for i, b in enumerate(site):
            seen[i][b] = seen[i].get(b, 0) + w

    cands = []                 # (minor weight, position, extra bases)
    unresolved = []
    for i in range(L):
        extra = {b: w for b, w in seen[i].items()
                 if b in "ACGT" and b != base[i] and w >= min_count}
        gaps = seen[i].get("-", 0)
        if gaps >= min_count:
            unresolved.append({"pos": i, "why": "insertion/deletion",
                               "weight": gaps})
        if not extra:
            continue
        in_3p = lim["protect_3p"] and i >= L - lim["protect_3p"]
        if in_3p:
            unresolved.append({"pos": i, "why": "3' end (kept exact)",
                               "weight": sum(extra.values()),
                               "bases": "".join(sorted(extra))})
            continue
        cands.append((sum(extra.values()), i, extra))

    cands.sort(key=lambda c: -c[0])
    seq = list(base)
    added = []
    for w, i, extra in cands:
        if len(added) >= lim["max_positions"]:
            unresolved.append({"pos": i, "why": "position limit", "weight": w,
                               "bases": "".join(sorted(extra))})
            continue
        new = CODE[frozenset(set(extra) | {base[i]})]
        trial = seq[:]
        trial[i] = new
        if fold("".join(trial)) > lim["max_fold"]:
            # try just the most common alternative base
            top = max(extra, key=extra.get)
            new = CODE[frozenset({top, base[i]})]
            trial[i] = new
            if fold("".join(trial)) > lim["max_fold"]:
                unresolved.append({"pos": i, "why": "fold limit", "weight": w,
                                   "bases": "".join(sorted(extra))})
                continue
        seq = trial
        added.append({"pos": i, "code": new, "weight": w})
    out = "".join(seq)
    return {"seq": out, "added": added, "unresolved": unresolved,
            "fold": fold(out)}


def predicted_coverage(oligos: dict, rows: list, protect_3p: int = 5) -> float:
    """Quick estimate from the alignment: share of copy weight that every
    oligo matches, allowing one mismatch outside a primer's 3' window.

    Only used to choose which candidates to test properly; the number in the
    report always comes from the in-silico PCR.
    """
    total = sum(w for _, w in rows) or 1
    ok = 0
    for row, w in rows:
        good = True
        for role, (o, seq) in oligos.items():
            lo, hi = _oligo_span(role, o)
            site = _oligo_bases(row, role, lo, hi)
            if len(site) != len(seq):
                good = False
                break
            mm = 0
            for i, (a, b) in enumerate(zip(seq, site)):
                if b not in IUPAC.get(a, ""):
                    if role != "probe" and i >= len(seq) - protect_3p:
                        mm = 99
                        break
                    mm += 1
            if mm > 1:
                good = False
                break
        if good:
            ok += w
    return ok / total


def degenerate_set(pset: dict, rows: list, min_count: float = 2) -> dict | None:
    """A degenerate version of a Primer3 set, or None if nothing changes."""
    roles = [("forward", pset["forward"]), ("reverse", pset["reverse"])]
    if pset.get("probe"):
        roles.append(("probe", pset["probe"]))
    new = {"index": pset.get("index"), "pair": dict(pset["pair"]),
           "warnings": list(pset.get("warnings", [])), "probe": None}
    changed = False
    detail = {}
    for role, o in roles:
        d = degenerate_oligo(role, o, rows, min_count=min_count)
        item = dict(o)
        if d["added"]:
            changed = True
            item["plain_seq"] = o["seq"]
            item["seq"] = d["seq"]
            lo_tm, hi_tm = tm_range(d["seq"])
            item["tm_range"] = [lo_tm, hi_tm]
            item["fold"] = d["fold"]
        item["unresolved"] = d["unresolved"]
        new[role] = item
        detail[role] = d
    if not changed:
        return None
    new["degenerate"] = {
        "total_fold": (new["forward"].get("fold", 1) * new["reverse"].get("fold", 1)),
        "positions": {r: [a["pos"] + 1 for a in d["added"]] for r, d in detail.items()},
    }
    if new.get("probe") and new["probe"].get("fold", 1) > 1:
        new["warnings"].append("degenerate probe: signal per variant is lower")
    return new
