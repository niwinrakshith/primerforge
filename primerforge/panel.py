"""Panels and multiplex.

Several assays in one tube is not several independent designs. Every oligo
can pair with every other oligo, so a panel of n assays with probes has
3n oligos and 3n(3n-1)/2 pairs to check. A 4-plex qPCR panel is 12 oligos and
66 pairs; one bad pair wastes the run.

This module takes finished assays and answers three questions:

  1. which pairs of oligos form dimers strong enough to matter
  2. which assays can therefore share a tube
  3. which reporter dye goes on each probe
"""
from __future__ import annotations

from dataclasses import dataclass, field

import primer3

# Reporter dyes in the order most qPCR instruments resolve them. Four is the
# usual practical limit on a 5-channel machine once one channel is kept for
# an internal control.
CHANNELS = ["FAM", "HEX/VIC", "Texas Red/ROX", "Cy5", "Cy5.5"]

THERMO = dict(mv_conc=50.0, dv_conc=3.0, dntp_conc=0.8, dna_conc=250.0)
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


@dataclass
class Assay:
    """One finished design, ready to be placed in a tube."""
    name: str
    forward: str
    reverse: str
    probe: str | None = None
    amplicon_len: int = 0
    tm_f: float = 0.0
    tm_r: float = 0.0
    tm_p: float | None = None
    coverage_pct: float | None = None
    notes: list = field(default_factory=list)
    alts: list = field(default_factory=list, repr=False)
    group_total: int | None = None

    def oligos(self) -> list:
        out = [(f"{self.name}-F", self.forward), (f"{self.name}-R", self.reverse)]
        if self.probe:
            out.append((f"{self.name}-P", self.probe))
        return out


# --------------------------------------------------------------------------
def dimer(a: str, b: str) -> dict:
    """Heterodimer between two oligos, and the 3'-end case separately.

    A dimer anywhere wastes primer. A dimer involving a 3' end is worse: it
    is extendable, so the polymerase turns it into primer-dimer product that
    competes with the real target for the whole run.
    """
    from .degenerate import expand, is_degenerate
    if is_degenerate(a) or is_degenerate(b):
        # a degenerate oligo is a mix: the worst pairing in the tube counts
        worst = None
        for va in expand(a, 16):
            for vb in expand(b, 16):
                d = dimer(va, vb)
                if worst is None or (d["dg"] or 0) < (worst["dg"] or 0):
                    worst = d
        return worst
    any_d = primer3.calc_heterodimer(a, b, **THERMO)
    end_d = primer3.calc_end_stability(a, b, **THERMO)
    return {
        "tm": round(any_d.tm, 1) if any_d.structure_found else None,
        "dg": round(any_d.dg / 1000.0, 2) if any_d.structure_found else None,
        "end_dg": round(end_d.dg / 1000.0, 2) if end_d.structure_found else None,
        "found": bool(any_d.structure_found),
    }


def shared_run(a: str, b: str) -> int:
    """Longest stretch two oligos share, read in the same direction.

    Complementarity makes a dimer; identity makes competition. Two oligos
    that share a long same-strand stretch bind the same site, so in one tube
    they fight over it — and the cross-dimer check, which only looks for
    complementarity, never sees it.
    """
    a, b = a.upper(), b.upper()
    best = 0
    prev = [0] * (len(b) + 1)
    for i in range(1, len(a) + 1):
        cur = [0] * (len(b) + 1)
        for j in range(1, len(b) + 1):
            if a[i - 1] == b[j - 1]:
                cur[j] = prev[j - 1] + 1
                if cur[j] > best:
                    best = cur[j]
        prev = cur
    return best


def cross_check(assays: list, dimer_tm_max: float = 45.0,
                dimer_dg_min: float = -9.0,
                end_dg_min: float = -6.0,
                overlap_min: int = 12) -> dict:
    """Every oligo against every other. Returns the problem pairs."""
    oligos: list = []
    for a in assays:
        oligos.extend(a.oligos())

    problems, checked = [], 0
    for i in range(len(oligos)):
        for j in range(i + 1, len(oligos)):
            n1, s1 = oligos[i]
            n2, s2 = oligos[j]
            same_assay = n1.rsplit("-", 1)[0] == n2.rsplit("-", 1)[0]
            d = dimer(s1, s2)
            checked += 1
            if not same_assay:
                run = max(shared_run(s1, s2), shared_run(s1, _rc(s2)))
                if run >= overlap_min:
                    problems.append({
                        "a": n1, "b": n2, "same_assay": False,
                        "kind": "overlap",
                        "why": (f"share {run} nt — compete for the same "
                                "binding site"),
                        "tm": None, "dg": None, "end_dg": None, "found": True,
                    })
                    continue
            if not d["found"]:
                continue
            why = []
            if d["tm"] is not None and d["tm"] > dimer_tm_max:
                why.append(f"dimer Tm {d['tm']} C")
            if d["dg"] is not None and d["dg"] < dimer_dg_min:
                why.append(f"dG {d['dg']} kcal/mol")
            if d["end_dg"] is not None and d["end_dg"] < end_dg_min:
                why.append(f"3'-end dG {d['end_dg']} kcal/mol (extendable)")
            if why:
                problems.append({
                    "a": n1, "b": n2, "same_assay": same_assay,
                    "kind": "dimer", "why": "; ".join(why), **d,
                })
    problems.sort(key=lambda p: (p["dg"] if p["dg"] is not None else 0))
    return {"n_oligos": len(oligos), "n_pairs": checked, "problems": problems}


def tm_spread(assays: list) -> dict:
    """Primers in one tube anneal at one temperature. A wide spread means
    some assays run inefficiently at whatever temperature is chosen."""
    tms = []
    for a in assays:
        tms.extend([a.tm_f, a.tm_r])
    if not tms:
        return {"min": 0, "max": 0, "spread": 0, "ok": True}
    lo, hi = min(tms), max(tms)
    return {"min": round(lo, 1), "max": round(hi, 1),
            "spread": round(hi - lo, 1), "ok": (hi - lo) <= 3.0}


def size_separation(assays: list, min_gap: int = 20) -> dict:
    """Only matters on a gel: products must be far enough apart in size to be
    told apart. Irrelevant for probe-based qPCR, where the dye separates
    them."""
    sizes = sorted((a.amplicon_len, a.name) for a in assays)
    clashes = []
    for (s1, n1), (s2, n2) in zip(sizes, sizes[1:]):
        if s2 - s1 < min_gap:
            clashes.append({"a": n1, "b": n2, "sizes": [s1, s2],
                            "gap": s2 - s1})
    return {"sizes": [{"assay": n, "bp": s} for s, n in sizes],
            "clashes": clashes, "ok": not clashes}


def group_into_tubes(assays: list, problems: list,
                     max_per_tube: int = 4) -> list:
    """Greedy grouping: keep assays together unless a cross-dimer forbids it,
    and cap each tube at the number of channels an instrument can resolve."""
    bad = set()
    for p in problems:
        if p["same_assay"]:
            continue
        a = p["a"].rsplit("-", 1)[0]
        b = p["b"].rsplit("-", 1)[0]
        if a != b:
            bad.add(frozenset((a, b)))

    tubes: list = []
    for a in assays:
        placed = False
        for t in tubes:
            if len(t) >= max_per_tube:
                continue
            if any(frozenset((a.name, other.name)) in bad for other in t):
                continue
            t.append(a)
            placed = True
            break
        if not placed:
            tubes.append([a])
    return tubes


def assign_channels(tube: list) -> list:
    out = []
    for i, a in enumerate(tube):
        out.append({"assay": a.name,
                    "channel": CHANNELS[i] if i < len(CHANNELS) else "—",
                    "probe": a.probe})
    return out


def evaluate_panel(assays: list, mode: str = "qpcr",
                   max_per_tube: int = 4) -> dict:
    """The whole panel check. Returns something a person can act on."""
    cc = cross_check(assays)
    tm = tm_spread(assays)
    sizes = size_separation(assays) if mode != "qpcr" else None
    tubes = group_into_tubes(assays, cc["problems"], max_per_tube)

    verdict = []
    if len(tubes) == 1:
        verdict.append(f"All {len(assays)} assays can share one tube.")
    else:
        verdict.append(
            f"{len(assays)} assays need {len(tubes)} tubes: "
            + "; ".join(f"tube {i + 1} = " + ", ".join(a.name for a in t)
                        for i, t in enumerate(tubes)))
    if not tm["ok"]:
        verdict.append(
            f"Primer Tm spans {tm['min']}-{tm['max']} C ({tm['spread']} C "
            "apart). Over about 3 C, one annealing temperature cannot suit "
            "every assay.")
    if sizes and not sizes["ok"]:
        for c in sizes["clashes"]:
            verdict.append(
                f"{c['a']} and {c['b']} differ by only {c['gap']} bp "
                f"({c['sizes'][0]} vs {c['sizes'][1]}) — not separable on a gel.")

    tube_of = {a.name: i for i, t in enumerate(tubes) for a in t}
    cross = [p for p in cc["problems"] if not p["same_assay"]]
    for p in cross:
        ta = tube_of.get(p["a"].rsplit("-", 1)[0])
        tb = tube_of.get(p["b"].rsplit("-", 1)[0])
        p["same_tube"] = ta == tb
    live = [p for p in cross if p["same_tube"]]
    parted = [p for p in cross if not p["same_tube"]]
    if live:
        verdict.append(f"{len(live)} problem(s) remain inside a tube, listed "
                       "below.")
    if parted:
        verdict.append(f"{len(parted)} problem(s) avoided by putting the "
                       "assays in different tubes.")
    within = [p for p in cc["problems"] if p["same_assay"]]

    return {
        "n_assays": len(assays),
        "n_oligos": cc["n_oligos"],
        "n_pairs_checked": cc["n_pairs"],
        "cross_dimers": live,
        "separated": parted,
        "within_assay_dimers": within,
        "tm": tm,
        "sizes": sizes,
        "tubes": [{"tube": i + 1,
                   "assays": [a.name for a in t],
                   "channels": assign_channels(t) if mode == "qpcr" else None}
                  for i, t in enumerate(tubes)],
        "verdict": verdict,
        "ok": len(tubes) == 1 and tm["ok"] and not live
              and (sizes is None or sizes["ok"]),
    }


def assay_from_result(name: str, result: dict,
                      coverage_pct: float | None = None) -> Assay:
    """Turn a pipeline result entry into an Assay."""
    s = result["set"]
    p = s.get("probe") or {}
    return Assay(
        name=name,
        forward=s["forward"]["seq"],
        reverse=s["reverse"]["seq"],
        probe=p.get("seq"),
        amplicon_len=s["pair"]["amplicon_len"],
        tm_f=s["forward"]["tm"],
        tm_r=s["reverse"]["tm"],
        tm_p=p.get("tm"),
        coverage_pct=(coverage_pct
                      if coverage_pct is not None
                      else result["evaluation"]["inclusivity_pct"]),
        notes=list(s.get("warnings", [])),
    )
