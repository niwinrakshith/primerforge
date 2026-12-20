"""Sequencing primer walks: cover a template with overlapping Sanger reads.

What a Sanger read gives you, and what the walk is built on:

  * the first ~50 bases after the primer are not reliable, so a primer is
    placed at least that far before the sequence you need (MGH core
    facility: "at least 50-60 bases upstream of your sequence of interest")
  * peaks stay sharp for about 500 bases and readable out to about 750
    (Oregon State CQLS), so the default read is 500 good bases
  * the 3' end must match the template exactly, the last 8 bases above all
    (Cornell BRC), so every primer here is checked for a second site
  * a long run of one base makes the polymerase slip and the trace after it
    is unreadable (Yale), so a read is cut short at a long homopolymer and
    the next primer is placed past it

Primers are 18-24 nt, Tm 55-60 C, GC 45-55%, with a G or C at the 3' end
(GENEWIZ, Karolinska, MGH). Where the template is a plasmid carrying
standard priming sites (M13, T7, SP6 ...), those are used first: they cost
nothing and most labs already have them.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from . import plasmid as pm
from .cloning import gc, hairpin_dg, rc, self_dimer_dg, tm

# read model
DEAD_ZONE = 50            # bases after the primer that are not reliable
READ_GOOD = 500           # good bases after that
READ_MAX = 750            # still readable, used only when asked
MIN_OVERLAP = 60          # overlap between consecutive reads

# primer rules
LEN_RANGE = (18, 24)
TM_RANGE = (55.0, 60.0)
TM_IDEAL = 57.5
GC_RANGE = (40.0, 60.0)
GC_IDEAL = (45.0, 55.0)
MAX_HOMOPOLYMER = 4       # in the primer itself
RUN_STOPS_READ = 8        # a run this long in the template truncates a read
SEARCH_WINDOW = 120       # how far to look for a good primer around the ideal


@dataclass
class Primer:
    name: str
    seq: str
    strand: str           # '+' reads rightwards, '-' reads leftwards
    start: int            # 1-based position of the primer's 5' base
    end: int              # 1-based position of its 3' base
    tm: float = 0.0
    gc: float = 0.0
    read_from: int = 0    # first base of usable sequence (1-based)
    read_to: int = 0      # last base of usable sequence
    source: str = "designed"
    warnings: list = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.seq)

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("name", "seq", "strand", "start", "end", "tm", "gc",
              "read_from", "read_to", "source", "warnings")}
        d["length"] = self.length
        return d


# --------------------------------------------------------------------------
# Template helpers
# --------------------------------------------------------------------------
def _homopolymer_runs(seq: str, n: int) -> list[tuple]:
    return [(m.start() + 1, m.end()) for m in
            re.finditer(r"([ACGT])\1{" + str(n - 1) + ",}", seq.upper())]


def longest_run(seq: str) -> int:
    best = 0
    for m in re.finditer(r"([ACGT])\1*", seq.upper()):
        best = max(best, len(m.group(0)))
    return best


def _count_sites(seq: str, probe: str, circular: bool) -> int:
    """How many times a primer's 3' anchor occurs, on either strand."""
    s = seq.upper()
    if circular:
        s = s + s[:len(probe)]
    n = 0
    for pat in (probe.upper(), rc(probe)):
        start = 0
        while True:
            i = s.find(pat, start)
            if i < 0:
                break
            n += 1
            start = i + 1
    return n


def read_span(end_pos: int, strand: str, L: int, circular: bool,
              dead: int = DEAD_ZONE, read: int = READ_GOOD,
              template: str | None = None) -> tuple:
    """Where a primer's usable sequence starts and ends.

    end_pos is the 1-based position of the primer's 3' base. A read is cut
    short at a long single-base run, because the trace after one is not
    callable.
    """
    if strand == "+":
        first = end_pos + dead + 1
        last = end_pos + dead + read
    else:
        first = end_pos - dead - read
        last = end_pos - dead - 1
    if template is not None:
        stop = _run_cut(template, end_pos, strand, L, circular, dead, read)
        if stop is not None:
            if strand == "+":
                last = min(last, stop)
            else:
                first = max(first, stop)
    if circular:
        first, last = ((first - 1) % L) + 1, ((last - 1) % L) + 1
    else:
        first, last = max(1, first), min(L, last)
    return first, last


def usable_read_len(template: str, end_pos: int, strand: str, L: int,
                    circular: bool, dead: int, read: int) -> int:
    """How many callable bases a read gives, after a long homopolymer run
    cuts it short."""
    stop = _run_cut(template, end_pos, strand, L, circular, dead, read)
    if stop is None:
        return read
    got = (stop - (end_pos + dead)) if strand == "+" else ((end_pos - dead) - stop)
    return max(0, min(read, got))


def _run_cut(template: str, end_pos: int, strand: str, L: int, circular: bool,
             dead: int, read: int) -> int | None:
    """The last callable base when a long homopolymer sits in the read."""
    if strand == "+":
        a, b = end_pos, end_pos + dead + read
    else:
        a, b = end_pos - dead - read - 1, end_pos - 1
    window = _slice(template, a, b, circular)
    if window is None:
        return None
    if strand == "-":
        window = window[::-1]
    runs = _homopolymer_runs(window, RUN_STOPS_READ)
    if not runs:
        return None
    off = runs[0][0] - 1                      # 0-based offset of the run
    return (a + off) if strand == "+" else (b - off)


def _slice(seq: str, a: int, b: int, circular: bool) -> str | None:
    """seq[a:b] in 0-based-ish coordinates, wrapping when circular."""
    L = len(seq)
    if circular:
        a, b = a % L, b
        n = max(0, b - (a if b >= a else a - L))
        return "".join(seq[(a + i) % L] for i in range(max(0, min(n, L))))
    a, b = max(0, a), min(L, b)
    return seq[a:b] if b > a else None


# --------------------------------------------------------------------------
# Scoring one candidate primer
# --------------------------------------------------------------------------
def score_primer(seq: str, template: str, circular: bool) -> tuple:
    """(score, warnings) for a candidate; higher is better, None if unusable."""
    w = []
    t = tm(seq)
    g = gc(seq)
    if not (TM_RANGE[0] - 3 <= t <= TM_RANGE[1] + 3):
        return None, [f"Tm {t} °C is outside 52-63 °C"]
    if not (GC_RANGE[0] <= g <= GC_RANGE[1]):
        return None, [f"GC {g}% is outside 40-60%"]
    if longest_run(seq) > MAX_HOMOPOLYMER:
        return None, ["the primer contains a long run of one base"]
    anchor = seq[-14:]
    n = _count_sites(template, anchor, circular)
    if n != 1:
        return None, [f"its 3' end occurs {n} times in the template"]
    s = 100.0
    s -= abs(t - TM_IDEAL) * 3.0
    if not (GC_IDEAL[0] <= g <= GC_IDEAL[1]):
        s -= 4.0
    if seq[-1].upper() not in "GC":
        s -= 6.0
        w.append("no G or C at the 3' end")
    hp = hairpin_dg(seq)
    if hp < -2.0:
        s += hp * 2.0
        w.append(f"can form a hairpin ({hp} kcal/mol)")
    sd = self_dimer_dg(seq)
    if sd < -6.0:
        s += (sd + 6.0)
        w.append(f"can self-dimerise ({sd} kcal/mol)")
    if longest_run(seq) == MAX_HOMOPOLYMER:
        s -= 3.0
    return round(s, 1), w


def best_primer_near(template: str, want_end: int, strand: str, circular: bool,
                     window: int = SEARCH_WINDOW, used: set | None = None):
    """The best primer whose 3' base sits near want_end (1-based).

    The search walks outwards from the ideal position, so a primer that
    reads from exactly where it is needed wins over one further away.
    """
    L = len(template)
    used = used or set()
    best = None
    for off in sorted(range(-window, window + 1), key=abs):
        end = want_end + off
        if not circular and not (1 <= end <= L):
            continue
        for ln in range(LEN_RANGE[0], LEN_RANGE[1] + 1):
            if strand == "+":
                a, b = end - ln, end
            else:
                a, b = end - 1, end - 1 + ln
            if not circular and (a < 0 or b > L):
                continue
            seq = _slice(template, a, b, circular)
            if not seq or len(seq) != ln or set(seq.upper()) - set("ACGT"):
                continue
            if strand == "-":
                seq = rc(seq)
            if seq in used:
                continue
            sc, w = score_primer(seq, template, circular)
            if sc is None:
                continue
            # a primer placed earlier than ideal only overlaps its
            # neighbour more; one placed later leaves a gap, so lateness
            # costs much more
            late = off > 0 if strand == "+" else off < 0
            sc -= abs(off) * (0.3 if late else 0.05)
            if best is None or sc > best[0]:
                start = (a % L) + 1 if strand == "+" else (b - 1) % L + 1
                end_pos = (end - 1) % L + 1
                best = (sc, seq, start, end_pos, w)
    return best


# --------------------------------------------------------------------------
# Existing priming sites on a vector
# --------------------------------------------------------------------------
def vector_primers(p: dict, template: str, circular: bool) -> list[Primer]:
    out = []
    for u in p.get("universal_sites", []) or []:
        seq = u["seq"] if u["strand"] == "+" else rc(u["seq"])
        # where its 3' base sits on the template
        end = u["end"] if u["strand"] == "+" else u["start"]
        pr = Primer(name=u["name"], seq=u["seq"], strand=u["strand"],
                    start=u["start"] if u["strand"] == "+" else u["end"],
                    end=end, tm=tm(u["seq"]), gc=gc(u["seq"]),
                    source="standard primer on the vector")
        if _count_sites(template, u["seq"][-14:], circular) != 1:
            pr.warnings.append("this site occurs more than once in the "
                               "template")
        out.append(pr)
    return out


# --------------------------------------------------------------------------
# Planning a walk
# --------------------------------------------------------------------------
def _to_offset(pos: int, r0: int, L: int) -> int:
    """Position on the template -> how far it is into the region."""
    return (pos - r0) % L


def _to_pos(off: int, r0: int, L: int) -> int:
    return ((r0 - 1 + off) % L) + 1


def plan_strand(template: str, circular: bool, r0: int, n: int, strand: str,
                available: list, dead: int, read: int, overlap: int,
                used: set, say) -> tuple:
    """Cover the region with reads on one strand.

    `covered` is how much of the region is read so far: offsets [0, covered)
    on the forward walk, [covered, n) on the reverse one. Each new read is
    asked to start `overlap` bases before the end of the last, so
    neighbouring reads agree over a stretch.
    """
    L = len(template)
    chosen, gaps = [], []
    covered = 0 if strand == "+" else n
    guard = 0
    while guard < 200:
        guard += 1
        if strand == "+" and covered >= n:
            break
        if strand == "-" and covered <= 0:
            break
        # where the next read should begin (forward) or end (reverse)
        if strand == "+":
            need = max(0, covered - overlap) if covered else 0
        else:
            need = min(n - 1, covered - 1 + overlap) if covered < n else n - 1

        expect = (need - dead - 1) if strand == "+" else (need + dead + 1)

        def span_of(end_pos):
            """(first pos, last pos, first offset, last offset) of the read.

            Offsets are unwrapped: a read that crosses the origin of a
            circular template keeps going past the end, or starts below
            zero, instead of jumping back.
            """
            e = _to_offset(end_pos, r0, L)
            if circular:
                # on a whole plasmid every offset is also "one lap back":
                # take the reading closest to where the walk wants it
                e = min((e - L, e, e + L), key=lambda x: abs(x - expect))
            rl = usable_read_len(template, end_pos, strand, L, circular,
                                 dead, read)
            if strand == "+":
                fo, to = e + dead + 1, e + dead + rl
            else:
                fo, to = e - dead - rl, e - dead - 1
            if not circular:
                fo, to = max(0, fo), min(n - 1, to)
            return _to_pos(fo, r0, L), _to_pos(to, r0, L), fo, to

        # a primer the lab already has, if one reads from here
        ready = None
        for pr in available:
            if pr.strand != strand or pr in chosen:
                continue
            f, t, fo, to = span_of(pr.end)
            if strand == "+" and fo <= need and to >= covered:
                if ready is None or to > ready[1]:
                    ready = (pr, to, fo, f, t)
            if strand == "-" and to >= need and fo < covered:
                if ready is None or fo < ready[2]:
                    ready = (pr, to, fo, f, t)
        if ready is not None:
            pr, to, fo, f, t = ready
            pr.read_from, pr.read_to = f, t
            chosen.append(pr)
            covered = min(to + 1, n) if strand == "+" else max(fo, 0)
            continue

        want_off = (need - dead - 1) if strand == "+" else (need + dead + 1)
        if not circular:
            want_off = min(max(want_off, 0), n - 1)
        want_end = _to_pos(want_off, r0, L)
        got = best_primer_near(template, want_end, strand, circular, used=used)
        if got is None:
            where = _to_pos(covered if strand == "+" else 0, r0, L)
            gaps.append({"from": where,
                         "to": _to_pos((covered + read) % max(n, 1)
                                       if strand == "+" else max(covered - 1, 0),
                                       r0, L),
                         "why": "no primer meeting the rules binds uniquely "
                                "near here"})
            covered = min(covered + read, n) if strand == "+" else max(covered - read, 0)
            continue
        sc, seq, start_pos, end_pos, w = got
        f, t, fo, to = span_of(end_pos)
        pr = Primer(name="", seq=seq, strand=strand, start=start_pos,
                    end=end_pos, tm=tm(seq), gc=gc(seq), read_from=f,
                    read_to=t, warnings=list(w))
        used.add(seq)
        chosen.append(pr)
        new_covered = min(to + 1, n) if strand == "+" else max(fo, 0)
        progressed = (new_covered > covered) if strand == "+" else (new_covered < covered)
        if not progressed:
            a = _to_pos(covered if strand == "+" else 0, r0, L)
            b = _to_pos(n - 1 if strand == "+" else max(covered - 1, 0), r0, L)
            gaps.append({"from": a, "to": b,
                         "why": "the walk could not get past this point"})
            break
        covered = new_covered
    return chosen, gaps


def plan(template: str, circular: bool = True, region: tuple | None = None,
         both_strands: bool = True, plasmid: dict | None = None,
         dead: int = DEAD_ZONE, read: int = READ_GOOD,
         overlap: int = MIN_OVERLAP, use_vector_primers: bool = True,
         say=None) -> dict:
    """A set of primers whose reads cover the region, on one or both strands."""
    say = say or (lambda *_: None)
    L = len(template)
    if region:
        r0, r1 = region
        n = ((r1 - r0) % L) + 1 if circular else (r1 - r0 + 1)
    else:
        r0, n = 1, L
    say(f"  covering {n} bp with {read} bp reads "
        f"({dead} bp after each primer is not reliable, "
        f"{overlap} bp overlap between reads)")
    available = []
    if use_vector_primers and plasmid is not None:
        available = vector_primers(plasmid, template, circular)
        if available:
            say("  standard primers on this vector: "
                + ", ".join(sorted({p.name for p in available})))
    used: set = set()
    out: dict = {"forward": [], "reverse": [], "gaps": []}
    strands = ["+", "-"] if both_strands else ["+"]
    for st in strands:
        chosen, gaps = plan_strand(template, circular, r0, n, st, available,
                                   dead, read, overlap, used, say)
        key = "forward" if st == "+" else "reverse"
        i = 0
        for p in chosen:
            if not p.name:
                i += 1
                p.name = f"seq_{'F' if st == '+' else 'R'}{i}"
        out[key] = chosen
        out["gaps"] += gaps
    both = out["forward"] + out["reverse"]
    new = [p for p in both if p.source == "designed"]
    say(f"  {len(both)} primers ({len(new)} to order, "
        f"{len(both) - len(new)} already standard)")
    out.update({"region": (r0, _to_pos(n - 1, r0, L)), "length": n,
                "circular": circular, "read": read, "dead": dead,
                "overlap": overlap, "template_len": L})
    out["coverage"] = coverage_summary(out)
    out["notes"] = _edge_notes(out, circular, strands, dead)
    return out


def _edge_notes(res: dict, circular: bool, strands: list, dead: int) -> list:
    """Why the ends of a linear template may be uncovered.

    A forward primer needs room to sit before the sequence it reads, so on a
    linear template the first bases cannot be reached from that strand at
    all; the same goes for the last bases from the reverse strand.
    """
    if circular:
        return []
    notes = []
    edge = dead + LEN_RANGE[1]
    holes = res["coverage"]["holes"]
    n = res["length"]
    for h in holes:
        at_start = h["from"] <= res["region"][0] + edge
        at_end = h["to"] >= res["region"][0] + n - 1 - edge
        if at_start and "+" in strands:
            notes.append(
                f"the first {h['length']} bases cannot be read with a forward "
                "primer: it would have to sit before the sequence starts. "
                + ("Read them from the reverse strand"
                   if "-" in strands else "Add the reverse strand")
                + ", or prime from the vector either side.")
        elif at_end and "-" in strands:
            notes.append(
                f"the last {h['length']} bases cannot be read with a reverse "
                "primer, for the same reason at the other end.")
    return notes


def coverage_summary(res: dict) -> dict:
    """How much of the region each strand covers, and where the holes are."""
    L, r0, n = res["template_len"], res["region"][0], res["length"]
    cov = {"forward": [False] * n, "reverse": [False] * n}
    for key in ("forward", "reverse"):
        for p in res[key]:
            f = _to_offset(p.read_from, r0, L)
            t = _to_offset(p.read_to, r0, L)
            if t < f:                       # the read crosses the origin
                for i in list(range(f, n)) + list(range(0, t + 1)):
                    cov[key][i] = True
                continue
            for i in range(max(0, f), min(n, t + 1)):
                cov[key][i] = True
    both = [a and b for a, b in zip(cov["forward"], cov["reverse"])]
    either = [a or b for a, b in zip(cov["forward"], cov["reverse"])]
    holes = []
    start = None
    for i, ok in enumerate(either + [True]):
        if not ok and start is None:
            start = i
        elif ok and start is not None:
            holes.append({"from": _to_pos(start, r0, L),
                          "to": _to_pos(i - 1, r0, L), "length": i - start})
            start = None
    return {"forward_pct": round(100 * sum(cov["forward"]) / n, 1),
            "reverse_pct": round(100 * sum(cov["reverse"]) / n, 1),
            "either_pct": round(100 * sum(either) / n, 1),
            "both_pct": round(100 * sum(both) / n, 1),
            "holes": holes}
