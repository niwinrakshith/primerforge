"""Aim primers at the bases where relatives differ.

Plain design puts primers on the most conserved stretches of the target.
For a gene conserved across a whole genus (18S in Plasmodium), those
stretches are conserved in the relatives too, and every primer cross-reacts.

Here the same gene is found in every non-target genome, aligned against the
target consensus, and each Primer3 candidate is judged by whether the
relatives' sequence differs from it where it matters:

  * a difference in the last 5 nt of a primer's 3' end stops extension
  * 4 or more differences anywhere in a primer also stop it
  * for qPCR, 3 or more differences in the probe stop the signal

A relative is blocked if, in every copy of the gene it carries, at least one
of those holds. Candidates that block the most relatives go on to the full
in-silico PCR, which has the final say.
"""
from __future__ import annotations

from collections import Counter
from pathlib import Path

from . import genes
from .degenerate import IUPAC, _oligo_bases, _oligo_span

PROTECT_3P = 5
PRIMER_MAX_DIFF = 4
PROBE_MAX_DIFF = 3


def homolog_rows(consensus: str, exclude: dict, workdir: Path,
                 per_record: bool = False) -> list:
    """[(unit, row)]: each non-target copy of the gene, over the target
    consensus positions ('-' where the relative has nothing there)."""
    if not exclude:
        return []
    workdir = Path(workdir)
    col = genes.collect_copies(consensus, exclude, workdir, min_cov=0.5,
                               min_ident=65.0, per_record=per_record)
    copies = col["copies"]
    if not copies:
        return []
    distinct = list(Counter(c["seq"] for c in copies))
    names = {"cons": consensus}
    names.update({f"h{i}": s for i, s in enumerate(distinct)})
    aligned = genes.align(names, workdir / "align")
    cols = [i for i, b in enumerate(aligned["cons"]) if b != "-"]
    row_of = {s: "".join(aligned[f"h{i}"][c] for c in cols)
              for i, s in enumerate(distinct)}
    return [(c["unit"], row_of[c["seq"]]) for c in copies]


def _diffs(seq: str, site: str) -> list[int]:
    """Oligo positions where the site does not match (gaps count)."""
    return [i for i, (a, b) in enumerate(zip(seq.upper(), site))
            if b not in IUPAC.get(a, a)]


def copy_blocked(pset: dict, row: str) -> bool:
    for role in ("forward", "reverse", "probe"):
        o = pset.get(role)
        if not o:
            continue
        lo, hi = _oligo_span(role, o)
        site = _oligo_bases(row, role, lo, hi)
        if len(site) != len(o["seq"]):
            return True
        d = _diffs(o["seq"], site)
        if role == "probe":
            if len(d) >= PROBE_MAX_DIFF:
                return True
        elif len(d) >= PRIMER_MAX_DIFF or any(i >= len(o["seq"]) - PROTECT_3P for i in d):
            return True
    return False


def blocked_units(pset: dict, nt_rows: list) -> tuple[set, set]:
    """(blocked, open) non-target units for one candidate set."""
    by_unit: dict = {}
    for unit, row in nt_rows:
        by_unit.setdefault(unit, []).append(row)
    blocked, open_ = set(), set()
    for unit, rows in by_unit.items():
        if all(copy_blocked(pset, r) for r in rows):
            blocked.add(unit)
        else:
            open_.add(unit)
    return blocked, open_


def rank(sets: list, nt_rows: list) -> list:
    """Candidates ordered by relatives blocked, then Primer3 penalty."""
    scored = []
    for ps in sets:
        b, o = blocked_units(ps, nt_rows)
        scored.append((len(b), -ps["pair"]["penalty"], ps, o))
    scored.sort(key=lambda x: (x[0], x[1]), reverse=True)
    return [(ps, n, o) for n, _, ps, o in scored]


def discriminating_positions(consensus: str, nt_rows: list) -> list[float]:
    """Per consensus position: share of non-target units whose every copy
    differs there. Shown in the report as where relatives can be told apart."""
    by_unit: dict = {}
    for unit, row in nt_rows:
        by_unit.setdefault(unit, []).append(row)
    n = len(by_unit) or 1
    out = []
    for i, b in enumerate(consensus):
        k = sum(1 for rows in by_unit.values()
                if all(r[i] != b for r in rows))
        out.append(round(k / n, 3))
    return out
