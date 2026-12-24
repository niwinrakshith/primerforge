"""Runs you can find again.

Every design is written to its own dated folder, which is fine on the
day and useless three months later. This gives a run a name, files it
under a project, and makes the collection searchable: by organism, by
gene, by variant, by plasmid, or by a primer sequence you have on a tube
and can no longer place.

The store is a single index file beside the runs. It is rebuilt from the
runs themselves whenever it is missing or behind, so deleting it loses
nothing but the names people typed.
"""
from __future__ import annotations

import json
import re
import shutil
import time
from dataclasses import dataclass, field
from pathlib import Path

INDEX = "index.json"
VERSION = 1


# --------------------------------------------------------------------------
# What a run looks like once it is filed
# --------------------------------------------------------------------------
@dataclass
class Entry:
    run_id: str                      # the folder name, which is its date
    kind: str = "design"
    title: str = ""                  # what it is, in a line
    name: str = ""                   # what the person called it
    project: str = ""
    organism: str = ""
    target: str = ""                 # gene, variant, plasmid or group
    mode: str = ""
    asked: str = ""
    when: str = ""
    ok: bool = True
    oligos: list = field(default_factory=list)   # sequences, for searching
    headline: str = ""               # the one number worth seeing in a list
    tags: list = field(default_factory=list)
    starred: bool = False

    def as_dict(self) -> dict:
        return {k: getattr(self, k) for k in
                ("run_id", "kind", "title", "name", "project", "organism",
                 "target", "mode", "asked", "when", "ok", "oligos",
                 "headline", "tags", "starred")}

    @property
    def label(self) -> str:
        return self.name or self.title or self.run_id

    def haystack(self) -> str:
        """The words a search matches. The oligo sequences are left out:
        every three-letter word is a substring of some primer, so a
        search for "cat" would hit half the store. Sequences are matched
        on their own path instead."""
        parts = [self.run_id, self.kind, self.title, self.name,
                 self.project, self.organism, self.target,
                 self.mode, self.asked, self.headline, *self.tags]
        return " ".join(_text(x) for x in parts).lower()


# --------------------------------------------------------------------------
# Reading a finished run
# --------------------------------------------------------------------------
def _text(x) -> str:
    """Any indexed field as plain text. Older runs sometimes hold a dict
    (a gene record) where the index expects a name."""
    if x is None:
        return ""
    if isinstance(x, str):
        return x
    if isinstance(x, dict):
        for k in ("name", "symbol", "gene", "label", "id"):
            if isinstance(x.get(k), str) and x[k]:
                return x[k]
        return ""
    return str(x)


def describe(out: dict) -> dict:
    """The few fields worth indexing, pulled from any kind of run."""
    kind = out.get("kind") or "design"
    organism = out.get("organism") or out.get("group") or ""
    target, title, headline = "", "", ""
    try:
        if kind == "snp":
            v = out.get("variant") or {}
            target = v.get("name", "")
            title = f"{target} {v.get('ref','')}>{v.get('alt','')}".strip()
            if v.get("gene"):
                title += f" in {v['gene']}"
            fmt = out.get("recommended") or ""
            headline = {"tetra": "tetra-primer ARMS", "simple": "two tubes",
                        "qpcr": "allele-specific qPCR"}.get(fmt, fmt)
        elif kind == "mutate":
            pl = out.get("plasmid") or {}
            target = pl.get("name", "")
            labels = [r.get("label", "") for r in out.get("results") or []]
            title = ", ".join(labels[:3]) + (" in " + target if target
                                             else "")
            headline = f"{len(labels)} edit" + ("s" if len(labels) != 1
                                                else "")
        elif kind == "barcode":
            target = out.get("marker", "")
            title = f"{organism} {target}".strip()
            best = out.get("best") or {}
            if best:
                headline = (f"{best['pair']['name']} covers "
                            f"{best['strict']['pct']}%")
        elif kind == "walk":
            pl = out.get("plasmid") or {}
            target = pl.get("name") or out.get("template") or ""
            title = f"sequencing walk, {target}".strip(", ")
            w = out.get("walk") or {}
            cov = w.get("coverage") or {}
            pct = cov.get("both_pct", cov.get("either_pct"))
            if pct is not None:
                headline = f"{pct}% covered on both strands"
        else:
            # the template line can be a paragraph; its first clause says
            # what the design is against, and that is the title
            tpl = (out.get("template") or "").split(",")[0].split(" \u2014 ")[0]
            target = out.get("gene") or tpl
            title = (f"{organism} {tpl}".strip()
                     if tpl and not tpl.startswith(organism) else tpl
                     or organism)
            rs = out.get("results") or []
            if rs:
                ev = rs[0].get("evaluation") or {}
                if ev.get("inclusivity_pct") is not None:
                    headline = f"{ev['inclusivity_pct']}% of targets"
    except Exception:                                         # noqa: BLE001
        pass
    if not title:
        title = organism or kind
    organism, target, title, headline = (_text(organism), _text(target),
                                         _text(title), _text(headline))
    return {"kind": kind, "organism": organism, "target": target,
            "title": title, "headline": headline,
            "mode": out.get("mode") or ""}


def oligos_of(out: dict) -> list:
    """Primer sequences, so a tube in the freezer can be traced back."""
    from .order import collect
    try:
        return [o.seq for o in collect(out)][:24]
    except Exception:                                         # noqa: BLE001
        return []


def entry_from(out: dict, run_id: str | None = None) -> Entry:
    d = describe(out)
    info = out.get("run") or {}
    rid = run_id or Path(out.get("run_dir", "")).name or ""
    return Entry(run_id=rid, kind=d["kind"], title=d["title"],
                 organism=d["organism"], target=d["target"], mode=d["mode"],
                 asked=info.get("asked") or "", when=info.get("when") or "",
                 ok=bool(out.get("ok")), oligos=oligos_of(out),
                 headline=d["headline"])


# --------------------------------------------------------------------------
# The store
# --------------------------------------------------------------------------
class Store:
    """The index of every run under one folder."""

    def __init__(self, root="runs"):
        self.root = Path(root)
        self.path = self.root / INDEX
        self.entries: dict = {}
        self.load()

    # ---- reading and writing
    def load(self) -> None:
        self.entries = {}
        if self.path.exists():
            try:
                doc = json.loads(self.path.read_text())
                for row in doc.get("runs") or []:
                    e = Entry(**{k: v for k, v in row.items()
                                 if k in Entry.__annotations__})
                    self.entries[e.run_id] = e
            except Exception:                                 # noqa: BLE001
                self.entries = {}
        self.refresh()

    def save(self) -> None:
        self.root.mkdir(parents=True, exist_ok=True)
        doc = {"version": VERSION, "saved": time.strftime("%Y-%m-%d %H:%M"),
               "runs": [e.as_dict() for e in self.sorted()]}
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(doc, indent=1))
        tmp.replace(self.path)

    def refresh(self) -> int:
        """Pick up runs the index has not seen, and drop ones deleted.

        The runs are the record; the index only remembers the names and
        projects people typed, so it can always be rebuilt from them.
        """
        if not self.root.exists():
            return 0
        found = 0
        on_disk = set()
        for folder in sorted(self.root.glob("*/")):
            rid = folder.name
            on_disk.add(rid)
            if rid in self.entries:
                continue
            result = folder / "result.json"
            if not result.exists():
                continue
            try:
                out = json.loads(result.read_text())
            except Exception:                                 # noqa: BLE001
                continue
            e = entry_from(out, rid)
            if not e.when:
                e.when = _when_of(rid)
            self.entries[rid] = e
            found += 1
        for rid in list(self.entries):
            if rid not in on_disk:
                del self.entries[rid]
        return found

    # ---- looking at it
    def sorted(self, newest_first: bool = True) -> list:
        return sorted(self.entries.values(), key=lambda e: e.run_id,
                      reverse=newest_first)

    def get(self, run_id: str) -> Entry | None:
        return self.entries.get(run_id)

    def result(self, run_id: str) -> dict | None:
        p = self.root / run_id / "result.json"
        if not p.exists():
            return None
        try:
            return json.loads(p.read_text())
        except Exception:                                     # noqa: BLE001
            return None

    def projects(self) -> dict:
        """Project name -> its runs, newest first. '' is everything
        unfiled."""
        out: dict = {}
        for e in self.sorted():
            out.setdefault(e.project, []).append(e)
        return out

    # ---- changing it
    def label(self, run_id: str, name: str | None = None,
              project: str | None = None, tags: list | None = None,
              starred: bool | None = None) -> Entry | None:
        e = self.entries.get(run_id)
        if not e:
            return None
        if name is not None:
            e.name = name.strip()
        if project is not None:
            e.project = project.strip()
        if tags is not None:
            e.tags = [t.strip() for t in tags if t.strip()]
        if starred is not None:
            e.starred = bool(starred)
        self.save()
        return e

    def forget(self, run_id: str, delete_files: bool = False) -> bool:
        """Drop a run. The files stay unless asked for explicitly."""
        if run_id not in self.entries:
            return False
        del self.entries[run_id]
        if delete_files:
            shutil.rmtree(self.root / run_id, ignore_errors=True)
        self.save()
        return True


def _when_of(run_id: str) -> str:
    m = re.fullmatch(r"(\d{4})(\d{2})(\d{2})-(\d{2})(\d{2})(\d{2})", run_id)
    if not m:
        return ""
    y, mo, d, h, mi, _ = m.groups()
    return f"{y}-{mo}-{d} {h}:{mi}"


# --------------------------------------------------------------------------
# Finding one again
# --------------------------------------------------------------------------
SEQ = re.compile(r"^[ACGTRYKMSWBDHVNI]{10,}$", re.I)


def _norm(seq: str) -> str:
    return re.sub(r"[^ACGTRYKMSWBDHVNI]", "", seq.upper())


def rc(seq: str) -> str:
    pairs = {"A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R",
             "K": "M", "M": "K", "S": "S", "W": "W", "B": "V", "V": "B",
             "D": "H", "H": "D", "N": "N", "I": "I"}
    return "".join(pairs.get(c, c) for c in reversed(seq.upper()))


def search(store: "Store", query: str = "", kind: str = "",
           project: str = "", starred: bool = False,
           limit: int = 50) -> list:
    """Runs matching a query, newest first.

    A query that looks like a sequence is matched against the primers
    themselves, either strand, so a tube with a label nobody can read
    still leads back to the run that designed it. Anything else is
    matched word by word, and every word has to appear somewhere.
    """
    q = (query or "").strip()
    rows = store.sorted()
    if kind:
        rows = [e for e in rows if e.kind == kind]
    if project:
        rows = [e for e in rows if e.project == project]
    if starred:
        rows = [e for e in rows if e.starred]
    if not q:
        return rows[:limit]
    if SEQ.fullmatch(_norm(q)) and len(_norm(q)) >= 10:
        want = _norm(q)
        other = rc(want)
        hits = []
        for e in rows:
            for seq in e.oligos:
                if want in seq or other in seq or seq in want:
                    hits.append(e)
                    break
        return hits[:limit]
    words = [w for w in re.split(r"\s+", q.lower()) if w]
    out = []
    for e in rows:
        hay = e.haystack()
        if all(w in hay for w in words):
            out.append(e)
    return out[:limit]


# --------------------------------------------------------------------------
# Two runs, side by side
# --------------------------------------------------------------------------
def _oligo_rows(out: dict) -> dict:
    """name -> the oligo, as ordered."""
    from .order import for_order
    try:
        return {o.name: o for o in for_order(out)}
    except Exception:                                         # noqa: BLE001
        return {}


def _numbers(out: dict) -> dict:
    """The figures worth comparing between two runs of the same kind."""
    kind = out.get("kind") or "design"
    got: dict = {}
    try:
        if kind == "snp":
            fmt = out.get("recommended")
            got["format"] = fmt
            a = (out.get("assays") or {}).get(fmt) or {}
            for k, v in (a.get("sizes") or {}).items():
                got[f"{k} product (bp)"] = v
            sv = (out.get("survey") or {}).get(fmt) or {}
            if sv.get("n_found"):
                got["genomes called right"] = (f"{sv['n_agree']}/"
                                               f"{sv['n_found']}")
        elif kind == "mutate":
            got["plasmid length (bp)"] = (out.get("plasmid")
                                          or {}).get("length")
            for r in out.get("results") or []:
                m = r.get("recommended")
                got[f"{r.get('label')} layout"] = m
                d = (r.get("by_method") or {}).get(m) or {}
                got[f"{r.get('label')} product (bp)"] = (
                    d.get("check") or {}).get("product_len")
        elif kind == "barcode":
            got["sequences tested"] = out.get("n_sequences")
            for r in out.get("published") or []:
                got[r["pair"]["name"] + " covers (%)"] = r["strict"]["pct"]
        elif kind == "walk":
            w = out.get("walk") or {}
            cov = w.get("coverage") or {}
            got["covered both strands (%)"] = cov.get("both_pct")
            got["covered either strand (%)"] = cov.get("either_pct")
            got["primers"] = len(w.get("forward") or []) + \
                len(w.get("reverse") or [])
        else:
            rs = out.get("results") or []
            if rs:
                ev = rs[0].get("evaluation") or {}
                got["inclusivity (%)"] = ev.get("inclusivity_pct")
                got["non-target hits"] = ev.get("nontarget_hits")
                s = rs[0].get("set") or {}
                got["amplicon (bp)"] = (s.get("pair")
                                        or {}).get("amplicon_len")
            got["genomes tested"] = out.get("n_include")
    except Exception:                                         # noqa: BLE001
        pass
    return {k: v for k, v in got.items() if v is not None}


def compare(a: dict, b: dict) -> dict:
    """What changed between two runs.

    Oligos are matched by sequence, not by name, because a name is
    regenerated every run and a sequence is the thing you ordered.
    """
    ao, bo = _oligo_rows(a), _oligo_rows(b)
    a_by_seq = {o.seq: o for o in ao.values()}
    b_by_seq = {o.seq: o for o in bo.values()}
    same = sorted(set(a_by_seq) & set(b_by_seq))
    only_a = sorted(set(a_by_seq) - set(b_by_seq))
    only_b = sorted(set(b_by_seq) - set(a_by_seq))

    an, bn = _numbers(a), _numbers(b)
    numbers = []
    for key in list(dict.fromkeys(list(an) + list(bn))):
        va, vb = an.get(key), bn.get(key)
        delta = None
        if isinstance(va, (int, float)) and isinstance(vb, (int, float)):
            delta = round(vb - va, 2)
        numbers.append({"what": key, "a": va, "b": vb, "delta": delta,
                        "changed": va != vb})

    sa = ((a.get("run") or {}).get("settings") or {})
    sb = ((b.get("run") or {}).get("settings") or {})
    settings = [{"what": k, "a": sa.get(k), "b": sb.get(k)}
                for k in dict.fromkeys(list(sa) + list(sb))
                if sa.get(k) != sb.get(k)]

    return {
        "same_kind": (a.get("kind") or "") == (b.get("kind") or ""),
        "kind_a": a.get("kind") or "design", "kind_b": b.get("kind")
        or "design",
        "shared_oligos": [{"name_a": a_by_seq[s].name,
                           "name_b": b_by_seq[s].name, "seq": s,
                           "renamed": a_by_seq[s].name != b_by_seq[s].name}
                          for s in same],
        "only_a": [{"name": a_by_seq[s].name, "seq": s} for s in only_a],
        "only_b": [{"name": b_by_seq[s].name, "seq": s} for s in only_b],
        "numbers": numbers,
        "settings": settings,
        "asked_a": ((a.get("run") or {}).get("asked") or ""),
        "asked_b": ((b.get("run") or {}).get("asked") or ""),
        "verdict": _verdict(same, only_a, only_b, numbers),
    }


def _verdict(same, only_a, only_b, numbers) -> str:
    """One sentence saying whether this is the same design."""
    changed = [n for n in numbers if n["changed"]]
    if not only_a and not only_b:
        if not changed:
            return ("The same oligos and the same numbers: these two runs "
                    "agree completely.")
        return (f"The same oligos, but {len(changed)} figure"
                f"{'s' if len(changed) != 1 else ''} moved - the design is "
                "unchanged and what it was measured against is not.")
    if not same:
        return ("No oligo is shared: these are two different designs, not "
                "two versions of one.")
    return (f"{len(same)} oligo{'s' if len(same) != 1 else ''} in common, "
            f"{len(only_a)} only in the first and {len(only_b)} only in "
            "the second.")


# --------------------------------------------------------------------------
# Handing a project to someone
# --------------------------------------------------------------------------
def _safe(text: str, fallback: str = "run") -> str:
    out = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text or "")).strip("_")
    return (out or fallback)[:60]


def export(store: "Store", project: str, folder, every: bool = False):
    """Write a project out as one folder: a report and an order sheet per
    run, the results themselves, and a contents page tying them together.
    """
    from . import order as _order
    from . import report as _report
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    rows = (store.sorted() if every
            else [e for e in store.sorted() if e.project == project])
    if not rows:
        return {"ok": False, "folder": str(folder),
                "reason": f"no runs are filed under {project!r}"}
    written, failed = [], []
    all_oligos: list = []
    for e in rows:
        out = store.result(e.run_id)
        if not out:
            failed.append({"run": e.run_id, "why": "its result is missing"})
            continue
        if not (out.get("protocol") or {}).get("oligos"):
            # runs made before the protocol existed still get one here
            try:
                out["protocol"] = _order.protocol(out)
            except Exception:                                 # noqa: BLE001
                pass
        stem = _safe(f"{e.run_id}_{e.name or e.title}")
        sub = folder / stem
        sub.mkdir(parents=True, exist_ok=True)
        (sub / "result.json").write_text(json.dumps(out, indent=1,
                                                    default=str))
        note = ""
        try:
            paths = _report.write_report(out, sub, "report")
        except Exception as exc:                              # noqa: BLE001
            # one report writer failing must not lose the run: the
            # result and the oligos still go out, with the reason
            paths = {}
            note = f"the report could not be built: {str(exc)[:100]}"
            try:
                paths["order"] = _report.order_csv(
                    out, sub / "report_order.csv",
                    (out.get("protocol") or {}).get("supplier", "idt"))
            except Exception:                                 # noqa: BLE001
                pass
            failed.append({"run": e.run_id, "why": note})
        files = sorted(p.name for p in paths.values())
        written.append({"run": e.run_id, "folder": stem, "label": e.label,
                        "kind": e.kind, "headline": e.headline,
                        "files": files + ["result.json"], "note": note})
        try:
            for o in _order.for_order(out):
                o.name = f"{stem[:18]}_{o.name}"
                all_oligos.append(o)
        except Exception:                                     # noqa: BLE001
            pass
    if all_oligos:
        _order.write_sheet(all_oligos, folder / "all_oligos.csv", "plain")
    index = folder / "index.html"
    index.write_text(_contents(project if not every else "every run",
                               written, failed, all_oligos))
    return {"ok": bool(written), "folder": str(folder), "runs": written,
            "failed": failed, "oligos": len(all_oligos),
            "index": str(index)}


def _contents(project: str, written: list, failed: list,
              oligos: list) -> str:
    import html as _html
    from .report import CSS
    e = _html.escape
    p = [f"<!DOCTYPE html><html><head><meta charset='utf-8'>"
         f"<meta name='viewport' content='width=device-width,"
         f"initial-scale=1'><title>{e(project)} - PrimerForge</title>"
         f"<style>{CSS}</style></head><body>"]
    p.append(f"<div class=head><h1>{e(project)}</h1>"
             f"<div class=meta>{len(written)} run"
             f"{'s' if len(written) != 1 else ''}"
             + (f", {len(oligos)} oligos in all" if oligos else "")
             + f" &middot; written {time.strftime('%Y-%m-%d %H:%M')}"
             "</div></div>")
    if oligos:
        p.append("<p><a href='all_oligos.csv'>all_oligos.csv</a> &mdash; "
                 "every oligo in this project, one table.</p>")
    p.append("<table><tr><th>Run</th><th>What</th><th>Result</th>"
             "<th>Files</th></tr>")
    for r in written:
        links = " &middot; ".join(
            f"<a href='{e(r['folder'])}/{e(f)}'>{e(f)}</a>"
            for f in r["files"])
        p.append(f"<tr><td class=meta>{e(r['run'])}</td>"
                 f"<td>{e(r['label'])}<br><span class=meta>{e(r['kind'])}"
                 "</span></td>"
                 f"<td>{e(r['headline'])}"
                 + (f"<br><span class=meta>{e(r['note'])}</span>"
                    if r.get("note") else "")
                 + f"</td><td>{links}</td></tr>")
    p.append("</table>")
    if failed:
        p.append("<h2>Reports that could not be built</h2>"
                 "<p class=meta>The result and the oligos of these runs "
                 "are still in their folders.</p><ul>")
        for f in failed:
            p.append(f"<li>{e(f['run'])}: {e(f['why'])}</li>")
        p.append("</ul>")
    p.append("<p class=note>Each folder holds the report, the order sheet "
             "and the raw result of one run. The reports open offline: "
             "nothing in them is fetched from the internet.</p>")
    p.append("</body></html>")
    return "".join(p)
