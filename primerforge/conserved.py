"""S3 path B: find a target region without being told a gene.

Whole-genome multiple alignment of hundreds of genomes is not viable on a
laptop. This does the same job as a BLAST problem instead:

  1. cut one anchor genome into overlapping windows
  2. keep windows present in nearly every target genome   (inclusivity)
  3. drop windows with any hit in the non-target genomes  (exclusivity)
  4. rank what survives

Runtime is minutes rather than hours, and it is the same answer a core-genome
alignment would give for the purpose of picking a primer site.
"""
from __future__ import annotations

import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from .ispcr import FIELDS
from .rules import Rules, template_gc


def _windows(seq: str, size: int, step: int, contig: str):
    n = len(seq)
    for s in range(0, max(1, n - size + 1), step):
        w = seq[s:s + size]
        if len(w) < size:
            break
        if w.count("N") > size * 0.02:
            continue
        yield f"{contig}:{s}", w


def _blast_windows(fa: Path, db: Path, perc_identity: float,
                   threads: int = 4) -> list[dict]:
    p = subprocess.run(
        ["blastn", "-task", "megablast", "-query", str(fa), "-db", str(db),
         "-outfmt", f"6 {FIELDS}", "-perc_identity", str(perc_identity),
         "-max_target_seqs", "5000", "-evalue", "1e-5",
         "-num_threads", str(threads)],
        check=True, capture_output=True, text=True)
    keys = FIELDS.split()
    out = []
    for line in p.stdout.splitlines():
        v = line.split("\t")
        if len(v) != len(keys):
            continue
        h = dict(zip(keys, v))
        h["pident"] = float(h["pident"])
        h["length"] = int(h["length"])
        h["qlen"] = int(h["qlen"])
        h["genome"] = h["sseqid"].split("|", 1)[0]
        out.append(h)
    return out


def find_regions(anchor_fasta: Path, target_db: Path, n_targets: int,
                 nontarget_db: Path | None, rules: Rules,
                 window: int = 400, step: int = 200,
                 min_presence: float = 0.95,
                 max_regions: int = 8,
                 progress=None) -> list[dict]:
    """Return candidate target regions, best first."""
    from .fetch import read_fasta

    say = progress or (lambda *_: None)
    contigs = read_fasta(anchor_fasta)
    with tempfile.TemporaryDirectory() as td:
        qfa = Path(td) / "windows.fna"
        wins: dict[str, str] = {}
        with open(qfa, "w") as fh:
            for cid, seq in contigs.items():
                for wid, w in _windows(seq.upper(), window, step, cid):
                    wins[wid] = w
                    fh.write(f">{wid}\n{w}\n")
        say(f"scanning {len(wins)} windows of {window} bp")
        if not wins:
            return []

        # ---- inclusivity: present in nearly every target genome
        hits = _blast_windows(qfa, target_db, perc_identity=95.0)
        present: dict[str, set] = defaultdict(set)
        ident: dict[str, list] = defaultdict(list)
        for h in hits:
            if h["length"] / h["qlen"] < 0.9:
                continue
            present[h["qseqid"]].add(h["genome"])
            ident[h["qseqid"]].append(h["pident"])
        need = max(1, int(round(min_presence * n_targets)))
        keep = {w for w, g in present.items() if len(g) >= need}
        say(f"{len(keep)} windows present in >= {need}/{n_targets} targets")
        if not keep:
            return []

        # ---- exclusivity: no hit in the non-targets
        excluded = set()
        nt_best: dict[str, float] = {}
        if nontarget_db is not None:
            kfa = Path(td) / "keep.fna"
            with open(kfa, "w") as fh:
                for w in keep:
                    fh.write(f">{w}\n{wins[w]}\n")
            nhits = _blast_windows(kfa, nontarget_db,
                                   perc_identity=rules.nontarget_warn_identity)
            for h in nhits:
                if h["length"] / h["qlen"] < 0.5:
                    continue
                excluded.add(h["qseqid"])
                nt_best[h["qseqid"]] = max(nt_best.get(h["qseqid"], 0.0),
                                           h["pident"])
            keep -= excluded
            say(f"{len(keep)} windows unique to the target "
                f"({len(excluded)} dropped for hitting a relative)")
        if not keep:
            return []

    # ---- rank: conservation first, then usable base composition
    out = []
    for w in keep:
        ids = ident[w]
        gc = template_gc(wins[w])
        conservation = sum(ids) / len(ids)
        gc_penalty = abs(gc - 50.0) / 50.0
        out.append({
            "id": w,
            "contig": w.rsplit(":", 1)[0],
            "start": int(w.rsplit(":", 1)[1]),
            "length": len(wins[w]),
            "sequence": wins[w],
            "present_in": len(present[w]),
            "of_targets": n_targets,
            "mean_identity": round(conservation, 2),
            "gc": round(gc, 1),
            "score": round(conservation - 8.0 * gc_penalty, 3),
        })
    out.sort(key=lambda r: -r["score"])

    # keep regions spread across the genome rather than ten overlapping windows
    chosen, used = [], []
    for r in out:
        if any(r["contig"] == c and abs(r["start"] - s) < window * 2
               for c, s in used):
            continue
        chosen.append(r)
        used.append((r["contig"], r["start"]))
        if len(chosen) >= max_regions:
            break
    return chosen
