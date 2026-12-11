"""S5: in-silico PCR by BLAST.

Primer3 only sees the template you gave it. This module is what catches a
primer that also binds somewhere else, and is the step that decides
inclusivity (does it hit every target?) and exclusivity (does it hit a
relative it shouldn't?).
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

from .rules import Rules

FIELDS = ("qseqid sseqid pident length mismatch gapopen qstart qend "
          "sstart send evalue bitscore qlen qseq sseq")


class BlastMissing(RuntimeError):
    pass


def require_blast() -> None:
    for exe in ("makeblastdb", "blastn"):
        if shutil.which(exe) is None:
            raise BlastMissing(
                f"{exe} not found on PATH.\n"
                "Install it with:  conda install -c bioconda blast\n"
                "or download NCBI BLAST+ from "
                "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/")


def build_db(fastas: dict[str, Path], workdir: Path, name: str,
             per_record: bool = False) -> tuple[Path, int]:
    """Concatenate sequences into one BLAST db and return (db, unit count).

    The unit is what inclusivity and exclusivity are counted in. For genomes
    that is the file: one assembly, many contigs, one unit. For a set of gene
    alleles it is the record: 98 NDM alleles are 98 units, and "amplifies 94
    of 98" is the number that matters. per_record switches between them.
    """
    workdir.mkdir(parents=True, exist_ok=True)
    combined = workdir / f"{name}.fna"
    units = set()
    with open(combined, "w") as out:
        for label, fa in fastas.items():
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        cid = line[1:].split()[0]
                        unit = cid if per_record else label
                        units.add(unit)
                        out.write(f">{unit}|{cid}\n")
                    else:
                        out.write(line)
    subprocess.run(
        ["makeblastdb", "-in", str(combined), "-dbtype", "nucl",
         "-out", str(workdir / name)],
        check=True, capture_output=True)
    return workdir / name, len(units)


def _blast(queries: dict[str, str], db: Path, rules: Rules) -> list[dict]:
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as q:
        for name, seq in queries.items():
            q.write(f">{name}\n{seq}\n")
        qpath = q.name
    try:
        p = subprocess.run(
            ["blastn", "-task", "blastn-short", "-query", qpath,
             "-db", str(db), "-outfmt", f"6 {FIELDS}",
             "-word_size", "7", "-evalue", "1000",
             "-max_target_seqs", "5000", "-dust", "no", "-soft_masking", "false",
             "-num_threads", "4"],
            check=True, capture_output=True, text=True)
    finally:
        Path(qpath).unlink(missing_ok=True)

    keys = FIELDS.split()
    hits = []
    for line in p.stdout.splitlines():
        v = line.split("\t")
        if len(v) != len(keys):
            continue
        h = dict(zip(keys, v))
        for k in ("pident", "evalue", "bitscore"):
            h[k] = float(h[k])
        for k in ("length", "mismatch", "gapopen", "qstart", "qend",
                  "sstart", "send", "qlen"):
            h[k] = int(h[k])
        h["genome"], _, h["contig"] = h["sseqid"].partition("|")
        h["plus"] = h["send"] > h["sstart"]
        hits.append(h)
    return hits


def _valid_binding(h: dict, rules: Rules, is_probe: bool = False) -> bool:
    """Does this alignment represent a real binding site?

    A primer only primes if its 3' end is matched: polymerase extends from
    there, so a terminal mismatch kills it even when the rest is perfect.

    A probe does not prime, it hybridises. Judging a probe by its 3' end is a
    category error — that end carries the quencher. A probe is called bound on
    identity and coverage alone.
    """
    if h["pident"] < rules.ispcr_min_identity:
        return False
    if is_probe:
        return (h["length"] / h["qlen"]) >= rules.ispcr_probe_min_coverage
    if h["length"] / h["qlen"] < rules.ispcr_min_coverage:
        return False
    # the 3' end of the query must be inside the alignment and match exactly
    if h["qend"] < h["qlen"]:
        return False
    w = rules.ispcr_3p_window
    if h["qseq"][-w:].upper() != h["sseq"][-w:].upper():
        return False
    return True


def amplicons(fwd: str, rev: str, db: Path, rules: Rules,
              probe: str | None = None) -> dict:
    """Find every product this primer pair would make in the database."""
    queries = {"F": fwd, "R": rev}
    if probe:
        queries["P"] = probe
    hits = [h for h in _blast(queries, db, rules)
            if _valid_binding(h, rules, is_probe=(h["qseqid"] == "P"))]

    by_contig: dict[tuple, dict[str, list]] = {}
    for h in hits:
        slot = by_contig.setdefault((h["genome"], h["contig"]),
                                    {"F": [], "R": [], "P": []})
        slot[h["qseqid"]].append(h)

    products = []
    for (genome, contig), slot in by_contig.items():
        for f in slot["F"] + [h for h in slot["R"] if h["plus"]]:
            if not f["plus"]:
                continue
            for r in slot["R"] + [h for h in slot["F"] if not h["plus"]]:
                if r["plus"]:
                    continue
                start, end = f["sstart"], r["sstart"]
                if end <= start:
                    continue
                size = end - start + 1
                if size > rules.ispcr_max_amplicon:
                    continue
                probe_ok = None
                if probe:
                    probe_ok = any(
                        min(p["sstart"], p["send"]) >= start and
                        max(p["sstart"], p["send"]) <= end
                        for p in slot["P"])
                products.append({
                    "genome": genome, "contig": contig,
                    "start": start, "end": end, "size": size,
                    "fwd_identity": f["pident"], "rev_identity": r["pident"],
                    "fwd_mismatch": f["mismatch"], "rev_mismatch": r["mismatch"],
                    "probe_binds": probe_ok,
                    "same_primer_both_ends": f["qseqid"] == r["qseqid"],
                })
    products.sort(key=lambda p: (p["genome"], p["start"]))
    return {"products": products, "n_binding_sites": len(hits)}


def evaluate(pset: dict, target_db: Path, nontarget_db: Path | None,
             rules: Rules, n_targets: int, n_nontargets: int,
             expected_size: int) -> dict:
    """Inclusivity and exclusivity for one primer set."""
    fwd = pset["forward"]["seq"]
    rev = pset["reverse"]["seq"]
    probe = (pset.get("probe") or {}).get("seq")

    t = amplicons(fwd, rev, target_db, rules, probe)
    tol = max(10, int(0.2 * expected_size))
    on_size = [p for p in t["products"]
               if abs(p["size"] - expected_size) <= tol]
    hit_genomes = {p["genome"] for p in on_size}
    extra = [p for p in t["products"] if p not in on_size]

    out = {
        "inclusivity_n": len(hit_genomes),
        "inclusivity_total": n_targets,
        "inclusivity_pct": round(100.0 * len(hit_genomes) / n_targets, 1) if n_targets else 0.0,
        "target_genomes_hit": sorted(hit_genomes),
        "off_target_in_targets": extra,
        "expected_size": expected_size,
        "observed_sizes": sorted({p["size"] for p in on_size}),
        "probe_binds_all": (all(p["probe_binds"] for p in on_size)
                            if probe and on_size else None),
        "nontarget_products": [],
        "exclusivity_ok": True,
        "nontarget_total": n_nontargets,
    }
    if nontarget_db is not None and n_nontargets:
        nt = amplicons(fwd, rev, nontarget_db, rules, probe)
        out["nontarget_products"] = nt["products"]
        out["exclusivity_ok"] = len(nt["products"]) == 0
    return out


def score(ev: dict, pset: dict, rules: Rules) -> float:
    s = rules.w_inclusivity * (ev["inclusivity_pct"] / 100.0)
    if ev["exclusivity_ok"]:
        s += rules.w_exclusivity
    else:
        s += rules.w_exclusivity * max(
            0.0, 1.0 - len(ev["nontarget_products"]) / max(1, ev["nontarget_total"]))
    if ev["off_target_in_targets"]:
        s -= 10.0
    pen = pset["pair"]["penalty"]
    s += rules.w_thermo * max(0.0, 1.0 - min(pen, 10.0) / 10.0)
    if pset.get("warnings"):
        s -= 2.0 * len(pset["warnings"])
    return round(s, 2)
