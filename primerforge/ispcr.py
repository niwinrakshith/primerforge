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
    index = {}
    # one line per record, plus a byte index, so the bases either side of a
    # BLAST hit can be read straight from disk (see _flank)
    with open(combined, "w") as out:
        def flush(hdr, buf):
            if hdr is None:
                return
            seq = "".join(buf).upper()
            out.write(f">{hdr}\n")
            index[hdr] = [out.tell(), len(seq)]
            out.write(seq + "\n")
        for label, fa in fastas.items():
            hdr, buf = None, []
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        flush(hdr, buf)
                        cid = line[1:].split()[0]
                        unit = cid if per_record else label
                        units.add(unit)
                        hdr, buf = f"{unit}|{cid}", []
                    else:
                        buf.append(line.strip())
            flush(hdr, buf)
    import json as _json
    (workdir / f"{name}.idx.json").write_text(_json.dumps(index))
    subprocess.run(
        ["makeblastdb", "-in", str(combined), "-dbtype", "nucl",
         "-out", str(workdir / name)],
        check=True, capture_output=True)
    return workdir / name, len(units)


_IDX_CACHE: dict = {}


def _flank(db: Path, sid: str, start: int, end: int) -> str | None:
    """Bases start..end (1-based, inclusive) of record sid in a database
    built by build_db, or None if unavailable."""
    import json as _json
    key = str(db)
    if key not in _IDX_CACHE:
        ip = Path(f"{db}.idx.json")
        fa = Path(f"{db}.fna")
        if not ip.exists() or not fa.exists():
            _IDX_CACHE[key] = None
        else:
            _IDX_CACHE[key] = (_json.loads(ip.read_text()), fa)
    got = _IDX_CACHE[key]
    if not got:
        return None
    idx, fa = got
    rec = idx.get(sid)
    if not rec:
        return None
    off, n = rec
    lo, hi = max(1, start), min(n, end)
    if hi < lo:
        return ""
    with open(fa, "rb") as fh:
        fh.seek(off + lo - 1)
        return fh.read(hi - lo + 1).decode()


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


# --------------------------------------------------------------------------
# Thermodynamic binding
#
# Percent identity is the wrong measure of whether an oligo binds. A 22-mer
# with one mismatch is 95.5% identical, and that one mismatch, in the middle
# of a probe, drops its duplex Tm by ~5-6 C: enough to lose signal. So a site
# is judged by the Tm of the duplex the oligo actually forms with it,
# mismatches included, computed by Primer3's nearest-neighbour model.
# --------------------------------------------------------------------------
import primer3 as _p3

THERMO = dict(mv_conc=50.0, dv_conc=3.0, dntp_conc=0.8, dna_conc=250.0)
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_MISMATCH = {"A": "C", "C": "A", "G": "T", "T": "G", "N": "N"}


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def duplex_tm(oligo: str, site: str) -> float:
    """Tm of oligo bound to the strand complementary to `site`.

    `site` is written in the same sense as the oligo, so a perfect site is
    identical to the oligo. Returns -100 when no duplex forms.
    """
    r = _p3.calc_heterodimer(oligo.upper(), _rc(site.upper()), **THERMO)
    return round(r.tm, 1) if r.structure_found else -100.0


def perfect_tm(oligo: str) -> float:
    return duplex_tm(oligo, oligo)


def _site_from_hit(h: dict) -> tuple[str | None, int]:
    """Rebuild the full-length site an oligo sees, from a BLAST alignment.

    BLAST stops an alignment before a mismatch near an oligo's end. The
    bases it left out are read from the genome itself (h['db'] set), so one
    mismatch three bases from the end counts as one mismatch, not three.
    Where the genome cannot be read (contig edge, old database) they are
    filled in as mismatches, the safe side. Returns (site, mismatches);
    site is None when the alignment has gaps.
    """
    q, sq = h["qseq"].upper(), h["sseq"].upper()
    if "-" in q or "-" in sq:
        return None, 99
    full = h["oligo"].upper()
    n_lead = h["qstart"] - 1
    n_tail = len(full) - h["qend"]
    lead = tail = None
    db = h.get("db")
    if db and (n_lead or n_tail):
        sid = h["sseqid"]
        if h["sstart"] <= h["send"]:
            if n_lead:
                lead = _flank(db, sid, h["sstart"] - n_lead, h["sstart"] - 1)
            if n_tail:
                tail = _flank(db, sid, h["send"] + 1, h["send"] + n_tail)
        else:
            if n_lead:
                x = _flank(db, sid, h["sstart"] + 1, h["sstart"] + n_lead)
                lead = _rc(x) if x is not None else None
            if n_tail:
                x = _flank(db, sid, h["send"] - n_tail, h["send"] - 1)
                tail = _rc(x) if x is not None else None
    if lead is None or len(lead) != n_lead:
        lead = "".join(_MISMATCH.get(b, "N") for b in full[:n_lead])
    if tail is None or len(tail) != n_tail:
        tail = "".join(_MISMATCH.get(b, "N") for b in full[h["qend"]:])
    site = lead.upper() + sq + tail.upper()
    mm = sum(1 for a, b in zip(full, site) if a != b)
    return site, mm


def _thermo(h: dict) -> None:
    """Attach site, mismatch count and duplex Tm to a hit, once."""
    if "tm" in h:
        return
    site, mm = _site_from_hit(h)
    h["site"], h["mm"] = site, mm
    h["tm"] = duplex_tm(h["oligo"], site) if site else -100.0


def _valid_binding(h: dict, rules: Rules, is_probe: bool = False) -> bool:
    """Lenient rule, used for exclusivity only.

    When the question is "could this amplify a relative?", erring towards
    yes is the safe side, so identity and coverage are enough.
    """
    if h["pident"] < rules.ispcr_min_identity:
        return False
    if is_probe:
        return (h["length"] / h["qlen"]) >= rules.ispcr_probe_min_coverage
    if h["length"] / h["qlen"] < rules.ispcr_min_coverage:
        return False
    if h["qend"] < h["qlen"]:
        return False
    w = rules.ispcr_3p_window
    return h["qseq"][-w:].upper() == h["sseq"][-w:].upper()


def _binds_strict(h: dict, rules: Rules, ref: dict) -> bool:
    """Strict rule, used for inclusivity: will this oligo really work here?

    Primer: its 3' end must match exactly (the polymerase extends from it),
    and its duplex Tm may fall at most a few degrees below its perfect Tm.

    Probe: it must stay bound above the primers, or it will not be in place
    when the polymerase reaches it. Its 3' end does not matter — that end
    carries the quencher, it is never extended.
    """
    _thermo(h)
    if h["site"] is None:
        return False
    role = h.get("role", h["qseqid"])
    if role == "P":
        return h["tm"] >= ref["primer_max"] + rules.ispcr_probe_min_tm_over_primers
    w = rules.ispcr_3p_window
    if h["oligo"][-w:].upper() != h["site"][-w:]:
        return False
    own = ref.get(h["qseqid"], ref.get(role))
    return h["tm"] >= own - rules.ispcr_primer_max_tm_drop


def variants(role: str, seq: str) -> dict:
    """{'F': seq} for a plain oligo; {'F~0': v0, 'F~1': v1, ...} for a
    degenerate one, so every variant in the tube is searched."""
    from .degenerate import expand, is_degenerate
    if not is_degenerate(seq):
        return {role: seq.upper()}
    return {f"{role}~{i}": v for i, v in enumerate(expand(seq))}


def reference_tms(queries: dict) -> dict:
    """Perfect-match Tm of every query, plus one per role (the median of
    its variants) and primer_max, the bar a probe must clear."""
    ref = {q: perfect_tm(s) for q, s in queries.items()}
    for role in ("F", "R", "P"):
        v = sorted(t for q, t in ref.items() if q.split("~")[0] == role)
        if v:
            ref[role] = v[len(v) // 2]
    ref["primer_max"] = max(ref.get("F", 0.0), ref.get("R", 0.0))
    return ref


def amplicons(fwd: str, rev: str, db: Path, rules: Rules,
              probe: str | None = None, strict: bool = False) -> dict:
    """Every product this primer pair would make in the database.

    strict=True  judges each site by duplex Tm (inclusivity: does it work?)
    strict=False judges by identity      (exclusivity: could it cross-react?)
    """
    queries = {}
    queries.update(variants("F", fwd))
    queries.update(variants("R", rev))
    if probe:
        queries.update(variants("P", probe))
    raw = _blast(queries, db, rules)
    for h in raw:
        h["oligo"] = queries[h["qseqid"]]
        h["role"] = h["qseqid"].split("~")[0]
        h["db"] = db

    ref = reference_tms(queries)

    # best site of each oligo in each sequence, for the per-oligo report;
    # for a degenerate oligo, the best of its variants
    best: dict = {}
    if strict:
        for h in raw:
            _thermo(h)
            k = (h["role"], h["genome"])
            if k not in best or h["tm"] > best[k]["tm"]:
                best[k] = h

    if strict:
        hits = [h for h in raw if _binds_strict(h, rules, ref)]
    else:
        hits = [h for h in raw
                if _valid_binding(h, rules, is_probe=(h["role"] == "P"))]

    by_contig: dict[tuple, dict[str, list]] = {}
    for h in hits:
        slot = by_contig.setdefault((h["genome"], h["contig"]),
                                    {"F": [], "R": [], "P": []})
        slot[h["role"]].append(h)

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
                    "same_primer_both_ends": f["role"] == r["role"],
                })
    products.sort(key=lambda p: (p["genome"], p["start"]))
    return {"products": products, "n_binding_sites": len(hits),
            "best_sites": best, "ref_tm": ref}


def oligo_report(best: dict, units: list, queries: dict, rules: Rules,
                 ref: dict) -> dict:
    """Per oligo: in how many target sequences is it perfect, one mismatch
    off, worse, or absent — and what those mismatches cost in Tm."""
    out = {}
    names = {"F": "forward", "R": "reverse", "P": "probe"}
    for role, seq in queries.items():
        ptm = ref.get(role) or perfect_tm(seq)
        perfect = one = more = absent = works = 0
        drops = []
        for u in units:
            h = best.get((role, u))
            if h is None or h.get("site") is None:
                absent += 1
                continue
            own = ref.get(h["qseqid"], ptm)
            if h["mm"] == 0:
                perfect += 1
            elif h["mm"] == 1:
                one += 1
                drops.append(own - h["tm"])
            else:
                more += 1
                drops.append(own - h["tm"])
            if _binds_strict(h, rules, ref):
                works += 1
        out[names[role]] = {
            "seq": seq, "perfect_tm": ptm,
            "perfect": perfect, "one_mismatch": one,
            "two_plus": more, "absent": absent, "binds": works,
            "total": len(units),
            "median_tm_drop": (round(sorted(drops)[len(drops) // 2], 1)
                               if drops else 0.0),
        }
    return out


def evaluate(pset: dict, target_db: Path, nontarget_db: Path | None,
             rules: Rules, n_targets: int, n_nontargets: int,
             expected_size: int, target_units: list | None = None) -> dict:
    """Inclusivity and exclusivity for one primer set.

    A target counts as detected only if both primers bind well enough to
    make the expected product AND, for qPCR, the probe binds inside it.
    Without the probe there is no signal, so there is no detection.
    """
    fwd = pset["forward"]["seq"]
    rev = pset["reverse"]["seq"]
    probe = (pset.get("probe") or {}).get("seq")

    t = amplicons(fwd, rev, target_db, rules, probe, strict=True)
    tol = max(10, int(0.2 * expected_size))
    on_size = [p for p in t["products"]
               if abs(p["size"] - expected_size) <= tol]
    detected = [p for p in on_size if (not probe) or p["probe_binds"]]
    hit_genomes = {p["genome"] for p in detected}
    amplified = {p["genome"] for p in on_size}
    extra = [p for p in t["products"] if p not in on_size]

    queries = {"F": fwd, "R": rev}
    if probe:
        queries["P"] = probe
    units = target_units or sorted({k[1] for k in t["best_sites"]})
    orep = oligo_report(t["best_sites"], units, queries, rules, t["ref_tm"])

    out = {
        "inclusivity_n": len(hit_genomes),
        "inclusivity_total": n_targets,
        "inclusivity_pct": (round(100.0 * len(hit_genomes) / n_targets, 1)
                            if n_targets else 0.0),
        "target_genomes_hit": sorted(hit_genomes),
        "amplified_without_probe": sorted(amplified - hit_genomes),
        "oligos": orep,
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
        nt = amplicons(fwd, rev, nontarget_db, rules, probe, strict=False)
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
