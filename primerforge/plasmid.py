"""Primers for plasmids: check an insert, detect a plasmid, or target a feature.

Input is a pasted or uploaded GenBank or FASTA file (SnapGene and Benchling
both export GenBank). A plasmid is circular, so every design is made on a
copy of the sequence rotated to put the region of interest in the middle:
no primer or product is lost at the numbering origin.

Three jobs:

  insert   colony PCR / insert check. Primers on the vector either side of
           the insert, so the band size says whether the insert is there.
           When the insert's sequence is in the file, a second pair (vector
           primer + insert primer) only gives a band if the insert is in the
           right orientation. Both band sizes are measured in silico, on the
           construct and on the empty vector.
  detect   find this plasmid in a sample: specific to the plasmid, checked
           against the host genome.
  feature  amplify a named feature (KanR, lacI, GFP ...).

Standard sequencing/colony primers (M13, T7, SP6 ...) and resistance
markers are recognised in the sequence, so a plain FASTA still gets labels.
"""
from __future__ import annotations

import dataclasses
import re
import subprocess
import tempfile
from pathlib import Path

from . import design, fetch, ispcr
from .degenerate import rc
from .rules import for_mode

# --------------------------------------------------------------------------
# Standard primers found on many vectors (5'->3', binding as written)
# --------------------------------------------------------------------------
UNIVERSAL_PRIMERS = {
    "M13 fwd (-20)": "GTAAAACGACGGCCAGT",
    "M13 rev": "CAGGAAACAGCTATGAC",
    "M13 rev (-48)": "AGCGGATAACAATTTCACACAGG",
    "T7 promoter": "TAATACGACTCACTATAGGG",
    "T7 terminator": "GCTAGTTATTGCTCAGCGG",
    "SP6": "ATTTAGGTGACACTATAG",
    "T3": "ATTAACCCTCACTAAAGGGA",
    "BGH reverse": "TAGAAGGCACAGTCGAGG",
    "CMV forward": "CGCAAATGGGCGGTAGGCGTG",
    "pGEX 5'": "GGGCTGGCAAGCCACGTTTGGTG",
    "pGEX 3'": "CCGGGAGCTGCATGTGTCAGAGG",
    "pBAD forward": "ATGCCATAGCATTTTTATCC",
    "pBAD reverse": "GATTTAATCTGTATCAGG",
}

# shared by most lab plasmids: primers here detect "a plasmid", not this one
COMMON_BACKBONE = re.compile(
    r"\b(ori|f1 ori|pbr322|amp|bla|kan|kanr|ampr|neo|rop|lac|laci|lacz|"
    r"cole1|pmb1|puc)\b", re.I)


# --------------------------------------------------------------------------
# Reading files
# --------------------------------------------------------------------------
def _parse_location(loc: str) -> tuple[int, int, str] | None:
    strand = "-" if "complement" in loc else "+"
    nums = [int(x) for x in re.findall(r"\d+", loc)]
    if not nums:
        return None
    if "join" in loc and len(nums) >= 4 and nums[1] > nums[2]:
        # join(5000..5386,1..100): crosses the origin
        return nums[0], nums[-1], strand
    return min(nums), max(nums), strand


def parse_genbank(text: str) -> dict:
    lines = text.splitlines()
    locus = next((l for l in lines if l.startswith("LOCUS")), "")
    name = locus.split()[1] if len(locus.split()) > 1 else "plasmid"
    circular = "circular" in locus.lower() or "linear" not in locus.lower()
    feats, seq = [], []
    in_feat = in_seq = False
    cur = None
    for line in lines:
        if line.startswith("FEATURES"):
            in_feat = True
            continue
        if line.startswith("ORIGIN"):
            in_feat, in_seq = False, True
            continue
        if line.startswith("//"):
            break
        if in_seq:
            seq.append(re.sub(r"[^A-Za-z]", "", line))
            continue
        if not in_feat:
            continue
        if len(line) > 5 and line[5] != " " and line[:5] == "     ":
            parts = line.strip().split(None, 1)
            if len(parts) == 2:
                cur = {"type": parts[0], "loc": parts[1], "q": {}}
                feats.append(cur)
            continue
        s = line.strip()
        if cur is None:
            continue
        if s.startswith("/"):
            k, _, v = s[1:].partition("=")
            cur["q"][k] = v.strip('"')
            cur["_last"] = k
        elif cur.get("_last"):
            cur["q"][cur["_last"]] += " " + s.strip('"')
        else:
            cur["loc"] += s
    out = []
    for f in feats:
        if f["type"] == "source":
            continue
        loc = _parse_location(f["loc"])
        if not loc:
            continue
        q = f["q"]
        label = (q.get("label") or q.get("gene") or q.get("product")
                 or q.get("note", "")[:40] or f["type"])
        out.append({"type": f["type"], "label": label.strip(),
                    "start": loc[0], "end": loc[1], "strand": loc[2],
                    "source": "file"})
    return {"name": name, "seq": "".join(seq).upper(), "circular": circular,
            "features": out}


def parse_fasta(text: str) -> dict:
    name, seq = "plasmid", []
    for line in text.splitlines():
        if line.startswith(">"):
            if seq:
                break
            name = line[1:].split()[0] if line[1:].strip() else name
        else:
            seq.append(re.sub(r"[^A-Za-z]", "", line))
    return {"name": name, "seq": "".join(seq).upper(), "circular": True,
            "features": []}


def read_plasmid(text: str) -> dict:
    t = text.lstrip()
    if t.startswith("LOCUS"):
        p = parse_genbank(t)
    elif t.startswith(">"):
        p = parse_fasta(t)
    else:
        seq = re.sub(r"[^ACGTNacgtn]", "", t)
        if len(seq) < 100:
            raise ValueError("this does not look like a GenBank, FASTA or "
                             "plain sequence. From SnapGene or Benchling, "
                             "export as GenBank (.gb).")
        p = {"name": "plasmid", "seq": seq.upper(), "circular": True,
             "features": []}
    if len(p["seq"]) < 100:
        raise ValueError("no sequence found in the file")
    bad = set(p["seq"]) - set("ACGTN")
    if bad:
        p["seq"] = re.sub(r"[^ACGTN]", "N", p["seq"])
    return p


# --------------------------------------------------------------------------
# Recognising features in an unannotated sequence
# --------------------------------------------------------------------------
def find_universal_sites(seq: str, circular: bool = True) -> list[dict]:
    L = len(seq)
    s2 = seq + (seq[:60] if circular else "")
    out = []
    for name, p in UNIVERSAL_PRIMERS.items():
        for strand, q in (("+", p), ("-", rc(p))):
            for m in re.finditer(q, s2):
                start = m.start() % L + 1
                if any(o["name"] == name and o["start"] == start for o in out):
                    continue
                out.append({"name": name, "seq": p, "strand": strand,
                            "start": start, "end": (m.start() + len(p) - 1) % L + 1})
    return sorted(out, key=lambda o: o["start"])


def find_markers(seq: str, cache: Path) -> list[dict]:
    """Resistance markers, by BLAST against NCBI's AMR catalogue."""
    from .targets import amr_catalogue
    try:
        cat = amr_catalogue(cache)
    except Exception:                                         # noqa: BLE001
        return []
    db = Path(cache) / "amr_blastdb" / "amr"
    if not Path(f"{db}.nsq").exists() and not Path(f"{db}.nal").exists():
        db.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["makeblastdb", "-in", str(cat), "-dbtype", "nucl",
                        "-out", str(db)], check=True, capture_output=True)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as q:
        q.write(f">p\n{seq}{seq[:3000]}\n")
        qp = q.name
    try:
        r = subprocess.run(
            ["blastn", "-task", "megablast", "-query", qp, "-db", str(db),
             "-outfmt", "6 sseqid pident length qstart qend slen stitle",
             "-perc_identity", "90", "-max_target_seqs", "50", "-evalue", "1e-50"],
            check=True, capture_output=True, text=True)
    finally:
        Path(qp).unlink(missing_ok=True)
    L = len(seq)
    hits = []
    for line in r.stdout.splitlines():
        v = line.split("\t")
        pid, alen, qs, qe, slen = float(v[1]), int(v[2]), int(v[3]), int(v[4]), int(v[5])
        if alen < 0.9 * slen:
            continue
        f = v[6].split("|")
        name = f[5] if len(f) > 5 else v[0]
        desc = f[6].split(" ", 1)[0] if len(f) > 6 else ""
        hits.append({"name": name, "class": desc, "pident": pid,
                     "start": (qs - 1) % L + 1, "end": (qe - 1) % L + 1,
                     "length": alen})
    # one per locus, best identity
    hits.sort(key=lambda h: (-h["pident"], -h["length"]))
    keep = []
    for h in hits:
        if any(abs(h["start"] - k["start"]) < 200 for k in keep):
            continue
        keep.append(h)
    return keep


def annotate(p: dict, cache: Path) -> dict:
    p = dict(p)
    p["universal_sites"] = find_universal_sites(p["seq"], p["circular"])
    p["markers"] = find_markers(p["seq"], cache)
    labels = {f["label"].lower() for f in p["features"]}
    for m in p["markers"]:
        if not any(m["name"].lower() in l for l in labels):
            p["features"].append({"type": "CDS", "label": f"{m['name']} (detected)",
                                  "start": m["start"], "end": m["end"],
                                  "strand": "+", "source": "detected"})
    return p


def find_feature(p: dict, query: str) -> dict | None:
    q = query.lower().strip()
    best = None
    for f in p["features"]:
        lab = f["label"].lower()
        if lab == q:
            return f
        if q in lab and (best is None or len(lab) < len(best["label"])):
            best = f
    return best


# --------------------------------------------------------------------------
# Circular coordinates
# --------------------------------------------------------------------------
def span(start: int, end: int, L: int) -> int:
    return (end - start) % L + 1


def rotate_to_centre(seq: str, start: int, end: int) -> tuple[str, int, int]:
    """Rotate so the region start..end (1-based, may wrap) sits mid-sequence.
    Returns (rotated sequence, 0-based region start in it, rotation offset)."""
    L = len(seq)
    n = span(start, end, L)
    centre = (start - 1 + n // 2) % L
    off = (centre - L // 2) % L
    rot = seq[off:] + seq[:off]
    return rot, (start - 1 - off) % L, off


def remove_region(seq: str, start: int, end: int) -> str:
    """The circular sequence with start..end cut out (the empty vector)."""
    rot, rs, _ = rotate_to_centre(seq, start, end)
    n = span(start, end, len(seq))
    return rot[:rs] + rot[rs + n:]


# --------------------------------------------------------------------------
# Design
# --------------------------------------------------------------------------
def _db(seqs: dict, workdir: Path, name: str) -> Path:
    workdir.mkdir(parents=True, exist_ok=True)
    files = {}
    for k, v in seqs.items():
        fa = workdir / f"{name}_{re.sub(r'[^A-Za-z0-9]', '_', k)}.fna"
        fa.write_text(f">{re.sub(r'[^A-Za-z0-9_.-]', '_', k)}\n{v}\n")
        files[k] = fa
    db, _ = ispcr.build_db(files, workdir, name)
    return db


def _sizes(ps: dict, db: Path, rules) -> list[int]:
    a = ispcr.amplicons(ps["forward"]["seq"], ps["reverse"]["seq"], db, rules,
                        (ps.get("probe") or {}).get("seq"), strict=True)
    return sorted({x["size"] for x in a["products"]})


def _host_db(host: str | None, cache: Path, workdir: Path, say):
    if not host:
        return None, None
    try:
        acc = fetch.genome_accessions(host, limit=1)[0]["accession"]
        got = fetch.download_genome(acc, cache)
        db, n = ispcr.build_db({f"{acc}:{host}": got["fasta"]}, workdir / "hostdb", "host")
        say(f"  host genome {host} ({acc}) used for the specificity check")
        return db, n
    except Exception as e:                                    # noqa: BLE001
        say(f"  ! host genome {host!r} not available: {e}")
        return None, None


def _evaluate(ps, tdb, hdb, n_host, rules, units):
    return ispcr.evaluate(ps, tdb, hdb, rules, n_targets=1,
                          n_nontargets=n_host or 0,
                          expected_size=ps["pair"]["amplicon_len"],
                          target_units=units)


def insert_check(p: dict, start: int, end: int, *, insert_in_file: bool = True,
                 insert_len: int | None = None, host: str | None = "Escherichia coli",
                 cache: Path, workdir: Path, max_sets: int = 3, say=None) -> dict:
    """Primers to see whether an insert is there (and which way round).

    insert_in_file: start..end is the insert inside a finished construct.
    Otherwise start..end is the cloning site of an empty vector and
    insert_len the expected insert size.
    """
    say = say or (lambda *_: None)
    L = len(p["seq"])
    n = span(start, end, L)
    rot, rs, off = rotate_to_centre(p["seq"], start, end)
    base = for_mode("conventional")
    grow = n if insert_in_file else (insert_len or 0)
    lo = n + 120
    hi = min(n + 900, L - 50)
    rules = dataclasses.replace(base, amplicon=(lo, max(lo + 50, hi)))
    d = design.design(rot, rules, "conventional", max_sets=max_sets * 3,
                      target_region=(rs, n))
    sets = d["sets"][:max_sets * 3]
    work = Path(workdir)
    construct_db = _db({p["name"]: rot}, work / "construct", "construct")
    empty = remove_region(p["seq"], start, end)
    empty_db = _db({p["name"] + "_empty": empty}, work / "empty", "empty")
    hdb, n_host = _host_db(host, cache, work, say)
    results = []
    for ps in sets:
        ev = _evaluate(ps, construct_db, hdb, n_host, rules, [p["name"]])
        with_ins = _sizes(ps, construct_db, rules)
        without = _sizes(ps, empty_db, dataclasses.replace(rules, amplicon=(30, hi)))
        if not insert_in_file and insert_len:
            # file is the empty vector: the band grows by the insert
            without, with_ins = with_ins, [s - n + insert_len for s in with_ins]
        ps["bands"] = {"with_insert": with_ins, "empty_vector": without}
        results.append({"set": ps, "evaluation": ev, "job": "flanking",
                        "score": ispcr.score(ev, ps, rules),
                        "template": f"{p['name']}, around {n} bp region"})
    results.sort(key=lambda r: -r["score"])
    results = results[:max_sets]

    junction = []
    if insert_in_file and n >= 120:
        # one primer in the vector upstream, one inside the insert: a band
        # only if the insert is present AND in this orientation
        left_lo = max(0, rs - 600)
        jr = dataclasses.replace(base, amplicon=(250, 900))
        ok = [[left_lo, rs - left_lo - 10, rs + 60, min(n - 60, 650)]]
        dj = design.design(rot, jr, "conventional", max_sets=max_sets * 2,
                           extra_seq_args={"SEQUENCE_PRIMER_PAIR_OK_REGION_LIST": ok})
        for ps in dj["sets"][:max_sets]:
            ev = _evaluate(ps, construct_db, hdb, n_host, jr, [p["name"]])
            flipped = (rot[:rs] + rc(rot[rs:rs + n]) + rot[rs + n:])
            flip_db = _db({p["name"] + "_flipped": flipped}, work / "flipped", "flipped")
            ps["bands"] = {"with_insert": _sizes(ps, construct_db, jr),
                           "empty_vector": _sizes(ps, empty_db, jr),
                           "reversed_insert": _sizes(ps, flip_db, jr)}
            junction.append({"set": ps, "evaluation": ev, "job": "orientation",
                             "score": ispcr.score(ev, ps, jr),
                             "template": f"{p['name']}, vector-insert junction"})
        junction.sort(key=lambda r: -r["score"])

    # standard primers either side of the region
    std = []
    sites = p.get("universal_sites", [])
    fw = [s for s in sites if s["strand"] == "+"]
    rv = [s for s in sites if s["strand"] == "-"]
    for a in fw:
        for b in rv:
            prod = span(a["start"], b["end"], L)
            up = span(a["start"], start, L)
            # both sites outside the region, region inside the product,
            # and a product a colony PCR can make
            if up < prod and span(a["start"], end, L) < prod and prod - n < 1500:
                size_with = prod if insert_in_file else prod - n + (insert_len or 0)
                size_without = prod - n if insert_in_file else prod
                std.append({"left": a["name"], "right": b["name"],
                            "with_insert": size_with, "empty_vector": size_without})
    std.sort(key=lambda s: s["with_insert"])
    notes = []
    if not insert_in_file and not insert_len:
        notes.append("Insert size not given: band sizes are for the empty "
                     "vector only.")
    if n > 3000 and insert_in_file:
        notes.append(f"The insert is {n} bp: flanking colony PCR products will "
                     "be long; the orientation pair gives a short band instead.")
    return {"flanking": results, "orientation": junction, "standard": std[:6],
            "region": {"start": start, "end": end, "length": n},
            "notes": notes, "grow": grow}


def detect_or_feature(p: dict, mode: str, *, start: int | None = None,
                      end: int | None = None, host: str | None = "Escherichia coli",
                      cache: Path, workdir: Path, max_sets: int = 3,
                      say=None) -> dict:
    """Primers inside a feature (start..end), or anywhere on the plasmid."""
    say = say or (lambda *_: None)
    L = len(p["seq"])
    rules = for_mode(mode)
    work = Path(workdir)
    cands = []
    if start is not None:
        n = span(start, end, L)
        rot, rs, off = rotate_to_centre(p["seq"], start, end)
        extra = {"SEQUENCE_INCLUDED_REGION": [rs, n]}
        d = design.design(rot, rules, mode, max_sets=max_sets * 4,
                          extra_seq_args=extra)
        cands = [(rot, off, ps) for ps in d["sets"]]
    else:
        for off in (0, L // 2):
            rot = p["seq"][off:] + p["seq"][:off]
            d = design.design(rot, rules, mode, max_sets=max_sets * 4)
            cands += [(rot, off, ps) for ps in d["sets"]]
    if not cands:
        return {"sets": [], "notes": ["Primer3 found no set that meets the rules "
                                      "in this region."]}
    tdb = _db({p["name"]: p["seq"] + p["seq"][:1000]}, work / "plasmid", "plasmid")
    hdb, n_host = _host_db(host, cache, work, say)
    out, seen = [], set()
    for rot, off, ps in cands:
        key = (ps["forward"]["seq"], ps["reverse"]["seq"])
        if key in seen:
            continue
        seen.add(key)
        ev = _evaluate(ps, tdb, hdb, n_host, rules, [p["name"]])
        # where on the plasmid the product sits, and what it overlaps
        a0 = (ps["pair"]["amplicon_start"] + off) % L + 1
        a1 = (a0 - 1 + ps["pair"]["amplicon_len"] - 1) % L + 1
        over = [f["label"] for f in p["features"]
                if _overlaps(a0, a1, f["start"], f["end"], L)]
        ps["plasmid_pos"] = [a0, a1]
        ps["overlaps"] = over
        backbone = any(COMMON_BACKBONE.search(o) for o in over)
        s = ispcr.score(ev, ps, rules) - (5.0 if backbone and start is None else 0.0)
        out.append({"set": ps, "evaluation": ev, "job": "feature" if start else "detect",
                    "score": round(s, 2), "backbone": backbone,
                    "template": p["name"]})
    out.sort(key=lambda r: -r["score"])
    notes = []
    if start is None and out and out[0]["backbone"]:
        notes.append("The best set sits on backbone shared by many lab plasmids "
                     "(ori, resistance marker, lac): it will detect those too.")
    return {"sets": out[:max_sets], "notes": notes}


def _overlaps(a0, a1, b0, b1, L) -> bool:
    def pts(s, e):
        n = span(s, e, L)
        return {(s - 1 + i) % L for i in range(0, n, max(1, n // 50))} | {(e - 1) % L}
    A = pts(a0, a1)
    n_b = span(b0, b1, L)
    return any(span(b0, x + 1, L) <= n_b for x in A)
