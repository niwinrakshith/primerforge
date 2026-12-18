"""Find a gene in any organism, by name or by description, and collect every
copy of it across many genomes.

The steps, for "H. pylori urease gene":

  1. read the reference genome's annotation and list every feature whose
     name or product matches what was asked (ureA, ureB, ureC ...)
  2. if more than one gene fits, return them as choices instead of guessing
  3. take the chosen gene from the reference as a seed
  4. BLAST the seed against every target genome, so copies the annotation
     missed, or genomes that were never annotated, are still found
  5. align all distinct copies with MAFFT and build a consensus with, for
     every position, the bases seen there and how often

Step 5 is what lets the design step keep primers off variable positions,
or put a degenerate base on them.
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from . import fetch

# --------------------------------------------------------------------------
# Annotation features, from a GFF (cellular genomes) or NCBI Virus JSON
# --------------------------------------------------------------------------
_KEEP_TYPES = {"gene", "pseudogene", "CDS", "rRNA", "tRNA", "ncRNA", "tmRNA",
               "mobile_genetic_element", "repeat_region", "transcript", "mRNA",
               "exon", "insertion_sequence"}


def _attrs(col: str) -> dict:
    out = {}
    for kv in col.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = urllib_unquote(v)
    return out


def urllib_unquote(s: str) -> str:
    import urllib.parse
    return urllib.parse.unquote(s)


def features_from_gff(gff: Path) -> list[dict]:
    """One entry per gene (or gene-less element), carrying its product.

    Prokaryote GFFs hang the product on a CDS whose parent is the gene.
    Eukaryote GFFs go gene -> mRNA -> CDS/exon, with the product on the
    mRNA or CDS; those are traced back to the gene, so a gene is one
    feature spanning its introns, not one feature per exon.
    """
    genes_: dict = {}
    rna_of: dict = {}               # transcript id -> gene id
    loose: list = []
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] in ("region", "source", "chromosome"):
                continue
            a = _attrs(f[8])
            rec = {
                "type": f[2], "seqid": f[0], "start": int(f[3]), "end": int(f[4]),
                "strand": f[6],
                "name": a.get("gene") or a.get("Name") or "",
                "locus_tag": a.get("locus_tag", ""),
                "product": a.get("product", "") or a.get("mobile_element_type", ""),
                "aliases": set(x for x in (a.get("gene_synonym", "").split(",")
                                           + [a.get("gene", ""), a.get("locus_tag", "")])
                               if x),
                "pseudo": f[2] == "pseudogene" or a.get("pseudo") == "true",
                "biotype": a.get("gene_biotype", ""),
            }
            if f[2] in ("gene", "pseudogene"):
                if a.get("Name"):
                    rec["aliases"].add(a["Name"])
                genes_[a.get("ID", f"{f[0]}:{f[3]}")] = rec
                continue
            parent = a.get("Parent", "").split(",")[0]
            gid = parent if parent in genes_ else rna_of.get(parent)
            if gid is not None:
                if a.get("ID") and f[2] not in ("CDS", "exon"):
                    rna_of[a["ID"]] = gid
                g = genes_[gid]
                if rec["product"] and not g["product"]:
                    g["product"] = rec["product"]
                if a.get("gene") and not g["name"]:
                    g["name"] = a["gene"]
                g["aliases"] |= {x for x in rec["aliases"] if x}
                continue
            if f[2] not in _KEEP_TYPES or f[2] in ("exon", "mRNA", "transcript"):
                continue
            if f[2] in ("mobile_genetic_element", "insertion_sequence",
                        "repeat_region"):
                me = a.get("mobile_element_type", "")
                if me:
                    # "insertion sequence:IS6110" -> name IS6110
                    rec["name"] = rec["name"] or me.split(":")[-1]
                    rec["product"] = me
            if a.get("Name") and f[2] != "CDS":
                rec["aliases"].add(a["Name"])
            loose.append(rec)
    feats = list(genes_.values()) + loose
    for r in feats:
        r["aliases"] = sorted(r["aliases"])
    return feats


def features_from_virus_json(path: Path) -> list[dict]:
    feats = []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        rec = json.loads(line)
        for g in rec.get("genes", []) or []:
            gname = g.get("name", "")
            for c in g.get("cds", []) or []:
                for item in [c] + (c.get("maturePeptide") or []):
                    nuc = item.get("nucleotide") or {}
                    rng = nuc.get("range") or []
                    if not rng:
                        continue
                    starts = [int(r["begin"]) for r in rng]
                    ends = [int(r["end"]) for r in rng]
                    strand = "-" if rng[0].get("orientation") == "minus" else "+"
                    is_pep = item is not c
                    feats.append({
                        "type": "mature_peptide" if is_pep else "CDS",
                        "seqid": nuc.get("accessionVersion", rec.get("accession")),
                        "start": min(starts), "end": max(ends), "strand": strand,
                        "name": "" if is_pep else gname,
                        "locus_tag": "",
                        "product": item.get("name", ""),
                        "aliases": sorted(set(item.get("otherNames") or [])),
                        "pseudo": False, "biotype": "",
                    })
    return feats


# --------------------------------------------------------------------------
# Matching what the user typed to annotation features
# --------------------------------------------------------------------------
_FILLER = {"gene", "genes", "the", "of", "for", "a", "an", "primer", "primers",
           "probe", "region", "sequence", "target", "targeting", "specific",
           "qpcr", "pcr", "assay", "in", "on", "from", "its", "protein"}

_SYNONYMS = [
    (r"\b(16s|23s|5s|18s|28s|5\.8s)\s*(rrna|rdna|ribosomal rna)?\b",
     lambda m: f"{m.group(1)} ribosomal rna"),
    (r"\brrna\b", lambda m: "ribosomal rna"),
    (r"\brdna\b", lambda m: "ribosomal rna"),
]


def normalise_query(q: str, organism: str = "") -> str:
    s = " ".join(q.lower().replace("_", " ").split())
    for pat, rep in _SYNONYMS:
        s = re.sub(pat, rep, s)
    org_words = {w.lower().strip(".") for w in organism.split()}
    words = [w for w in re.split(r"[\s,]+", s) if w]
    keep = [w for w in words if w not in _FILLER and w.strip(".") not in org_words]
    return " ".join(keep) or s


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.lower())


_MOBILE = {"mobile_genetic_element", "insertion_sequence", "repeat_region"}


def _base_name(f: dict) -> str:
    """Gene name without a copy number: IS6110-3 -> IS6110."""
    name = f["name"]
    if not name or name == f["locus_tag"]:
        return ""
    if f["type"] in _MOBILE:
        name = re.sub(r"[-_]\d+$", "", name)
    return name


def _feature_key(f: dict) -> str:
    # unnamed copies of the same thing (two 16S genes) group by product
    return _base_name(f) or f["product"] or f["locus_tag"]


# Names still used in the diagnostic literature that genome annotations no
# longer carry. Only well-established cases; anything else goes through the
# normal search and the user is shown what the annotation does contain.
LEGACY_NAMES = {
    "helicobacter pylori": {"urec": "glmM"},
    "campylobacter jejuni": {"hipo": "hipO"},
}


def legacy_alias(query: str, organism: str) -> str | None:
    org = " ".join(organism.lower().split()[:2])
    return LEGACY_NAMES.get(org, {}).get(_norm(normalise_query(query, organism)))


def gene_candidates(features: list[dict], query: str, organism: str = "",
                    limit: int = 8) -> list[dict]:
    """Rank annotation features against a gene name or a description.

    Returns groups of features sharing a gene name (or, unnamed, a product),
    best first, each with a score:
      100  exact gene name, locus tag or synonym
       90  exact product
       70  every word of the description found in the product
       50  name starts with what was typed (ure -> ureA, ureB)
    """
    alias = legacy_alias(query, organism)
    q = alias or normalise_query(query, organism)
    nq = _norm(q)
    words = [w for w in q.split() if len(w) > 1 or w.isdigit()]
    groups: dict = {}
    for f in features:
        names = {_norm(x) for x in ([f["name"], _base_name(f), f["locus_tag"]]
                                    + f["aliases"]) if x}
        prod = f["product"].lower()
        score = 0
        if nq and nq in names:
            score = 100
        elif nq and _norm(prod) == nq:
            score = 90
        elif words and all(re.search(r"(?<![a-z0-9])" + re.escape(w), prod)
                           for w in words):
            score = 70
        elif (len(nq) >= 3 and f["name"]
              and _norm(f["name"]).startswith(nq) and len(f["name"]) <= len(nq) + 2):
            score = 50
        if not score:
            continue
        if f["pseudo"]:
            score -= 30
        key = _feature_key(f)
        g = groups.setdefault(key, {"key": key, "name": _base_name(f),
                                    "product": f["product"], "score": score,
                                    "features": []})
        g["score"] = max(g["score"], score)
        if not g["product"] and f["product"]:
            g["product"] = f["product"]
        g["features"].append(f)
    out = sorted(groups.values(),
                 key=lambda g: (-g["score"], len(g["product"] or g["key"]), g["key"]))
    for g in out:
        if alias:
            g["legacy"] = f"{query.strip()} is an older name for {alias}"
        g["copies"] = len(g["features"])
        lens = sorted(x["end"] - x["start"] + 1 for x in g["features"])
        g["length"] = lens[len(lens) // 2]
    return out[:limit]


# Words annotations use interchangeably. Tried only when the words as
# typed match nothing.
ALTERNATES = [
    ("capsid", "head"), ("head", "capsid"), ("fibre", "fiber"), ("fiber", "fibre"),
    ("spike", "surface glycoprotein"), ("nucleocapsid", "nucleoprotein"),
    ("nucleoprotein", "nucleocapsid"), ("polymerase", "replicase"),
    ("haemolysin", "hemolysin"), ("haemagglutinin", "hemagglutinin"),
    ("ribosomal rna", "rrna"),
]


def gene_candidates_any(features: list[dict], query: str, organism: str = "",
                        limit: int = 8) -> tuple[list, str]:
    """gene_candidates, retrying with interchangeable words if nothing fits.
    Returns (candidates, the query that matched)."""
    c = gene_candidates(features, query, organism, limit)
    if c:
        return c, query
    low = query.lower()
    for a, b in ALTERNATES:
        if a in low:
            alt = low.replace(a, b)
            c = gene_candidates(features, alt, organism, limit)
            if c:
                return c, alt
    return [], query


def is_ambiguous(cands: list[dict]) -> bool:
    """True when the best match does not stand out from the rest."""
    if not cands:
        return False
    top = cands[0]["score"]
    if top >= 90:
        return sum(1 for c in cands if c["score"] == top) > 1
    return len(cands) > 1


# --------------------------------------------------------------------------
# Collect every copy across genomes
# --------------------------------------------------------------------------
_RC = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def revcomp(s: str) -> str:
    return s.translate(_RC)[::-1]


def extract(fasta: Path, f: dict) -> str:
    seqs = fetch.read_fasta(fasta)
    contig = seqs.get(f["seqid"])
    if contig is None:
        # NCBI Virus ids may lack the version suffix, or carry it
        base = f["seqid"].split(".")[0]
        contig = next((v for k, v in seqs.items() if k.split(".")[0] == base), None)
    if contig is None:
        raise fetch.FetchError(f"sequence {f['seqid']} not in {fasta.name}")
    sub = contig[f["start"] - 1:f["end"]].upper()
    return revcomp(sub) if f["strand"] == "-" else sub


def _blast_seed(seed: str, db: Path) -> list[dict]:
    fields = "sseqid pident length qstart qend sstart send qlen bitscore"
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as q:
        q.write(f">seed\n{seed}\n")
        qp = q.name
    try:
        task = "dc-megablast" if len(seed) >= 300 else "blastn"
        p = subprocess.run(
            ["blastn", "-task", task, "-query", qp, "-db", str(db),
             "-outfmt", f"6 {fields}", "-evalue", "1e-10",
             "-max_target_seqs", "100000", "-max_hsps", "200",
             "-num_threads", "2"],
            check=True, capture_output=True, text=True)
    finally:
        Path(qp).unlink(missing_ok=True)
    out = []
    for line in p.stdout.splitlines():
        v = line.split("\t")
        if len(v) != 9:
            continue
        unit, _, contig = v[0].partition("|")
        out.append({"unit": unit, "contig": contig, "pident": float(v[1]),
                    "length": int(v[2]), "qstart": int(v[3]), "qend": int(v[4]),
                    "sstart": int(v[5]), "send": int(v[6]), "qlen": int(v[7]),
                    "bits": float(v[8])})
    return out


def _chain(hits: list[dict], qlen: int) -> list[dict]:
    """Join HSPs of one copy split by an indel; return one record per copy."""
    by: dict = {}
    for h in hits:
        plus = h["send"] > h["sstart"]
        lo, hi = sorted((h["sstart"], h["send"]))
        by.setdefault((h["unit"], h["contig"], plus), []).append({**h, "lo": lo, "hi": hi})
    copies = []
    for (unit, contig, plus), hs in by.items():
        hs.sort(key=lambda h: h["lo"])
        cur = None
        for h in hs:
            if cur and h["lo"] <= cur["hi"] + qlen * 0.3 and h["hi"] - cur["lo"] <= qlen * 1.5:
                cur["hi"] = max(cur["hi"], h["hi"])
                cur["q"] |= set(range(h["qstart"], h["qend"] + 1))
                cur["bits"] += h["bits"]
                cur["id_len"] += h["pident"] * h["length"]
                cur["len"] += h["length"]
                cur["qmin"] = min(cur["qmin"], h["qstart"])
                cur["qmax"] = max(cur["qmax"], h["qend"])
            else:
                if cur:
                    copies.append(cur)
                cur = {"unit": unit, "contig": contig, "plus": plus,
                       "lo": h["lo"], "hi": h["hi"], "bits": h["bits"],
                       "q": set(range(h["qstart"], h["qend"] + 1)),
                       "id_len": h["pident"] * h["length"], "len": h["length"],
                       "qmin": h["qstart"], "qmax": h["qend"]}
        if cur:
            copies.append(cur)
    for c in copies:
        c["qcov"] = len(c["q"]) / qlen
        c["pident"] = c["id_len"] / max(1, c["len"])
        del c["q"]
    return copies


def collect_copies(seed: str, genomes: dict, workdir: Path,
                   min_cov: float = 0.8, min_ident: float = 70.0,
                   per_record: bool = False, progress=None) -> dict:
    """Find the seed gene in every genome.

    genomes: label -> fasta path. With per_record, each fasta record is its
    own unit (virus genomes in one file); otherwise each file is one unit.
    Returns {'copies': [{unit, contig, start, end, strand, seq, pident, qcov}],
             'units_with': set, 'units_without': set, 'partial': set}.
    """
    from . import ispcr
    say = progress or (lambda *_: None)
    workdir = Path(workdir)
    db, _ = ispcr.build_db(genomes, workdir / "genedb", "genomes",
                           per_record=per_record)
    hits = _blast_seed(seed, db)
    qlen = len(seed)
    copies = _chain(hits, qlen)
    good = [c for c in copies if c["qcov"] >= min_cov and c["pident"] >= min_ident]
    partial = {c["unit"] for c in copies
               if c["pident"] >= min_ident and 0.3 <= c["qcov"] < min_cov}

    # read each genome once and cut out its copies, extended to full length
    # where BLAST stopped short of the seed's ends
    by_unit: dict = {}
    for c in good:
        by_unit.setdefault(c["unit"], []).append(c)
    all_units = set()
    label_of_record: dict = {}
    for label, fa in genomes.items():
        if per_record:
            for line in open(fa):
                if line.startswith(">"):
                    rid = line[1:].split()[0]
                    all_units.add(rid)
                    label_of_record[rid] = fa
        else:
            all_units.add(label)
    out = []
    files = {}
    for unit, cs in by_unit.items():
        fa = label_of_record.get(unit) if per_record else genomes.get(unit)
        if fa is None:
            continue
        if fa not in files:
            files = {fa: fetch.read_fasta(fa)}       # one genome in memory at a time
        seqs = files[fa]
        for c in cs:
            contig = seqs.get(c["contig"])
            if contig is None:
                continue
            ext5 = c["qmin"] - 1
            ext3 = qlen - c["qmax"]
            if c["plus"]:
                lo, hi = c["lo"] - ext5, c["hi"] + ext3
            else:
                lo, hi = c["lo"] - ext3, c["hi"] + ext5
            lo, hi = max(1, lo), min(len(contig), hi)
            sub = contig[lo - 1:hi].upper()
            if not c["plus"]:
                sub = revcomp(sub)
            out.append({"unit": unit, "contig": c["contig"], "start": lo, "end": hi,
                        "strand": "+" if c["plus"] else "-", "seq": sub,
                        "pident": round(c["pident"], 1), "qcov": round(c["qcov"], 3)})
    with_gene = {c["unit"] for c in out}
    say(f"  gene found in {len(with_gene)} of {len(all_units)} genomes "
        f"({len(out)} copies)")
    return {"copies": out, "units_with": with_gene,
            "units_without": all_units - with_gene,
            "partial": partial - with_gene, "db": db}


# --------------------------------------------------------------------------
# Alignment and the per-position profile
# --------------------------------------------------------------------------
def mafft_available() -> bool:
    return shutil.which("mafft") is not None


def align(seqs: dict, workdir: Path) -> dict:
    """MAFFT alignment of name -> sequence. Single sequences pass through."""
    if len(seqs) == 1:
        return dict(seqs)
    if not mafft_available():
        raise RuntimeError("MAFFT not found. Install it with: "
                           "conda install -c bioconda mafft")
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    inp = workdir / "copies.fna"
    with open(inp, "w") as fh:
        for k, v in seqs.items():
            fh.write(f">{k}\n{v}\n")
    longest = max(len(v) for v in seqs.values())
    args = ["mafft", "--quiet", "--thread", "2"]
    if len(seqs) > 200 or longest > 5000:
        args += ["--retree", "1", "--maxiterate", "0"]
    else:
        args += ["--auto"]
    p = subprocess.run(args + [str(inp)], check=True, capture_output=True, text=True)
    out, name = {}, None
    for line in p.stdout.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in out.items()}


def profile(aligned: dict, weights: dict | None = None,
            anchor: str | None = None) -> dict:
    """Consensus over the alignment, with what is seen at every position.

    A column is kept if most sequences (by weight) have a base there. Each
    kept column records base -> weight (gaps as '-'), so later steps can ask
    "how many genomes have a T here?". conservation is the weight share of
    the consensus base, gaps counting against it.
    """
    names = list(aligned)
    w = {n: (weights or {}).get(n, 1) for n in names}
    total = sum(w.values())
    L = len(next(iter(aligned.values())))
    cons, cols, conservation, colmap = [], [], [], []
    for i in range(L):
        c = Counter()
        for n in names:
            c[aligned[n][i]] += w[n]
        if c.get("-", 0) * 2 >= total:
            continue
        bases = {b: v for b, v in c.items() if b != "-"}
        top = max(sorted(bases), key=lambda b: bases[b])
        if top not in "ACGT":
            acgt = {b: v for b, v in bases.items() if b in "ACGT"}
            top = max(sorted(acgt), key=lambda b: acgt[b]) if acgt else "N"
        cons.append(top)
        cols.append(dict(c))
        conservation.append(round(c[top] / total, 4))
        colmap.append(i)
    rows = [("".join(aligned[n][i] for i in colmap), w[n]) for n in names]
    return {"consensus": "".join(cons), "columns": cols,
            "conservation": conservation, "n_weight": total,
            "alignment_columns": colmap, "rows": rows}


def columns_from_equal_length(seqs: list) -> list:
    """Per-position base counts over sequences of the most common length.

    Used for gene families from a catalogue (AMR), where alleles are
    already the same length and a full alignment adds nothing.
    """
    lengths = Counter(len(s) for s in seqs)
    modal = lengths.most_common(1)[0][0]
    same = [s for s in seqs if len(s) == modal] or seqs
    cols = []
    for i in range(modal):
        cols.append(dict(Counter(s[i] for s in same if i < len(s))))
    return cols
