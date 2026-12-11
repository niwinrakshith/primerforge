"""S1/S2: genome + gene retrieval from NCBI Datasets. Organism-agnostic.

Nothing here is specific to any taxon. Everything keys off a taxon name or
taxid the caller supplies.
"""
from __future__ import annotations

import io
import json
import re
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha"
UA = {"User-Agent": "primerforge/0.1 (internal lab tool)"}
TIMEOUT = 180


class FetchError(RuntimeError):
    pass


def _get(url: str, retries: int = 3) -> bytes:
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                return r.read()
        except Exception as e:                      # noqa: BLE001
            last = e
            time.sleep(2 * (i + 1))
    raise FetchError(f"GET failed after {retries} tries: {url}\n  {last}")


def _get_json(url: str) -> dict:
    return json.loads(_get(url).decode())


# --------------------------------------------------------------- taxonomy
def resolve_taxon(name_or_taxid: str | int) -> dict:
    """Return {'tax_id', 'organism_name', 'lineage', 'children'} for any taxon."""
    q = urllib.parse.quote(str(name_or_taxid))
    d = _get_json(f"{API}/taxonomy/taxon/{q}")
    nodes = d.get("taxonomy_nodes") or []
    if not nodes or "taxonomy" not in nodes[0]:
        raise FetchError(f"taxon not found: {name_or_taxid!r}")
    t = nodes[0]["taxonomy"]
    return {
        "tax_id": t["tax_id"],
        "organism_name": t.get("organism_name", str(name_or_taxid)),
        "lineage": t.get("lineage", []),
        "children": t.get("children", []),
    }


def sibling_taxa(taxon: str | int, limit: int = 12) -> list[dict]:
    """Closest relatives: other species under the same parent (usually genus).

    This is the non-target set. Works for any organism because it walks the
    NCBI lineage rather than using a hardcoded list.
    """
    me = resolve_taxon(taxon)
    if not me["lineage"]:
        return []
    parent = me["lineage"][-1]
    pnode = resolve_taxon(parent)
    out = []
    for child in pnode["children"]:
        if child == me["tax_id"]:
            continue
        try:
            c = resolve_taxon(child)
        except FetchError:
            continue
        if not _is_real_species(c["organism_name"]):
            continue
        out.append(c)

    # Rank by how many assemblies exist. A well-sequenced relative is both
    # more likely to be clinically relevant and gives a real specificity
    # test; a taxon with no genome tests nothing.
    ranked = []
    for c in out:
        accs = genome_accessions(c["tax_id"], limit=1)
        if not accs:
            continue
        ranked.append((_assembly_count(c["tax_id"]), c))
    ranked.sort(key=lambda x: -x[0])
    return [c for _, c in ranked[:limit]]


_JUNK = ("candidatus", "unclassified", "environmental", "uncultured",
         "metagenome", " sp.", "symbiont", "endosymbiont", "bacterium")


def _is_real_species(name: str) -> bool:
    low = name.lower()
    if any(j in low for j in _JUNK):
        return False
    parts = name.split()
    if len(parts) < 2:
        return False
    # genus + lowercase specific epithet
    return parts[1][:1].islower()


def _assembly_count(taxon) -> int:
    q = urllib.parse.quote(str(taxon))
    try:
        d = _get_json(f"{API}/genome/taxon/{q}/dataset_report?page_size=1")
    except FetchError:
        return 0
    return int(d.get("total_count", 0))


# --------------------------------------------------------------- genomes
def genome_accessions(taxon: str | int, limit: int = 5,
                      reference_only: bool = False,
                      complete_only: bool = True) -> list[dict]:
    """Assembly accessions for a taxon, best first."""
    q = urllib.parse.quote(str(taxon))
    params = ["page_size=" + str(max(limit * 4, 20))]
    if reference_only:
        params.append("filters.reference_only=true")
    if complete_only:
        params.append("filters.assembly_level=complete_genome")
    url = f"{API}/genome/taxon/{q}/dataset_report?" + "&".join(params)
    try:
        d = _get_json(url)
    except FetchError:
        return []
    reports = d.get("reports") or []
    if not reports and complete_only:          # retry without the level filter
        return genome_accessions(taxon, limit, reference_only, complete_only=False)
    # prefer RefSeq (GCF) and drop the paired GenBank (GCA) duplicate
    seen_pairs = set()
    reports.sort(key=lambda r: 0 if r.get("source_database") == "SOURCE_DATABASE_REFSEQ" else 1)
    out = []
    for r in reports:
        acc = r.get("accession")
        if not acc:
            continue
        pair = r.get("paired_accession")
        key = tuple(sorted(x for x in (acc, pair) if x))
        if key in seen_pairs:
            continue
        seen_pairs.add(key)
        out.append({
            "accession": acc,
            "organism": r.get("organism", {}).get("organism_name", ""),
            "strain": (r.get("organism", {}).get("infraspecific_names", {}) or {}).get("strain", ""),
            "level": r.get("assembly_info", {}).get("assembly_level", ""),
        })
        if len(out) >= limit:
            break
    return out


def download_genome(accession: str, cache_dir: Path,
                    want_gff: bool = False) -> dict:
    """Download one assembly. Returns {'fasta': Path, 'gff': Path|None}.

    Cached: a second call for the same accession does no network I/O.
    """
    cache_dir = Path(cache_dir)
    dest = cache_dir / accession
    fa = next(iter(sorted(dest.glob("*.fna"))), None)
    gf = dest / "genomic.gff"
    if fa and (not want_gff or gf.exists()):
        return {"fasta": fa, "gff": gf if gf.exists() else None, "cached": True}

    dest.mkdir(parents=True, exist_ok=True)
    inc = "include_annotation_type=GENOME_FASTA"
    if want_gff:
        inc += "&include_annotation_type=GENOME_GFF"
    url = f"{API}/genome/accession/{accession}/download?{inc}"
    blob = _get(url)
    try:
        zf = zipfile.ZipFile(io.BytesIO(blob))
    except zipfile.BadZipFile:
        raise FetchError(f"{accession}: server did not return a zip "
                         f"(first bytes: {blob[:120]!r})")
    for m in zf.namelist():
        base = m.rsplit("/", 1)[-1]
        if base.endswith(".fna") or base == "genomic.gff":
            (dest / base).write_bytes(zf.read(m))
    fa = next(iter(sorted(dest.glob("*.fna"))), None)
    if fa is None:
        raise FetchError(f"{accession}: no .fna in download")
    gf = dest / "genomic.gff"
    return {"fasta": fa, "gff": gf if gf.exists() else None, "cached": False}


# --------------------------------------------------------------- sequence
def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


_RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s: str) -> str:
    return s.translate(_RC)[::-1]


def find_gene(gff: Path, gene: str) -> dict | None:
    """Locate a gene in a GFF by Name=, gene=, or locus_tag=. Case-insensitive."""
    want = gene.strip().lower()
    product_hit = None
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] in ("region", "source"):
                continue
            attrs = dict(
                kv.split("=", 1) for kv in f[8].split(";") if "=" in kv
            )
            names = {
                (attrs.get("Name") or "").lower(),
                (attrs.get("gene") or "").lower(),
                (attrs.get("locus_tag") or "").lower(),
            }
            product = (attrs.get("product") or "").lower()
            if want not in names:
                # remember the first feature whose product text matches,
                # so "16S ribosomal RNA" or "hippurate hydrolase" also work
                if product_hit is None and want and want in product:
                    product_hit = (f, attrs)
                continue
            if True:
                return {
                    "seqid": f[0],
                    "start": int(f[3]),          # 1-based inclusive
                    "end": int(f[4]),
                    "strand": f[6],
                    "name": attrs.get("Name") or attrs.get("gene") or attrs.get("locus_tag"),
                    "locus_tag": attrs.get("locus_tag", ""),
                    "product": attrs.get("product", ""),
                }
    if product_hit is not None:
        f, attrs = product_hit
        return {
            "seqid": f[0],
            "start": int(f[3]),
            "end": int(f[4]),
            "strand": f[6],
            "name": (attrs.get("Name") or attrs.get("gene")
                     or attrs.get("locus_tag") or gene),
            "locus_tag": attrs.get("locus_tag", ""),
            "product": attrs.get("product", ""),
            "matched_by": "product",
        }
    return None


def extract_gene_sequence(fasta: Path, gff: Path, gene: str,
                          flank: int = 0) -> dict:
    hit = find_gene(gff, gene)
    if hit is None:
        raise FetchError(f"gene {gene!r} not found in {gff.parent.name}")
    seqs = read_fasta(fasta)
    contig = seqs.get(hit["seqid"])
    if contig is None:
        raise FetchError(f"contig {hit['seqid']} missing from {fasta.name}")
    s = max(0, hit["start"] - 1 - flank)
    e = min(len(contig), hit["end"] + flank)
    sub = contig[s:e]
    if hit["strand"] == "-":
        sub = revcomp(sub)
    hit["sequence"] = sub.upper()
    return hit


def parse_accession_or_sequence(text: str) -> str | None:
    """If the user pasted a raw sequence (or FASTA), return it; else None."""
    t = text.strip()
    if t.startswith(">"):
        t = "".join(l for l in t.splitlines()[1:])
    t = re.sub(r"\s", "", t)
    if len(t) >= 40 and re.fullmatch(r"[ACGTUNRYKMSWBVDHacgtunrykmswbvdh]+", t):
        return t.upper().replace("U", "T")
    return None


def similar_gene_names(gff: Path, gene: str, limit: int = 8) -> list[str]:
    """Annotation names that look like what the user asked for — so a failed
    lookup can say 'did you mean' instead of just 'not found'."""
    want = gene.strip().lower()
    stem = want[:3]
    found = set()
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            for key in ("Name", "gene"):
                m = re.search(rf"{key}=([^;]+)", f[8])
                if m and m.group(1).lower().startswith(stem):
                    found.add(m.group(1))
            m = re.search(r"product=([^;]+)", f[8])
            if m and want in m.group(1).lower():
                found.add(m.group(1))
    return sorted(found)[:limit]


# --------------------------------------------------------------- viruses
def virus_genomes(taxon: str | int, cache_dir: Path, limit: int = 20,
                  complete_only: bool = True) -> tuple[Path, int]:
    """Download complete genomes for a virus or phage taxon.

    complete_only matters a great deal: without it NCBI Virus returns every
    deposited fragment. For phage lambda that is 596 sequences with a median
    length of 130 bp, which would make the inclusivity number meaningless.
    With it, 7 genomes of ~48.5 kb.
    """
    cache_dir = Path(cache_dir)
    dest = cache_dir / f"virus_{str(taxon).replace(' ', '_')}"
    out = dest / "genomic.fna"
    if out.exists() and out.stat().st_size > 0:
        return out, sum(1 for l in open(out) if l.startswith(">"))

    dest.mkdir(parents=True, exist_ok=True)
    q = urllib.parse.quote(str(taxon))
    url = (f"{API}/virus/taxon/{q}/genome/download?include_sequence=GENOME"
           + ("&complete_only=true" if complete_only else ""))
    blob = _get(url)
    try:
        zf = zipfile.ZipFile(io.BytesIO(blob))
    except zipfile.BadZipFile:
        raise FetchError(f"virus download failed for {taxon!r}")
    src = next((m for m in zf.namelist() if m.endswith("genomic.fna")), None)
    if src is None:
        raise FetchError(f"no genome sequences returned for {taxon!r}")

    seqs = {}
    name = None
    for raw in zf.read(src).decode().splitlines():
        if raw.startswith(">"):
            name = raw[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(raw.strip())
    joined = {k: "".join(v) for k, v in seqs.items() if v}
    if not joined:
        raise FetchError(f"no genome sequences returned for {taxon!r}")

    # keep near-full-length records only, then cap the count
    longest = max(len(v) for v in joined.values())
    keep = {k: v for k, v in joined.items() if len(v) >= 0.8 * longest}
    items = sorted(keep.items(), key=lambda kv: -len(kv[1]))[:limit]
    with open(out, "w") as fh:
        for k, v in items:
            fh.write(f">{k}\n{v}\n")
    return out, len(items)


def child_species(taxon: str | int, limit: int = 6) -> list[dict]:
    """Species *inside* a genus or family, ranked by how well sequenced.

    sibling_taxa walks up then across, which is right for finding what a
    species must be distinguished from. For "which species of Campylobacter
    did you mean?" the answer is one level down, not across.
    """
    me = resolve_taxon(taxon)
    out = []
    for child in me.get("children", []):
        try:
            c = resolve_taxon(child)
        except FetchError:
            continue
        if not _is_real_species(c["organism_name"]):
            continue
        n = _assembly_count(c["tax_id"])
        if n:
            out.append((n, c))
    out.sort(key=lambda x: -x[0])
    return [c for _, c in out[:limit]]
