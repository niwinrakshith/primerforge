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


HTTP_CACHE = Path("cache/http")
HTTP_TTL = 7 * 24 * 3600          # metadata changes slowly; a week is safe


def _get_json(url: str) -> dict:
    """JSON from NCBI, cached on disk for a week.

    Finding relatives walks the taxonomy one node at a time, which is
    dozens of requests; caching makes the second design for any organism
    in a genus start in seconds.
    """
    import hashlib
    key = hashlib.sha1(url.encode()).hexdigest()
    p = HTTP_CACHE / key[:2] / f"{key}.json"
    try:
        if p.exists() and time.time() - p.stat().st_mtime < HTTP_TTL:
            return json.loads(p.read_text())
    except Exception:                                     # noqa: BLE001
        pass
    d = json.loads(_get(url).decode())
    try:
        if "error" not in d:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps(d))
    except Exception:                                     # noqa: BLE001
        pass
    return d


# --------------------------------------------------------------- taxonomy
def _taxon_exact(name_or_taxid) -> dict | None:
    q = urllib.parse.quote(str(name_or_taxid).strip())
    try:
        d = _get_json(f"{API}/taxonomy/taxon/{q}")
    except FetchError:
        return None
    nodes = d.get("taxonomy_nodes") or []
    if not nodes or "taxonomy" not in nodes[0]:
        return None
    t = nodes[0]["taxonomy"]
    return {
        "tax_id": t["tax_id"],
        "organism_name": t.get("organism_name", str(name_or_taxid)),
        "lineage": t.get("lineage", []),
        "children": t.get("children", []),
    }


def suggest_taxa(text: str, limit: int = 6) -> list[dict]:
    """NCBI's name suggestions: 'H. pylori', 'T4 phage', common names."""
    q = str(text).strip()
    abbrev = re.match(r"^([A-Z])\.\s*([a-z]+)", q)
    queries = [q] + ([abbrev.group(2)] if abbrev else [])
    out, seen = [], set()
    for qq in queries:
        try:
            d = _get_json(f"{API}/taxonomy/taxon_suggest/{urllib.parse.quote(qq)}")
        except FetchError:
            continue
        for x in d.get("sci_name_and_ids", []) or []:
            tid, name = x.get("tax_id"), x.get("sci_name", "")
            if not tid or tid in seen:
                continue
            if abbrev and not (name.startswith(abbrev.group(1))
                               and abbrev.group(2) in name.lower()):
                continue
            seen.add(tid)
            out.append({"tax_id": int(tid), "name": name,
                        "matched": x.get("matched_term", "")})
    return out[:limit]


def resolve_taxon(name_or_taxid: str | int) -> dict:
    """Return {'tax_id', 'organism_name', 'lineage', 'children'} for any taxon.

    Exact names and taxids first; failing that, NCBI's own suggestion
    service, so shorthand such as 'H. pylori' or 'T4 phage' works.
    """
    t = _taxon_exact(name_or_taxid)
    if t:
        return t
    for s in suggest_taxa(str(name_or_taxid)):
        t = _taxon_exact(s["tax_id"])
        if t:
            t["read_as"] = f"{name_or_taxid} read as {t['organism_name']}"
            return t
    raise FetchError(f"taxon not found: {name_or_taxid!r}")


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


# whole words only: "bacterium" must reject "Clostridiales bacterium" but
# not Mycobacterium, Corynebacterium or Bifidobacterium
_JUNK = ("candidatus", "unclassified", "environmental", "uncultured",
         "metagenome", "sp.", "symbiont", "endosymbiont", "bacterium",
         "archaeon", "cf.", "aff.", "complex", "group", "clade")


def taxa_batch(ids) -> dict:
    """tax_id -> {name, rank, assemblies, children, lineage}, 100 per call."""
    ids = [str(i) for i in ids if str(i).strip()]
    out = {}
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        try:
            d = _get_json(f"{API}/taxonomy/taxon/{','.join(chunk)}")
        except FetchError:
            continue
        for n in d.get("taxonomy_nodes") or []:
            t = n.get("taxonomy")
            if not t:
                continue
            asm = next((c.get("count", 0) for c in (t.get("counts") or [])
                        if c.get("type") == "COUNT_TYPE_ASSEMBLY"), 0)
            out[int(t["tax_id"])] = {
                "tax_id": int(t["tax_id"]),
                "organism_name": t.get("organism_name", ""),
                "rank": (t.get("rank") or "").upper(),
                "assemblies": int(asm or 0),
                "children": [int(c) for c in t.get("children") or []],
                "lineage": [int(c) for c in t.get("lineage") or []],
            }
    return out


def _ok_name(name: str, virus: bool) -> bool:
    words = name.lower().split()
    if any(j in words for j in _JUNK):
        return False
    return True if virus else _is_real_species(name)


def relatives(taxon, limit: int = 6, virus: bool = False) -> list[dict]:
    """The closest sequenced relatives of a taxon, closest first.

    1. species in the same genus (members of the same species complex
       first, so M. canettii comes before M. avium for M. tuberculosis)
    2. if the genus has too few, the best-sequenced species of sister
       genera in the same family (Salmonella -> E. coli, Citrobacter ...)

    Uses batch taxonomy lookups, so it costs a handful of requests.
    """
    me = resolve_taxon(taxon)
    my_id = int(me["tax_id"])
    lin = [int(x) for x in me.get("lineage") or []]
    nodes = taxa_batch(lin)
    genus = next((t for t in reversed(lin) if nodes.get(t, {}).get("rank") == "GENUS"), None)
    family = next((t for t in reversed(lin) if nodes.get(t, {}).get("rank") == "FAMILY"), None)
    if genus is None and lin:
        genus = lin[-1]
    own_path = set(lin) | {my_id}

    def species_under(root: int, depth: int = 3) -> list[dict]:
        found, frontier = [], [root]
        for _ in range(depth):
            kids = []
            info = taxa_batch(frontier)
            for f in frontier:
                kids += info.get(f, {}).get("children", [])
            if not kids:
                break
            kinfo = taxa_batch(kids)
            frontier = []
            for k in kids:
                n = kinfo.get(k)
                if not n or k == my_id:
                    continue
                if n["rank"] in ("SPECIES",) or (virus and n["rank"] in ("SPECIES", "NO_RANK", "")):
                    found.append(n)
                elif n["rank"] not in ("STRAIN", "SUBSPECIES", "SEROTYPE", "ISOLATE",
                                       "SEROGROUP", "BIOTYPE", "FORMA", "VARIETAS"):
                    frontier.append(k)
            if not frontier:
                break
        return found

    out, seen = [], {my_id}
    # below species level (SARS-CoV-2 under its species, a serovar, a
    # variant), the nearest relatives are the other members of that species
    parent = lin[-1] if lin else None
    if parent is not None and nodes.get(parent, {}).get("rank") == "SPECIES":
        kids = taxa_batch(nodes[parent]["children"][:100])
        for n in sorted(kids.values(), key=lambda n: -n["assemblies"]):
            if n["tax_id"] in seen or len(out) >= max(1, limit // 3):
                continue
            if n["assemblies"] > 0 or virus:
                out.append(n)
                seen.add(n["tax_id"])
    if genus is not None:
        sp = [n for n in species_under(genus)
              if n["tax_id"] not in seen and n["assemblies"] > 0
              and _ok_name(n["organism_name"], virus)
              and n["tax_id"] not in own_path]
        # same complex first (shares an ancestor below the genus), then by
        # how well sequenced
        def closeness(n):
            shared = len(set(n["lineage"]) & own_path)
            return (-shared, -n["assemblies"])
        # half the slots for the nearest cousins, half for the
        # best-sequenced species of the genus: for P. falciparum that is
        # the ape parasites AND P. vivax / P. knowlesi, which are the ones
        # a clinical lab meets
        sp = [n for n in sp if "nom." not in n["organism_name"]] or sp
        near_quota = max(1, (limit + 1) // 2)
        for n in sorted(sp, key=closeness):
            if len(out) >= near_quota:
                break
            if n["tax_id"] in seen:
                continue
            out.append(n)
            seen.add(n["tax_id"])
        for n in sorted(sp, key=lambda n: -n["assemblies"]):
            if len(out) >= limit:
                break
            if n["tax_id"] in seen:
                continue
            out.append(n)
            seen.add(n["tax_id"])
    # mark relatives that sit with the target inside a species, complex or
    # group: a marker that cannot separate them is often expected biology
    below = set()
    if genus in lin:
        below = set(lin[lin.index(genus) + 1:])
    for n in out:
        n["same_group"] = bool(set(n.get("lineage", [])) & below)
    if len(out) < limit and family is not None:
        fam = taxa_batch([family]).get(family, {})
        genera = [g for g in fam.get("children", []) if g != genus][:60]
        ginfo = taxa_batch(genera)
        ranked = sorted((n for n in ginfo.values() if n["assemblies"] > 0),
                        key=lambda n: -n["assemblies"])
        for g in ranked:
            if len(out) >= limit:
                break
            kids = taxa_batch(g["children"][:100])
            best = sorted((n for n in kids.values()
                           if n["rank"] == "SPECIES" and n["assemblies"] > 0
                           and _ok_name(n["organism_name"], virus)
                           and n["tax_id"] not in seen),
                          key=lambda n: -n["assemblies"])
            if best:
                out.append(best[0])
                seen.add(best[0]["tax_id"])
    return out


def _is_real_species(name: str) -> bool:
    words = name.lower().split()
    if any(j in words for j in _JUNK):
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

    Looks through species complexes and groups (K. pneumoniae sits inside
    the "K. pneumoniae complex" node, not directly under Klebsiella).
    """
    me = resolve_taxon(taxon)
    frontier = list(me.get("children", []))
    found = []
    for _ in range(3):
        if not frontier:
            break
        info = taxa_batch(frontier)
        frontier = []
        for n in info.values():
            if n["rank"] == "SPECIES":
                if _is_real_species(n["organism_name"]) and n["assemblies"]:
                    found.append(n)
            elif n["rank"] in ("SPECIES_GROUP", "SPECIES_SUBGROUP", "NO_RANK",
                               "SUBGENUS", "SECTION", "SERIES", "CLADE", ""):
                frontier += n["children"][:200]
    found.sort(key=lambda n: -n["assemblies"])
    return found[:limit]


# ==========================================================================
# Diverse genome selection, for any organism
#
# Fifty genomes from one outbreak study are one genome fifty times. To make
# an inclusivity number mean something, genomes are picked to spread across
# countries, years and studies, which is the best proxy for lineage that
# NCBI's metadata offers before anything is downloaded.
# ==========================================================================
def _report_page(url: str) -> dict:
    try:
        return _get_json(url)
    except FetchError:
        return {}


def _year(s) -> str:
    m = re.search(r"(19|20)\d\d", str(s or ""))
    return m.group(0) if m else ""


_NO_VALUE = {"", "missing", "not applicable", "not collected", "unknown",
             "not provided", "na", "n/a", "none", "restricted access"}


def _country(s) -> str:
    c = str(s or "").split(":")[0].strip()
    return "" if c.lower() in _NO_VALUE else c


def pick_diverse(items: list, n: int, keys=("country", "year", "study")) -> list:
    """Greedy pick: each step takes the item adding the most unseen values.

    items keep their order as the tie-break, so callers put preferred ones
    (reference, RefSeq, complete) first.
    """
    seen = {k: set() for k in keys}
    pool = list(items)
    out = []
    while pool and len(out) < n:
        best_i, best_s = 0, -1
        for i, it in enumerate(pool):
            s = sum(1 for k in keys if it.get(k) and it[k] not in seen[k])
            if s > best_s:
                best_i, best_s = i, s
                if s == len(keys):
                    break
        it = pool.pop(best_i)
        out.append(it)
        for k in keys:
            if it.get(k):
                seen[k].add(it[k])
    return out


def genome_reports(taxon, max_reports: int = 1000,
                   complete_only: bool = True) -> list[dict]:
    """Assembly metadata for a taxon, one row per assembly (GCA/GCF merged)."""
    q = urllib.parse.quote(str(taxon))
    rows, token = [], None
    while len(rows) < max_reports:
        params = ["page_size=500"]
        if complete_only:
            params.append("filters.assembly_level=complete_genome")
        if token:
            params.append("page_token=" + urllib.parse.quote(token))
        d = _report_page(f"{API}/genome/taxon/{q}/dataset_report?" + "&".join(params))
        reps = d.get("reports") or []
        rows.extend(reps)
        token = d.get("next_page_token")
        if not token or not reps:
            break
    seen, out = set(), []
    rows.sort(key=lambda r: 0 if r.get("source_database") == "SOURCE_DATABASE_REFSEQ" else 1)
    for r in rows:
        acc = r.get("accession")
        pair = r.get("paired_accession")
        key = tuple(sorted(x for x in (acc, pair) if x))
        if not acc or key in seen:
            continue
        seen.add(key)
        ai = r.get("assembly_info", {}) or {}
        bs = ai.get("biosample", {}) or {}
        org = r.get("organism", {}) or {}
        # prefer the RefSeq accession of a pair: it carries the annotation
        use = acc
        if not acc.startswith("GCF_") and pair and pair.startswith("GCF_"):
            use = pair
        out.append({
            "accession": use,
            "organism": org.get("organism_name", ""),
            "strain": (org.get("infraspecific_names", {}) or {}).get("strain", "")
                      or bs.get("strain", ""),
            "level": ai.get("assembly_level", ""),
            "country": _country(bs.get("geo_loc_name")),
            "year": _year(bs.get("collection_date")),
            "study": ai.get("bioproject_accession", ""),
            "length": int((r.get("assembly_stats", {}) or {}).get("total_sequence_length", 0) or 0),
            "refseq": use.startswith("GCF_"),
        })
    return out


def reference_accession(taxon) -> str | None:
    q = urllib.parse.quote(str(taxon))
    d = _report_page(f"{API}/genome/taxon/{q}/dataset_report?page_size=5"
                     "&filters.reference_only=true")
    for r in d.get("reports") or []:
        acc = r.get("accession")
        pair = r.get("paired_accession")
        if acc and acc.startswith("GCF_"):
            return acc
        if pair and pair.startswith("GCF_"):
            return pair
        if acc:
            return acc
    return None


def diverse_genomes(taxon, n: int = 50, max_total_mb: int = 600) -> dict:
    """Up to n assemblies spread across countries, years and studies.

    The genome budget caps total download size, so a 23 Mb parasite gets
    fewer genomes than a 1.7 Mb bacterium. Returns
    {'picked': [...], 'available': int, 'complete_only': bool,
     'reference': accession or None}.
    """
    reps = genome_reports(taxon, complete_only=True)
    complete = True
    if len(reps) < min(n, 10):
        more = genome_reports(taxon, complete_only=False)
        have = {r["accession"] for r in reps}
        reps = reps + [r for r in more if r["accession"] not in have]
        complete = False
    if not reps:
        return {"picked": [], "available": 0, "complete_only": complete,
                "reference": None}
    sizes = sorted(r["length"] for r in reps if r["length"])
    med = sizes[len(sizes) // 2] if sizes else 5_000_000
    budget_n = max(3, int(max_total_mb * 1_000_000 / max(med, 1)))
    n = min(n, budget_n)

    ref = reference_accession(taxon)
    # reference first, then complete genomes, then RefSeq, then the rest
    reps.sort(key=lambda r: (r["accession"] != ref,
                             r["level"] != "Complete Genome",
                             not r["refseq"]))
    # one assembly per strain name
    seen_strain, uniq = set(), []
    for r in reps:
        s = (r["strain"] or "").lower()
        if s and s in seen_strain:
            continue
        seen_strain.add(s)
        uniq.append(r)
    picked = pick_diverse(uniq, n)
    return {"picked": picked, "available": len(reps),
            "complete_only": complete, "reference": ref,
            "budget_note": (f"limited to {n} genomes by size "
                            f"(~{med / 1e6:.1f} Mb each)"
                            if n == budget_n else "")}


def download_genomes(accessions: list, cache_dir: Path,
                     gff_for: set | None = None, batch: int = 20,
                     progress=None) -> dict:
    """Batch download; returns accession -> {'fasta','gff'}. Cached."""
    say = progress or (lambda *_: None)
    cache_dir = Path(cache_dir)
    gff_for = set(gff_for or ())
    out, todo = {}, []
    for acc in accessions:
        dest = cache_dir / acc
        fa = next(iter(sorted(dest.glob("*.fna"))), None) if dest.exists() else None
        gf = dest / "genomic.gff"
        if fa and (acc not in gff_for or gf.exists()):
            out[acc] = {"fasta": fa, "gff": gf if gf.exists() else None}
        else:
            todo.append(acc)
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        want_gff = any(a in gff_for for a in chunk)
        inc = "include_annotation_type=GENOME_FASTA"
        if want_gff:
            inc += "&include_annotation_type=GENOME_GFF"
        say(f"  downloading genomes {i + 1}-{i + len(chunk)} of {len(todo)}")
        try:
            blob = _get(f"{API}/genome/accession/{','.join(chunk)}/download?{inc}")
            zf = zipfile.ZipFile(io.BytesIO(blob))
        except Exception:                                     # noqa: BLE001
            # one bad accession can sink a batch: fall back to one by one
            for acc in chunk:
                try:
                    got = download_genome(acc, cache_dir, want_gff=acc in gff_for)
                    out[acc] = {"fasta": got["fasta"], "gff": got["gff"]}
                except Exception as e:                        # noqa: BLE001
                    say(f"  ! skipped {acc}: {e}")
            continue
        for m in zf.namelist():
            parts = m.split("/")
            if len(parts) < 4:
                continue
            acc, base = parts[-2], parts[-1]
            if base.endswith(".fna") or base == "genomic.gff":
                d = cache_dir / acc
                d.mkdir(parents=True, exist_ok=True)
                (d / base).write_bytes(zf.read(m))
        for acc in chunk:
            d = cache_dir / acc
            fa = next(iter(sorted(d.glob("*.fna"))), None) if d.exists() else None
            if fa:
                gf = d / "genomic.gff"
                out[acc] = {"fasta": fa, "gff": gf if gf.exists() else None}
            else:
                say(f"  ! {acc}: no sequence returned")
    return out


# ==========================================================================
# Viruses: diverse complete genomes by accession, and annotation
# ==========================================================================
def _virus_row(r: dict) -> dict:
    v = r.get("virus", {}) or {}
    iso = r.get("isolate", {}) or {}
    loc = r.get("location", {}) or {}
    return {
        "accession": r.get("accession"),
        "organism": v.get("organism_name", ""),
        "lineage": v.get("pangolin_classification", "") or "",
        "country": _country(loc.get("geographic_location")),
        "year": _year(iso.get("collection_date")),
        "study": ",".join(r.get("bioprojects", []) or [])[:40],
        "length": int(r.get("length", 0) or 0),
        "refseq": str(r.get("source_database", "")).lower() == "refseq",
        "complete": r.get("completeness") == "COMPLETE",
        "annotated": bool(r.get("is_annotated")),
    }


def virus_reports(taxon, max_reports: int = 2000) -> tuple[list, str]:
    """Complete genomes of a virus taxon, with a note on how they were found.

    Very large taxa (SARS-CoV-2 has millions of records) time out on a full
    query, so recent releases are used instead.
    """
    import datetime as _dt
    q = urllib.parse.quote(str(taxon))
    base = f"{API}/virus/taxon/{q}/dataset_report?page_size=1000&filter.complete_only=true"
    rows, note = [], ""
    d = _report_page(base)
    if d.get("reports"):
        rows = d["reports"]
        token = d.get("next_page_token")
        while token and len(rows) < max_reports:
            d = _report_page(base + "&page_token=" + urllib.parse.quote(token))
            rows += d.get("reports") or []
            token = d.get("next_page_token")
    else:
        today = _dt.date.today()
        for days in (90, 365, 1095):
            since = (today - _dt.timedelta(days=days)).isoformat()
            d = _report_page(base + f"&filter.released_since={since}T00:00:00Z")
            if len(d.get("reports") or []) >= 50:
                rows = d["reports"]
                note = (f"this virus has too many sequences to scan in full; "
                        f"genomes released in the last {days} days were used, "
                        "plus the reference")
                break
    ref = _report_page(f"{API}/virus/taxon/{q}/dataset_report?page_size=5"
                       "&filter.refseq_only=true").get("reports") or []
    out, seen = [], set()
    for r in ref + rows:
        row = _virus_row(r)
        if not row["accession"] or row["accession"] in seen:
            continue
        if not row["complete"] and not row["refseq"]:
            continue
        seen.add(row["accession"])
        out.append(row)
    return out, note


def diverse_virus_genomes(taxon, n: int = 50) -> dict:
    rows, note = virus_reports(taxon)
    if not rows:
        return {"picked": [], "available": 0, "note": note, "reference": None}
    longest = max(r["length"] for r in rows)
    # segmented viruses aside, a complete genome is near full length
    rows = [r for r in rows if r["length"] >= 0.8 * longest or r["refseq"]]
    rows.sort(key=lambda r: (not r["refseq"], not r["annotated"]))
    ref = next((r["accession"] for r in rows if r["refseq"]), rows[0]["accession"])
    picked = pick_diverse(rows, n, keys=("lineage", "country", "year", "study"))
    return {"picked": picked, "available": len(rows), "note": note,
            "reference": ref}


def download_virus(accessions: list, cache_dir: Path, tag: str,
                   annotation_for: str | None = None) -> dict:
    """One fasta for these virus genomes, plus the annotation of one of them."""
    cache_dir = Path(cache_dir)
    dest = cache_dir / f"virusset_{tag}"
    dest.mkdir(parents=True, exist_ok=True)
    fa = dest / "genomes.fna"
    ann = dest / "annotation.jsonl"
    if not fa.exists():
        recs = {}
        for i in range(0, len(accessions), 100):
            chunk = accessions[i:i + 100]
            blob = _get(f"{API}/virus/accession/{','.join(chunk)}/genome/download"
                        "?include_sequence=GENOME")
            zf = zipfile.ZipFile(io.BytesIO(blob))
            src = next((m for m in zf.namelist() if m.endswith("genomic.fna")), None)
            if src:
                name = None
                for raw in zf.read(src).decode().splitlines():
                    if raw.startswith(">"):
                        name = raw[1:].split()[0]
                        recs[name] = []
                    elif name:
                        recs[name].append(raw.strip())
        with open(fa, "w") as fh:
            for k, v in recs.items():
                fh.write(f">{k}\n{''.join(v)}\n")
    if annotation_for and not ann.exists():
        try:
            blob = _get(f"{API}/virus/accession/{annotation_for}/genome/download"
                        "?include_sequence=NONE&aux_report=ANNOTATION")
            zf = zipfile.ZipFile(io.BytesIO(blob))
            src = next((m for m in zf.namelist()
                        if m.endswith("annotation_report.jsonl")), None)
            if src:
                ann.write_bytes(zf.read(src))
        except Exception:                                     # noqa: BLE001
            pass
    return {"fasta": fa, "annotation": ann if ann.exists() else None}


def virus_hosts(taxon, limit: int = 3) -> list[str]:
    """Most common hosts recorded for a virus's genomes, as species names.

    NCBI often records a phage host only as a genus ("Escherichia"); that is
    turned into the genus's best-sequenced species (E. coli), since a host
    check needs a genome.
    """
    from collections import Counter
    try:
        taxon = resolve_taxon(taxon)["tax_id"]
    except FetchError:
        pass
    q = urllib.parse.quote(str(taxon))
    d = _report_page(f"{API}/virus/taxon/{q}/dataset_report?page_size=200")
    c = Counter()
    for r in d.get("reports") or []:
        h = (r.get("host") or {}).get("organism_name")
        if h:
            c[h] += 1
    out = []
    for name, _ in c.most_common(limit + 2):
        low = name.lower()
        if any(w in low.split() for w in ("complex", "group", "sp.", "unclassified")):
            continue
        if len(out) >= limit:
            break
        if len(name.split()) == 1:
            try:
                sp = child_species(name, limit=1)
                if sp:
                    name = sp[0]["organism_name"]
            except FetchError:
                pass
        if name not in out:
            out.append(name)
    return out


def paired_accession(acc: str) -> str | None:
    """GCF_x <-> GCA_y: the other database's copy of the same assembly.

    RefSeq and the submitter's GenBank record can carry different
    annotation; eukaryote RefSeq records often omit rRNA genes that the
    submitter annotated.
    """
    try:
        d = _get_json(f"{API}/genome/accession/{urllib.parse.quote(acc)}/dataset_report")
    except FetchError:
        return None
    for r in d.get("reports") or []:
        p = r.get("paired_accession") or (r.get("assembly_info", {})
                                         .get("paired_assembly", {}) or {}).get("accession")
        if p and p != acc:
            return p
    return None
