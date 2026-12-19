"""One resolver for any organism and any gene.

  organism + gene      ->  every copy of that gene across many genomes
  organism, no gene    ->  a region present in every strain, absent from
                           relatives, found by scanning whole genomes

Bacteria, fungi, parasites, viruses and phages all take the same path.
The only branch is where genomes come from: NCBI Datasets genomes for
cellular organisms, NCBI Virus for viruses, since that is how NCBI stores
them.
"""
from __future__ import annotations

from collections import Counter
from pathlib import Path

from . import conserved, fetch, genes, ispcr, specific
from .targets import Target

VIRUS_ROOT = 10239
MAX_HOST_MB = 200          # larger genomes (human, plants) cannot be fetched whole
MAX_DISTINCT = 400         # distinct copies aligned; rarer ones are dropped


class GeneChoice(Exception):
    """The gene could not be pinned down; carries the options to ask about."""

    def __init__(self, organism: str, query: str, candidates: list, reason: str):
        super().__init__(reason)
        self.organism = organism
        self.query = query
        self.candidates = candidates
        self.reason = reason


def is_virus(tax: dict) -> bool:
    return VIRUS_ROOT in (tax.get("lineage") or []) or tax.get("tax_id") == VIRUS_ROOT


def _genome_mb(taxon) -> float:
    reps = fetch.genome_reports(taxon, max_reports=5, complete_only=False)
    sizes = [r["length"] for r in reps if r["length"]]
    return (sorted(sizes)[len(sizes) // 2] / 1e6) if sizes else 0.0


# --------------------------------------------------------------------------
# Getting genomes and annotation, cellular or viral
# --------------------------------------------------------------------------
def _cellular_set(tax: dict, n: int, cache: Path, say) -> dict:
    d = fetch.diverse_genomes(tax["tax_id"], n)
    if not d["picked"]:
        raise fetch.FetchError(f"no genome assemblies found for {tax['organism_name']}")
    picked = d["picked"]
    ref = d["reference"]
    accs = [r["accession"] for r in picked]
    if ref and ref not in accs:
        accs = [ref] + accs[:-1] if len(accs) >= n else [ref] + accs
    say(f"  {len(accs)} genomes chosen from {d['available']} available "
        f"({len({r['country'] for r in picked if r['country']})} countries, "
        f"{len({r['study'] for r in picked if r['study']})} studies)"
        + (f"; {d['budget_note']}" if d.get("budget_note") else ""))
    got = fetch.download_genomes(accs, cache, gff_for={ref} if ref else set(),
                                 progress=say)
    # annotation: the reference, else the first annotated RefSeq genome
    gff, anno_acc = None, None
    order = ([ref] if ref else []) + [a for a in accs if a != ref and a.startswith("GCF_")]
    for a in order[:4]:
        g = got.get(a, {}).get("gff")
        if g is None:
            try:
                g = fetch.download_genome(a, cache, want_gff=True)["gff"]
            except Exception:                                 # noqa: BLE001
                g = None
        if g is not None:
            gff, anno_acc = g, a
            break
    return {"virus": False, "genomes": {a: got[a]["fasta"] for a in got},
            "gff": gff, "anno_acc": anno_acc,
            "complete_only": d["complete_only"], "available": d["available"],
            "note": ("" if d["complete_only"] else
                     "few complete genomes exist, so draft assemblies were included")}


def _virus_set(tax: dict, n: int, cache: Path, say) -> dict:
    d = fetch.diverse_virus_genomes(tax["tax_id"], n)
    if not d["picked"]:
        raise fetch.FetchError(
            f"no complete genomes of {tax['organism_name']} in NCBI Virus. "
            "For an unsequenced isolate, paste its sequence instead.")
    accs = [r["accession"] for r in d["picked"]]
    ref = d["reference"]
    if ref and ref not in accs:
        accs = [ref] + accs[:-1]
    say(f"  {len(accs)} complete genomes chosen from {d['available']}"
        f" ({len({r['lineage'] for r in d['picked'] if r['lineage']})} lineages, "
        f"{len({r['country'] for r in d['picked'] if r['country']})} countries)")
    if d["note"]:
        say("  " + d["note"])
    vs = fetch.download_virus(accs, cache, tag=f"{tax['tax_id']}_{len(accs)}",
                              annotation_for=ref)
    return {"virus": True, "genomes": {"genomes": vs["fasta"]},
            "annotation": vs["annotation"], "anno_acc": ref,
            "available": d["available"], "note": d["note"]}


def _features(gs: dict) -> list:
    if gs["virus"]:
        return genes.features_from_virus_json(gs["annotation"]) if gs.get("annotation") else []
    return genes.features_from_gff(gs["gff"]) if gs.get("gff") else []


def _anno_fasta(gs: dict) -> Path:
    if gs["virus"]:
        return gs["genomes"]["genomes"]
    if gs.get("anno_fasta"):
        return gs["anno_fasta"]
    return gs["genomes"][gs["anno_acc"]]


def _other_annotations(gs: dict, cache: Path, say):
    """Further annotations to search when the first lacks the gene:
    the submitter's (GenBank) copy of the annotated assembly, then other
    annotated genomes in the set. Yields (features, fasta, accession)."""
    if gs["virus"] or not gs.get("anno_acc"):
        return
    tried = {gs["anno_acc"]}
    pair = fetch.paired_accession(gs["anno_acc"])
    order = ([pair] if pair else []) + [a for a in gs["genomes"]
                                         if a.startswith("GCF_")][:3]
    for acc in order:
        if acc in tried:
            continue
        tried.add(acc)
        try:
            got = fetch.download_genome(acc, cache, want_gff=True)
        except Exception:                                     # noqa: BLE001
            continue
        if got.get("gff"):
            yield genes.features_from_gff(got["gff"]), got["fasta"], acc


# --------------------------------------------------------------------------
# Exclusion set: closest relatives, the host, and anything named
# --------------------------------------------------------------------------
def _add_exclusions(t: Target, tax: dict, virus: bool, cache: Path,
                    n_relatives: int, n_relative_genomes: int,
                    host: str | None, extra: list, say) -> None:
    if n_relatives:
        try:
            sibs = fetch.relatives(tax["tax_id"], limit=n_relatives, virus=virus)
        except Exception as e:                                # noqa: BLE001
            say(f"  ! could not look up relatives: {e}")
            sibs = []
        say("  closest relatives used as non-targets: "
            + (", ".join(s["organism_name"] for s in sibs) or "none found"))
        t.meta.setdefault("same_group", [])
        t.meta["same_group"] += [s["organism_name"] for s in sibs if s.get("same_group")]
        for s in sibs:
            try:
                if virus:
                    d = fetch.diverse_virus_genomes(s["tax_id"], 3)
                    if not d["picked"]:
                        continue
                    vs = fetch.download_virus(
                        [r["accession"] for r in d["picked"]], cache,
                        tag=f"{s['tax_id']}_rel")
                    t.exclude[s["organism_name"].replace(" ", "_")] = vs["fasta"]
                else:
                    for a in fetch.genome_accessions(s["tax_id"], limit=n_relative_genomes):
                        got = fetch.download_genome(a["accession"], cache)
                        t.exclude[f"{a['accession']}:{s['organism_name']}".replace(" ", "_")] = got["fasta"]
            except Exception as e:                            # noqa: BLE001
                say(f"  ! skipped relative {s['organism_name']}: {e}")
    for name in ([host] if host else []) + list(extra or []):
        if not name or not str(name).strip():
            continue
        try:
            mb = _genome_mb(name)
            if mb > MAX_HOST_MB:
                note = (f"{name} genome is {mb:.0f} Mb, too large to download; "
                        "specificity against it was not checked in silico")
                t.notes.append(note)
                say("  ! " + note)
                continue
            for a in fetch.genome_accessions(name, limit=1):
                got = fetch.download_genome(a["accession"], cache)
                t.exclude[f"{a['accession']}:{name}".replace(" ", "_")] = got["fasta"]
                say(f"  background {name} {a['accession']}")
        except Exception as e:                                # noqa: BLE001
            say(f"  ! could not add {name!r}: {e}")


# --------------------------------------------------------------------------
# From copies to a template with a per-position profile
# --------------------------------------------------------------------------
def _template_from_copies(copies: list, label: str, workdir: Path, say) -> dict:
    cnt = Counter(c["seq"] for c in copies)
    distinct = cnt.most_common()
    dropped = 0
    if len(distinct) > MAX_DISTINCT:
        dropped = sum(n for _, n in distinct[MAX_DISTINCT:])
        distinct = distinct[:MAX_DISTINCT]
    names = {f"v{i}": s for i, (s, _) in enumerate(distinct)}
    weights = {f"v{i}": n for i, (_, n) in enumerate(distinct)}
    aligned = genes.align(names, workdir / "align")
    pr = genes.profile(aligned, weights)
    cons_copy = pr["conservation"]
    conservation = cons_copy
    units_of = {}
    for c in copies:
        units_of.setdefault(c["seq"], set()).add(c["unit"])
    n_units = len({c["unit"] for c in copies})
    multi = len(copies) > n_units
    if multi:
        # a strain needs only ONE copy to amplify: a position counts as
        # conserved in a genome if any of its copies has the consensus base
        # (P. falciparum's A- and S-type 18S differ from each other, but
        # every strain carries both)
        seqs = [s for s, _ in distinct]
        cons = pr["consensus"]
        conservation = []
        for i, b in enumerate(cons):
            hit = set()
            for k, (row, _) in enumerate(pr["rows"]):
                if row[i] == b:
                    hit |= units_of.get(seqs[k], set())
            conservation.append(round(len(hit) / n_units, 4))
    var = sum(1 for x in conservation if x < 0.95)
    say(f"  {len(copies)} copies, {len(cnt)} distinct versions; "
        f"{var} of {len(pr['consensus'])} positions vary in >5% of "
        + ("genomes (counting any copy)" if multi else "copies"))
    return {
        "desc": (f"{label}: consensus of {len(copies)} copies "
                 f"({len(cnt)} distinct), {len(pr['consensus'])} bp"),
        "seq": pr["consensus"],
        "meta": {"conservation": conservation, "conservation_copies": cons_copy,
                 "rows": pr["rows"], "multi_copy": multi,
                 "n_copies": len(copies), "n_distinct": len(cnt),
                 "rare_dropped": dropped, "variable_positions": var},
    }


def _include_set(gs: dict, units_with: set, workdir: Path) -> tuple[dict, bool]:
    """Inclusivity set: the genomes that carry the target."""
    if gs["virus"]:
        src = gs["genomes"]["genomes"]
        out = Path(workdir) / "target_genomes.fna"
        keep, name = False, None
        with open(src) as fh, open(out, "w") as o:
            for line in fh:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    keep = name in units_with
                if keep:
                    o.write(line)
        return {"genomes": out}, True
    return {a: p for a, p in gs["genomes"].items() if a in units_with}, False


# --------------------------------------------------------------------------
def resolve_gene(organism: str, gene_query: str, workdir: Path, cache: Path,
                 n_targets: int = 50, n_relatives: int = 6,
                 n_relative_genomes: int = 1, host: str | None = None,
                 extra_exclude: list | None = None, choice: str | None = None,
                 progress=None) -> Target:
    say = progress or (lambda *_: None)
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    cache = Path(cache)
    tax = fetch.resolve_taxon(organism)
    virus = is_virus(tax)
    say(f"target: {tax['organism_name']} (taxid {tax['tax_id']}), "
        f"gene: {gene_query}")
    gs = _virus_set(tax, n_targets, cache, say) if virus else _cellular_set(tax, n_targets, cache, say)

    feats = _features(gs)
    if not feats:
        raise fetch.FetchError(
            f"no annotated genome of {tax['organism_name']} was found to look "
            f"up {gene_query!r}. Paste the gene sequence instead.")
    cands, matched = genes.gene_candidates_any(feats, gene_query, tax["organism_name"])
    if not cands:
        for f2, fa2, acc2 in _other_annotations(gs, cache, say):
            c2, m2 = genes.gene_candidates_any(f2, gene_query, tax["organism_name"])
            if c2:
                say(f"  {gene_query!r} is not in the RefSeq annotation; "
                    f"found it in {acc2}")
                feats, cands, matched = f2, c2, m2
                gs["anno_acc"], gs["anno_fasta"] = acc2, fa2
                break
    if matched != gene_query and cands:
        say(f"  no annotation says {gene_query!r}; matched {matched!r} instead")
    if choice:
        pick = [c for c in cands if c["key"].lower() == choice.lower()]
        if not pick:
            pick = [c for c in genes.gene_candidates(feats, choice, tax["organism_name"])
                    if c["score"] >= 90]
        cands = pick
    if not cands:
        near = genes.gene_candidates(feats, gene_query[:3], tax["organism_name"])
        raise GeneChoice(tax["organism_name"], gene_query, near,
                         f"{gene_query!r} was not found in the "
                         f"{tax['organism_name']} annotation")
    if not choice and genes.is_ambiguous(cands):
        raise GeneChoice(tax["organism_name"], gene_query, cands,
                         f"{gene_query!r} matches several genes")
    chosen = cands[0]
    if chosen.get("legacy"):
        say("  " + chosen["legacy"])

    # seed: the copy of the most common length in the annotated genome
    lens = Counter(f["end"] - f["start"] for f in chosen["features"])
    modal = lens.most_common(1)[0][0]
    feat = next(f for f in chosen["features"] if f["end"] - f["start"] == modal)
    seed = genes.extract(_anno_fasta(gs), feat)
    label = chosen["key"] + (f" ({chosen['product']})"
                             if chosen["product"] and chosen["product"] != chosen["key"] else "")
    say(f"  {label}: {len(seed)} bp in {gs['anno_acc']}; searching every genome")

    col = genes.collect_copies(seed, gs["genomes"], workdir, per_record=virus,
                               progress=say)
    if not col["copies"]:
        raise fetch.FetchError(f"{chosen['key']} was not found in any genome")
    tmpl = _template_from_copies(col["copies"], label, workdir, say)
    tmpl["meta"]["gene"] = chosen["key"]

    include, per_record = _include_set(gs, col["units_with"], workdir)
    t = Target(kind="gene", name=f"{tax['organism_name']} {chosen['key']}",
               include=include,
               include_unit=("virus genomes carrying the gene" if virus
                             else "genomes carrying the gene"),
               exclude_unit="non-target genomes")
    t.templates = [tmpl]
    t.per_record = per_record
    n_all = len(col["units_with"]) + len(col["units_without"])
    t.notes.append(
        f"{chosen['key']} was found in {len(col['units_with'])} of {n_all} "
        f"{tax['organism_name']} genomes; inclusivity is counted over those.")
    if col["units_without"]:
        t.notes.append("Genomes without the gene: "
                       + ", ".join(sorted(col["units_without"])[:10])
                       + (" …" if len(col["units_without"]) > 10 else ""))
    per_genome = Counter(c["unit"] for c in col["copies"])
    if max(per_genome.values()) > 1:
        v = sorted(per_genome.values())
        t.notes.append(f"Multi-copy target: {v[0]}–{v[-1]} copies per genome "
                       f"(median {v[len(v) // 2]}).")
    if gs.get("note"):
        t.notes.append(gs["note"].capitalize() + ".")
    if chosen.get("legacy"):
        t.notes.append(chosen["legacy"].capitalize() + ".")
    if n_all < 10:
        t.notes.append(f"Only {n_all} genomes were available, so the coverage "
                       "figure rests on few strains.")
    _add_exclusions(t, tax, virus, cache, n_relatives, n_relative_genomes,
                    host, extra_exclude or [], say)
    # the same gene in the relatives, aligned to the target, so primers can
    # be aimed at the bases where they differ
    if t.exclude:
        try:
            nt = specific.homolog_rows(tmpl["seq"], t.exclude,
                                       workdir / "homologs", per_record=virus)
        except Exception as e:                                # noqa: BLE001
            nt = []
            say(f"  ! could not compare with relatives' copies: {e}")
        tmpl["meta"]["nt_rows"] = nt
        if nt:
            units_h = sorted({u for u, _ in nt})
            say(f"  {chosen['key']} also occurs in {len(units_h)} non-target "
                "genome(s); primers will be aimed at where they differ if needed")
            t.meta["homolog_in"] = units_h
    t.meta.update({"taxid": tax["tax_id"], "virus": virus, "gene": chosen["key"],
                   "product": chosen["product"], "genomes_total": n_all,
                   "genomes_with": len(col["units_with"])})
    return t


def resolve_organism(organism: str, workdir: Path, cache: Path,
                     n_targets: int = 30, n_relatives: int = 6,
                     n_relative_genomes: int = 1, host: str | None = None,
                     extra_exclude: list | None = None, rules=None,
                     window: int = 400, max_regions: int = 6,
                     progress=None) -> Target:
    """No gene named: find a region in every strain and in no relative."""
    say = progress or (lambda *_: None)
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    tax = fetch.resolve_taxon(organism)
    virus = is_virus(tax)
    say(f"target: {tax['organism_name']} (taxid {tax['tax_id']}), no gene named")
    gs = _virus_set(tax, n_targets, cache, say) if virus else _cellular_set(tax, n_targets, cache, say)
    t = Target(kind="organism", name=tax["organism_name"],
               include=dict(gs["genomes"]),
               include_unit="virus genomes" if virus else "target genomes",
               exclude_unit="non-target genomes")
    t.per_record = virus
    _add_exclusions(t, tax, virus, cache, n_relatives, n_relative_genomes,
                    host, extra_exclude or [], say)
    dbdir = workdir / "regiondb"
    tdb, n_inc = ispcr.build_db(t.include, dbdir, "targets", per_record=virus)
    ndb = None
    if t.exclude:
        ndb, _ = ispcr.build_db(t.exclude, dbdir, "nontargets", per_record=virus)

    # the anchor: the annotated/reference genome
    if virus:
        recs = fetch.read_fasta(gs["genomes"]["genomes"])
        ref = gs.get("anno_acc") or next(iter(recs))
        key = next((k for k in recs if k.split(".")[0] == str(ref).split(".")[0]),
                   next(iter(recs)))
        anchor = workdir / "anchor.fna"
        anchor.write_text(f">{key}\n{recs[key]}\n")
    else:
        anchor = gs["genomes"].get(gs.get("anno_acc")) or next(iter(gs["genomes"].values()))
    say("  scanning the genome for regions present in every strain and no relative")
    alen = sum(len(v) for v in fetch.read_fasta(anchor).values())
    step = max(window // 2, alen // 20000)       # at most ~20k windows
    regions = conserved.find_regions(anchor, tdb, n_inc, ndb, rules,
                                     window=window, step=step,
                                     max_regions=max_regions, progress=say)
    if not regions:
        raise fetch.FetchError(
            "no region was found that is present in nearly every target genome "
            "and absent from every relative tested. Try naming a gene, or "
            "fewer relatives.")
    for r in regions[:3]:
        col = genes.collect_copies(r["sequence"], t.include, workdir / r["id"].replace(":", "_"),
                                   per_record=virus)
        if not col["copies"]:
            continue
        # a region is single-copy by construction; keep one copy per genome
        one = {}
        for c in col["copies"]:
            one.setdefault(c["unit"], c)
        tm = _template_from_copies(list(one.values()),
                                   f"conserved region {r['id']}",
                                   workdir / r["id"].replace(":", "_"), say)
        tm["meta"].update({k: r[k] for k in ("id", "present_in", "of_targets",
                                             "mean_identity", "gc")})
        t.templates.append(tm)
    t.regions = regions
    t.meta.update({"taxid": tax["tax_id"], "virus": virus})
    return t
