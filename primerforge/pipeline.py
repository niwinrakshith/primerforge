"""Orchestration.

This module knows nothing about organisms, resistance genes or viruses. It
asks a resolver for a Target — what must amplify, what must not, and a
template to design on — and then runs the same design and in-silico PCR
engine over whatever comes back.
"""
from __future__ import annotations

import json
import re
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import (conserved, degenerate, design, fetch, ispcr, specific,
               targets, universal)
from .rules import for_mode


@dataclass
class Request:
    target: str                       # organism, gene family, virus, taxid
    gene: str | None = None           # gene name, locus tag, or pasted sequence
    mode: str = "qpcr"                # 'qpcr' | 'conventional'
    kind: str = "auto"                # auto | species | amr | virus | sequence
    n_target_genomes: int = 5
    n_nontarget_species: int = 6
    n_nontarget_genomes: int = 1
    extra_nontargets: list = field(default_factory=list)
    host: str | None = None           # for virus/phage, and AMR host check
    background_sequence: str | None = None   # pasted non-targets
    max_sets: int = 5
    resolve_dimers: bool = True       # try alternative designs to clear a cross-dimer
    cover_family: bool = True         # split a diverse family across assays
    amr_groups: object = "main"       # main | top2 | all | [group labels]
    cover_target_pct: float = 95.0    # coverage to aim for
    max_assays: int = 4
    window: int = 400
    max_regions: int = 6
    n_genomes: int = 50               # target genomes for organism/gene designs
    gene_choice: str | None = None    # answer to "which gene did you mean?"
    degenerate: str = "auto"          # never | auto | always
    plasmid_text: str | None = None   # GenBank/FASTA of a plasmid
    plasmid_job: str = "auto"         # insert | detect | feature
    plasmid_feature: str | None = None
    insert_len: int | None = None     # for an empty vector: expected insert
    rt: bool = False                  # RT-qPCR: design on transcripts
    variant: str | None = None        # one transcript variant (NM_...)
    clone: bool = False               # cloning primers
    clone_method: str = "auto"        # restriction | gibson | goldengate
    insert_text: str | None = None    # the fragment to clone (FASTA/GenBank)
    insert_feature: str | None = None
    vector_text: str | None = None    # the destination vector
    tag: str | None = None            # fuse to this vector tag (His, GST ...)
    tag_position: str = "n"           # n | c | none
    enzymes: list = field(default_factory=list)
    walk: bool = False                # sequencing primer walk
    walk_region: str | None = None    # a feature name, "insert", or "a-b"
    walk_strands: str = "both"        # both | forward
    read_len: int = 500               # good bases per read
    walk_vector_primers: bool = True
    snp: bool = False                 # SNP genotyping (ARMS / probes)
    snp_spec: str | None = None       # rs1801133, "rpoB S450L", "412 C>T"
    snp_sequence: str | None = None   # pasted sequence, variant as [C/T]
    snp_format: str = "auto"          # auto | tetra | simple | qpcr
    mutate: bool = False              # site-directed mutagenesis
    mutate_spec: str | None = None    # S450L, insert FLAG after 5, ...
    mutate_method: str = "auto"       # auto | q5 | quikchange
    mutate_feature: str | None = None  # which CDS the residue numbers mean
    host: str | None = None           # codon usage for a new residue
    barcode: bool = False             # metabarcoding / universal primers
    marker: str | None = None         # 16S, 18S, ITS, COI, rbcL, matK, trnL
    group: str | None = None          # the group to cover
    platform: str = "miseq-2x300"     # what it will be sequenced on
    barcode_pair: str | None = None   # one published pair to look at
    barcode_fasta: str | None = None  # the user's own reference sequences
    design_new: bool = True           # also design a pair from the group
    asked: str | None = None          # what the person typed, for the record
    reactions: int = 10               # how many tubes the protocol is for
    supplier: str = "idt"             # whose order form to lay out
    control_size: int = 450           # tetra-primer outer product
    workdir: Path = Path("runs")
    cache: Path = Path("cache/genomes")


# --------------------------------------------------------------------------
AMR_HINT = ("bla", "mcr-", "van", "erm", "tet", "aac(", "aph(", "ant(",
            "sul", "dfr", "qnr", "oxa", "ndm", "kpc", "vim", "imp", "ctx-m")


def mode_label(mode: str) -> str:
    m = (mode or "").lower()
    if m.startswith("q"):
        return "qpcr"
    if m.startswith("s") or m in ("evagreen", "dye"):
        return "sybr"
    return "conventional"


def looks_amr(text: str) -> bool:
    import re as _re
    t = text.lower()
    for h in AMR_HINT:
        # short hints must be a whole token: 'oxa' in 'oxa-48', not 'oxaloacetate'
        if len(h) <= 4 and h[-1].isalpha():
            if _re.search(rf"(?<![a-z]){_re.escape(h)}(?=[-\d ]|$)", t):
                return True
        elif h in t:
            return True
    return False


PLASMID_RE = re.compile(
    r"\b(plasmid|vector|colony\s*pcr|p(?:ET|UC|GEX|cDNA|BAD|ACYC|BR322|MAL|GEM|"
    r"Bluescript|LKO|X330|CDH|LVX|ENTR|DONR|DEST|JET|CR|TZ57R|GFP|EGFP|mCherry)"
    r"[\w().+-]*)", re.I)


def guess_kind(req: Request) -> str:
    """Work out what sort of thing is being targeted, when not told.

    Any organism with a gene goes down one path ('gene'), any organism
    without one down another ('organism'). Resistance gene families and
    pasted sequences keep their own paths because their background differs.
    """
    if req.plasmid_text:
        return "plasmid"
    if req.kind and req.kind != "auto":
        if req.kind in ("species", "virus"):
            return "gene" if req.gene else "organism"
        return req.kind
    if req.gene and fetch.parse_accession_or_sequence(req.gene):
        return "sequence"
    if looks_amr(f"{req.gene or req.target}"):
        return "amr"
    return "gene" if req.gene else "organism"


def _design_masked(t: dict, rules, mode: str, max_sets: int, say=None):
    """Design on a template, keeping oligos off variable columns.

    Tries the strictest conservation threshold first and relaxes only if
    nothing can be designed. Returns (design result, note or None).
    """
    cons = (t.get("meta") or {}).get("conservation")
    if not cons:
        return design.design(t["seq"], rules, mode, max_sets=max_sets), None
    for thr in rules.mask_thresholds:
        var = [i for i, c in enumerate(cons) if c < thr]
        d = design.design(t["seq"], rules, mode, max_sets=max_sets,
                          variable_positions=var)
        if d["sets"]:
            note = (f"{len(var)} variable positions (conserved in <{int(thr * 100)}% "
                    "of sequences) kept free of primers and probe")
            if say:
                say("  " + note)
            return d, note
    d = design.design(t["seq"], rules, mode, max_sets=max_sets)
    note = ("this family is too variable to keep every oligo off variable "
            "positions; per-oligo mismatch counts below show the cost")
    if say:
        say("  " + note)
    return d, note


def _want_degenerate(req, best_plain: float, t: dict) -> bool:
    mode = (req.degenerate or "auto").lower()
    if mode == "never":
        return False
    rows = (t.get("meta") or {}).get("rows") or []
    if len(rows) < 2:
        return False
    if mode == "always":
        return True
    return best_plain < req.cover_target_pct


def _degenerate_results(t, rules, req, tdb, ndb, n_inc, n_exc, units, unit,
                        say, plain=()) -> list:
    """Degenerate versions of the best-placed Primer3 sets, tested in silico.

    Plain designs avoid variable positions; that is what fails when a gene
    has no long conserved stretch. Here Primer3 is let onto variable
    positions (masking relaxed step by step), every candidate gets IUPAC
    bases where real variants sit, and the ones the alignment predicts to
    cover most are run through the full in-silico PCR.
    """
    rows = t["meta"]["rows"]
    cons = t["meta"].get("conservation") or []
    pool, seen = [], set()
    for r in plain:
        pool.append(r["set"])
    for thr in (0.80, 0.60, None):
        var = [i for i, c in enumerate(cons) if thr is not None and c < thr]
        d = design.design(t["seq"], rules, req.mode, max_sets=20,
                          variable_positions=var or None)
        pool.extend(d["sets"])
    cands = []
    for ps in pool:
        key = (ps["forward"]["seq"], ps["reverse"]["seq"],
               (ps.get("probe") or {}).get("seq"))
        if key in seen:
            continue
        seen.add(key)
        dset = degenerate.degenerate_set(ps, rows)
        if dset is None:
            continue
        roles = {"forward": (dset["forward"], dset["forward"]["seq"]),
                 "reverse": (dset["reverse"], dset["reverse"]["seq"])}
        if dset.get("probe"):
            roles["probe"] = (dset["probe"], dset["probe"]["seq"])
        est = degenerate.predicted_coverage(roles, rows)
        cands.append((est, -dset["degenerate"]["total_fold"], dset))
    if not cands:
        return []
    cands.sort(key=lambda c: (c[0], c[1]), reverse=True)
    say(f"  plain oligos miss strains; testing {min(4, len(cands))} "
        f"degenerate (IUPAC) designs")
    out = []
    for est, _, dset in cands[:4]:
        ev = ispcr.evaluate(dset, tdb, ndb, rules, n_targets=n_inc,
                            n_nontargets=n_exc,
                            expected_size=dset["pair"]["amplicon_len"],
                            target_units=units)
        ev["unit"] = unit
        import math
        fold_pen = math.log2(max(1, dset["degenerate"]["total_fold"]))
        out.append({"set": dset, "evaluation": ev, "degenerate": True,
                    "predicted_pct": round(100 * est, 1),
                    "score": round(ispcr.score(ev, dset, rules) - fold_pen, 2),
                    "template": t["desc"], "region": _slim(t.get("meta")) or None})
    best = max(out, key=lambda r: r["evaluation"]["inclusivity_pct"])
    say(f"  best degenerate design: {best['evaluation']['inclusivity_pct']}% "
        f"({best['set']['degenerate']['total_fold']}-fold)")
    return out


def _specific_results(t, rules, req, tdb, ndb, n_inc, n_exc, units, unit,
                      say) -> list:
    """Candidates chosen for the relatives' differences, tested in silico.

    Many Primer3 candidates are drawn (at each masking level), ranked by how
    many relatives their 3' ends and probe can tell apart (see specific.py),
    and the best few go through the full in-silico PCR.
    """
    nt = t["meta"]["nt_rows"]
    cons = t["meta"].get("conservation") or []
    pool, seen = [], set()
    levels = list(rules.mask_thresholds) if cons else [None]
    for thr in levels:
        var = [i for i, c in enumerate(cons) if thr is not None and c < thr]
        d = design.design(t["seq"], rules, req.mode, max_sets=200,
                          variable_positions=var or None)
        for ps in d["sets"]:
            k = (ps["forward"]["seq"], ps["reverse"]["seq"],
                 (ps.get("probe") or {}).get("seq"))
            if k not in seen:
                seen.add(k)
                pool.append(ps)
    ranked = specific.rank(pool, nt)
    n_units = len({u for u, _ in nt})
    top = [x for x in ranked if x[1] > 0][:6]
    if not top:
        say(f"  no candidate differs from the relatives at a 3' end; the gene "
            "is too conserved across them to separate here")
        return []
    say(f"  {len(pool)} candidates checked against the relatives' copies; "
        f"best blocks {top[0][1]} of {n_units}; testing {len(top)}")
    out = []
    for ps, n_blk, open_units in top:
        ev = ispcr.evaluate(ps, tdb, ndb, rules, n_targets=n_inc,
                            n_nontargets=n_exc,
                            expected_size=ps["pair"]["amplicon_len"],
                            target_units=units)
        ev["unit"] = unit
        out.append({"set": ps, "evaluation": ev, "specific": True,
                    "blocks": n_blk, "homolog_units": n_units,
                    "score": ispcr.score(ev, ps, rules),
                    "template": t["desc"], "region": _slim(t.get("meta")) or None})
    best = max(out, key=lambda r: r["score"])
    say(f"  best specificity-aimed set: {best['evaluation']['inclusivity_pct']}% "
        f"of targets, {len(best['evaluation']['nontarget_products'])} "
        "non-target product(s)")
    return out


def _promote_specific(results: list, say) -> list:
    """Lead with a set that keeps relatives out, if the best does not.

    Taken when it detects nearly as many targets (within 5 points) and
    amplifies fewer non-target genomes.
    """
    if not results or results[0]["evaluation"]["exclusivity_ok"]:
        return results
    lead = results[0]
    pct = lambda r: r["evaluation"]["inclusivity_pct"]          # noqa: E731
    hit = lambda r: len({p["genome"] for p in                   # noqa: E731
                         r["evaluation"]["nontarget_products"]})
    cands = [r for r in results if r.get("specific")
             and pct(r) >= pct(lead) - 5 and hit(r) < hit(lead)]
    if not cands:
        return results
    best = min(cands, key=lambda r: (hit(r), -pct(r), -r["score"]))
    best["promoted"] = True
    say(f"  specificity-aimed set ranked first: {hit(best)} non-target "
        f"genome(s) amplified vs {hit(lead)}")
    return [best] + [r for r in results if r is not best]


def _promote_degenerate(results: list, req, say) -> list:
    """Put the best degenerate design first when it clearly earns it.

    The score ranks plain designs slightly ahead at equal coverage, which is
    right. But "when needed" means: if plain primers miss strains and the
    degenerate set detects clearly more (2+ percentage points, or reaches
    the coverage target that plain could not), it leads. The plain set stays
    listed beside it.
    """
    if (req.degenerate or "auto").lower() == "never":
        return results
    plain = [r for r in results if not r.get("degenerate")]
    deg = [r for r in results if r.get("degenerate")]
    if not plain or not deg:
        return results
    pct = lambda r: r["evaluation"]["inclusivity_pct"]          # noqa: E731
    bp = max(plain, key=lambda r: (pct(r), r["score"]))
    bd = max(deg, key=lambda r: (pct(r), r["score"]))
    gain = pct(bd) - pct(bp)
    reaches = pct(bd) >= req.cover_target_pct > pct(bp)
    excl_ok = bd["evaluation"]["exclusivity_ok"] or not bp["evaluation"]["exclusivity_ok"]
    if (gain >= 2.0 or reaches) and excl_ok and pct(results[0]) < pct(bd):
        say(f"  degenerate set ranked first: {pct(bd)}% vs {pct(bp)}% plain")
        bd["promoted"] = True
        return [bd] + [r for r in results if r is not bd]
    return results


def _allele_names(tgt) -> set:
    """Unit names of a per-record target (alleles, virus genomes)."""
    out = set()
    for src in tgt.include.values():
        out |= {l[1:].split()[0] for l in open(src) if l.startswith(">")}
    return out


def _slim(meta):
    """Template metadata without the per-copy rows (large, design-only)."""
    if not meta:
        return meta
    return {k: v for k, v in meta.items()
            if k not in ("rows", "nt_rows", "conservation_copies")}


def run(req: Request, progress=None) -> dict:
    """Every run goes out stamped with when it happened, what was asked,
    which versions did the work and what was tested."""
    from .order import protocol
    from .runinfo import stamp
    out = stamp(_dispatch(req, progress), req)
    if isinstance(out, dict) and out.get("ok"):
        try:
            out["protocol"] = protocol(out, req.reactions,
                                       supplier=req.supplier)
        except Exception as e:                                # noqa: BLE001
            out.setdefault("notes", []).append(
                f"could not work out the order sheet: {str(e)[:120]}")
    return out


def _dispatch(req: Request, progress=None) -> dict:
    if req.barcode:
        return run_barcode(req, progress)
    if req.mutate:
        return run_mutate(req, progress)
    if req.snp:
        return run_snp(req, progress)
    if req.walk:
        return run_walk(req, progress)
    if req.clone:
        return run_clone(req, progress)
    if guess_kind(req) == "plasmid":
        return run_plasmid(req, progress)
    if req.rt:
        return run_rt(req, progress)
    t0 = time.time()
    log: list[str] = []

    def say(s: str) -> None:
        log.append(s)
        if progress:
            progress(s)
        else:
            print(s, flush=True)

    ispcr.require_blast()
    rules = for_mode(req.mode)
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    cache = Path(req.cache)

    kind = guess_kind(req)
    say(f"target type: {kind}")

    # ---- S1-S3: resolve the target -----------------------------------------
    regions: list[dict] = []
    region_note = None
    extra: dict = {}

    if kind == "amr":
        family = req.gene or req.target
        hosts = [h for h in ([req.host] if req.host else []) if h]
        if req.target and req.target.lower() != (req.gene or "").lower():
            hosts.append(req.target)
        tgt = targets.resolve_amr(family, run_dir, cache,
                                  host_taxa=hosts,
                                  n_host_genomes=req.n_nontarget_genomes,
                                  progress=say)

    elif kind == "gene":
        try:
            tgt = universal.resolve_gene(
                req.target, req.gene, run_dir, cache,
                n_targets=req.n_genomes,
                n_relatives=req.n_nontarget_species,
                n_relative_genomes=req.n_nontarget_genomes,
                host=req.host, extra_exclude=req.extra_nontargets,
                choice=req.gene_choice, progress=say)
        except universal.GeneChoice as gc:
            return {"ok": False, "needs_choice": True, "reason": gc.reason,
                    "organism": gc.organism, "query": gc.query,
                    "candidates": [{"key": c["key"], "name": c["name"],
                                    "product": c["product"], "copies": c["copies"],
                                    "length": c["length"], "score": c["score"]}
                                   for c in gc.candidates],
                    "log": log, "run_dir": str(run_dir)}

    elif kind == "organism":
        tgt = universal.resolve_organism(
            req.target, run_dir, cache, n_targets=min(req.n_genomes, 30),
            n_relatives=req.n_nontarget_species,
            n_relative_genomes=req.n_nontarget_genomes,
            host=req.host, extra_exclude=req.extra_nontargets, rules=rules,
            window=req.window, max_regions=req.max_regions, progress=say)
        regions = tgt.regions
        region_note = (f"{len(regions)} candidate regions found; designing on "
                       f"the best {len(tgt.templates)}")
        say(region_note)

    elif kind == "virus":
        tgt = targets.resolve_virus(req.target, cache,
                                    n_targets=req.n_target_genomes,
                                    n_relatives=req.n_nontarget_species,
                                    host=req.host, progress=say)

    elif kind == "sequence":
        tgt = targets.resolve_sequence(req.gene or "", run_dir,
                                       exclude_fasta=req.background_sequence,
                                       name=req.target or "pasted sequence")

    else:
        tgt, extra = targets.resolve_species(
            req.target, cache,
            n_targets=req.n_target_genomes,
            n_relatives=req.n_nontarget_species,
            n_relative_genomes=req.n_nontarget_genomes,
            extra_exclude=req.extra_nontargets, progress=say)

    # pasted background applies to every kind
    if req.background_sequence and kind != "sequence":
        bt = targets.resolve_sequence("N" * 60, run_dir,
                                      exclude_fasta=req.background_sequence)
        tgt.exclude.update(bt.exclude)

    # ---- BLAST databases ---------------------------------------------------
    per_record = kind in ("amr", "sequence") or getattr(tgt, "per_record", False)
    dbdir = run_dir / "blastdb"
    tdb, n_inc = ispcr.build_db(tgt.include, dbdir, "targets",
                                per_record=per_record)
    if tgt.exclude:
        ndb, n_exc = ispcr.build_db(tgt.exclude, dbdir, "nontargets",
                                    per_record=per_record)
    else:
        ndb, n_exc = None, 0

    # ---- template(s) -------------------------------------------------------
    if tgt.templates:
        templates = tgt.templates
    elif kind == "species" and req.gene:
        g = src = None
        suggestions: list[str] = []
        for a in extra["accs"]:
            got = fetch.download_genome(a["accession"], cache, want_gff=True)
            if got["gff"] is None:
                continue
            try:
                g = fetch.extract_gene_sequence(got["fasta"], got["gff"], req.gene)
                src = a["accession"]
                break
            except fetch.FetchError:
                if not suggestions:
                    suggestions = fetch.similar_gene_names(got["gff"], req.gene)
                say(f"  {req.gene!r} not annotated in {a['accession']}, "
                    "trying the next genome")
        if g is None:
            msg = (f"gene {req.gene!r} is not annotated in any of the "
                   f"{len(extra['accs'])} {tgt.name} genomes checked.")
            if suggestions:
                msg += "\n  The annotation does contain: " + ", ".join(suggestions)
            msg += ("\n  Use one of those names, paste the sequence, or leave "
                    "the gene blank to search for a region automatically.")
            raise RuntimeError(msg)
        templates = [{
            "desc": (f"{g['name']} ({g['locus_tag']}) from {src}, "
                     f"{len(g['sequence'])} bp"
                     + (f" — {g['product']}" if g.get("product") else "")),
            "seq": g["sequence"], "meta": {},
        }]
    elif kind == "species":
        say("no gene given — searching for regions unique to the target")
        regions = conserved.find_regions(
            extra["anchor"]["fasta"], tdb, n_inc, ndb, rules,
            window=req.window, max_regions=req.max_regions, progress=say)
        if not regions:
            raise RuntimeError(
                "no region was found that is present in nearly every target "
                "genome and absent from every relative tested.\n"
                "  Try fewer relatives, more target genomes, or name a gene.")
        region_note = (f"{len(regions)} candidate regions found; designing on "
                       f"the best {min(3, len(regions))}")
        say(region_note)
        templates = [{
            "desc": (f"conserved region {r['id']} ({r['length']} bp, "
                     f"{r['mean_identity']}% mean identity across "
                     f"{r['present_in']}/{r['of_targets']} targets)"),
            "seq": r["sequence"], "meta": r,
        } for r in regions[:3]]
    else:
        raise RuntimeError(f"nothing to design on for target type {kind!r}")

    # ---- S4 design + S5 in-silico PCR -------------------------------------
    say(f"in-silico PCR against {n_inc} {tgt.include_unit} and "
        f"{n_exc} {tgt.exclude_unit}")
    results, adjustments, gc_seen, explains = [], [], [], []
    mask_notes: list = []
    units = (sorted(_allele_names(tgt)) if per_record
             else sorted(tgt.include) if kind in ("gene", "organism") else None)
    for t in templates:
        t_results = []
        d, note = _design_masked(t, rules, req.mode, req.max_sets, say)
        if note and note not in mask_notes:
            mask_notes.append(note)
        gc_seen.append(d["template_gc"])
        for a in d["adjustments"]:
            if a not in adjustments:
                adjustments.append(a)
        if not d["sets"]:
            explains.append({"template": t["desc"], **d["explain"]})
            continue
        for pset in d["sets"]:
            ev = ispcr.evaluate(pset, tdb, ndb, rules,
                                n_targets=n_inc, n_nontargets=n_exc,
                                expected_size=pset["pair"]["amplicon_len"],
                                target_units=units)
            ev["unit"] = tgt.include_unit
            t_results.append({
                "set": pset, "evaluation": ev,
                "score": ispcr.score(ev, pset, rules),
                "template": t["desc"],
                "region": _slim(t.get("meta")) or None,
            })
        results.extend(t_results)
        # ---- relatives amplify: aim primers at where they differ
        nt_rows = (t.get("meta") or {}).get("nt_rows") or []
        top_plain = max(t_results, key=lambda r: r["score"], default=None)
        if nt_rows and top_plain and not top_plain["evaluation"]["exclusivity_ok"]:
            results.extend(_specific_results(t, rules, req, tdb, ndb, n_inc,
                                             n_exc, units, tgt.include_unit,
                                             say))
        # ---- IUPAC: only when plain oligos miss strains (or always, if set)
        best_plain = max((r["evaluation"]["inclusivity_pct"] for r in t_results),
                         default=0.0)
        # a family split into groups (CTX-M) gets group-specific assays from
        # the group plan; a broad degenerate family-wide primer would overlap
        # those assays and cost a tube in a panel, so it is not tried there
        grouped = (kind == "amr" and req.cover_family
                   and len(getattr(tgt, "groups", []) or []) > 1)
        if not grouped and _want_degenerate(req, best_plain, t):
            deg = _degenerate_results(t, rules, req, tdb, ndb, n_inc, n_exc,
                                      units, tgt.include_unit, say,
                                      plain=t_results)
            results.extend(deg)
    results.sort(key=lambda r: -r["score"])
    results = _promote_degenerate(results, req, say)
    results = _promote_specific(results, say)

    # ---- covering search --------------------------------------------------
    # A diverse family (CTX-M spans several groups) cannot always be caught by
    # one primer pair. Rather than quietly reporting 56% coverage, design again
    # on exactly the alleles the best assay missed, and keep going until the
    # family is covered or the limit is reached.
    coverage_plan = None
    group_plan = None
    if (kind == "amr" and results and req.cover_family
            and len(getattr(tgt, "groups", []) or []) > 1):
        coverage_plan, group_plan = _group_plan(
            tgt, results, req, rules, run_dir, dbdir, tdb, ndb, n_exc,
            units, say)
    # a grouped family that still ends up as ONE family-wide assay (VIM):
    # that assay may use IUPAC bases like any single-gene design. Several
    # group-specific assays (CTX-M) stay plain, so they do not overlap.
    if (group_plan is not None and coverage_plan
            and coverage_plan["n_assays"] == 1
            and coverage_plan["pct"] < req.cover_target_pct
            and _want_degenerate(req, coverage_plan["pct"], templates[0])):
        deg = _degenerate_results(templates[0], rules, req, tdb, ndb, n_inc,
                                  n_exc, units, tgt.include_unit, say,
                                  plain=[r for r in results if not r.get("degenerate")])
        if deg:
            bd = max(deg, key=lambda r: (r["evaluation"]["inclusivity_pct"], r["score"]))
            gain = bd["evaluation"]["inclusivity_pct"] - coverage_plan["pct"]
            if (gain >= 2.0 or bd["evaluation"]["inclusivity_pct"] >= req.cover_target_pct) \
                    and bd["evaluation"]["exclusivity_ok"]:
                bd["promoted"] = True
                say(f"  one family-wide assay: IUPAC version detects "
                    f"{bd['evaluation']['inclusivity_pct']}% vs {coverage_plan['pct']}%")
                results = [bd] + [r for r in results if r is not bd] + \
                          [r for r in deg if r is not bd]
                coverage_plan, group_plan = _group_plan(
                    tgt, results, req, rules, run_dir, dbdir, tdb, ndb, n_exc,
                    units, say)
            else:
                results.extend(deg)

    if (kind == "amr" and results and req.cover_family and group_plan is None
            and results[0]["evaluation"]["inclusivity_pct"] < req.cover_target_pct):
        plan = [{"assay": 1, "set": results[0],
                 "covers": set(results[0]["evaluation"]["target_genomes_hit"]),
                 "alts": list(results[1:])}]
        covered = set(plan[0]["covers"])
        all_alleles = _allele_names(tgt)
        for n in range(2, req.max_assays + 1):
            missing = all_alleles - covered
            pct = 100.0 * len(covered) / max(1, len(all_alleles))
            if not missing or pct >= req.cover_target_pct:
                break
            say(f"assay {n - 1} covers {len(covered)}/{len(all_alleles)} "
                f"({pct:.1f}%); designing for the {len(missing)} remaining")
            try:
                sub = targets.subset_target(tgt, missing, run_dir, f"group{n}")
            except fetch.FetchError as e:
                say(f"  stopped: {e}")
                break
            sdb, s_inc = ispcr.build_db(sub.include, dbdir, f"targets_g{n}",
                                        per_record=True)
            sd, _ = _design_masked(sub.templates[0], rules, req.mode,
                                   req.max_sets, say)
            sub_units = sorted(_allele_names(sub))
            best = None
            group_cands = []
            for pset in sd["sets"]:
                sev = ispcr.evaluate(pset, sdb, ndb, rules,
                                     n_targets=s_inc, n_nontargets=n_exc,
                                     expected_size=pset["pair"]["amplicon_len"],
                                     target_units=sub_units)
                sev["unit"] = tgt.include_unit
                cand = {"set": pset, "evaluation": sev,
                        "score": ispcr.score(sev, pset, rules),
                        "template": sub.templates[0]["desc"],
                        "region": sub.templates[0].get("meta")}
                group_cands.append(cand)
                if best is None or cand["score"] > best["score"]:
                    best = cand
            if best is None:
                say(f"  no design possible for the remaining {len(missing)}")
                break
            gained = set(best["evaluation"]["target_genomes_hit"])
            if not gained - covered:
                say("  the next assay adds nothing; stopping")
                break
            covered |= gained
            plan.append({"assay": n, "set": best, "covers": gained,
                         "alts": [c for c in group_cands if c is not best]})
            results.append(best)
        final_pct = round(100.0 * len(covered) / max(1, len(all_alleles)), 1)
        coverage_plan = {
            "n_assays": len(plan),
            "covered": len(covered),
            "total": len(all_alleles),
            "pct": final_pct,
            "assays": [{"assay": a["assay"],
                        "forward": a["set"]["set"]["forward"]["seq"],
                        "reverse": a["set"]["set"]["reverse"]["seq"],
                        "probe": (a["set"]["set"].get("probe") or {}).get("seq"),
                        "covers": len(a["covers"]),
                        # the full result entry, so a panel can use every
                        # assay of the plan even after `results` is trimmed
                        "entry": a["set"],
                        # runner-ups designed for this same group of alleles,
                        # so a panel can swap within the group, never across
                        "alts": a.get("alts", [])} for a in plan],
            "uncovered": sorted(all_alleles - covered)[:40],
        }
        if len(plan) > 1:
            say(f"{len(plan)} assays needed to reach {final_pct}% of "
                f"{tgt.name}")

    kept = results[:max(req.max_sets, 5)]
    # plain and degenerate are shown side by side: keep the best of each
    if any(r.get("specific") for r in results) and not any(r.get("specific") for r in kept):
        kept.append(next(r for r in results if r.get("specific")))
    for flag in (True, False):
        if not any(bool(r.get("degenerate")) == flag for r in kept):
            extra_r = next((r for r in results
                            if bool(r.get("degenerate")) == flag), None)
            if extra_r is not None:
                kept.append(extra_r)
    results = kept

    if not results:
        return {"ok": False, "reason": "no primer sets passed the rules",
                "explain": explains, "log": log, "run_dir": str(run_dir),
                "organism": tgt.name}

    say(f"done in {time.time() - t0:.0f}s")
    gene_meta = getattr(tgt, "meta", {}) or {}
    same = gene_meta.get("same_group") or []
    if same and results:
        hit = {q["genome"].partition(":")[2].replace("_", " ") or q["genome"].replace("_", " ")
               for q in results[0]["evaluation"]["nontarget_products"]}
        if hit and all(any(sg in h or h in sg for sg in same) for h in hit):
            tgt.notes.append(
                "The best set also amplifies " + ", ".join(sorted(hit))
                + ": these sit in the same species, complex or group as the "
                "target. That is usually the marker's biology (it is shared "
                "across the group), not a design fault; a different gene is "
                "needed to tell them apart.")
    out = {
        "ok": True,
        "request": {k: (str(v) if isinstance(v, Path) else v)
                    for k, v in req.__dict__.items()},
        "kind": kind,
        "organism": tgt.name,
        "taxid": (extra.get("tax") or {}).get("tax_id") or gene_meta.get("taxid"),
        "gene_info": gene_meta,
        "template": templates[0]["desc"],
        "templates": [t["desc"] for t in templates],
        "regions": regions,
        "region_note": region_note,
        "coverage_plan": coverage_plan,
        "group_plan": group_plan,
        "template_gc": gc_seen[0] if gc_seen else None,
        "adjustments": adjustments,
        "notes": tgt.notes + mask_notes,
        "mode": mode_label(req.mode),
        "include_unit": tgt.include_unit,
        "exclude_unit": tgt.exclude_unit,
        "target_genomes": [{"accession": k, "file": str(v)}
                           for k, v in tgt.include.items()],
        "nontarget_genomes": sorted(tgt.exclude),
        "n_include": n_inc,
        "n_exclude": n_exc,
        "results": results,
        "rules_used": rules.as_dict(),
        "log": log,
        "run_dir": str(run_dir),
        "seconds": round(time.time() - t0, 1),
    }
    (run_dir / "result.json").write_text(json.dumps(out, indent=2, default=str))
    return out


# ==========================================================================
# Panels: several targets designed together and checked as one reaction
# ==========================================================================
def run_panel(targets_spec: list, base: Request, progress=None) -> dict:
    """Design several targets and check whether they can share a tube.

    targets_spec is a list of dicts: {"name", "gene", "target", "kind"}.
    Each is designed on its own, then every oligo in the panel is checked
    against every other.
    """
    from . import panel as panel_mod

    log: list = []

    def say(s: str) -> None:
        log.append(s)
        if progress:
            progress(s)
        else:
            print(s, flush=True)

    runs, assays, failures = [], [], []
    for spec in targets_spec:
        name = spec.get("name") or spec.get("gene") or spec.get("target")
        say(f"--- designing {name}")
        req = Request(**{**base.__dict__,
                         "target": spec.get("target", base.target),
                         "gene": spec.get("gene"),
                         "kind": spec.get("kind", base.kind),
                         "amr_groups": spec.get("amr_groups",
                                                base.amr_groups),
                         "gene_choice": spec.get("gene_choice")})
        try:
            out = run(req, progress=say)
        except Exception as e:                              # noqa: BLE001
            say(f"  ! {name} failed: {e}")
            failures.append({"name": name, "error": str(e)})
            continue
        if not out.get("ok"):
            failures.append({"name": name, "error": out.get("reason")})
            continue
        runs.append({"name": name, "result": out})

        cp = out.get("coverage_plan")
        if cp and cp["n_assays"] > 1:
            # a family split across assays contributes one assay per group
            for a in cp["assays"]:
                if a["covers"] <= 0:
                    say(f"  dropped {name}.{a.get('label') or a['assay']}: "
                        "detects nothing new")
                    continue
                sub = a.get("entry") or next(
                    (r for r in out["results"]
                     if r["set"]["forward"]["seq"] == a["forward"]), None)
                if sub is None:
                    continue
                tag = a.get("label") or a["assay"]
                pct = round(100.0 * a["covers"] / cp["total"], 1)
                gp_ = out.get("group_plan")
                if gp_ and tag and tag != "pan":
                    # a group assay is judged against the group(s) it is for
                    sizes = {g["group"]: g["alleles"] for g in gp_["groups"]}
                    row = next((r for r in gp_["assays"]
                                if r["label"] == tag), None)
                    scope = [f"{t} group" for t in tag.split("+")]
                    if row and all(sc in sizes for sc in scope):
                        hit = sum(row["by_group"].get(sc, 0) for sc in scope)
                        size = sum(sizes[sc] for sc in scope)
                        pct = round(100.0 * hit / max(1, size), 1)
                asy = panel_mod.assay_from_result(
                    f"{name}.{tag}", sub, coverage_pct=pct)
                asy.alts = a.get("alts", [])
                asy.group_total = cp["total"]
                assays.append(asy)
            say(f"  {name}: {cp['n_assays']} assays for {cp['pct']}% coverage")
        else:
            asy = panel_mod.assay_from_result(name, out["results"][0])
            asy.alts = list(out["results"][1:])
            assays.append(asy)
            ev = out["results"][0]["evaluation"]
            say(f"  {name}: 1 assay, {ev['inclusivity_pct']}% coverage")

    if not assays:
        return {"ok": False, "reason": "no assay could be designed",
                "failures": failures, "log": log}

    say(f"checking {len(assays)} assays as one panel")
    check = panel_mod.evaluate_panel(assays, mode=base.mode)

    # A cross-dimer is usually not inherent to the target: it is one unlucky
    # pair of oligos. Before reporting an extra tube, try the runner-up
    # designs for the offending assays and see if the conflict disappears.
    # every cross-assay problem counts, including ones only avoided by an
    # extra tube: fixing those is what saves the tube
    def _n(c):
        return len(c["cross_dimers"]) + len(c.get("separated", []))

    if _n(check) and base.resolve_dimers:
        swapped = _reselect_for_dimers(assays, runs, check, base, say)
        if swapped:
            check2 = panel_mod.evaluate_panel(assays, mode=base.mode)
            if (_n(check2), len(check2["tubes"])) < (_n(check), len(check["tubes"])):
                say(f"  resolved {_n(check) - _n(check2)} problem(s) by "
                    "swapping in alternative designs")
                check = check2
            else:
                say("  alternatives did not help; keeping the original designs")

    for v in check["verdict"]:
        say("  " + v)

    return {
        "ok": True,
        "is_panel": True,
        "mode": mode_label(base.mode),
        "assays": [a.__dict__ for a in assays],
        "panel": check,
        "runs": runs,
        "failures": failures,
        "log": log,
    }


def _reselect_for_dimers(assays: list, runs: list, check: dict,
                         base: Request, say) -> bool:
    """Swap an offending assay for one of its runner-up designs.

    Keeps coverage: only candidates whose inclusivity is within 2 points of
    the original are considered, so a dimer is never traded for a worse assay.
    """
    from . import panel as panel_mod

    by_name = {a.name: a for a in assays}
    offenders: dict = {}
    for d in check["cross_dimers"] + check.get("separated", []):
        for side in ("a", "b"):
            nm = d[side].rsplit("-", 1)[0]
            offenders[nm] = offenders.get(nm, 0) + 1
    if not offenders:
        return False

    changed = False
    for nm in sorted(offenders, key=lambda k: -offenders[k]):
        target = by_name.get(nm)
        if target is None:
            continue
        # Alternatives must come from this assay's own design pool. A sub-assay
        # of a split family covers one group of alleles; a runner-up from
        # another group would silently leave this group uncovered.
        alts = [r for r in getattr(target, "alts", [])
                if r["set"]["forward"]["seq"] != target.forward]
        if not alts:
            continue
        others = [a for a in assays if a.name != nm]
        taken = {(a.forward, a.reverse) for a in others}
        best = None
        for alt in alts:
            cand = panel_mod.assay_from_result(nm, alt)
            if (cand.forward, cand.reverse) in taken:
                continue                       # would duplicate another assay
            if getattr(target, "group_total", None):
                n_hit = alt["evaluation"]["inclusivity_n"]
                cand.coverage_pct = round(100.0 * n_hit / target.group_total, 1)
            # never trade detection for a cleaner tube: the replacement must
            # detect at least as much as the assay it replaces, and something
            if (cand.coverage_pct is None or cand.coverage_pct <= 0
                    or (target.coverage_pct is not None
                        and cand.coverage_pct < target.coverage_pct - 0.5)):
                continue
            probs = panel_mod.cross_check(others + [cand])["problems"]
            n_cross = len([p for p in probs if not p["same_assay"]])
            if best is None or n_cross < best[0]:
                best = (n_cross, cand)
        if best is None:
            continue
        current = len([p for p in panel_mod.cross_check(assays)["problems"]
                       if not p["same_assay"]])
        if best[0] < current:
            idx = assays.index(target)
            best[1].alts = [r for r in target.alts
                            if r["set"]["forward"]["seq"] != best[1].forward]
            best[1].group_total = getattr(target, "group_total", None)
            assays[idx] = best[1]
            by_name[nm] = best[1]
            say(f"  swapped {nm} for an alternative design "
                f"({current} -> {best[0]} cross-dimers)")
            changed = True
    return changed


def _short_group(label: str) -> str:
    """'CTX-M-1 group' -> 'CTX-M-1'"""
    return label.replace(" group", "")


def _group_plan(tgt, results, req, rules, run_dir, dbdir, tdb, ndb, n_exc,
                units, say):
    """Cover a gene family group by group.

    One assay across the whole family is tried first, because when it covers
    several groups (as one VIM assay covers the VIM-1 and VIM-2 groups) that
    saves channels. Then every selected group it covers poorly gets an assay
    designed on that group's own alleles. Designing on a consensus of mixed
    groups gives a chimera that matches no group well; a group on its own is
    highly conserved.

    Every assay is then scored against every allele of the family, so the
    report can say which groups each one detects.
    """
    groups = tgt.groups
    all_units = set(units or [])
    total = len(all_units)
    chosen = select_groups_for(req, groups, total)
    say("groups to cover: " + ", ".join(
        f"{g['label']} ({len(g['members'])})" for g in chosen))

    def by_group(detected: set) -> dict:
        return {g["label"]: len(detected & set(g["members"])) for g in groups}

    if not results:
        return None, None
    first = results[0]
    plan = [{"entry": first, "alts": list(results[1:]),
             "detected": set(first["evaluation"]["target_genomes_hit"])}]
    covered = set(plan[0]["detected"])

    for g in chosen:
        members = set(g["members"])
        have_n = len(covered & members)
        have = have_n / max(1, len(members))
        if have >= 0.98:
            continue
        say(f"  {g['label']}: {have * 100:.0f}% covered so far; trying a "
            "design on this group alone")
        try:
            sub = targets.subset_target(tgt, members, run_dir,
                                        _short_group(g["label"]))
        except fetch.FetchError as e:
            say(f"    skipped: {e}")
            continue
        sd, _ = _design_masked(sub.templates[0], rules, req.mode,
                               req.max_sets, say)
        cands = []
        for pset in sd["sets"]:
            ev = ispcr.evaluate(pset, tdb, ndb, rules, n_targets=total,
                                n_nontargets=n_exc,
                                expected_size=pset["pair"]["amplicon_len"],
                                target_units=sorted(all_units))
            ev["unit"] = tgt.include_unit
            in_group = len(set(ev["target_genomes_hit"]) & members)
            cands.append(({"set": pset, "evaluation": ev,
                           "score": ispcr.score(ev, pset, rules),
                           "template": sub.templates[0]["desc"],
                           "region": sub.templates[0].get("meta")},
                          in_group))
        if not cands:
            say(f"    no design possible for {g['label']}")
            continue
        # best = most of this group detected, then the usual score
        cands.sort(key=lambda c: (-c[1], -c[0]["score"]))
        best, best_in = cands[0]
        det = set(best["evaluation"]["target_genomes_hit"])
        # Swap: an existing assay that only serves this group (within the
        # groups asked for) can be replaced by the group design if that
        # covers more of the group. Same number of channels, better result.
        chosen_now = set().union(*(set(x["members"]) for x in chosen))
        old_cov = len(covered & chosen_now)
        swap, swap_cov = None, -1
        for p_ in plan:
            others = set().union(*(q["detected"] for q in plan if q is not p_))
            after = det | others
            new_cov = len(after & chosen_now)
            if (len(after & members) > have_n and new_cov >= old_cov
                    and new_cov > swap_cov):
                swap, swap_cov = p_, new_cov
        if swap is not None:
            say(f"    {g['label']}: group design reaches {best_in}/"
                f"{len(members)}; replaces an assay that covered {have_n}")
            plan.remove(swap)
            if swap["entry"] in results:
                results.remove(swap["entry"])
            plan.append({"entry": best, "alts": [c[0] for c in cands[1:]],
                         "detected": det, "group": g["label"]})
            covered = set().union(*(q["detected"] for q in plan))
            results.append(best)
            continue
        # Otherwise it costs a channel, so it must clearly beat what is
        # already covered.
        gain = len((covered | det) & members) - have_n
        if gain < max(3, 0.05 * len(members)):
            say(f"    {g['label']}: group design reaches {best_in}/"
                f"{len(members)}, not enough gain over {have_n}; skipped")
            continue
        plan.append({"entry": best, "alts": [c[0] for c in cands[1:]],
                     "detected": det, "group": g["label"]})
        covered |= det
        results.append(best)

    # drop assays that no longer add anything within the chosen groups, so
    # a family-wide assay made redundant by group assays gives back its tube
    chosen_units = set().union(*(set(g["members"]) for g in chosen)) \
        if chosen else set()
    changed = True
    while changed and len(plan) > 1:
        changed = False
        for a in sorted(plan, key=lambda x: (bool(x.get("group")),
                                             len(x["detected"]))):
            rest = set().union(*(b["detected"] for b in plan if b is not a))
            if (a["detected"] & chosen_units) <= rest:
                say(f"  dropped an assay made redundant by the group assays")
                plan.remove(a)
                if a["entry"] in results and a["entry"] is not results[0]:
                    results.remove(a["entry"])
                changed = True
                break
    covered = set().union(*(a["detected"] for a in plan))
    if plan and plan[0]["entry"] is not results[0]:
        # keep the first reported result in step with the plan
        if plan[0]["entry"] in results:
            results.remove(plan[0]["entry"])
        results.insert(0, plan[0]["entry"])

    # label every assay by the groups it detects well
    sizes = {g["label"]: len(g["members"]) for g in groups}
    chosen_labels = {g["label"] for g in chosen}
    rows = []
    for i, a in enumerate(plan, 1):
        bg = by_group(a["detected"])
        strong = [lab for lab, n in bg.items()
                  if lab in chosen_labels and sizes[lab]
                  and n / sizes[lab] >= 0.5]
        if a.get("group") and len(strong) <= 1:
            label = _short_group(a["group"])
        elif len(strong) == 1:
            label = _short_group(strong[0])
        elif 1 < len(strong) <= 2:
            label = "+".join(_short_group(x) for x in strong)
        else:
            label = "pan"
        a["label"] = label
        rows.append({
            "assay": i, "label": label,
            "forward": a["entry"]["set"]["forward"]["seq"],
            "reverse": a["entry"]["set"]["reverse"]["seq"],
            "probe": (a["entry"]["set"].get("probe") or {}).get("seq"),
            "detects": len(a["detected"]),
            "by_group": {lab: n for lab, n in bg.items() if n},
        })

    group_rows = []
    for g in groups:
        members = set(g["members"])
        group_rows.append({
            "group": g["label"], "alleles": len(members),
            "selected": g in chosen,
            "detected": len(covered & members),
            "pct": round(100.0 * len(covered & members) / len(members), 1),
        })

    pct = round(100.0 * len(covered) / max(1, total), 1)
    say(f"{len(plan)} assay(s) detect {len(covered)}/{total} ({pct}%)")
    for r in group_rows:
        mark = "" if r["selected"] else "  (not selected)"
        say(f"  {r['group']}: {r['detected']}/{r['alleles']}{mark}")

    coverage_plan = {
        "n_assays": len(plan), "covered": len(covered), "total": total,
        "pct": pct,
        "assays": [{"assay": i, "label": a["label"],
                    "forward": a["entry"]["set"]["forward"]["seq"],
                    "reverse": a["entry"]["set"]["reverse"]["seq"],
                    "probe": (a["entry"]["set"].get("probe") or {}).get("seq"),
                    "covers": len(a["detected"]),
                    "entry": a["entry"], "alts": a["alts"]}
                   for i, a in enumerate(plan, 1)],
        "uncovered": sorted(all_units - covered)[:40],
    }
    return coverage_plan, {"assays": rows, "groups": group_rows,
                           "selection": req.amr_groups}


def select_groups_for(req, groups, total):
    return targets.select_groups(groups, total, req.amr_groups)


# ==========================================================================
# Plasmids
# ==========================================================================
INSERT_WORDS = ("insert", "colony", "verify", "confirm", "screen", "check",
                "orientation", "clone")


def plasmid_job(req) -> str:
    j = (req.plasmid_job or "auto").lower()
    if j != "auto":
        return j
    text = f"{req.target} {req.gene or ''}".lower()
    if any(w in text for w in INSERT_WORDS) or req.insert_len:
        return "insert"
    if req.plasmid_feature or req.gene:
        return "feature"
    return "detect"


def run_plasmid(req, progress=None) -> dict:
    """Plasmid designs: insert check, plasmid detection, or one feature."""
    from . import plasmid as pm
    say = progress or (lambda *_: None)
    t0 = time.time()
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    cache = Path(req.cache)
    if not req.plasmid_text:
        return {"ok": False, "kind": "plasmid", "run_dir": str(run_dir),
                "reason": "paste or upload the plasmid (GenBank or FASTA)"}
    p = pm.annotate(pm.read_plasmid(req.plasmid_text), cache)
    L = len(p["seq"])
    say(f"plasmid {p['name']}: {L} bp, {'circular' if p['circular'] else 'linear'}, "
        f"{len(p['features'])} features")
    if p["markers"]:
        say("  resistance markers: " + ", ".join(m["name"] for m in p["markers"]))
    if p["universal_sites"]:
        say("  standard primer sites: " + ", ".join(sorted({u["name"] for u in p["universal_sites"]})))
    job = plasmid_job(req)
    host = req.host if req.host is not None else "Escherichia coli"
    out = {"ok": True, "kind": "plasmid", "job": job, "mode": req.mode,
           "organism": p["name"], "run_dir": str(run_dir),
           "plasmid": {k: p[k] for k in ("name", "circular", "features",
                                         "universal_sites", "markers")},
           "length": L, "host": host or None, "notes": []}
    feat_name = req.plasmid_feature or (req.gene if req.gene and not
                                        fetch.parse_accession_or_sequence(req.gene) else None)
    feat = pm.find_feature(p, feat_name) if feat_name else None
    if feat_name and not feat:
        return {**out, "ok": False,
                "reason": f"no feature called {feat_name!r} in this plasmid",
                "feature_names": sorted({f["label"] for f in p["features"]})}
    if job == "insert":
        if not feat:
            # an empty vector: the cloning site, if labelled
            feat = (pm.find_feature(p, "MCS") or pm.find_feature(p, "multiple cloning")
                    or pm.find_feature(p, "polylinker"))
        if not feat:
            return {**out, "ok": False,
                    "reason": "say which feature is the insert (or the cloning "
                              "site of an empty vector)",
                    "feature_names": sorted({f["label"] for f in p["features"]})}
        is_site = bool(re.search(r"mcs|cloning|polylinker", feat["label"], re.I))
        in_file = not is_site
        say(f"  insert check around {feat['label']} ({feat['start']}..{feat['end']})"
            + ("" if in_file else f", expected insert {req.insert_len or '?'} bp"))
        r = pm.insert_check(p, feat["start"], feat["end"], insert_in_file=in_file,
                            insert_len=req.insert_len, host=host, cache=cache,
                            workdir=run_dir, max_sets=req.max_sets, say=say)
        out.update({"region": {**r["region"], "label": feat["label"],
                               "insert_in_file": in_file},
                    "flanking": r["flanking"], "orientation": r["orientation"],
                    "standard": r["standard"]})
        out["notes"] += r["notes"]
        if not in_file and req.insert_len:
            out["notes"].append("Sizes with the insert assume it replaces the "
                                "whole cloning site; the real band can differ "
                                "by up to the site's length.")
    else:
        rr = pm.detect_or_feature(p, req.mode,
                                  start=feat["start"] if feat else None,
                                  end=feat["end"] if feat else None,
                                  host=host, cache=cache, workdir=run_dir,
                                  max_sets=req.max_sets, say=say)
        out.update({"sets": rr["sets"],
                    "region": ({"start": feat["start"], "end": feat["end"],
                                "label": feat["label"]} if feat else None)})
        out["notes"] += rr["notes"]
    out["seconds"] = round(time.time() - t0)
    say(f"done in {out['seconds']}s")
    try:
        (run_dir / "result.json").write_text(json.dumps(out, default=str))
    except Exception:                                         # noqa: BLE001
        pass
    return out


# ==========================================================================
# RT-qPCR
# ==========================================================================
def run_rt(req, progress=None) -> dict:
    """Primers on mRNA: across exon junctions where the gene has introns."""
    from . import rna
    say = progress or (lambda *_: None)
    t0 = time.time()
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    ispcr.require_blast()
    if not req.gene:
        return {"ok": False, "kind": "rt", "run_dir": str(run_dir),
                "reason": "name the gene (for example: RT-qPCR for human GAPDH)"}
    try:
        r = rna.design_rt(req.gene, req.target, req.mode, Path(req.cache),
                          run_dir, variant=req.variant, max_sets=req.max_sets,
                          say=say)
    except rna.GeneNotFound as e:
        return {"ok": False, "kind": "rt", "run_dir": str(run_dir),
                "reason": str(e)}
    g = r["gene"]
    out = {"ok": bool(r["results"]), "kind": "rt", "mode": mode_label(req.mode),
           "organism": f"{g['organism']} {g['symbol']}",
           "gene": g, "reference": r["reference"], "variants": r["variants"],
           "all_variants": r["all_variants"], "noncoding": r["noncoding"],
           "exons": r["exons"], "junctions": r["junctions"],
           "results": r["results"], "notes": r["notes"],
           "genome_checked": r["genome_checked"],
           "template": f"{r['reference']} ({g['symbol']} mRNA)",
           "run_dir": str(run_dir), "seconds": round(time.time() - t0)}
    if not out["ok"]:
        out["reason"] = ("Primer3 found no set that meets the rules on this "
                         "transcript")
    say(f"done in {out['seconds']}s")
    try:
        (run_dir / "result.json").write_text(json.dumps(
            {k: v for k, v in out.items() if k != "ctx"}, default=str))
    except Exception:                                         # noqa: BLE001
        pass
    return out


# ==========================================================================
# Cloning
# ==========================================================================
def insert_from_gene(organism: str, gene: str, cache: Path, say) -> dict:
    """One real copy of a gene, from the organism's reference genome.

    Cloning needs an actual sequence, not the consensus a detection assay
    is designed on.
    """
    from . import genes as gn
    tax = fetch.resolve_taxon(organism)
    acc = fetch.reference_accession(tax["tax_id"])
    if not acc:
        raise fetch.FetchError(f"no reference genome for {tax['organism_name']}")
    got = fetch.download_genome(acc, cache, want_gff=True)
    if not got.get("gff"):
        raise fetch.FetchError(f"{acc} has no annotation to find {gene!r} in")
    feats = gn.features_from_gff(got["gff"])
    cands, matched = gn.gene_candidates_any(feats, gene, tax["organism_name"])
    if not cands:
        raise fetch.FetchError(f"{gene!r} is not in the {tax['organism_name']} "
                               "annotation")
    if gn.is_ambiguous(cands):
        raise AmbiguousGene(tax["organism_name"], gene, cands)
    chosen = cands[0]
    f = chosen["features"][0]
    seq = gn.extract(got["fasta"], f)
    say(f"  insert: {chosen['key']} from {acc}, {len(seq)} bp")
    return {"name": chosen["key"], "seq": seq, "source": f"{acc} {chosen['key']}",
            "product": chosen["product"]}


class AmbiguousGene(Exception):
    def __init__(self, organism, query, candidates):
        super().__init__(f"{query!r} matches several genes")
        self.organism, self.query, self.candidates = organism, query, candidates


def _read_insert(req, cache, say) -> dict:
    from . import plasmid as pm
    if req.insert_text and req.insert_text.strip():
        p = pm.read_plasmid(req.insert_text)
        if req.insert_feature:
            f = pm.find_feature(p, req.insert_feature)
            if not f:
                raise fetch.FetchError(
                    f"no feature called {req.insert_feature!r} in the insert "
                    "file; it has: "
                    + ", ".join(sorted({x['label'] for x in p['features']})[:12]))
            seq = p["seq"][f["start"] - 1:f["end"]]
            if f["strand"] == "-":
                seq = fetch.revcomp(seq)
            say(f"  insert: {f['label']} from the file, {len(seq)} bp")
            return {"name": f["label"], "seq": seq, "source": p["name"]}
        say(f"  insert: {p['name']}, {len(p['seq'])} bp")
        return {"name": p["name"], "seq": p["seq"], "source": p["name"]}
    if req.target and req.gene:
        return insert_from_gene(req.target, req.gene, cache, say)
    raise fetch.FetchError("give the fragment to clone: paste or upload it, "
                           "or name an organism and a gene")


def run_clone(req, progress=None) -> dict:
    from . import cloning as cl
    from . import plasmid as pm
    say = progress or (lambda *_: None)
    t0 = time.time()
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    out = {"ok": False, "kind": "clone", "run_dir": str(run_dir),
           "mode": "cloning", "method": req.clone_method, "notes": []}
    try:
        ins = _read_insert(req, Path(req.cache), say)
    except AmbiguousGene as e:
        return {**out, "needs_choice": True, "reason": str(e),
                "organism": e.organism, "query": e.query,
                "candidates": [{"key": c["key"], "name": c["name"],
                                "product": c["product"], "copies": c["copies"],
                                "length": c["length"], "score": c["score"]}
                               for c in e.candidates]}
    except (fetch.FetchError, ValueError) as e:
        return {**out, "reason": str(e)}
    if not req.vector_text or not req.vector_text.strip():
        return {**out, "insert": {k: ins[k] for k in ("name", "source")},
                "reason": "upload or paste the destination vector "
                          "(GenBank keeps its feature names)"}
    try:
        vec = pm.annotate(pm.read_plasmid(req.vector_text), Path(req.cache))
    except ValueError as e:
        return {**out, "reason": f"the vector file could not be read: {e}"}
    say(f"vector {vec['name']}: {len(vec['seq'])} bp, "
        f"{len(vec['features'])} features")
    tag = req.tag if req.tag_position in ("n", "c") else None
    drop_stop = req.tag_position == "c"
    method = (req.clone_method or "auto").lower()
    insert = ins["seq"].upper()
    designs, tried = [], []
    order = ([method] if method in ("restriction", "gibson", "goldengate")
             else ["restriction", "gibson"])
    for m in order:
        say(f"  trying {m}")
        if m == "restriction":
            got = cl.restriction_designs(insert, vec, req.enzymes or None, tag,
                                         drop_stop, req.max_sets, say)
        elif m == "gibson":
            got = cl.gibson_designs(insert, vec, req.enzymes or None, tag,
                                    drop_stop, req.max_sets, say)
        else:
            enz = (req.enzymes or ["BsaI"])[0]
            got = cl.goldengate_designs(insert, vec, enz, None, tag, drop_stop,
                                        req.max_sets, say)
        tried.append(m)
        designs += got
        if got and method != "auto":
            break
        if got and m == "restriction" and got[0].score >= 95:
            break
    if not designs:
        return {**out, "insert": {k: ins[k] for k in ("name", "source")},
                "reason": "no design was possible: no enzyme cuts the vector "
                          "once without cutting the insert, and the vector "
                          "could not be opened for Gibson. Name the enzymes "
                          "to use, or try another vector."}
    designs.sort(key=lambda d: -d.score)
    out.update({
        "ok": True, "insert": {**{k: ins[k] for k in ("name", "source")},
                               "length": len(insert)},
        "vector": {"name": vec["name"], "length": len(vec["seq"]),
                   "features": vec["features"], "markers": vec["markers"]},
        "tag": tag, "tag_position": req.tag_position,
        "methods_tried": tried,
        "designs": [d.as_dict() for d in designs[:max(3, req.max_sets)]],
        "organism": f"{ins['name']} into {vec['name']}",
        "seconds": round(time.time() - t0)})
    say(f"done in {out['seconds']}s")
    try:
        (run_dir / "result.json").write_text(json.dumps(out, default=str))
    except Exception:                                         # noqa: BLE001
        pass
    return out


# ==========================================================================
# Sequencing walks
# ==========================================================================
def _walk_region(p: dict, want: str | None) -> tuple:
    """(start, end, label) of the stretch to sequence."""
    from . import plasmid as pm
    L = len(p["seq"])
    if not want or want.strip().lower() in ("", "all", "whole", "everything",
                                            "plasmid", "vector"):
        return 1, L, "the whole sequence"
    w = want.strip()
    m = re.fullmatch(r"(\d+)\s*[-:.]+\s*(\d+)", w)
    if m:
        a, b = int(m.group(1)), int(m.group(2))
        return max(1, a), min(L, b) if b <= L else L, f"{a}-{b}"
    f = pm.find_feature(p, w)
    if f is None and w.lower() in ("insert", "mcs", "cloning site"):
        f = (pm.find_feature(p, "MCS") or pm.find_feature(p, "insert")
             or pm.find_feature(p, "polylinker"))
    if f is None:
        raise fetch.FetchError(
            f"no feature called {want!r} in this sequence; it has: "
            + ", ".join(sorted({x['label'] for x in p['features']})[:12]))
    return f["start"], f["end"], f["label"]


def run_walk(req, progress=None) -> dict:
    """Primers whose Sanger reads cover a template end to end."""
    from . import plasmid as pm
    from . import sequencing as sq
    say = progress or (lambda *_: None)
    t0 = time.time()
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    out = {"ok": False, "kind": "walk", "run_dir": str(run_dir),
           "mode": "sequencing", "notes": []}
    text = req.plasmid_text or req.insert_text or (req.gene if req.gene and fetch.parse_accession_or_sequence(req.gene) else None)
    if not text or not text.strip():
        return {**out, "reason": "paste or upload the sequence to cover "
                                 "(GenBank, FASTA or plain sequence)"}
    try:
        p = pm.annotate(pm.read_plasmid(text), Path(req.cache))
    except ValueError as e:
        return {**out, "reason": str(e)}
    try:
        a, b, label = _walk_region(p, req.walk_region)
    except fetch.FetchError as e:
        return {**out, "reason": str(e)}
    pad = 0
    if label != "the whole sequence":
        # read a little way into the vector on each side, so the junctions
        # are covered too
        pad = min(60, len(p["seq"]) // 4)
        a = ((a - 1 - pad) % len(p["seq"])) + 1
        b = ((b - 1 + pad) % len(p["seq"])) + 1
        say(f"  covering {label}, plus {pad} bp either side so the junctions "
            "are read")
    say(f"{p['name']}: {len(p['seq'])} bp "
        f"{'circular' if p['circular'] else 'linear'}")
    res = sq.plan(p["seq"], p["circular"], region=(a, b),
                  both_strands=(req.walk_strands != "forward"), plasmid=p,
                  read=req.read_len,
                  use_vector_primers=req.walk_vector_primers, say=say)
    primers = res["forward"] + res["reverse"]
    out.update({
        "ok": bool(primers), "organism": p["name"], "label": label,
        "plasmid": {k: p[k] for k in ("name", "circular", "features",
                                      "universal_sites", "markers")},
        "template_len": len(p["seq"]),
        "walk": {**{k: res[k] for k in ("gaps", "coverage", "region",
                                        "length", "circular", "read", "dead",
                                        "overlap", "template_len")},
                 "forward": [x.as_dict() for x in res["forward"]],
                 "reverse": [x.as_dict() for x in res["reverse"]]},
        "n_new": sum(1 for x in primers if x.source == "designed"),
        "n_standard": sum(1 for x in primers if x.source != "designed"),
        "seconds": round(time.time() - t0)})
    if not primers:
        out["reason"] = "no primer meeting the sequencing rules could be placed"
    out["notes"] += res.get("notes", [])
    explained = len(res.get("notes", []))
    for h in res["coverage"]["holes"][explained:]:
        out["notes"].append(
            f"{h['length']} bp at {h['from']}-{h['to']} is not covered: no "
            "primer meeting the rules binds uniquely near it. A longer read, "
            "or priming from the other strand, may reach it.")
    say(f"done in {out['seconds']}s")
    try:
        (run_dir / "result.json").write_text(json.dumps(out, default=str))
    except Exception:                                         # noqa: BLE001
        pass
    return out


# ==========================================================================
# SNP genotyping
# ==========================================================================
SNP_GENOMES = 20          # strains checked for a microbial variant


def run_snp(req, progress=None) -> dict:
    """Allele-specific primers for one single-base variant."""
    from . import snp
    say = progress or (lambda *_: None)
    t0 = time.time()
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    out = {"ok": False, "kind": "snp", "mode": "SNP genotyping",
           "run_dir": str(run_dir), "notes": []}
    try:
        v = snp.resolve(spec=req.snp_spec or "", sequence=req.snp_sequence or "",
                        organism=req.target or "", gene=req.gene or "",
                        cache=Path(req.cache), genome_cache=Path(req.cache),
                        say=say)
    except (snp.VariantError, fetch.FetchError) as e:
        return {**out, "reason": str(e)}
    say(f"{v.name}: {v.ref}>{v.alt}"
        + (f" in {v.gene}" if v.gene else ""))
    asked = req.snp_format if req.snp_format in snp.FORMATS else "auto"
    order = ([asked] if asked != "auto" else []) + \
        [f for f in snp.FORMATS if f != asked]
    assays = {}
    for fmt in order:
        a = snp.design(v, fmt, control=req.control_size, say=say)
        assays[fmt] = a

    # beyond the sequence itself: the genome, and for microbes, the strains
    genome_note = ""
    acc = v.extra.get("accession")
    survey = {}
    if acc:
        try:
            got = fetch.download_genome(acc, Path(req.cache))
            genome = fetch.read_fasta(got["fasta"])
            for fmt, a in assays.items():
                if not a.get("ok"):
                    continue
                oligos = a["primers"] + a.get("probes", [])
                probes = tuple(x.name for x in a.get("probes", []))
                gc_ = snp.genome_check(oligos, genome)
                wanted = set(a.get("sizes", {}).values())
                a["check"]["notes"] += snp.genome_notes(gc_, wanted, probes)
                a["check"]["genome"] = gc_["sites"]
            genome_note = (f"every 3' end checked against the whole {acc} "
                           "genome, and the products they would make there")
        except Exception as e:                               # noqa: BLE001
            genome_note = f"genome check skipped: {str(e)[:80]}"
        try:
            survey = _snp_survey(v, assays, req, say)
        except Exception as e:                               # noqa: BLE001
            out["notes"].append(f"strain check skipped: {str(e)[:100]}")
    elif v.extra.get("chromosome_pos"):
        genome_note = ("checked across the " + (v.gene or "local") +
                       " sequence only; the human genome is too large to "
                       "search here, so run the outer primers through "
                       "NCBI Primer-BLAST before ordering")
    else:
        genome_note = "checked across the sequence you gave only"

    rec = snp.recommend(assays, asked)
    out.update({
        "ok": rec is not None,
        "organism": v.organism,
        "variant": v.as_dict(),
        "assays": {f: snp.serial(a) for f, a in assays.items()},
        "recommended": rec, "asked": asked,
        "genome_note": genome_note, "survey": survey,
        "seconds": round(time.time() - t0)})
    out["notes"] = v.notes + out["notes"]
    if rec is None:
        out["reason"] = "; ".join(a.get("reason", "") for a in assays.values()
                                  if not a.get("ok"))
    say(f"done in {out['seconds']}s")
    try:
        (run_dir / "result.json").write_text(json.dumps(out, default=str))
    except Exception:                                         # noqa: BLE001
        pass
    return out


def _snp_survey(v, assays: dict, req, say) -> dict:
    """Each format, run in silico on up to SNP_GENOMES strains."""
    from . import snp
    tax = fetch.resolve_taxon(v.organism)
    picks = fetch.diverse_genomes(tax["tax_id"], n=min(req.n_genomes,
                                                       SNP_GENOMES))
    accs = [r["accession"] for r in picks["picked"]]
    if not accs:
        return {}
    say(f"  checking {len(accs)} {tax['organism_name']} genomes")
    files = fetch.download_genomes(accs, Path(req.cache), progress=say)
    genomes = {a: fetch.read_fasta(f["fasta"]) for a, f in files.items()}
    res = {}
    for fmt, a in assays.items():
        if a.get("ok"):
            res[fmt] = snp.strain_survey(a["variant"], a, genomes)
    return res


# ==========================================================================
# Site-directed mutagenesis
# ==========================================================================
def run_mutate(req, progress=None) -> dict:
    """Primers that make a change to a plasmid the user uploaded."""
    from . import mutate as mu
    from .plasmid import read_plasmid
    say = progress or (lambda *_: None)
    t0 = time.time()
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    out = {"ok": False, "kind": "mutate", "mode": "site-directed mutagenesis",
           "run_dir": str(run_dir), "notes": []}
    text = req.plasmid_text or req.vector_text or req.snp_sequence
    if not text or not text.strip():
        return {**out, "reason": "upload the plasmid or sequence to change"}
    try:
        p = read_plasmid(text)
    except Exception as e:                                    # noqa: BLE001
        return {**out, "reason": f"could not read that file: {str(e)[:120]}"}
    host = mu.host_key(req.host or req.target)
    try:
        if p.get("features"):
            t = mu.target_from_plasmid(p, req.mutate_feature)
        else:
            t = mu.target_from_sequence(p["seq"], p.get("circular", True),
                                        p.get("name", "sequence"))
        if not t.has_cds and p.get("features") and not req.mutate_feature:
            found = mu.target_from_sequence(p["seq"],
                                            p.get("circular", True),
                                            p.get("name", "sequence"))
            if found.has_cds:
                t.cds_start, t.cds_end = found.cds_start, found.cds_end
                t.cds_strand, t.cds_label = found.cds_strand, found.cds_label
                out["notes"].append(
                    f"the file annotates no coding sequence, so "
                    f"{found.cds_label} was used for residue numbers")
        edits = mu.resolve_edit(req.mutate_spec or "", t, host, say=say)
    except mu.EditError as e:
        return {**out, "reason": str(e),
                "plasmid": {"name": p.get("name"), "length": len(p["seq"]),
                            "circular": p.get("circular", True)}}
    say(f"{p.get('name')}: {len(p['seq'])} bp"
        + (f", {t.cds_label} ({len(t.protein())} aa)" if t.has_cds else ""))
    method = req.mutate_method if req.mutate_method in mu.METHODS else "q5"
    got = mu.design(t, edits, method, host, say=say)
    out.update({
        "ok": got["ok"],
        "organism": req.target or "",
        "host": host,
        "asked": req.mutate_method,
        "plasmid": {"name": p.get("name"), "length": len(t.seq),
                    "circular": t.circular, "cds": t.cds_label,
                    "residues": len(t.protein()) if t.has_cds else 0},
        "results": [_mut_row(r) for r in got["results"]],
        "seconds": round(time.time() - t0)})
    for r in got["results"]:
        out["notes"] += r["edit"].get("notes", [])
    if not got["ok"]:
        out["reason"] = "; ".join(
            d.get("reason", "") for r in got["results"]
            for d in r["by_method"].values() if not d.get("ok"))
    say(f"done in {out['seconds']}s")
    try:
        (run_dir / "result.json").write_text(json.dumps(out, default=str))
    except Exception:                                         # noqa: BLE001
        pass
    return out


def _mut_row(r: dict) -> dict:
    """One edit, as plain data: the primers stay as dicts, not objects."""
    by = {}
    for m, d in r["by_method"].items():
        if not d.get("ok"):
            by[m] = {"ok": False, "reason": d.get("reason", "")}
            continue
        keep = {k: v for k, v in d.items() if k != "primers"}
        chk = dict(keep.get("check", {}))
        chk.pop("mutant", None)
        keep["check"] = chk
        by[m] = keep
    return {"label": r["label"], "edit": r["edit"], "by_method": by,
            "recommended": r["recommended"]}


# ==========================================================================
# Metabarcoding
# ==========================================================================
def run_barcode(req, progress=None) -> dict:
    """One primer pair for a whole group: assess the published ones, and
    design one from the group's own sequences."""
    from . import barcode as bc
    say = progress or (lambda *_: None)
    t0 = time.time()
    run_dir = Path(req.workdir) / time.strftime("%Y%m%d-%H%M%S")
    run_dir.mkdir(parents=True, exist_ok=True)
    group = req.group or req.target or ""
    marker = bc.pick_marker(group, req.marker)
    out = {"ok": False, "kind": "barcode", "mode": "metabarcoding",
           "run_dir": str(run_dir), "group": group, "marker": marker,
           "marker_info": bc.MARKERS[marker], "platform": req.platform,
           "notes": []}

    if req.barcode_fasta and req.barcode_fasta.strip():
        seqs = bc.read_fasta_text(req.barcode_fasta)
        if len(seqs) < 2:
            return {**out, "reason": "that FASTA has fewer than two "
                                     "sequences to measure anything against"}
        source = f"the {len(seqs)} sequences you gave"
        out["organism"] = group or "your sequences"
        say(f"{len(seqs)} sequences from your file")
    else:
        if not group:
            return {**out, "reason": "name the group to cover, for example "
                                     "bacteria, fungi, insects or "
                                     "Enterobacteriaceae"}
        try:
            got = bc.reference_set(group, marker, min(req.n_genomes, 40),
                                   Path(req.cache), say=say)
        except fetch.FetchError as e:
            return {**out, "reason": str(e)}
        if not got.get("ok"):
            return {**out, "reason": got["reason"]}
        seqs = got["seqs"]
        source = (f"{len(seqs)} {bc.MARKERS[marker]['name']} sequences "
                  f"pulled from NCBI genomes")
        out["organism"] = got["organism"]
        if got.get("missing"):
            out["notes"].append(
                f"{len(got['missing'])} genomes had no "
                f"{bc.MARKERS[marker]['name']} annotated and were left out")
    if len(seqs) < 4:
        out["notes"].append(
            f"only {len(seqs)} sequences: a coverage figure from so few "
            "says little about the group as a whole")

    ref16s = bc.ecoli_16s(Path(req.cache)) if marker == "16S" else None
    say("checking the published pairs")
    rows = bc.assess(seqs, marker, req.platform, ref16s, say=say)
    if req.barcode_pair:
        want = bc.find_pair(req.barcode_pair)
        if want is None:
            out["notes"].append(
                f"no pair called {req.barcode_pair!r} is in the catalogue; "
                "all of them for this marker are shown instead")
        else:
            rows = [r for r in rows if r["pair"]["name"] == want.name] + \
                   [r for r in rows if r["pair"]["name"] != want.name]
    designed = []
    if req.design_new and len(seqs) >= 4:
        say("designing a pair from this group's own alignment")
        try:
            want_size = _size_window(req.platform)
            designed = bc.design_pairs(seqs, run_dir, want_size,
                                       req.platform, 3, say=say)
        except Exception as e:                                # noqa: BLE001
            out["notes"].append(f"could not design from the alignment: "
                                f"{str(e)[:120]}")
    out.update({
        "ok": bool(rows),
        "n_sequences": len(seqs), "source": source,
        "published": rows, "best": bc.best_of(rows),
        "designed": [_bc_row(c) for c in designed],
        "sequences": {k: len(v) for k, v in list(seqs.items())[:60]},
        "seconds": round(time.time() - t0)})
    if not rows:
        out["reason"] = f"no published pairs are catalogued for {marker}"
    say(f"done in {out['seconds']}s")
    try:
        (run_dir / "result.json").write_text(json.dumps(out, default=str))
    except Exception:                                         # noqa: BLE001
        pass
    return out


def _size_window(platform: str) -> tuple:
    """What length of amplicon suits the run."""
    from . import barcode as bc
    plat = bc.PLATFORMS.get(platform) or bc.PLATFORMS["miseq-2x300"]
    if not plat["paired"]:
        return (400, min(1200, plat["read"]))
    reach = 2 * plat["read"]
    return (max(150, int(reach * 0.45)), reach - 60)


def _bc_row(c: dict) -> dict:
    """A designed pair as plain data."""
    cov = {k: v for k, v in c["coverage"].items() if k != "rows"}
    return {"forward": c["forward"], "reverse": c["reverse"],
            "coverage": cov, "resolution": c["resolution"], "fit": c["fit"],
            "variability": c["variability"]}
