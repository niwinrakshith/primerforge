"""Orchestration.

This module knows nothing about organisms, resistance genes or viruses. It
asks a resolver for a Target — what must amplify, what must not, and a
template to design on — and then runs the same design and in-silico PCR
engine over whatever comes back.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import conserved, design, fetch, ispcr, targets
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
    cover_target_pct: float = 95.0    # coverage to aim for
    max_assays: int = 4
    window: int = 400
    max_regions: int = 6
    workdir: Path = Path("runs")
    cache: Path = Path("cache/genomes")


# --------------------------------------------------------------------------
AMR_HINT = ("bla", "mcr-", "van", "erm", "tet", "aac(", "aph(", "ant(",
            "sul", "dfr", "qnr", "oxa", "ndm", "kpc", "vim", "imp", "ctx-m")


def guess_kind(req: Request) -> str:
    """Work out what sort of thing is being targeted, when not told."""
    if req.kind and req.kind != "auto":
        return req.kind
    if req.gene and fetch.parse_accession_or_sequence(req.gene):
        return "sequence"
    probe = f"{req.target} {req.gene or ''}".lower()
    if any(h in probe for h in AMR_HINT):
        return "amr"
    if any(w in probe for w in ("phage", "virus", "viridae", "virales",
                                "coronavirus", "influenza")):
        return "virus"
    return "species"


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
                    "of alleles) kept free of primers and probe")
            if say:
                say("  " + note)
            return d, note
    d = design.design(t["seq"], rules, mode, max_sets=max_sets)
    note = ("this family is too variable to keep every oligo off variable "
            "positions; per-oligo mismatch counts below show the cost")
    if say:
        say("  " + note)
    return d, note


def _allele_names(tgt) -> set:
    src = tgt.include.get("alleles")
    if src is None:
        return set()
    return {l[1:].split()[0] for l in open(src) if l.startswith(">")}


def run(req: Request, progress=None) -> dict:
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
    per_record = kind in ("amr", "sequence")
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
    units = sorted(_allele_names(tgt)) if per_record else None
    for t in templates:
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
            results.append({
                "set": pset, "evaluation": ev,
                "score": ispcr.score(ev, pset, rules),
                "template": t["desc"],
                "region": t.get("meta") or None,
            })
    results.sort(key=lambda r: -r["score"])

    # ---- covering search --------------------------------------------------
    # A diverse family (CTX-M spans several groups) cannot always be caught by
    # one primer pair. Rather than quietly reporting 56% coverage, design again
    # on exactly the alleles the best assay missed, and keep going until the
    # family is covered or the limit is reached.
    coverage_plan = None
    if (kind == "amr" and results and req.cover_family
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

    results = results[:max(req.max_sets, 5)]

    if not results:
        return {"ok": False, "reason": "no primer sets passed the rules",
                "explain": explains, "log": log, "run_dir": str(run_dir),
                "organism": tgt.name}

    say(f"done in {time.time() - t0:.0f}s")
    out = {
        "ok": True,
        "request": {k: (str(v) if isinstance(v, Path) else v)
                    for k, v in req.__dict__.items()},
        "kind": kind,
        "organism": tgt.name,
        "taxid": (extra.get("tax") or {}).get("tax_id"),
        "template": templates[0]["desc"],
        "templates": [t["desc"] for t in templates],
        "regions": regions,
        "region_note": region_note,
        "coverage_plan": coverage_plan,
        "template_gc": gc_seen[0] if gc_seen else None,
        "adjustments": adjustments,
        "notes": tgt.notes + mask_notes,
        "mode": "qpcr" if req.mode.lower().startswith("q") else "conventional",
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
                         "kind": spec.get("kind", base.kind)})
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
                    say(f"  dropped {name}.{a['assay']}: detects nothing new")
                    continue
                sub = a.get("entry") or next(
                    (r for r in out["results"]
                     if r["set"]["forward"]["seq"] == a["forward"]), None)
                if sub is None:
                    continue
                asy = panel_mod.assay_from_result(
                    f"{name}.{a['assay']}", sub,
                    coverage_pct=round(100.0 * a["covers"] / cp["total"], 1))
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
        "mode": "qpcr" if base.mode.lower().startswith("q") else "conventional",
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
