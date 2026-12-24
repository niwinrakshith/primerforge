#!/usr/bin/env python3
"""PrimerForge — primer and probe design for any organism.

Examples
--------
  python run.py --target "Helicobacter pylori" --gene glmM --mode qpcr
  python run.py --target "H. pylori" --gene "urease subunit beta"
  python run.py --target SARS-CoV-2 --gene N
  python run.py --target "Candida auris"            (no gene: finds a region)
  python run.py --target human --gene GAPDH --rt --mode sybr
  python run.py --walk construct.gb
  python run.py --walk construct.gb --region insert --read-len 600
  python run.py --clone --insert gene.fa --vector pET-28a.gb --tag His
  python run.py --clone --target "Klebsiella pneumoniae" --gene rcsA \
                --vector pET-28a.gb --method gibson --tag-position c
  python run.py --list                        what has been designed before
  python run.py --find "rs1801133"            find a run again
  python run.py --find GTGYCAGCMGCCGCGGTAA    find it by a primer sequence
  python run.py --compare RUN_A RUN_B         what changed between two
  python run.py --name RUN --as "V4 assay" --project "CRO panel"
  python run.py --export "CRO panel" --out handover/
  python run.py --barcode bacteria
  python run.py --barcode fungi --marker ITS --platform miseq-2x250
  python run.py --barcode Diptera --pair Folmer
  python run.py --barcode "my group" --fasta refs.fasta
  python run.py --mutate "S450L" --plasmid my.gb --feature rpoB
  python run.py --mutate "insert FLAG after residue 5" --plasmid my.gb
  python run.py --mutate "delete residues 100-120" --plasmid my.gb --layout quikchange
  python run.py --snp rs1801133
  python run.py --snp "rpoB S450L" --target "M. tuberculosis" --gene rpoB
  python run.py --snp "A2143G" --target "H. pylori" --gene 23S --format simple
  python run.py --snp "412 C>T" --sequence region.fasta
  python run.py --plasmid construct.gb --job insert --feature GFP
  python run.py --plasmid pET-28a.gb --job insert --insert-len 1200
  python run.py --plasmid pET-28a.gb --job feature --feature KanR --mode qpcr
  python run.py --target 573 --sequence target.fasta --mode qpcr
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from primerforge.pipeline import Request, run
from primerforge.report import (FORMAT_NAME as FORMATS, csv_report,
                                html_report, order_csv, text_report)


def _order_sheet(out, outdir, stem):
    """The supplier upload file, written beside every report."""
    pr = out.get("protocol") or {}
    if not pr.get("oligos"):
        return None
    path = order_csv(out, Path(outdir) / f"{stem}_order.csv",
                     pr.get("supplier", "idt"))
    n = len(pr["oligos"])
    print(f"Order sheet ({pr['supplier_label']}, {n} oligo"
          f"{'s' if n != 1 else ''}): {path}")
    if pr.get("mix"):
        m = pr["mix"]
        print(f"Master mix for {m['reactions']} reactions: "
              f"{m['mix_per_reaction_uL']} ul per tube + "
              f"{m['template_uL']} ul template"
              + (f", anneal at {pr['anneal']['ta']} C"
                 if pr["anneal"].get("ok") else ""))
    return path


def _print_runs(rows, title: str) -> int:
    if not rows:
        print(f"{title}: nothing found.")
        return 1
    print(f"{title}: {len(rows)}\n")
    for e in rows:
        star = "*" if e.starred else " "
        proj = f"[{e.project}] " if e.project else ""
        print(f"{star}{e.run_id}  {e.kind:8} {proj}{e.label[:40]:42}"
              f"{e.headline[:30]}")
    return 0


def _projects_cli(a) -> int | None:
    """The commands that look at past runs rather than making one."""
    from primerforge.projects import Store, compare, export, search
    if not (a.list or a.find or a.compare or a.name or a.export):
        return None
    store = Store(a.runs)
    store.save()
    if a.list:
        by_project = store.projects()
        if len(by_project) > 1:
            for proj in sorted(by_project, key=lambda p: (p == "", p)):
                print(f"\n== {proj or '(not in a project)'}")
                _print_runs(by_project[proj], "runs")
            return 0
        return _print_runs(store.sorted(), "runs")
    if a.find:
        return _print_runs(search(store, a.find), f"matching {a.find!r}")
    if a.name:
        e = store.label(a.name, name=a.label_as, project=a.project,
                        tags=a.label or None)
        if not e:
            print(f"No run called {a.name!r}. Try --list.", file=sys.stderr)
            return 1
        print(f"{e.run_id}: {e.label}"
              + (f"  [{e.project}]" if e.project else "")
              + (f"  tags: {', '.join(e.tags)}" if e.tags else ""))
        return 0
    if a.compare:
        ra, rb = a.compare
        oa, ob = store.result(ra), store.result(rb)
        for rid, got in ((ra, oa), (rb, ob)):
            if not got:
                print(f"No result for {rid!r}.", file=sys.stderr)
                return 1
        c = compare(oa, ob)
        print(f"\n{ra}  vs  {rb}\n")
        print(c["verdict"] + "\n")
        if not c["same_kind"]:
            print(f"  (one is a {c['kind_a']} run, the other a "
                  f"{c['kind_b']} run)\n")
        if c["shared_oligos"]:
            print("  shared oligos:")
            for o in c["shared_oligos"]:
                extra = (f"   {o['name_a']} -> {o['name_b']}"
                         if o["renamed"] else f"   {o['name_a']}")
                print(f"    {o['seq']:34}{extra}")
        for side, rid in (("only_a", ra), ("only_b", rb)):
            if c[side]:
                print(f"  only in {rid}:")
                for o in c[side]:
                    print(f"    {o['seq']:34}   {o['name']}")
        changed = [n for n in c["numbers"] if n["changed"]]
        if changed:
            print("\n  what moved:")
            for n in changed:
                d = (f"  ({n['delta']:+})"
                     if isinstance(n["delta"], (int, float)) else "")
                print(f"    {n['what']:28} {str(n['a']):>14} -> "
                      f"{str(n['b']):<14}{d}")
        if c["settings"]:
            print("\n  settings that differed:")
            for n in c["settings"]:
                print(f"    {n['what']:28} {str(n['a']):>14} -> {n['b']}")
        return 0
    if a.export:
        every = a.export.lower() in ("all", "everything", "*")
        got = export(store, a.export, a.out, every=every)
        if not got["ok"]:
            print(got.get("reason", "nothing to export"), file=sys.stderr)
            return 1
        print(f"{len(got['runs'])} run(s), {got['oligos']} oligos -> "
              f"{got['folder']}")
        print(f"Open {got['index']}")
        for f in got["failed"]:
            print(f"  ! {f['run']}: {f['why']}")
        return 0
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="primerforge",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=__doc__)
    ap.add_argument("--target", default="",
                    help="organism name or NCBI taxid")
    g = ap.add_mutually_exclusive_group(required=False)
    g.add_argument("--gene", help="gene name or locus tag")
    g.add_argument("--sequence", help="FASTA file or raw sequence to target")
    # with neither --gene nor --sequence, a specific region is found
    # automatically by scanning the genome
    ap.add_argument("--mode", default="qpcr",
                    choices=["qpcr", "sybr", "conventional"])
    ap.add_argument("--targets", type=int, default=50,
                    help="number of target genomes, picked to be diverse "
                         "(default 50; capped by size for large genomes)")
    ap.add_argument("--degenerate", default="auto",
                    choices=["auto", "never", "always"],
                    help="IUPAC degenerate bases: only when plain primers "
                         "miss strains (auto), never, or always try")
    ap.add_argument("--gene-choice",
                    help="when --gene matches several genes, which one")
    ap.add_argument("--list", action="store_true",
                    help="list past runs, newest first")
    ap.add_argument("--find", metavar="QUERY",
                    help="search past runs: an organism, gene, variant, "
                         "plasmid or a primer sequence (either strand)")
    ap.add_argument("--compare", nargs=2, metavar=("RUN_A", "RUN_B"),
                    help="what changed between two runs")
    ap.add_argument("--name", metavar="RUN",
                    help="the run to label, with --as, --project or --tag")
    ap.add_argument("--as", dest="label_as", metavar="NAME",
                    help="what to call that run")
    ap.add_argument("--project", metavar="NAME",
                    help="the project to file it under")
    ap.add_argument("--label", action="append", default=[],
                    metavar="WORD",
                    help="a label for that run; repeat for several")
    ap.add_argument("--export", metavar="PROJECT",
                    help="write a project out as one folder, or 'all'")
    ap.add_argument("--runs", type=Path, default=Path("runs"),
                    help="where runs are kept (default: runs/)")
    ap.add_argument("--reactions", type=int, default=10,
                    help="how many reactions the master mix is for "
                         "(default 10)")
    ap.add_argument("--supplier", default="idt",
                    choices=["idt", "sigma", "eurofins", "plain"],
                    help="whose order form to lay the oligos out for")
    ap.add_argument("--barcode",
                    help="the group to cover with one primer pair: "
                         "bacteria, fungi, insects, Enterobacteriaceae ...")
    ap.add_argument("--marker", choices=["16S", "23S", "18S", "ITS", "COI",
                                         "rbcL", "matK", "trnL"],
                    help="which marker (default: whichever suits the group)")
    ap.add_argument("--platform", default="miseq-2x300",
                    choices=["miseq-2x300", "miseq-2x250", "novaseq-2x250",
                             "nextseq-2x150", "iseq-2x150", "pacbio",
                             "nanopore", "sanger"],
                    help="what it will be sequenced on")
    ap.add_argument("--pair", help="one published pair to look at first "
                                   "(515F/806R, Folmer, ITS1F ...)")
    ap.add_argument("--fasta", type=Path,
                    help="your own reference sequences, instead of NCBI's")
    ap.add_argument("--no-design", action="store_true",
                    help="only assess published pairs, design nothing")
    ap.add_argument("--mutate",
                    help="a change to make: 'S450L', 'c.742G>A', "
                         "'insert FLAG after residue 5', "
                         "'delete residues 100-120', 'truncate at 250', "
                         "'alanine scan 40-48'")
    ap.add_argument("--layout", dest="mutate_method", default="auto",
                    choices=["auto", "q5", "quikchange"],
                    help="mutagenesis primer layout: back-to-back (q5) or "
                         "overlapping (quikchange). Default: both, best "
                         "first")
    ap.add_argument("--host", help="codon usage for a new residue "
                                   "(e. coli, human, yeast)")
    ap.add_argument("--snp",
                    help="a variant to genotype: an rs number, a mutation "
                         "such as 'rpoB S450L' (with --target and --gene), "
                         "or a position such as '412 C>T' in --sequence")
    ap.add_argument("--format", dest="snp_format", default="auto",
                    choices=["auto", "tetra", "simple", "qpcr"],
                    help="SNP assay format (default: whichever checks out "
                         "best for this variant)")
    ap.add_argument("--control-size", type=int, default=450,
                    help="outer product of a tetra-primer assay (default 450)")
    ap.add_argument("--walk", type=Path,
                    help="sequencing primer walk over this sequence "
                         "(GenBank or FASTA)")
    ap.add_argument("--region", help="a feature name, or start-end, to cover")
    ap.add_argument("--read-len", type=int, default=500,
                    help="good bases per Sanger read (default 500)")
    ap.add_argument("--one-strand", action="store_true",
                    help="cover the forward strand only")
    ap.add_argument("--no-standard-primers", action="store_true",
                    help="do not reuse M13/T7 and other sites on the vector")
    ap.add_argument("--clone", action="store_true",
                    help="cloning primers: tails that add sites, homology "
                         "arms or fusion sites")
    ap.add_argument("--insert", type=Path,
                    help="the fragment to clone (GenBank or FASTA)")
    ap.add_argument("--insert-feature", help="which feature of --insert to use")
    ap.add_argument("--vector", type=Path,
                    help="destination vector (GenBank keeps feature names)")
    ap.add_argument("--method", default="auto",
                    choices=["auto", "restriction", "gibson", "goldengate"],
                    help="how the pieces are joined")
    ap.add_argument("--tag", help="vector tag to fuse to (His, GST ...)")
    ap.add_argument("--tag-position", default="none", choices=["none", "n", "c"],
                    help="which end of the insert the tag is on")
    ap.add_argument("--enzymes", help="enzymes to use, comma separated")
    ap.add_argument("--rt", action="store_true",
                    help="RT-qPCR: design on the gene's mRNA (exon junctions)")
    ap.add_argument("--variant", help="RT-qPCR: one transcript variant (NM_...)")
    ap.add_argument("--plasmid", type=Path,
                    help="plasmid file (GenBank or FASTA)")
    ap.add_argument("--job", default="auto",
                    choices=["auto", "insert", "detect", "feature"],
                    help="plasmid job: insert check, detect plasmid, or a feature")
    ap.add_argument("--feature", help="plasmid feature label (insert, KanR ...)")
    ap.add_argument("--insert-len", type=int,
                    help="empty vector: expected insert size in bp")
    ap.add_argument("--relatives", type=int, default=6,
                    help="number of close relative species as non-targets")
    ap.add_argument("--also-exclude", nargs="*", default=[],
                    help="extra non-target organisms by name or taxid")
    ap.add_argument("--sets", type=int, default=5,
                    help="candidate sets to design")
    ap.add_argument("--out", default="reports",
                    help="where to write the HTML report")
    ap.add_argument("--cache", default="cache/genomes")
    ap.add_argument("--window", type=int, default=400,
                    help="window size for automatic region search")
    ap.add_argument("--regions", type=int, default=6,
                    help="candidate regions to keep from the search")
    a = ap.parse_args(argv)
    early = _projects_cli(a)
    if early is not None:
        return early

    gene = a.gene
    if a.sequence:
        p = Path(a.sequence)
        gene = p.read_text() if p.exists() else a.sequence

    req = Request(target=a.target, gene=gene, mode=a.mode,
                  n_target_genomes=min(a.targets, 20), n_genomes=a.targets,
                  degenerate=a.degenerate, gene_choice=a.gene_choice,
                  n_nontarget_species=a.relatives,
                  window=a.window, max_regions=a.regions,
                  extra_nontargets=list(a.also_exclude),
                  max_sets=a.sets, cache=Path(a.cache),
                  rt=a.rt, variant=a.variant)
    if a.barcode:
        req.barcode = True
        req.group = a.barcode
        req.marker = a.marker
        req.platform = a.platform
        req.barcode_pair = a.pair
        req.design_new = not a.no_design
        req.rt = False
        req.target = req.target or a.barcode
        if a.fasta:
            req.barcode_fasta = a.fasta.read_text()
    elif a.mutate:
        if not a.plasmid:
            print("Error: --mutate needs --plasmid (the sequence to change)",
                  file=sys.stderr)
            return 2
        req.mutate = True
        req.mutate_spec = a.mutate
        req.mutate_method = a.mutate_method
        req.mutate_feature = a.feature
        req.host = a.host
        req.rt = False
        req.plasmid_text = a.plasmid.read_text()
        req.target = req.target or a.plasmid.stem
    elif a.snp:
        req.snp = True
        req.snp_spec = a.snp
        req.snp_format = a.snp_format
        req.control_size = a.control_size
        req.rt = False
        if a.sequence:
            req.snp_sequence = gene
            req.gene = a.gene
    elif a.walk:
        req.walk = True
        req.plasmid_text = a.walk.read_text()
        req.walk_region = a.region
        req.walk_strands = "forward" if a.one_strand else "both"
        req.read_len = a.read_len
        req.walk_vector_primers = not a.no_standard_primers
        req.target = req.target or a.walk.stem
    elif a.clone:
        req.clone = True
        req.clone_method = a.method
        req.insert_text = a.insert.read_text() if a.insert else None
        req.insert_feature = a.insert_feature
        req.vector_text = a.vector.read_text() if a.vector else None
        req.tag = a.tag
        req.tag_position = a.tag_position if a.tag_position != "none" else (
            "n" if a.tag else "none")
        req.enzymes = [x.strip() for x in (a.enzymes or "").split(",")
                       if x.strip()]
        req.target = req.target or (a.insert.stem if a.insert else "insert")
    elif a.plasmid:
        req.plasmid_text = a.plasmid.read_text()
        req.plasmid_job = a.job
        req.plasmid_feature = a.feature
        req.insert_len = a.insert_len
        req.target = req.target or a.plasmid.stem
    elif not a.target:
        print("Error: --target is required (or --plasmid, or --clone)",
              file=sys.stderr)
        return 2
    req.asked = " ".join(sys.argv[1:])
    req.reactions = a.reactions
    req.supplier = a.supplier
    try:
        out = run(req)
    except Exception as e:                                # noqa: BLE001
        print(f"\nError: {e}", file=sys.stderr)
        return 2

    if out.get("needs_choice"):
        print(f"\n{out['reason']}. Re-run with --gene-choice and one of:")
        for c in out.get("candidates", []):
            print(f"  {c['key']!r:32} {c['product']}  ({c['length']} bp)")
        return 3
    if out.get("kind") == "barcode":
        from primerforge.report import barcode_csv, barcode_html
        if not out.get("ok"):
            print(f"\n{out.get('reason')}")
            return 1
        outdir = Path(a.out)
        outdir.mkdir(parents=True, exist_ok=True)
        import re as _re
        mi = out["marker_info"]
        print(f"\n{out['group']} · {mi['name']} · {out['n_sequences']} "
              f"sequences · {out['platform']}")
        print(f"\n  {'pair':24} {'covers':>7} {'amplicon':>12} "
              f"{'distinct':>9}  run")
        for r in out["published"]:
            st = r["strict"]
            size = (f"{st['size_min']}-{st['size_max']}"
                    if st["size_min"] else "-")
            print(f"  {r['pair']['name']:24} {st['pct']:6.1f}% "
                  f"{size:>12} {r['resolution']['pct']:8.1f}%  "
                  + ("fits" if r["fit"]["ok"] else "too long"))
        for r in out["published"]:
            if r["strict"]["genera_lost"]:
                print(f"  ! {r['pair']['name']} misses "
                      + ", ".join(r["strict"]["genera_lost"]))
        if out.get("designed"):
            print("\n  designed from this group:")
            for i, d in enumerate(out["designed"], 1):
                print(f"   {i}. F {d['forward']['seq']:28} "
                      f"R {d['reverse']['seq']:28} "
                      f"{d['coverage']['pct']:.1f}% "
                      f"{d['coverage']['size_min']}-"
                      f"{d['coverage']['size_max']} bp "
                      f"{d['resolution']['pct']:.1f}% distinct")
        for n_ in out.get("notes", []):
            print(f"  - {n_}")
        safe = _re.sub(r"[^A-Za-z0-9._-]+", "_",
                       f"{out['group']}_{out['marker']}").strip("_")
        rpt = barcode_html(out, outdir / f"{safe}_barcode.html")
        csvp = barcode_csv(out, outdir / f"{safe}_barcode.csv")
        print(f"\nHTML report: {rpt}\nCSV (for ordering): {csvp}")
        _order_sheet(out, outdir, safe)
        return 0
    if out.get("kind") == "mutate":
        from primerforge.report import (METHOD_LABEL, mutate_csv,
                                        mutate_html)
        if not out.get("ok"):
            print(f"\n{out.get('reason')}")
            return 1
        outdir = Path(a.out)
        outdir.mkdir(parents=True, exist_ok=True)
        import re as _re
        pl = out["plasmid"]
        print(f"\n{pl['name']}: {pl['length']} bp"
              + (f", {pl['cds']} ({pl['residues']} aa)" if pl.get("cds")
                 else ""))
        for i, r in enumerate(out["results"]):
            m = r["recommended"]
            if not m:
                print(f"\n{r['label']}: could not be designed")
                continue
            d = r["by_method"][m]
            print(f"\n{r['label']}  ({METHOD_LABEL[m]})")
            for o in d["oligos"]:
                tail = (f"  5' {len(o['tail'])} nt carry the change"
                        if o["tail"] else "")
                print(f"  {o['name']:14} {o['seq']:56} "
                      f"Tm {o['tm']:.1f}{tail}")
            chk = d["check"]
            print(f"  product {chk.get('product_len')} bp; "
                  + ("closes to exactly the plasmid asked for"
                     if chk.get("same_molecule") else "see problems below"))
            for n_ in chk.get("notes", []):
                print(f"  - {n_}")
            for n_ in chk.get("problems", []):
                print(f"  ! {n_}")
            clean = (d.get("digest") or {}).get("clean") or []
            if clean:
                print(f"  screen with {clean[0]}")
            elif d.get("screen"):
                sx = d["screen"][0]
                print(f"  a silent {sx['from']}>{sx['to']} at codon "
                      f"{sx['codon']} would add a unique {sx['enzyme']} site")
            safe = _re.sub(r"[^A-Za-z0-9._-]+", "_",
                           r["label"]).strip("_") or "edit"
            rpt = mutate_html(out, outdir / f"{safe}_mutagenesis.html", i)
            print(f"  report: {rpt}")
        csvp = mutate_csv(out, outdir / "mutagenesis_primers.csv")
        print(f"\nCSV (for ordering): {csvp}")
        _order_sheet(out, outdir, "mutagenesis")
        return 0
    if out.get("kind") == "snp":
        from primerforge.report import snp_csv, snp_html
        if not out.get("ok"):
            print(f"\n{out.get('reason')}")
            return 1
        outdir = Path(a.out)
        outdir.mkdir(parents=True, exist_ok=True)
        import re as _re
        v = out["variant"]
        safe = _re.sub(r"[^A-Za-z0-9._-]+", "_", v["name"]).strip("_") or "snp"
        fmt = out["recommended"]
        asy = out["assays"][fmt]
        print(f"\n{v['name']}: {v['ref']}>{v['alt']}"
              + (f" in {v['gene']}" if v["gene"] else "")
              + f"  ({FORMATS[fmt]})")
        for o in asy["oligos"]:
            extra = (f"  3' {o['allele']}, deliberate {o['mismatch_class']} "
                     "mismatch at the 3rd base from the 3' end"
                     if o["kind"] == "allele-specific" else
                     f"  probe for {o['allele']}" if o["kind"] == "probe"
                     else "")
            print(f"  {o['name']:18} {o['seq']:32} "
                  f"Tm {o.get('tm_match') or o['tm']:.1f}{extra}")
        for g, sizes in asy["check"]["lanes"].items():
            print(f"  {g:14} "
                  + (", ".join(f"{x} bp" for x in sizes) or "no band"))
        for g, ch in (asy["check"].get("channels") or {}).items():
            print(f"  {g:14} " + (", ".join(ch) or "no signal"))
        for n_ in out["notes"] + asy.get("warnings", []) \
                + asy["check"]["notes"] + asy["check"]["problems"]:
            print(f"  ! {n_}")
        sv = (out.get("survey") or {}).get(fmt)
        if sv and sv["n_found"]:
            print(f"  {sv['n_agree']}/{sv['n_found']} genomes called "
                  f"correctly ({sv['n_ref']} {v['ref']}, {sv['n_alt']} "
                  f"{v['alt']})")
        rpt = snp_html(out, outdir / f"{safe}_snp.html")
        csvp = snp_csv(out, outdir / f"{safe}_snp.csv")
        print(f"\nHTML report: {rpt}\nCSV (for ordering): {csvp}")
        _order_sheet(out, outdir, safe)
        return 0
    if out.get("kind") == "walk":
        from primerforge.report import walk_csv, walk_html
        if not out.get("ok"):
            print(f"\n{out.get('reason')}")
            return 1
        outdir = Path(a.out)
        outdir.mkdir(parents=True, exist_ok=True)
        import re as _re
        safe = _re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_")
        w = out["walk"]
        cov = w["coverage"]
        print(f"\n{w['length']} bp covered {cov['either_pct']}% "
              f"({cov['both_pct']}% on both strands) by "
              f"{len(w['forward']) + len(w['reverse'])} primers "
              f"({out['n_new']} to order)")
        for x in w["forward"] + w["reverse"]:
            tail = "" if x["source"] == "designed" else "   [standard]"
            print(f"  {x['name']:10} {x['seq']:26} "
                  f"{'fwd' if x['strand'] == '+' else 'rev'} "
                  f"reads {x['read_from']}-{x['read_to']}{tail}")
        for n_ in out.get("notes", []):
            print(f"  ! {n_}")
        rpt = walk_html(out, outdir / f"{safe}_walk.html")
        csvp = walk_csv(out, outdir / f"{safe}_walk.csv")
        print(f"\nHTML report: {rpt}\nCSV (for ordering): {csvp}")
        _order_sheet(out, outdir, safe)
        return 0
    if out.get("kind") == "clone":
        from primerforge.report import clone_csv, clone_html
        if not out.get("ok"):
            print(f"\n{out.get('reason')}")
            if out.get("candidates"):
                print("Genes found: "
                      + ", ".join(c["key"] for c in out["candidates"]))
            return 1
        outdir = Path(a.out)
        outdir.mkdir(parents=True, exist_ok=True)
        import re as _re
        safe = _re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_")
        for i, d in enumerate(out["designs"], 1):
            enz = ("+".join(d["enzymes"]) + " ") if d["enzymes"] else ""
            fr = d.get("frame") or {}
            frame = ("" if not fr.get("checked") else
                     "  in frame" if fr["in_frame"] else "  NOT in frame")
            print(f"{i}. {d['method']} {enz}score {d['score']}{frame}")
            print(f"   F {d['forward']['seq']}")
            print(f"   R {d['reverse']['seq']}")
        rpt = clone_html(out, outdir / f"{safe}_clone.html")
        csvp = clone_csv(out, outdir / f"{safe}_clone.csv")
        print(f"\nHTML report: {rpt}\nCSV (for ordering): {csvp}")
        _order_sheet(out, outdir, safe)
        return 0
    if out.get("kind") == "rt":
        from primerforge.report import rt_csv, rt_html
        if not out.get("ok"):
            print(f"\n{out.get('reason')}")
            return 1
        outdir = Path(a.out)
        outdir.mkdir(parents=True, exist_ok=True)
        import re as _re
        safe = _re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_")
        for i, r in enumerate(out["results"], 1):
            s_ = r["set"]
            print(f"set {i}: {s_['forward']['seq']}  {s_['reverse']['seq']}  "
                  f"{(s_.get('probe') or {}).get('seq') or ''}  "
                  f"{s_['pair']['amplicon_len']} bp  | {s_['rt']['how']}")
        rpt = rt_html(out, outdir / f"{safe}_rt.html")
        csvp = rt_csv(out, outdir / f"{safe}_rt.csv")
        print(f"\nHTML report: {rpt}\nCSV (for ordering): {csvp}")
        _order_sheet(out, outdir, safe)
        return 0
    if out.get("kind") == "plasmid":
        from primerforge.report import plasmid_csv, plasmid_html
        if not out.get("ok"):
            print(f"\n{out.get('reason')}")
            if out.get("feature_names"):
                print("Features: " + ", ".join(out["feature_names"]))
            return 1
        outdir = Path(a.out)
        outdir.mkdir(parents=True, exist_ok=True)
        import re as _re
        safe = _re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_") or "plasmid"
        rpt = plasmid_html(out, outdir / f"{safe}_{out['job']}.html")
        csvp = plasmid_csv(out, outdir / f"{safe}_{out['job']}.csv")
        for title, job, r in __import__("primerforge.report", fromlist=["x"])._plasmid_sets(out):
            s_ = r["set"]
            print(f"{job:12} {s_['forward']['seq']}  {s_['reverse']['seq']}  "
                  f"{(s_.get('bands') or {}).get('with_insert') or s_['pair']['amplicon_len']}")
        print(f"\nHTML report: {rpt}\nCSV (for ordering): {csvp}")
        _order_sheet(out, outdir, safe)
        return 0
    print()
    print(text_report(out))
    outdir = Path(a.out)
    outdir.mkdir(parents=True, exist_ok=True)
    safe = "".join(c if c.isalnum() or c in "-_" else "_"
                   for c in f"{a.target}_{a.gene or 'seq'}_{a.mode}")
    rpt = html_report(out, outdir / f"{safe}.html")
    csvp = csv_report(out, outdir / f"{safe}.csv")
    print(f"\nHTML report: {rpt}")
    print(f"CSV (for ordering): {csvp}")
    _order_sheet(out, outdir, safe)
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
