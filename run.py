#!/usr/bin/env python3
"""PrimerForge — primer and probe design for any organism.

Examples
--------
  python run.py --target "Helicobacter pylori" --gene glmM --mode qpcr
  python run.py --target "H. pylori" --gene "urease subunit beta"
  python run.py --target SARS-CoV-2 --gene N
  python run.py --target "Candida auris"            (no gene: finds a region)
  python run.py --target 573 --sequence target.fasta --mode qpcr
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from primerforge.pipeline import Request, run
from primerforge.report import csv_report, html_report, text_report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="primerforge",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=__doc__)
    ap.add_argument("--target", required=True,
                    help="organism name or NCBI taxid")
    g = ap.add_mutually_exclusive_group(required=False)
    g.add_argument("--gene", help="gene name or locus tag")
    g.add_argument("--sequence", help="FASTA file or raw sequence to target")
    # with neither --gene nor --sequence, a specific region is found
    # automatically by scanning the genome
    ap.add_argument("--mode", default="qpcr",
                    choices=["qpcr", "conventional"])
    ap.add_argument("--targets", type=int, default=50,
                    help="number of target genomes, picked to be diverse "
                         "(default 50; capped by size for large genomes)")
    ap.add_argument("--degenerate", default="auto",
                    choices=["auto", "never", "always"],
                    help="IUPAC degenerate bases: only when plain primers "
                         "miss strains (auto), never, or always try")
    ap.add_argument("--gene-choice",
                    help="when --gene matches several genes, which one")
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
                  max_sets=a.sets, cache=Path(a.cache))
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
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
