"""RT-qPCR primers for eukaryote genes: across exon junctions.

The gene comes from NCBI Gene (human, mouse, yeast, Candida, Plasmodium ...)
with every transcript and the genomic locus. Exons are found by aligning
each transcript back to the locus; where the alignment breaks is an exon
junction, and the genomic gap there is the intron.

Two ways to keep genomic DNA from giving a signal, best first:

  junction   one primer straddles an exon-exon junction (at least 7 nt on
             its 5' side, 4 nt on its 3' side). On genomic DNA the intron
             sits in the middle of that primer, so it cannot bind.
  spanning   the primers sit in different exons. Genomic DNA gives a
             product only if the intron is short enough to amplify; the
             in-silico PCR on the locus measures it.

Each set is then checked against
  * every transcript variant of the gene (which variants it detects),
  * every other transcript of the organism (paralogs, transcribed
    pseudogenes), and
  * genomic DNA: the gene's locus, and the whole genome when it is small
    enough to download (yeast, Candida, Plasmodium). For human and mouse,
    processed pseudogenes elsewhere in the genome cannot be checked here.
"""
from __future__ import annotations

import io
import re
import subprocess
import tempfile
import urllib.parse
import zipfile
from pathlib import Path

from . import design, fetch, ispcr
from .rules import for_mode

COMMON_NAMES = {
    "human": "Homo sapiens", "humans": "Homo sapiens", "mouse": "Mus musculus",
    "mice": "Mus musculus", "murine": "Mus musculus", "rat": "Rattus norvegicus",
    "zebrafish": "Danio rerio", "yeast": "Saccharomyces cerevisiae",
    "budding yeast": "Saccharomyces cerevisiae",
    "fission yeast": "Schizosaccharomyces pombe",
    "fruit fly": "Drosophila melanogaster", "fly": "Drosophila melanogaster",
    "drosophila": "Drosophila melanogaster", "worm": "Caenorhabditis elegans",
    "c. elegans": "Caenorhabditis elegans", "chicken": "Gallus gallus",
    "pig": "Sus scrofa", "cow": "Bos taurus", "bovine": "Bos taurus",
    "dog": "Canis lupus familiaris", "rhesus": "Macaca mulatta",
    "macaque": "Macaca mulatta", "hamster": "Cricetulus griseus",
    "cho": "Cricetulus griseus", "arabidopsis": "Arabidopsis thaliana",
    "rice": "Oryza sativa", "xenopus": "Xenopus laevis", "frog": "Xenopus laevis",
    "sheep": "Ovis aries", "horse": "Equus caballus", "rabbit": "Oryctolagus cuniculus",
}
SMALL_GENOME_MB = 120          # whole genome checked for genomic DNA below this
MIN_INTRON_SAFE = 1000         # spanning design: gDNA product this much longer is ok


class GeneNotFound(Exception):
    pass


def organism_name(text: str) -> str:
    return COMMON_NAMES.get(text.strip().lower(), text.strip())


# --------------------------------------------------------------------------
# NCBI Gene
# --------------------------------------------------------------------------
def _strain_taxa(tax_id: int) -> list[int]:
    """The species, then the strain its reference genome comes from
    (NCBI Gene files yeast genes under S288C, Candida under SC5314)."""
    out = [tax_id]
    try:
        acc = fetch.reference_accession(tax_id)
        if acc:
            d = fetch._get_json(f"{fetch.API}/genome/accession/{acc}/dataset_report")
            for r in d.get("reports") or []:
                t = (r.get("organism") or {}).get("tax_id")
                if t and int(t) not in out:
                    out.append(int(t))
    except fetch.FetchError:
        pass
    return out


def find_gene(symbol: str, organism: str) -> dict:
    tax = fetch.resolve_taxon(organism_name(organism))
    sym = symbol.strip()
    tries = [sym, sym.upper(), sym[:1].upper() + sym[1:].lower(), sym.lower()]
    seen = set()
    for tid in _strain_taxa(tax["tax_id"]):
        for s in tries:
            if (tid, s) in seen:
                continue
            seen.add((tid, s))
            for url in (f"{fetch.API}/gene/symbol/{urllib.parse.quote(s)}/taxon/{tid}",
                        f"{fetch.API}/gene/locus_tag/{urllib.parse.quote(s)}"):
                try:
                    d = fetch._get_json(url)
                except fetch.FetchError:
                    continue
                for rep in d.get("reports") or []:
                    g = rep.get("gene") or {}
                    if g.get("gene_id"):
                        return {"gene_id": int(g["gene_id"]), "symbol": g.get("symbol", s),
                                "description": g.get("description", ""),
                                "type": g.get("type", ""),
                                "tax_id": int(g.get("tax_id", tid)),
                                "organism": g.get("taxname", tax["organism_name"]),
                                "species_tax_id": tax["tax_id"],
                                "lineage": tax.get("lineage", [])}
    raise GeneNotFound(f"{symbol!r} was not found in NCBI Gene for "
                       f"{tax['organism_name']}. Check the official symbol "
                       "(human GAPDH, mouse Gapdh, yeast ACT1).")


def download_gene(gene_id: int, cache: Path) -> dict:
    d = Path(cache) / "genes" / str(gene_id)
    rna, gen = d / "rna.fna", d / "gene.fna"
    if not (rna.exists() and gen.exists()):
        d.mkdir(parents=True, exist_ok=True)
        blob = fetch._get(f"{fetch.API}/gene/id/{gene_id}/download"
                          "?include_annotation_type=FASTA_RNA"
                          "&include_annotation_type=FASTA_GENE")
        zf = zipfile.ZipFile(io.BytesIO(blob))
        for m in zf.namelist():
            if m.endswith("/rna.fna"):
                rna.write_bytes(zf.read(m))
            elif m.endswith("/gene.fna"):
                gen.write_bytes(zf.read(m))
        if not gen.exists():
            raise GeneNotFound(f"NCBI returned no genomic sequence for gene {gene_id}")
        if not rna.exists():
            rna.write_text("")
    return {"rna": rna, "gene": gen}


def _records(path: Path) -> list[tuple[str, str, str]]:
    """[(id, header, seq)] in file order."""
    out, hid, hdr, buf = [], None, "", []
    for line in open(path):
        if line.startswith(">"):
            if hid:
                out.append((hid, hdr, "".join(buf).upper()))
            hdr = line[1:].strip()
            hid, buf = hdr.split()[0], []
        else:
            buf.append(line.strip())
    if hid:
        out.append((hid, hdr, "".join(buf).upper()))
    return out


def transcripts(rna: Path) -> dict:
    """Curated mRNAs (NM_) if any, else predicted (XM_); non-coding listed."""
    recs = _records(rna)
    nm = [r for r in recs if r[0].startswith("NM_")]
    xm = [r for r in recs if r[0].startswith("XM_")]
    nr = [r for r in recs if r[0].startswith(("NR_", "XR_"))]
    other = [r for r in recs if not r[0][:3] in ("NM_", "XM_", "NR_", "XR_")]
    coding = nm or xm or other
    return {"coding": coding, "noncoding": nr, "curated": bool(nm)}


def reference_transcript(coding: list) -> tuple[str, str, str]:
    def num(h):
        m = re.search(r"\[transcript=(\d+)\]", h)
        return int(m.group(1)) if m else 999
    return sorted(coding, key=lambda r: (num(r[1]), -len(r[2])))[0]


# --------------------------------------------------------------------------
# Exons, by aligning a transcript to its locus
# --------------------------------------------------------------------------
def _blast_pair(q: str, s: str, ident: float = 97.0) -> list[dict]:
    with tempfile.TemporaryDirectory() as td:
        qp, sp = Path(td) / "q.fa", Path(td) / "s.fa"
        qp.write_text(f">q\n{q}\n")
        sp.write_text(f">s\n{s}\n")
        r = subprocess.run(
            ["blastn", "-task", "megablast", "-query", str(qp), "-subject", str(sp),
             "-perc_identity", str(ident), "-word_size", "16", "-evalue", "1e-3",
             "-outfmt", "6 qstart qend sstart send pident length", "-max_hsps", "200"],
            check=True, capture_output=True, text=True)
    hs = []
    for line in r.stdout.splitlines():
        v = line.split("\t")
        hs.append({"q0": int(v[0]), "q1": int(v[1]), "s0": int(v[2]), "s1": int(v[3]),
                   "pid": float(v[4]), "len": int(v[5])})
    return hs


def exon_map(tx: str, locus: str) -> list[dict]:
    """Exons of a transcript on its locus: [{t0, t1, g0, g1}] (1-based, t
    = transcript, g = genomic), in transcript order."""
    hs = [h for h in _blast_pair(tx, locus) if h["len"] >= 15]
    if not hs:
        return []
    plus = sum(h["len"] for h in hs if h["s1"] > h["s0"]) >= \
        sum(h["len"] for h in hs if h["s1"] < h["s0"])
    hs = [h for h in hs if (h["s1"] > h["s0"]) == plus]
    hs.sort(key=lambda h: (-h["len"]))
    chosen = []
    for h in hs:                        # greedy: longest first, no overlap
        if any(not (h["q1"] < c["q0"] or h["q0"] > c["q1"]) and
               min(h["q1"], c["q1"]) - max(h["q0"], c["q0"]) > 10 for c in chosen):
            continue
        chosen.append(h)
    chosen.sort(key=lambda h: h["q0"])
    # keep a chain that moves forward on the genome too
    chain = []
    for h in chosen:
        if chain:
            prev = chain[-1]
            ok = h["s0"] > prev["s0"] if plus else h["s0"] < prev["s0"]
            if not ok:
                continue
        chain.append(h)
    exons = [{"t0": h["q0"], "t1": h["q1"], "g0": h["s0"], "g1": h["s1"]} for h in chain]
    return _short_exons(tx, locus, exons, plus)


def _short_exons(tx: str, locus: str, exons: list, plus: bool,
                 min_len: int = 6, reach: int = 20000) -> list:
    """Find exons too short for BLAST (yeast ACT1 starts with 12 nt).

    Transcript stretches left uncovered at either end, or between two
    exons, are looked up as exact matches in the genome on the correct side
    of their neighbouring exon.
    """
    from .degenerate import rc
    if not exons:
        return exons
    g = locus if plus else rc(locus)
    L = len(locus)

    def to_g(x):                      # locus coordinate -> oriented coordinate
        return x if plus else L - x + 1

    def from_g(x):
        return x if plus else L - x + 1

    out = list(exons)
    # 5' end
    first = out[0]
    if first["t0"] - 1 >= min_len:
        seg = tx[:first["t0"] - 1]
        end = to_g(first["g0"]) - 1                         # oriented, exclusive
        k = g.rfind(seg, max(0, end - reach), max(0, end - 20))
        if k >= 0:
            out.insert(0, {"t0": 1, "t1": first["t0"] - 1,
                           "g0": from_g(k + 1), "g1": from_g(k + len(seg))})
    # 3' end
    last = out[-1]
    if len(tx) - last["t1"] >= min_len:
        seg = tx[last["t1"]:]
        start = to_g(last["g1"])                           # oriented
        k = g.find(seg, start + 20, start + reach)
        if k >= 0:
            out.append({"t0": last["t1"] + 1, "t1": len(tx),
                        "g0": from_g(k + 1), "g1": from_g(k + len(seg))})
    return out


def junctions(exons: list) -> list[dict]:
    """Exon-exon junctions in transcript coordinates.

    pos is the 0-based index of the first base of the downstream exon, as
    Primer3 wants it. BLAST may give both exons the same few bases at the
    boundary; the junction is put at the end of the upstream exon.
    """
    out = []
    for a, b in zip(exons, exons[1:]):
        pos = a["t1"]                                   # 1-based end = 0-based next
        intron = abs(b["g0"] - a["g1"]) - 1
        if intron < 20:
            continue                                    # not an intron
        out.append({"pos": pos, "intron": intron,
                    "exons": (exons.index(a) + 1, exons.index(b) + 1)})
    return out


def shared_positions(ref: str, variants: list) -> list[bool]:
    """Positions of the reference transcript present in every variant."""
    keep = [True] * len(ref)
    for vid, _, vseq in variants:
        cov = [False] * len(ref)
        for h in _blast_pair(vseq, ref, ident=99.0):
            if h["s1"] < h["s0"]:
                continue
            for i in range(h["s0"] - 1, h["s1"]):
                cov[i] = True
        keep = [k and c for k, c in zip(keep, cov)]
    return keep


def _excluded_runs(mask: list[bool]) -> list[list[int]]:
    runs, start = [], None
    for i, ok in enumerate(mask + [True]):
        if not ok and start is None:
            start = i
        elif ok and start is not None:
            runs.append([start, i - start])
            start = None
    return runs


# --------------------------------------------------------------------------
# Background sequences
# --------------------------------------------------------------------------
def transcriptome_db(tax_ids: list, cache: Path, say) -> tuple[Path | None, str]:
    """BLAST database of every RefSeq transcript of the organism (cached)."""
    acc = None
    for t in tax_ids:
        acc = fetch.reference_accession(t)
        if acc:
            break
    if not acc:
        return None, ""
    d = Path(cache) / "transcriptomes" / acc
    db = d / "db" / "rna"
    if Path(f"{db}.idx.json").exists():
        return db, acc
    d.mkdir(parents=True, exist_ok=True)
    fa = d / "rna.fna"
    if not fa.exists():
        say(f"  downloading every transcript of the organism ({acc}), once")
        blob = fetch._get(f"{fetch.API}/genome/accession/{acc}/download"
                          "?include_annotation_type=RNA_FASTA")
        zf = zipfile.ZipFile(io.BytesIO(blob))
        src = next((m for m in zf.namelist() if m.endswith("rna.fna")), None)
        if not src:
            return None, acc
        with zf.open(src) as fin, open(fa, "wb") as fout:
            while True:
                chunk = fin.read(1 << 20)
                if not chunk:
                    break
                fout.write(chunk)
    say("  indexing transcripts for the specificity check (first time only)")
    db2, _ = ispcr.build_db({"rna": fa}, d / "db", "rna", per_record=True)
    return db2, acc


def genome_db(tax_ids: list, cache: Path, say) -> tuple[Path | None, str]:
    """Whole-genome database when the genome is small enough to download."""
    for t in tax_ids:
        acc = fetch.reference_accession(t)
        if not acc:
            continue
        reps = fetch.genome_reports(t, max_reports=3, complete_only=False)
        mb = max((r["length"] for r in reps), default=0) / 1e6
        if mb == 0 or mb > SMALL_GENOME_MB:
            return None, (f"{mb:.0f} Mb" if mb else "")
        got = fetch.download_genome(acc, cache)
        db, _ = ispcr.build_db({acc: got["fasta"]}, Path(cache) / "genomedb" / acc, "genome")
        return db, acc
    return None, ""


def _junction_crossed(ps: dict, js: list) -> dict | None:
    """The junction a primer straddles, if any (>=4 nt each side)."""
    f = ps["forward"]
    r = ps["reverse"]
    spans = [("forward", f["start"], f["start"] + f["len"]),
             ("reverse", r["start"] - r["len"] + 1, r["start"] + 1)]
    for role, lo, hi in spans:
        for j in js:
            if lo + 4 <= j["pos"] <= hi - 4:
                return {"primer": role, **j}
    return None


# --------------------------------------------------------------------------
def check_pair(ps: dict, ctx: dict) -> tuple[dict, float]:
    """In-silico PCR of one set on variants, other transcripts and gDNA.
    Adds ps['rt'] (how genomic DNA is excluded, gDNA product sizes)."""
    ldb, gdb, js = ctx["ldb"], ctx["gdb"], ctx["js"]
    own_base, units = ctx["own_base"], ctx["units"]
    rules, amp_rules, mode = ctx["rules"], ctx["amp_rules"], ctx["mode"]
    ps.setdefault("warnings", [])
    ev = ispcr.evaluate(ps, ctx["tdb"], ctx["rdb"], rules, n_targets=ctx["n_t"],
                        n_nontargets=1 if ctx["rdb"] else 0,
                        expected_size=ps["pair"]["amplicon_len"],
                        target_units=units)
    # the gene's own transcripts are not off-targets
    off = [q for q in ev["nontarget_products"]
           if q["genome"].split("|")[0].split(".")[0] not in own_base]
    ev["nontarget_products"] = off
    ev["exclusivity_ok"] = not off
    ev["unit"] = "transcript variants"
    gl = ispcr.amplicons(ps["forward"]["seq"], ps["reverse"]["seq"], ldb, amp_rules,
                         (ps.get("probe") or {}).get("seq"), strict=True)
    gsizes = sorted({x["size"] for x in gl["products"]})
    gwide = []
    if gdb is not None:
        gw = ispcr.amplicons(ps["forward"]["seq"], ps["reverse"]["seq"], gdb, amp_rules,
                             (ps.get("probe") or {}).get("seq"), strict=True)
        gwide = sorted({x["size"] for x in gw["products"]})
    jx = _junction_crossed(ps, js)
    amp = ps["pair"]["amplicon_len"]
    a0 = ps["pair"]["amplicon_start"]
    inside = [j for j in js if a0 < j["pos"] < a0 + amp]
    if jx:
        how = (f"{jx['primer']} primer spans exon {jx['exons'][0]}-"
               f"{jx['exons'][1]} junction")
    elif inside:
        how = (f"primers in different exons (intron {inside[0]['intron']} bp "
               f"between exons {inside[0]['exons'][0]} and {inside[0]['exons'][1]})")
    else:
        how = "both primers in one exon: genomic DNA amplifies too"
    # genomic DNA: the amplicon size from the locus, or whole genome
    gdna = sorted(set(gsizes) | set(gwide))
    # a genomic product close in size amplifies as well as the cDNA one;
    # anything under ~1 kb can still form in qPCR (a second melt peak)
    near = [s for s in gdna if s <= amp + 300]
    under_kb = [s for s in gdna if s < MIN_INTRON_SAFE and s not in near]
    score = ispcr.score(ev, ps, rules)
    if jx and not gdna:
        score += 6
    elif inside and not near and not under_kb:
        score += 3
    if near:
        score -= 12
        ps["warnings"].append(f"genomic DNA gives a {near[0]} bp product, "
                              "close to the cDNA product")
    elif under_kb:
        score -= 4
        ps["warnings"].append(f"genomic DNA can give a {under_kb[0]} bp product "
                              "(a second melt peak with SYBR)")
    ps["rt"] = {"how": how, "junction": jx, "gdna_products": gdna,
                "gdna_locus": gsizes, "gdna_genome": gwide,
                "variants_detected": ev["target_genomes_hit"]
                if isinstance(ev.get("target_genomes_hit"), list) else None}
    return ev, score


# --------------------------------------------------------------------------
def design_rt(symbol: str, organism: str, mode: str, cache: Path, workdir: Path,
              variant: str | None = None, max_sets: int = 5, say=None) -> dict:
    say = say or (lambda *_: None)
    cache, workdir = Path(cache), Path(workdir)
    g = find_gene(symbol, organism)
    say(f"gene {g['symbol']} ({g['description']}), {g['organism']}, "
        f"GeneID {g['gene_id']}")
    files = download_gene(g["gene_id"], cache)
    tx = transcripts(files["rna"])
    loci = _records(files["gene"])
    if not tx["coding"]:
        raise GeneNotFound(f"no transcript sequences for {g['symbol']}")
    locus = loci[0][2]
    coding = tx["coding"]
    if variant:
        pick = [r for r in coding if r[0].split(".")[0] == variant.split(".")[0]]
        if not pick:
            raise GeneNotFound(f"variant {variant} is not a transcript of {g['symbol']}; "
                               "options: " + ", ".join(r[0] for r in coding))
        ref = pick[0]
        targets = pick
    else:
        ref = reference_transcript(coding)
        targets = coding
    say(f"  {len(coding)} transcript variant(s)"
        + ("" if tx["curated"] else " (predicted, XM_)")
        + f"; designing on {ref[0]} ({len(ref[2])} nt)")
    exons = exon_map(ref[2], locus)
    js = junctions(exons)
    say(f"  {len(exons)} exons, {len(js)} exon-exon junctions on {ref[0]}")

    rules = for_mode(mode)
    tmpl = ref[2]
    excluded = []
    if len(targets) > 1 and not variant:
        mask = shared_positions(tmpl, [r for r in targets if r[0] != ref[0]])
        excluded = _excluded_runs(mask)
        shared = sum(mask)
        say(f"  {shared} of {len(tmpl)} nt shared by all variants; oligos kept there")
    seq_extra = {"SEQUENCE_EXCLUDED_REGION": excluded} if excluded else {}
    if mode.lower().startswith("q"):
        seq_extra = dict(seq_extra)
        if excluded:
            seq_extra["SEQUENCE_INTERNAL_EXCLUDED_REGION"] = excluded

    pool = []
    if js:
        d = design.design(tmpl, rules, mode, max_sets=max_sets * 4,
                          extra_seq_args={**seq_extra,
                                          "SEQUENCE_OVERLAP_JUNCTION_LIST": [j["pos"] for j in js]},
                          extra_global_args={"PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION": 4,
                                             "PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION": 7})
        pool += d["sets"]
        for j in sorted(js, key=lambda j: -j["intron"])[:4]:
            d = design.design(tmpl, rules, mode, max_sets=max_sets * 2,
                              target_region=(max(0, j["pos"] - 1), 2),
                              extra_seq_args=seq_extra)
            pool += d["sets"]
    else:
        d = design.design(tmpl, rules, mode, max_sets=max_sets * 4,
                          extra_seq_args=seq_extra)
        pool += d["sets"]

    # ---- databases
    tdir = workdir / "tx"
    tdir.mkdir(parents=True, exist_ok=True)
    tfa = tdir / "variants_in.fna"
    tfa.write_text("".join(f">{r[0]}\n{r[2]}\n" for r in targets))
    tdb, n_t = ispcr.build_db({"t": tfa}, tdir, "targets", per_record=True)
    lfa = tdir / "locus_in.fna"
    lfa.write_text(f">{loci[0][0].replace(':', '_')}\n{locus}\n")
    ldb, _ = ispcr.build_db({"locus": lfa}, tdir, "locus", per_record=True)
    taxa = _strain_taxa(g["species_tax_id"])
    if g["tax_id"] not in taxa:
        taxa.insert(0, g["tax_id"])
    try:
        rdb, racc = transcriptome_db(taxa, cache, say)
    except Exception as e:                                    # noqa: BLE001
        rdb, racc = None, ""
        say(f"  ! transcript set not available: {e}")
    try:
        gdb, gnote = genome_db(taxa, cache, say)
    except Exception as e:                                    # noqa: BLE001
        gdb, gnote = None, ""
        say(f"  ! genome not available: {e}")
    own = {r[0] for r in coding} | {r[0] for r in tx["noncoding"]}
    own_base = {x.split(".")[0] for x in own}
    units = [r[0] for r in targets]
    import dataclasses
    # genomic products can be long (an intron inside): let pairing reach 5 kb
    amp_rules = dataclasses.replace(rules, ispcr_max_amplicon=5000)

    ctx = {"tdb": tdb, "n_t": n_t, "rdb": rdb, "ldb": ldb, "gdb": gdb,
           "own_base": own_base, "units": units, "js": js, "rules": rules,
           "amp_rules": amp_rules, "mode": mode}
    seen, results = set(), []
    for ps in pool:
        key = (ps["forward"]["seq"], ps["reverse"]["seq"], (ps.get("probe") or {}).get("seq"))
        if key in seen:
            continue
        seen.add(key)
        if len(results) >= max_sets * 3:
            break
        ev, score = check_pair(ps, ctx)
        results.append({"set": ps, "evaluation": ev, "score": round(score, 2),
                        "template": f"{ref[0]} ({g['symbol']})"})
    results.sort(key=lambda r: -r["score"])
    notes = []
    if js and results and not any(r["set"]["rt"]["junction"] for r in results[:max_sets]):
        extra = ""
        if excluded:
            extra = (" while staying on the parts shared by all "
                     f"{len(targets)} transcript variants; designing for one "
                     "variant may allow it")
        notes.append("No set could place a primer across an exon junction"
                     + extra + ". The sets below use primers in different "
                     "exons instead, and the genomic-DNA product size is "
                     "given for each.")
    if not js:
        if len(exons) <= 1 and abs(len(locus) - len(ref[2])) < 50:
            why = ("NCBI's genomic record for this gene has no introns (it is the "
                   "same length as the mRNA)")
        else:
            why = "no intron was found between the transcript's exons"
        notes.append(why + ", so genomic DNA cannot be excluded by design: treat "
                     "RNA with DNase and run a no-RT control.")
    if rdb is None:
        notes.append("The organism's transcript set was not available, so paralogs "
                     "were not checked.")
    if gdb is None:
        notes.append("Genomic DNA was checked on the gene's own locus only"
                     + (f" (the genome is {gnote}, too large to download)" if gnote else "")
                     + "; processed pseudogenes elsewhere can still amplify from "
                     "genomic DNA, so keep the no-RT control.")
    return {"ctx": ctx, "gene": g, "reference": ref[0], "variants": [r[0] for r in targets],
            "all_variants": [r[0] for r in coding],
            "noncoding": [r[0] for r in tx["noncoding"]],
            "exons": exons, "junctions": js, "results": results[:max_sets],
            "transcriptome": racc, "genome_checked": bool(gdb), "notes": notes}


def place_pair(fwd: str, rev: str, ref_seq: str, probe: str | None = None) -> dict | None:
    """A set in design() format for primers given by sequence (to check
    published or existing primers on the same footing as designed ones)."""
    from .degenerate import rc
    f, r = fwd.upper(), rev.upper()
    i = ref_seq.find(f)
    j = ref_seq.find(rc(r))
    if i < 0 or j < 0 or j < i:
        return None
    rstart = j + len(r) - 1
    ps = {"forward": {"seq": f, "start": i, "len": len(f), "tm": 0, "gc": 0},
          "reverse": {"seq": r, "start": rstart, "len": len(r), "tm": 0, "gc": 0},
          "probe": ({"seq": probe.upper(), "start": ref_seq.find(probe.upper()),
                     "len": len(probe), "tm": 0, "gc": 0} if probe else None),
          "pair": {"amplicon_len": rstart - i + 1, "amplicon_start": i, "penalty": 0.0},
          "warnings": []}
    return ps
