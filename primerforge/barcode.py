"""Metabarcoding: one primer pair for a whole group, not one organism.

A barcode primer sits in a part of a marker gene that almost nothing has
changed, and reads across a part that nearly everything has. 16S for
bacteria and archaea, 18S and ITS for eukaryotes, COI for animals, rbcL
and matK and trnL for plants.

Three things are done here:

  * published pairs are checked against a real set of sequences for the
    group in hand, because a pair that covers 97% of all bacteria can
    still miss a genus outright;
  * new pairs are designed from the alignment when nothing published
    fits, with IUPAC bases where the group genuinely varies;
  * what comes back is judged on coverage, on how far down the taxonomy
    the amplicon can tell sequences apart, and on whether it will fit
    the sequencer it is headed for.

16S positions are given in E. coli numbering, as every 16S primer name
does -- 515F starts at position 515 of the E. coli 16S gene. The
reference is read from the E. coli K-12 genome rather than written in
here, so the numbering is the real thing.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from .cloning import gc, hairpin_dg, rc, self_dimer_dg, tm
from .degenerate import IUPAC, expand, fold as _fold_iupac, is_degenerate

# Inosine pairs with all four bases, but unlike N it is one base on one
# oligo, not a mixture of four oligos. jgHCO2198 is published with three
# of them, and counting them as mixtures would say the primer is 64 times
# more degenerate than it is.
INOSINE = "I"
ANY = set("ACGT")


def bases_of(letter: str) -> set:
    if letter.upper() == INOSINE:
        return set(ANY)
    return set(IUPAC.get(letter.upper(), "ACGT"))


def fold(seq: str) -> int:
    """How many different oligos a primer really is."""
    return _fold_iupac(seq.upper().replace(INOSINE, "G"))


def as_dna(seq: str) -> str:
    """The primer with inosine written as G, for Tm and GC sums: inosine
    stacks most like G, and no thermodynamic table covers it."""
    return seq.upper().replace(INOSINE, "G")


def rc_primer(seq: str) -> str:
    """Reverse complement, leaving inosine as it is: it pairs with
    anything, so it still does after flipping."""
    return "".join({"I": "I"}.get(c, "") or c
                   for c in rc(seq.upper().replace("I", "N")))

ECOLI = "GCF_000005845.2"          # K-12 MG1655, the 16S numbering reference

# ==========================================================================
# The markers
# ==========================================================================
MARKERS = {
    "16S": {
        "name": "16S rRNA",
        "for": "bacteria and archaea",
        "source": "genome", "product": "16S ribosomal RNA",
        "length": 1542,
        "note": "the standard prokaryote barcode; its nine variable "
                "regions (V1-V9) sit between conserved stretches",
    },
    "23S": {
        "name": "23S rRNA", "for": "bacteria and archaea",
        "source": "genome", "product": "23S ribosomal RNA", "length": 2900,
        "note": "longer and more variable than 16S, used where 16S cannot "
                "separate close species",
    },
    "18S": {
        "name": "18S rRNA", "for": "eukaryotes",
        "source": "genome", "product": "18S ribosomal RNA", "length": 1800,
        "note": "the eukaryote counterpart of 16S; V4 and V9 are the "
                "regions usually sequenced",
    },
    "ITS": {
        "name": "ITS", "for": "fungi",
        "source": "between", "between": ("18S ribosomal RNA",
                                         "28S ribosomal RNA"),
        "length": 600, "plausible": (300, 1200),
        "note": "ITS1, 5.8S and ITS2 together; the formal fungal barcode, "
                "and much more variable in length than a gene",
    },
    "COI": {
        "name": "COI (cox1)", "for": "animals",
        "source": "organelle", "organelle": "Mitochondrion",
        "symbols": ("COX1", "COI", "CO1", "MT-CO1", "COXI", "cox1"),
        "length": 1540,
        "note": "the animal barcode; the Folmer window is its first 658 "
                "bases",
    },
    "rbcL": {
        "name": "rbcL", "for": "plants and algae",
        "source": "organelle", "organelle": "Chloroplast",
        "symbols": ("rbcL",), "length": 1430,
        "note": "a plastid gene, easy to amplify, slow to change: good to "
                "family or genus, often not to species",
    },
    "matK": {
        "name": "matK", "for": "plants",
        "source": "organelle", "organelle": "Chloroplast",
        "symbols": ("matK",), "length": 1550,
        "note": "the faster-evolving plant barcode, harder to amplify "
                "across families",
    },
    "trnL": {
        "name": "trnL", "for": "plants, degraded DNA",
        "source": "organelle", "organelle": "Chloroplast",
        "symbols": ("trnL", "trnL-UAA"), "length": 550,
        "note": "the P6 loop is short enough to survive in diet and soil "
                "samples, at the cost of resolution",
    },
}

GROUP_MARKER = {
    "bacteria": "16S", "archaea": "16S", "prokaryote": "16S",
    "fungi": "ITS", "fungus": "ITS", "yeast": "ITS",
    "animal": "COI", "animalia": "COI", "insect": "COI", "metazoa": "COI",
    "fish": "COI", "invertebrate": "COI",
    "eukaryote": "18S", "protist": "18S", "plankton": "18S",
    "plant": "rbcL", "viridiplantae": "rbcL", "algae": "rbcL",
    "diet": "trnL", "soil": "16S",
}


# ==========================================================================
# Published primers
# ==========================================================================
@dataclass
class Pair:
    name: str
    marker: str
    forward: str
    reverse: str
    fname: str
    rname: str
    region: str
    source: str                 # who published it
    note: str = ""
    barcode_len: int = 0        # published length BETWEEN the primers, where
                                # the field quotes one (BOLD's 658 bp Folmer
                                # barcode is the 709 bp amplicon less its
                                # two primers). 0 means none is quoted.

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("name", "marker", "forward", "reverse", "fname", "rname",
              "region", "source", "note", "barcode_len")}
        d["fold"] = [fold(self.forward), fold(self.reverse)]
        d["length"] = [len(self.forward), len(self.reverse)]
        return d


PAIRS = [
    # ---- 16S
    Pair("27F/1492R", "16S", "AGAGTTTGATCMTGGCTCAG",
         "TACGGYTACCTTGTTACGACTT", "27F", "1492R", "V1-V9",
         "Lane 1991", "nearly the whole gene: for Sanger or long reads, "
         "not for short-read metabarcoding"),
    Pair("27F/338R", "16S", "AGAGTTTGATCMTGGCTCAG",
         "TGCTGCCTCCCGTAGGAGT", "27F", "338R", "V1-V2",
         "Lane 1991 / Amann 1990",
         "V1-V2 separates staphylococci well and misses some others"),
    Pair("341F/785R", "16S", "CCTACGGGNGGCWGCAG", "GACTACHVGGGTATCTAATCC",
         "341F", "785R", "V3-V4", "Klindworth 2013",
         "the usual choice on a MiSeq 2x300: long amplicon, reads only "
         "just overlap"),
    Pair("515F/806R", "16S", "GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT",
         "515F", "806R", "V4", "Parada 2016 / Apprill 2015",
         "the Earth Microbiome Project pair, with the updated degenerate "
         "bases that take in Crenarchaeota and SAR11"),
    Pair("515F/926R", "16S", "GTGYCAGCMGCCGCGGTAA", "CCGYCAATTYMTTTRAGTTT",
         "515F", "926R", "V4-V5", "Parada 2016",
         "wider than V4 alone and still covers archaea"),
    Pair("967F/1046R", "16S", "CAACGCGAAGAACCTTACC", "CGACAGCCATGCANCACCT",
         "967F", "1046R", "V6", "Sogin 2006",
         "very short: made for early short-read runs, weak resolution"),
    # ---- 18S
    Pair("TAReuk454FWD1/TAReukREV3", "18S", "CCAGCASCYGCGGTAATTCC",
         "ACTTTCGTTCTTGATYRA", "TAReuk454FWD1", "TAReukREV3", "V4",
         "Stoeck 2010", "the usual eukaryote V4 pair for plankton and "
         "soil"),
    Pair("1391F/EukBr", "18S", "GTACACACCGCCCGTC",
         "TGATCCTTCTGCAGGTTCACCTAC", "1391F", "EukBr", "V9",
         "Amaral-Zettler 2009",
         "V9 is short and amplifies broadly, but resolves less than V4"),
    # ---- ITS
    Pair("ITS1F/ITS2", "ITS", "CTTGGTCATTTAGAGGAAGTAA",
         "GCTGCGTTCTTCATCGATGC", "ITS1F", "ITS2", "ITS1",
         "Gardes & Bruns 1993 / White 1990",
         "ITS1F is aimed at fungi rather than plants, which matters in "
         "soil and plant-associated samples"),
    Pair("ITS3/ITS4", "ITS", "GCATCGATGAAGAACGCAGC", "TCCTCCGCTTATTGATATGC",
         "ITS3", "ITS4", "ITS2", "White 1990",
         "ITS2 varies less in length than ITS1, which suits short reads"),
    Pair("ITS1/ITS4", "ITS", "TCCGTAGGTGAACCTGCGG", "TCCTCCGCTTATTGATATGC",
         "ITS1", "ITS4", "ITS1-5.8S-ITS2", "White 1990",
         "the whole barcode: for Sanger or long reads"),
    # ---- COI
    Pair("LCO1490/HCO2198", "COI", "GGTCAACAAATCATAAAGATATTGG",
         "TAAACTTCAGGGTGACCAAAAAATCA", "LCO1490", "HCO2198", "Folmer",
         "Folmer 1994",
         "the original 658 bp animal barcode; made for Sanger, and too "
         "long for most short-read runs", 658),
    Pair("mlCOIintF/jgHCO2198", "COI", "GGWACWGGWTGAACWGTWTAYCCYCC",
         "TAIACYTCIGGRTGICCRAARAAYCA", "mlCOIintF", "jgHCO2198", "Leray",
         "Leray 2013",
         "the 313 bp window inside the Folmer region: the usual choice "
         "for short-read metabarcoding of animals", 313),
    # ---- plants
    Pair("rbcLa-F/rbcLa-R", "rbcL", "ATGTCACCACAAACAGAGACTAAAGC",
         "GTAAAATCAAGTCCACCRCG", "rbcLa-F", "rbcLa-R", "rbcLa",
         "CBOL Plant Working Group 2009",
         "the agreed plant barcode region; reliable to amplify"),
    Pair("trnL-g/trnL-h", "trnL", "GGGCAATCCTGAGCCAA", "CCATTGAGTCTCTGCACCTATC",
         "g", "h", "P6 loop", "Taberlet 2007",
         "short enough for degraded DNA in diet and sediment samples"),
]


def pairs_for(marker: str) -> list:
    return [p for p in PAIRS if p.marker == marker]


def find_pair(name: str):
    key = re.sub(r"[^a-z0-9]", "", name.lower())
    for p in PAIRS:
        if re.sub(r"[^a-z0-9]", "", p.name.lower()) == key:
            return p
    for p in PAIRS:
        flat = re.sub(r"[^a-z0-9]", "", p.name.lower())
        if key and (key in flat or flat in key):
            return p
    for p in PAIRS:
        if key in (re.sub(r"[^a-z0-9]", "", p.fname.lower()),
                   re.sub(r"[^a-z0-9]", "", p.rname.lower())):
            return p
    return None


# ==========================================================================
# Matching a degenerate primer to a sequence
# ==========================================================================
def _sets(primer: str) -> list:
    return [bases_of(b) for b in primer.upper()]


def match_at(sets: list, seq: str, i: int) -> tuple:
    """(total mismatches, mismatches in the last five bases) at one spot."""
    mm = near = 0
    n = len(sets)
    for k in range(n):
        if seq[i + k] not in sets[k]:
            mm += 1
            if k >= n - 5:
                near += 1
    return mm, near


def best_match(primer: str, seq: str, strand: str = "+") -> dict:
    """Where a primer sits best on one sequence.

    A primer only primes if its 3' end pairs, so a site is ranked on
    mismatches in the last five bases first and on the total second.
    """
    probe = primer.upper() if strand == "+" else rc_primer(primer)
    sets = _sets(probe)
    n = len(sets)
    best = None
    for i in range(0, len(seq) - n + 1):
        mm, near = match_at(sets, seq, i)
        key = (near, mm)
        if best is None or key < best[0]:
            best = (key, i, mm, near)
            if mm == 0:
                break
    if best is None:
        return {"found": False}
    _, i, mm, near = best
    return {"found": True, "start": i, "end": i + n - 1, "mismatches": mm,
            "near_3p": near, "strand": strand}


def primes(hit: dict, max_mm: int = 3, max_3p: int = 0) -> bool:
    """Whether that site would actually prime.

    The default is the usual one in the coverage literature: no mismatch
    in the last five bases, and at most three anywhere.
    """
    return bool(hit.get("found")) and hit["mismatches"] <= max_mm \
        and hit["near_3p"] <= max_3p


# ==========================================================================
# Getting a real set of sequences for the group
# ==========================================================================
def read_fasta_text(text: str) -> dict:
    """name -> sequence, from pasted or uploaded FASTA."""
    out, name, buf = {}, None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf).upper()
            name = line[1:].strip() or f"seq{len(out) + 1}"
            buf = []
        elif line:
            buf.append(re.sub(r"[^A-Za-z]", "", line))
    if name:
        out[name] = "".join(buf).upper()
    return {k: v.replace("U", "T") for k, v in out.items() if v}


def _label(report: dict) -> str:
    org = (report.get("organism") or {}).get("organism_name", "")
    acc = (report.get("refseq") or report.get("genbank") or {}).get(
        "accession", "")
    return f"{org} [{acc}]" if org else acc


def organelle_reports(tax_id, kind: str, n: int) -> list:
    """Mitochondrial or chloroplast genomes for a group, one per species."""
    from . import fetch
    url = (f"{fetch.API}/organelle/taxon/{tax_id}/dataset_report"
           f"?page_size={min(n * 4, 400)}")
    doc = fetch._get_json(url)
    seen, out = set(), []
    for r in doc.get("reports", []):
        if kind.lower() not in (r.get("description") or "").lower():
            continue
        org = (r.get("organism") or {}).get("organism_name", "")
        sp = " ".join(org.split()[:2])
        if sp in seen:
            continue
        seen.add(sp)
        out.append(r)
        if len(out) >= n:
            break
    return out


def organelle_sequences(reports: list, cache: Path, say=None) -> dict:
    """The sequence and the gene table of each organelle genome."""
    from . import fetch
    say = say or (lambda *_: None)
    out = {}
    for r in reports:
        acc = (r.get("refseq") or r.get("genbank") or {}).get("accession")
        if not acc:
            continue
        try:
            got = _organelle_download(acc, cache)
        except Exception as e:                                # noqa: BLE001
            say(f"  {acc}: {str(e)[:60]}")
            continue
        if got:
            out[_label(r)] = got
    return out


def _organelle_download(acc: str, cache: Path) -> dict | None:
    import json
    import zipfile

    from . import fetch
    d = Path(cache) / "organelle" / acc
    fna, genes_json = d / "genome.fna", d / "genes.jsonl"
    if not (fna.exists() and genes_json.exists()):
        d.mkdir(parents=True, exist_ok=True)
        url = (f"{fetch.API}/organelle/accession/{acc}/download"
               f"?include_annotation_type=GENOME_FASTA,CDS_FASTA")
        blob = fetch._get(url)
        zpath = d / "download.zip"
        zpath.write_bytes(blob)
        with zipfile.ZipFile(zpath) as z:
            for member in z.namelist():
                if member.endswith(".fna") and "data" in member:
                    fna.write_bytes(z.read(member))
                if member.endswith("organelle_gene_report.jsonl"):
                    genes_json.write_bytes(z.read(member))
        zpath.unlink(missing_ok=True)
    if not (fna.exists() and genes_json.exists()):
        return None
    seqs = fetch.read_fasta(fna)
    rows = [json.loads(x) for x in genes_json.read_text().splitlines() if x]
    return {"seqs": seqs, "genes": rows}


def gene_from_organelle(got: dict, symbols: tuple) -> str | None:
    """Pull one gene out of an organelle genome by its symbol."""
    want = {s.lower() for s in symbols}
    for row in got["genes"]:
        names = {str(row.get("symbol", "")).lower()}
        names |= {str(s).lower() for s in row.get("synonyms", [])}
        names |= {n.split(":")[-1] for n in list(names)}
        if not (names & want):
            continue
        for ann in row.get("annotations", []):
            for loc in ann.get("genomicLocations", []):
                rng = loc.get("genomicRange") or {}
                acc = loc.get("genomicAccessionVersion")
                seq = got["seqs"].get(acc) or next(
                    (v for k, v in got["seqs"].items()
                     if k.split()[0] == acc), None)
                if not (seq and rng.get("begin") and rng.get("end")):
                    continue
                a, b = int(rng["begin"]), int(rng["end"])
                piece = seq[a - 1:b].upper()
                if (rng.get("orientation") or "plus") == "minus":
                    piece = rc(piece)
                if len(piece) > 200:
                    return piece
    return None


def marker_from_genome(acc: str, marker: dict, cache: Path) -> str | None:
    """Pull an rRNA gene, or the stretch between two of them, out of a
    genome's annotation."""
    from . import fetch, genes as gn
    got = fetch.download_genome(acc, Path(cache), want_gff=True)
    if not got.get("gff"):
        return None
    feats = gn.features_from_gff(got["gff"])
    contigs = fetch.read_fasta(got["fasta"])

    def slice_of(f):
        seq = contigs.get(f["seqid"]) or next(
            (v for k, v in contigs.items()
             if k.split(".")[0] == f["seqid"].split(".")[0]), None)
        if not seq:
            return None
        piece = seq[f["start"] - 1:f["end"]].upper()
        return rc(piece) if f["strand"] == "-" else piece

    if marker["source"] == "genome":
        hits = [f for f in feats
                if (f.get("product") or "").strip() == marker["product"]]
        if not hits:
            return None
        return slice_of(hits[0])

    # the stretch between two genes: ITS sits between 18S and 28S
    a_name, b_name = marker["between"]
    a = [f for f in feats if (f.get("product") or "").strip() == a_name]
    b = [f for f in feats if (f.get("product") or "").strip() == b_name]
    for fa in a:
        for fb in b:
            if fa["seqid"] != fb["seqid"] or fa["strand"] != fb["strand"]:
                continue
            if fa["strand"] == "+":
                lo, hi = fa["end"], fb["start"] - 1
            else:
                lo, hi = fb["end"], fa["start"] - 1
            lo_ok, hi_ok = marker.get("plausible", (1, 3000))
            if not lo_ok <= hi - lo <= hi_ok:
                continue
            seq = contigs.get(fa["seqid"]) or next(
                (v for k, v in contigs.items()
                 if k.split(".")[0] == fa["seqid"].split(".")[0]), None)
            if not seq:
                continue
            piece = seq[lo:hi].upper()
            return rc(piece) if fa["strand"] == "-" else piece
    return None


def reference_set(group: str, marker_key: str, n: int, cache: Path,
                  say=None) -> dict:
    """A spread of real sequences of one marker across one group."""
    from . import fetch
    say = say or (lambda *_: None)
    marker = MARKERS[marker_key]
    tax = fetch.resolve_taxon(group)
    say(f"{tax['organism_name']} (taxid {tax['tax_id']}), {marker['name']}")
    out, missing = {}, []
    if marker["source"] == "organelle":
        reports = organelle_reports(tax["tax_id"], marker["organelle"], n)
        if not reports:
            return {"ok": False,
                    "reason": f"NCBI has no {marker['organelle'].lower()} "
                              f"genomes for {tax['organism_name']}"}
        say(f"  {len(reports)} {marker['organelle'].lower()} genomes")
        got = organelle_sequences(reports, cache, say)
        for label, g in got.items():
            seq = gene_from_organelle(g, marker["symbols"])
            if seq:
                out[label] = seq
            else:
                missing.append(label)
    else:
        picks = fetch.diverse_genomes(tax["tax_id"], n=n)
        rows = picks["picked"]
        if not rows:
            return {"ok": False,
                    "reason": f"NCBI has no genomes for "
                              f"{tax['organism_name']}"}
        say(f"  {len(rows)} genomes chosen from "
            f"{picks.get('available', len(rows))} available")
        for r in rows:
            acc = r["accession"]
            label = f"{r.get('organism', '')} [{acc}]".strip()
            try:
                seq = marker_from_genome(acc, marker, cache)
            except Exception as e:                            # noqa: BLE001
                say(f"  {acc}: {str(e)[:60]}")
                seq = None
            if seq:
                out[label] = seq
            else:
                missing.append(label)
    if len(out) < 4:
        had = (f"only {len(out)} of the genomes fetched has "
               if out else "none of the genomes fetched has ")
        return {"ok": False,
                "reason": had + f"{marker['name']} annotated at a "
                "believable length, so there is nothing solid to measure "
                "coverage against. Upload a FASTA of the marker instead: "
                "SILVA for 16S and 18S, UNITE for ITS, BOLD for COI. "
                + ("Whole-genome assemblies rarely annotate ITS, so this "
                   "is the usual answer for fungi."
                   if marker["source"] == "between" else "")}
    say(f"  {len(out)} {marker['name']} sequences"
        + (f", {len(missing)} genomes had none annotated" if missing else ""))
    return {"ok": True, "seqs": out, "missing": missing,
            "organism": tax["organism_name"], "tax_id": tax["tax_id"],
            "marker": marker_key}


def ecoli_16s(cache: Path) -> str | None:
    """The 16S gene every 16S primer is numbered against."""
    try:
        return marker_from_genome(ECOLI, MARKERS["16S"], Path(cache))
    except Exception:                                         # noqa: BLE001
        return None


def ecoli_position(primer: str, ref: str, strand: str = "+") -> int | None:
    """Where a 16S primer sits in E. coli numbering (1-based)."""
    if not ref:
        return None
    hit = best_match(primer, ref, strand)
    if not hit.get("found") or hit["mismatches"] > 4:
        return None
    return hit["start"] + 1


# ==========================================================================
# Coverage: how much of the group a pair really amplifies
# ==========================================================================
STRICT = {"max_mm": 3, "max_3p": 0}
RELAXED = {"max_mm": 4, "max_3p": 1}


def species_of(label: str) -> str:
    """The binomial out of a sequence label, for counting by species."""
    bits = re.sub(r"\[[^]]*\]", "", label).split()
    return " ".join(bits[:2]) if len(bits) >= 2 else (bits[0] if bits
                                                      else label)


def genus_of(label: str) -> str:
    return species_of(label).split()[0] if species_of(label) else ""


def amplify(fwd: str, rev: str, seq: str, rule: dict = None) -> dict:
    """What one pair does on one sequence."""
    rule = rule or STRICT
    f = best_match(fwd, seq, "+")
    r = best_match(rev, seq, "-")
    ok_f, ok_r = primes(f, **rule), primes(r, **rule)
    row = {"forward": f, "reverse": r, "f_ok": ok_f, "r_ok": ok_r,
           "ok": False, "size": None}
    if f.get("found") and r.get("found") and r["end"] > f["start"]:
        row["size"] = r["end"] - f["start"] + 1
        row["insert"] = row["size"] - len(fwd) - len(rev)
        row["ok"] = ok_f and ok_r
    return row


def coverage(fwd: str, rev: str, seqs: dict, rule: dict = None) -> dict:
    """A pair measured against every sequence in the set."""
    rule = rule or STRICT
    rows, sizes = {}, []
    for name, seq in seqs.items():
        row = amplify(fwd, rev, seq, rule)
        rows[name] = row
        if row["ok"] and row["size"]:
            sizes.append(row["size"])
    n = len(seqs)
    hit = [k for k, v in rows.items() if v["ok"]]
    missed = [k for k, v in rows.items() if not v["ok"]]
    why = {"forward only": 0, "reverse only": 0, "neither": 0,
           "no product": 0}
    for k in missed:
        v = rows[k]
        if v["f_ok"] and not v["r_ok"]:
            why["reverse only"] += 1
        elif v["r_ok"] and not v["f_ok"]:
            why["forward only"] += 1
        elif not v["f_ok"] and not v["r_ok"]:
            why["neither"] += 1
        else:
            why["no product"] += 1
    genera = {genus_of(k) for k in seqs}
    lost = sorted({genus_of(k) for k in missed}
                  - {genus_of(k) for k in hit})
    return {
        "n": n, "hit": len(hit), "pct": round(100.0 * len(hit) / n, 1) if n
        else 0.0,
        "missed": missed[:40], "n_missed": len(missed),
        "why": {k: v for k, v in why.items() if v},
        "sizes": sorted(set(sizes)),
        "size_min": min(sizes) if sizes else None,
        "size_max": max(sizes) if sizes else None,
        "size_median": sorted(sizes)[len(sizes) // 2] if sizes else None,
        "genera": len(genera), "genera_lost": lost[:12],
        "rows": rows, "rule": rule}


def mismatch_detail(fwd: str, rev: str, seqs: dict) -> dict:
    """Where the mismatches fall, which is what decides a redesign."""
    out = {"forward": {}, "reverse": {}}
    for name, seq in seqs.items():
        for role, primer, strand in (("forward", fwd, "+"),
                                     ("reverse", rev, "-")):
            hit = best_match(primer, seq, strand)
            if not hit.get("found"):
                continue
            probe = (primer.upper() if strand == "+"
                     else rc_primer(primer))
            sets = _sets(probe)
            for k in range(len(sets)):
                if seq[hit["start"] + k] not in sets[k]:
                    # count from the 3' end, which is what matters
                    pos = len(sets) - k
                    out[role][pos] = out[role].get(pos, 0) + 1
    return {k: dict(sorted(v.items())) for k, v in out.items()}


# ==========================================================================
# Resolution: how far down the taxonomy the amplicon can tell things apart
# ==========================================================================
def amplicons(fwd: str, rev: str, seqs: dict, rule: dict = None) -> dict:
    """The piece each sequence gives, primers trimmed off, as the
    sequencer would read it."""
    rule = rule or RELAXED
    out = {}
    for name, seq in seqs.items():
        row = amplify(fwd, rev, seq, rule)
        if not row["ok"] or not row["size"]:
            continue
        a = row["forward"]["start"] + len(fwd)
        b = row["reverse"]["end"] - len(rev) + 1
        if b > a:
            out[name] = seq[a:b]
    return out


def resolution(pieces: dict) -> dict:
    """How many sequences the amplicon alone can separate.

    Two sequences with the same amplicon are indistinguishable after
    sequencing, however different the rest of the gene is.
    """
    by_seq: dict = {}
    for name, piece in pieces.items():
        by_seq.setdefault(piece, []).append(name)
    clashes = [v for v in by_seq.values() if len(v) > 1]
    same_species = sum(1 for v in clashes
                       if len({species_of(x) for x in v}) == 1)
    n = len(pieces)
    return {
        "n": n, "distinct": len(by_seq),
        "pct": round(100.0 * len(by_seq) / n, 1) if n else 0.0,
        "clashes": [sorted(v)[:4] for v in clashes[:10]],
        "n_clashes": len(clashes),
        "clashes_within_a_species": same_species,
        "clashes_across_species": len(clashes) - same_species,
    }


# ==========================================================================
# Will it fit the sequencer?
# ==========================================================================
PLATFORMS = {
    "miseq-2x300": {"name": "Illumina MiSeq 2x300", "read": 300,
                    "paired": True},
    "miseq-2x250": {"name": "Illumina MiSeq 2x250", "read": 250,
                    "paired": True},
    "novaseq-2x250": {"name": "Illumina NovaSeq 2x250", "read": 250,
                      "paired": True},
    "nextseq-2x150": {"name": "Illumina NextSeq 2x150", "read": 150,
                      "paired": True},
    "iseq-2x150": {"name": "Illumina iSeq 2x150", "read": 150,
                   "paired": True},
    "pacbio": {"name": "PacBio HiFi", "read": 15000, "paired": False},
    "nanopore": {"name": "Oxford Nanopore", "read": 50000, "paired": False},
    "sanger": {"name": "Sanger", "read": 800, "paired": False},
}
MIN_OVERLAP = 20          # bases two reads need in common to be merged

# Illumina's own overhangs for the two-step amplicon protocol
ADAPTERS = {
    "forward": "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
    "reverse": "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
}


def platform_fit(size_min: int, size_max: int, platform: str) -> dict:
    """Whether the amplicon suits the run, and by how much."""
    plat = PLATFORMS.get(platform) or PLATFORMS["miseq-2x300"]
    out = {"platform": plat["name"], "read": plat["read"],
           "paired": plat["paired"], "ok": True, "notes": []}
    if not size_max:
        out["ok"] = False
        out["notes"].append("no amplicon to measure")
        return out
    if not plat["paired"]:
        out["ok"] = size_max <= plat["read"]
        if not out["ok"]:
            out["notes"].append(
                f"{size_max} bp is longer than a {plat['read']} base read")
        return out
    reach = 2 * plat["read"]
    out["overlap_min"] = reach - size_max
    out["overlap_max"] = reach - size_min
    if size_max > reach - MIN_OVERLAP:
        out["ok"] = False
        out["notes"].append(
            f"{size_max} bp will not merge on {plat['name']}: two "
            f"{plat['read']} base reads leave "
            f"{max(reach - size_max, 0)} bases of overlap, and merging "
            f"needs about {MIN_OVERLAP}")
    elif reach - size_max < 50:
        out["notes"].append(
            f"only {reach - size_max} bases of overlap at the longest "
            "amplicon, so merging will fail on any read that loses quality "
            "at its end; trim gently")
    if size_max < plat["read"] * 0.6:
        out["notes"].append(
            f"the amplicon is short for this run: both reads cover it "
            "twice over, which is fine but wastes cycles")
    return out


def with_adapters(fwd: str, rev: str, spacer: int = 0) -> dict:
    """The oligos as ordered for a two-step Illumina protocol."""
    pad_f = "N" * spacer
    pad_r = "N" * spacer
    return {
        "forward": ADAPTERS["forward"] + pad_f + fwd,
        "reverse": ADAPTERS["reverse"] + pad_r + rev,
        "note": "Illumina's two-step overhangs; the index primers go on in "
                "a second, short PCR" + (
                    f". The {spacer} N bases are a heterogeneity spacer: an "
                    "amplicon library is the same base at every position "
                    "early on, which the instrument cannot focus on, and "
                    "staggering the start fixes it. Order a set with "
                    "0, 1, 2 and 3 spacer bases and pool them."
                    if spacer else ""),
    }


# ==========================================================================
# Designing a pair for a group nothing published fits
# ==========================================================================
ANCHOR_LEN = (17, 24)
ANCHOR_TM = (52.0, 68.0)
MAX_FOLD = 48                 # how many oligos one degenerate primer is
MAX_GAP = 0.08                # fraction of the group that may have a gap
MIN_SHARE = 0.97              # of the group an anchor must match


def columns(aligned: dict) -> list:
    """Base counts down each column of the alignment."""
    names = list(aligned)
    L = len(aligned[names[0]])
    out = []
    for i in range(L):
        counts: dict = {}
        for n in names:
            counts[aligned[n][i]] = counts.get(aligned[n][i], 0) + 1
        out.append(counts)
    return out


def column_code(counts: dict, share: float) -> tuple:
    """The IUPAC letter covering at least `share` of the column.

    Returns (letter, fraction covered, gap fraction). Rare bases are left
    out: chasing the last 1% costs more degeneracy than it buys.
    """
    total = sum(counts.values())
    gaps = sum(v for k, v in counts.items() if k not in "ACGT")
    bases = {k: v for k, v in counts.items() if k in "ACGT"}
    if not bases:
        return "N", 0.0, 1.0
    order = sorted(bases, key=lambda b: -bases[b])
    keep, got = [], 0
    for b in order:
        keep.append(b)
        got += bases[b]
        if got / total >= share:
            break
    letter = next((k for k, v in IUPAC.items()
                   if set(v) == set(keep) and len(k) == 1), "N")
    return letter, got / total, gaps / total


def entropy(counts: dict) -> float:
    import math
    total = sum(v for k, v in counts.items() if k in "ACGT")
    if total <= 1:
        return 0.0
    h = 0.0
    for k, v in counts.items():
        if k in "ACGT" and v:
            p = v / total
            h -= p * math.log(p, 4)
    return h


def anchors(cols: list, strand: str, share: float = MIN_SHARE) -> list:
    """Stretches of the alignment conserved enough to prime on.

    The 3'-most base has to be all but invariant, because a primer whose
    last base does not pair does not extend.
    """
    out = []
    L = len(cols)
    codes = [column_code(c, share) for c in cols]
    for length in range(ANCHOR_LEN[0], ANCHOR_LEN[1] + 1):
        for i in range(0, L - length + 1):
            win = codes[i:i + length]
            if any(g > MAX_GAP for _, _, g in win):
                continue
            seq = "".join(c for c, _, _ in win)
            if "N" in seq:
                continue
            # every base of a designed primer is a real base or a mixture
            oligo = seq if strand == "+" else rc(seq)
            tip = cols[i + length - 1] if strand == "+" else cols[i]
            tip_code, tip_share, _ = column_code(tip, 0.999)
            if len(IUPAC.get(tip_code, "ACGT")) > 1 or tip_share < 0.99:
                continue
            f = fold(oligo)
            if f > MAX_FOLD:
                continue
            t = tm(expand(as_dna(oligo), 32)[0])
            if not ANCHOR_TM[0] <= t <= ANCHOR_TM[1]:
                continue
            worst = min(s for _, s, _ in win)
            out.append({"start": i, "end": i + length - 1, "seq": oligo,
                        "strand": strand, "fold": f, "tm": round(t, 1),
                        "gc": round(gc(expand(as_dna(oligo), 32)[0]), 1),
                        "worst_column": round(worst, 3),
                        "length": length})
    return out


def _anchor_score(a: dict) -> float:
    s = abs(a["tm"] - 58.0) * 1.5
    s += (a["fold"] - 1) * 0.8
    s += (1.0 - a["worst_column"]) * 60
    if a["gc"] < 35 or a["gc"] > 70:
        s += 15
    seq1 = expand(as_dna(a["seq"]), 8)[0]
    if hairpin_dg(seq1) < -3.0:
        s += 8
    if self_dimer_dg(seq1) < -6.0:
        s += 6
    return s


def pick_anchors(cols: list, strand: str, keep: int = 60) -> list:
    got = anchors(cols, strand)
    best: dict = {}
    for a in got:
        key = a["end"] if strand == "+" else a["start"]
        if key not in best or _anchor_score(a) < _anchor_score(best[key]):
            best[key] = a
    return sorted(best.values(), key=_anchor_score)[:keep]


def design_pairs(seqs: dict, workdir: Path, want: tuple = (250, 450),
                 platform: str = "miseq-2x300", n: int = 3,
                 say=None) -> list:
    """Primer pairs that fit this group, built from its own alignment."""
    from . import genes as gn
    say = say or (lambda *_: None)
    if len(seqs) < 4:
        return []
    say(f"  aligning {len(seqs)} sequences")
    aligned = gn.align(seqs, Path(workdir))
    cols = columns(aligned)
    ent = [entropy(c) for c in cols]
    fwd = pick_anchors(cols, "+")
    rev = pick_anchors(cols, "-")
    say(f"  {len(fwd)} forward and {len(rev)} reverse anchors conserved "
        "enough to prime on")
    # alignment column -> position in the ungapped first sequence, so a
    # length in the alignment can be turned into a real amplicon length
    out = []
    for f in fwd:
        for r in rev:
            if r["start"] <= f["end"]:
                continue
            span = r["end"] - f["start"] + 1
            if not want[0] * 0.8 <= span <= want[1] * 1.2:
                continue
            inner = ent[f["end"] + 1:r["start"]]
            if not inner:
                continue
            out.append({
                "forward": f, "reverse": r, "span": span,
                "variability": round(sum(inner) / len(inner), 4),
                "cost": _anchor_score(f) + _anchor_score(r)
                + abs(f["tm"] - r["tm"]) * 2.0
                - 40 * (sum(inner) / len(inner)),
            })
    out.sort(key=lambda d: d["cost"])
    chosen, seen = [], set()
    for cand in out:
        key = (cand["forward"]["end"] // 25, cand["reverse"]["start"] // 25)
        if key in seen:
            continue
        seen.add(key)
        cov = coverage(cand["forward"]["seq"], cand["reverse"]["seq"], seqs,
                       STRICT)
        if cov["pct"] < 80:
            continue
        pieces = amplicons(cand["forward"]["seq"], cand["reverse"]["seq"],
                           seqs)
        cand.update({
            "coverage": cov, "resolution": resolution(pieces),
            "fit": platform_fit(cov["size_min"], cov["size_max"], platform),
        })
        chosen.append(cand)
        if len(chosen) >= n:
            break
    for i, c in enumerate(chosen, 1):
        say(f"  pair {i}: {c['coverage']['pct']}% of the group, "
            f"{c['coverage']['size_min']}-{c['coverage']['size_max']} bp, "
            f"{c['resolution']['pct']}% of sequences distinct")
    return chosen


# ==========================================================================
# One call
# ==========================================================================
def pick_marker(group: str, asked: str | None = None) -> str:
    if asked and asked in MARKERS:
        return asked
    low = (group or "").lower()
    for word, marker in GROUP_MARKER.items():
        if word in low:
            return marker
    return "16S"


def assess(seqs: dict, marker_key: str, platform: str = "miseq-2x300",
           ref16s: str | None = None, say=None) -> list:
    """Every published pair for this marker, measured on these sequences."""
    say = say or (lambda *_: None)
    out = []
    for p in pairs_for(marker_key):
        strict = coverage(p.forward, p.reverse, seqs, STRICT)
        relaxed = coverage(p.forward, p.reverse, seqs, RELAXED)
        pieces = amplicons(p.forward, p.reverse, seqs)
        row = {
            "pair": p.as_dict(),
            "strict": {k: v for k, v in strict.items() if k != "rows"},
            "relaxed": {k: v for k, v in relaxed.items() if k != "rows"},
            "resolution": resolution(pieces),
            "fit": platform_fit(strict["size_min"], strict["size_max"],
                                platform),
            "mismatches": mismatch_detail(p.forward, p.reverse, seqs),
        }
        if strict["size_median"] and p.barcode_len:
            between = strict["size_median"] - len(p.forward) - len(p.reverse)
            row["barcode_check"] = {
                "published": p.barcode_len, "here": between,
                "agrees": abs(between - p.barcode_len) <= 25}
        if ref16s and marker_key == "16S":
            row["ecoli"] = {
                "forward": ecoli_position(p.forward, ref16s, "+"),
                "reverse": ecoli_position(p.reverse, ref16s, "-")}
        out.append(row)
        say(f"  {p.name}: {strict['pct']}% of the group"
            + (f", {row['resolution']['pct']}% of sequences distinct"
               if row["resolution"]["n"] else ""))
    out.sort(key=lambda r: (-r["strict"]["pct"], not r["fit"]["ok"],
                            -r["resolution"]["pct"]))
    return out


def best_of(rows: list) -> dict | None:
    """The published pair to recommend: it has to fit the run first."""
    fits = [r for r in rows if r["fit"]["ok"]]
    pool = fits or rows
    return max(pool, key=lambda r: (r["strict"]["pct"],
                                    r["resolution"]["pct"])) if pool else None
