"""The resolver layer.

Every primer design answers the same three questions:

  1. what must amplify?   -> the inclusivity set
  2. what must not?       -> the exclusivity set
  3. where do both come from?

Only the answers differ between a species assay, an AMR gene panel, a phage
assay and a pasted sequence. Everything downstream — design, in-silico PCR,
scoring, reporting — is identical, so it lives outside this module.

A resolver turns a request into a `Target`: templates to design on, a set of
sequences that must amplify, and a set that must not.
"""
from __future__ import annotations

import re
import urllib.parse
from dataclasses import dataclass, field
from pathlib import Path

from . import fetch

AMR_DB_URL = ("https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/"
              "AMRFinderPlus/database/latest/AMR_CDS.fa")


@dataclass
class Target:
    """What the pipeline needs, whatever kind of thing is being targeted."""
    kind: str                                   # species | amr | virus | sequence
    name: str                                   # human-readable
    templates: list = field(default_factory=list)   # [{"desc","seq","meta"}]
    # inclusivity: everything that must amplify, as label -> fasta path
    include: dict = field(default_factory=dict)
    # exclusivity: everything that must not, as label -> fasta path
    exclude: dict = field(default_factory=dict)
    # how to phrase the two numbers in the report
    include_unit: str = "target genomes"
    exclude_unit: str = "non-target genomes"
    notes: list = field(default_factory=list)


# ==========================================================================
# AMR gene families
# ==========================================================================
_AMR_CACHE: dict = {}


def amr_catalogue(cache_dir: Path) -> Path:
    """Download NCBI's AMR reference gene catalogue once, then reuse it."""
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    p = cache_dir / "AMR_CDS.fa"
    if p.exists() and p.stat().st_size > 1_000_000:
        return p
    data = fetch._get(AMR_DB_URL)
    p.write_bytes(data)
    return p


def _parse_amr(path: Path) -> dict:
    """family -> [{'allele', 'seq', 'desc'}]. Cached in memory per path."""
    key = str(path)
    if key in _AMR_CACHE:
        return _AMR_CACHE[key]
    fams: dict = {}
    allele = family = desc = None
    buf: list = []

    def flush():
        if family and buf:
            fams.setdefault(family, []).append(
                {"allele": allele, "seq": "".join(buf).upper(), "desc": desc})

    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                buf = []
                parts = line[1:].rstrip().split("|")
                if len(parts) >= 7:
                    allele, family = parts[4], parts[5]
                    desc = parts[6].split(" ")[0].replace("_", " ")
                else:
                    allele = family = desc = None
            elif family:
                buf.append(line.strip())
    flush()
    _AMR_CACHE[key] = fams
    return fams


def find_amr_family(query: str, fams: dict) -> tuple[str | None, list]:
    """Match a user's spelling to a catalogue family key.

    'blandm', 'NDM', 'bla-NDM', 'oxa-48like', 'OXA 48' all have to work.
    Returns (key, suggestions).
    """
    def norm(s: str) -> str:
        return re.sub(r"[^a-z0-9]", "", s.lower()).replace("bla", "", 1)

    q = norm(query)
    if not q:
        return None, []
    # 'oxa48like' -> 'oxa48'
    q = re.sub(r"(like|family|fam|group)$", "", q)

    exact, prefix = [], []
    for k in fams:
        nk = norm(k).replace("fam", "")
        if nk == q:
            exact.append(k)
        elif nk.startswith(q) or q.startswith(nk):
            prefix.append(k)
    if exact:
        return max(exact, key=lambda k: len(fams[k])), []
    if prefix:
        # prefer the family with the most alleles: blaCTX-M over blaCTX-M-151_fam
        return max(prefix, key=lambda k: len(fams[k])), []
    close = sorted(k for k in fams if q[:3] and q[:3] in norm(k))[:8]
    return None, close


def _consensus(seqs: list) -> str:
    """Majority-rule consensus over equal-length-ish sequences.

    Alleles of one family differ by a handful of point mutations, so a simple
    position-wise majority over the most common length is accurate and avoids
    pulling in MAFFT for this step.
    """
    from collections import Counter
    lengths = Counter(len(s) for s in seqs)
    modal = lengths.most_common(1)[0][0]
    same = [s for s in seqs if len(s) == modal] or seqs
    out = []
    for i in range(modal):
        col = Counter(s[i] for s in same if i < len(s))
        out.append(col.most_common(1)[0][0])
    return "".join(out)


def _conservation(seqs: list) -> list:
    """How conserved each column of the consensus is, 0-1.

    Computed over alleles of the most common length, the same set the
    consensus is built from. 1.0 means every allele has the consensus base
    there; 0.53 means only 53% do, as at the column under the VIM probe
    that this exists to catch.
    """
    from collections import Counter
    lengths = Counter(len(s) for s in seqs)
    modal = lengths.most_common(1)[0][0]
    same = [s for s in seqs if len(s) == modal] or seqs
    out = []
    for i in range(modal):
        col = Counter(s[i] for s in same if i < len(s))
        out.append(round(col.most_common(1)[0][1] / max(1, sum(col.values())), 4))
    return out


def resolve_amr(gene: str, workdir: Path, cache: Path,
                host_taxa: list | None = None,
                n_host_genomes: int = 1,
                progress=None) -> Target:
    """Target = every allele of a gene family. Background = every other family
    in the catalogue, plus host chromosomes if asked for."""
    say = progress or (lambda *_: None)
    cat = amr_catalogue(cache)
    fams = _parse_amr(cat)
    key, close = find_amr_family(gene, fams)
    if key is None:
        msg = f"{gene!r} is not a family in the NCBI AMR gene catalogue."
        if close:
            msg += " Did you mean: " + ", ".join(close)
        raise fetch.FetchError(msg)

    alleles = fams[key]
    say(f"{key}: {len(alleles)} alleles in the catalogue")

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    # inclusivity set: one fasta holding every allele
    inc = workdir / f"{key}_alleles.fna"
    with open(inc, "w") as fh:
        for a in alleles:
            fh.write(f">{a['allele']}\n{a['seq']}\n")

    # exclusivity set: every other family in the catalogue
    exc = workdir / f"{key}_others.fna"
    n_other = 0
    with open(exc, "w") as fh:
        for fam, items in fams.items():
            if fam == key:
                continue
            for a in items:
                fh.write(f">{fam}:{a['allele']}\n{a['seq']}\n")
                n_other += 1
    say(f"background: {n_other} sequences from {len(fams) - 1} other families")

    t = Target(
        kind="amr",
        name=key,
        include={"alleles": inc},
        exclude={"other_amr_families": exc},
        include_unit="alleles of the family",
        exclude_unit="other resistance genes",
    )
    seqs = [a["seq"] for a in alleles]
    cons = _consensus(seqs)
    t.templates = [{
        "desc": (f"{key} consensus of {len(alleles)} alleles, {len(cons)} bp"
                 + (f" — {alleles[0]['desc']}" if alleles[0].get("desc") else "")),
        "seq": cons,
        "meta": {"family": key, "n_alleles": len(alleles),
                 "conservation": _conservation(seqs)},
    }]
    t.notes.append(
        f"{key} is a mobile resistance gene, so the assay is judged by how many "
        f"of its {len(alleles)} known alleles amplify, not by which organism "
        "carries it.")

    # optional: host chromosomes, to catch a primer that hits the genome itself
    for taxon in (host_taxa or []):
        try:
            for a in fetch.genome_accessions(taxon, limit=n_host_genomes):
                got = fetch.download_genome(a["accession"], cache)
                label = f"{a['accession']}:{taxon}".replace(" ", "_")
                t.exclude[label] = got["fasta"]
                say(f"  host background {taxon} {a['accession']}")
        except Exception as e:                              # noqa: BLE001
            say(f"  ! could not add host {taxon!r}: {e}")
    return t


# ==========================================================================
# Species / strain  (the original behaviour, now one resolver among several)
# ==========================================================================
def resolve_species(taxon: str, cache: Path, n_targets: int = 5,
                    n_relatives: int = 6, n_relative_genomes: int = 1,
                    extra_exclude: list | None = None,
                    progress=None) -> tuple[Target, dict]:
    say = progress or (lambda *_: None)
    tax = fetch.resolve_taxon(taxon)
    say(f"target: {tax['organism_name']} (taxid {tax['tax_id']})")
    accs = fetch.genome_accessions(tax["tax_id"], limit=n_targets)
    if not accs:
        raise fetch.FetchError(f"no assemblies found for {taxon!r}")

    t = Target(kind="species", name=tax["organism_name"])
    anchor = None
    for i, a in enumerate(accs):
        got = fetch.download_genome(a["accession"], cache, want_gff=(i == 0))
        t.include[a["accession"]] = got["fasta"]
        if i == 0:
            anchor = {**a, **got}
        say(f"  target {a['accession']} {a['strain'] or a['organism']}"
            + (" (cached)" if got["cached"] else ""))

    if n_relatives:
        sibs = fetch.sibling_taxa(tax["tax_id"], limit=n_relatives)
        say(f"closest relatives chosen as non-targets: {len(sibs)}")
        for s in sibs:
            for a in fetch.genome_accessions(s["tax_id"], limit=n_relative_genomes):
                try:
                    got = fetch.download_genome(a["accession"], cache)
                except Exception as e:                      # noqa: BLE001
                    say(f"  ! skipped {a['accession']}: {e}")
                    continue
                label = f"{a['accession']}:{s['organism_name']}".replace(" ", "_")
                t.exclude[label] = got["fasta"]
                say(f"  non-target {s['organism_name']} {a['accession']}"
                    + (" (cached)" if got["cached"] else ""))

    for extra in (extra_exclude or []):
        if not str(extra).strip():
            continue
        try:
            for a in fetch.genome_accessions(extra, limit=n_relative_genomes):
                got = fetch.download_genome(a["accession"], cache)
                t.exclude[f"{a['accession']}:{extra}".replace(" ", "_")] = got["fasta"]
                say(f"  non-target {extra} {a['accession']}")
        except Exception as e:                              # noqa: BLE001
            say(f"  ! could not add non-target {extra!r}: {e}")

    return t, {"tax": tax, "accs": accs, "anchor": anchor}


# ==========================================================================
# Viruses and phages
# ==========================================================================
def resolve_virus(taxon: str, cache: Path, n_targets: int = 8,
                  n_relatives: int = 4, host: str | None = None,
                  progress=None) -> Target:
    """Target = genomes of this virus. Background = related viruses, and the
    host genome if named (a phage assay that also amplifies its host is
    useless)."""
    say = progress or (lambda *_: None)
    tax = fetch.resolve_taxon(taxon)
    say(f"virus target: {tax['organism_name']} (taxid {tax['tax_id']})")

    try:
        fa, n = fetch.virus_genomes(tax["tax_id"], cache, limit=n_targets)
    except fetch.FetchError as e:
        raise fetch.FetchError(
            f"no complete genomes found for {taxon!r} in NCBI Virus.\n"
            f"  {e}\n"
            "  For an unsequenced isolate, paste the sequence instead.")
    t = Target(kind="virus", name=tax["organism_name"],
               include_unit="virus genomes",
               exclude_unit="background genomes")
    t.include[tax["organism_name"].replace(" ", "_")] = fa
    say(f"  {n} complete genomes")

    seqs = fetch.read_fasta(fa)
    if seqs:
        longest = max(seqs.values(), key=len)
        t.templates = [{
            "desc": (f"{tax['organism_name']} genome "
                     f"{list(seqs)[0]}, {len(longest)} bp"),
            "seq": longest.upper(),
            "meta": {"n_genomes": len(seqs)},
        }]

    if n_relatives:
        for sib in fetch.sibling_taxa(tax["tax_id"], limit=n_relatives):
            try:
                rfa, rn = fetch.virus_genomes(sib["tax_id"], cache, limit=3)
                t.exclude[sib["organism_name"].replace(" ", "_")] = rfa
                say(f"  related virus {sib['organism_name']} ({rn})")
            except Exception as e:                          # noqa: BLE001
                say(f"  ! skipped {sib['organism_name']}: {e}")

    if host:
        try:
            for a in fetch.genome_accessions(host, limit=1):
                got = fetch.download_genome(a["accession"], cache)
                t.exclude[f"host:{host}".replace(" ", "_")] = got["fasta"]
                say(f"  host background {host} {a['accession']}")
            t.notes.append(f"Checked against the host genome ({host}).")
        except Exception as e:                              # noqa: BLE001
            say(f"  ! could not add host {host!r}: {e}")
    return t


# ==========================================================================
# Pasted sequences — the universal escape hatch
# ==========================================================================
def resolve_sequence(seq_or_fasta: str, workdir: Path,
                     exclude_fasta: str | None = None,
                     name: str = "pasted sequence") -> Target:
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    recs = _read_fasta_text(seq_or_fasta)
    if not recs:
        raise fetch.FetchError("no usable sequence found in what was pasted")
    inc = workdir / "pasted_targets.fna"
    with open(inc, "w") as fh:
        for n, s in recs.items():
            fh.write(f">{n}\n{s}\n")
    t = Target(kind="sequence", name=name, include={"pasted": inc},
               include_unit="pasted sequences",
               exclude_unit="pasted background sequences")
    longest = max(recs.values(), key=len)
    t.templates = [{"desc": f"{name} ({len(longest)} bp)",
                    "seq": longest, "meta": {"n": len(recs)}}]
    if exclude_fasta and exclude_fasta.strip():
        ex = _read_fasta_text(exclude_fasta)
        if ex:
            p = workdir / "pasted_background.fna"
            with open(p, "w") as fh:
                for n, s in ex.items():
                    fh.write(f">{n}\n{s}\n")
            t.exclude["pasted_background"] = p
    return t


def _read_fasta_text(text: str) -> dict:
    out, name, buf = {}, None, []
    valid = set("ACGTUNRYKMSWBVDH")
    for line in (text or "").splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name and buf:
                out[name] = "".join(buf)
            name, buf = (line[1:].split() or ["seq"])[0], []
        elif line:
            s = re.sub(r"[\s\d]", "", line).upper().replace("U", "T")
            if s and set(s) <= valid:
                buf.append(s)
    if name and buf:
        out[name] = "".join(buf)
    if not out:
        s = fetch.parse_accession_or_sequence(text)
        if s:
            out["seq1"] = s
    return {k: v for k, v in out.items() if len(v) >= 40}


def subset_target(base: Target, allele_names: set, workdir: Path,
                  tag: str) -> Target:
    """A new Target over just these alleles, same background.

    Used by the covering search: when one assay cannot reach every allele of a
    diverse family, the alleles it missed become the next assay's target.
    """
    workdir = Path(workdir)
    src = base.include.get("alleles")
    if src is None:
        raise fetch.FetchError("subset_target expects an allele-based target")
    keep: dict = {}
    name = None
    buf: list = []
    with open(src) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in allele_names and buf:
                    keep[name] = "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name in allele_names and buf:
        keep[name] = "".join(buf)
    if not keep:
        raise fetch.FetchError("no alleles left for the next assay")

    out = workdir / f"{base.name}_{tag}.fna"
    with open(out, "w") as fh:
        for k, v in keep.items():
            fh.write(f">{k}\n{v}\n")

    t = Target(kind=base.kind, name=f"{base.name} ({tag})",
               include={"alleles": out}, exclude=dict(base.exclude),
               include_unit=base.include_unit,
               exclude_unit=base.exclude_unit)
    cons = _consensus(list(keep.values()))
    t.templates = [{
        "desc": f"{base.name} {tag}: consensus of {len(keep)} alleles, "
                f"{len(cons)} bp",
        "seq": cons,
        "meta": {"family": base.name, "n_alleles": len(keep), "subset": tag,
                 "conservation": _conservation(list(keep.values()))},
    }]
    return t
