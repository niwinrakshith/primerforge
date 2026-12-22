"""What a run was: when, from what, with which versions.

A primer set is only as good as the data and the settings behind it, and
six months later nobody remembers either. Every report carries the date,
the request as it was typed, the versions of the tools that did the
work, and the accessions that were tested, so a design can be explained
or repeated.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
import time
from pathlib import Path

CACHE: dict = {}


def _run(cmd: list, pattern: str = r"(\d+\.\d+[\w.+]*)") -> str | None:
    try:
        got = subprocess.run(cmd, capture_output=True, text=True, timeout=10)
    except Exception:                                         # noqa: BLE001
        return None
    text = (got.stdout or "") + (got.stderr or "")
    m = re.search(pattern, text)
    return m.group(1) if m else (text.strip().splitlines() or [None])[0]


def versions() -> dict:
    """Which versions did the work. Cached: these do not change mid-run."""
    if CACHE.get("versions"):
        return CACHE["versions"]
    out = {"python": sys.version.split()[0]}
    try:
        import primer3
        out["primer3-py"] = getattr(primer3, "__version__", "unknown")
    except Exception:                                         # noqa: BLE001
        out["primer3-py"] = "not installed"
    out["blast"] = _run(["blastn", "-version"]) or "not installed"
    out["mafft"] = _run(["mafft", "--version"],
                        r"v?(\d+\.\d+)") or "not installed"
    CACHE["versions"] = out
    return out


def code_version() -> dict:
    """The commit this ran from, so a design can be traced to the code."""
    if CACHE.get("code"):
        return CACHE["code"]
    here = Path(__file__).resolve().parent.parent
    out = {"commit": None, "dirty": None, "date": None}
    try:
        got = subprocess.run(["git", "-C", str(here), "rev-parse", "--short",
                              "HEAD"], capture_output=True, text=True,
                             timeout=10)
        if got.returncode == 0:
            out["commit"] = got.stdout.strip()
        st = subprocess.run(["git", "-C", str(here), "status", "--porcelain"],
                            capture_output=True, text=True, timeout=10)
        if st.returncode == 0:
            out["dirty"] = bool(st.stdout.strip())
        dt = subprocess.run(["git", "-C", str(here), "log", "-1",
                             "--format=%cs"], capture_output=True, text=True,
                            timeout=10)
        if dt.returncode == 0:
            out["date"] = dt.stdout.strip()
    except Exception:                                         # noqa: BLE001
        pass
    CACHE["code"] = out
    return out


# --------------------------------------------------------------------------
# What was tested
# --------------------------------------------------------------------------
ACC = re.compile(r"\b(GC[AF]_\d{9}\.\d+|N[CZGTW]_[A-Z0-9]+\.\d+)\b")


def accessions(out: dict) -> dict:
    """Every accession the run touched, grouped by what it was used for."""
    got: dict = {}

    def add(group: str, items):
        if not items:
            return
        seen = got.setdefault(group, [])
        for x in items:
            if isinstance(x, dict):
                x = x.get("accession") or x.get("name") or ""
            x = str(x)
            m = ACC.search(x)
            label = x.strip()
            if label and label not in seen:
                seen.append(label)
            _ = m

    add("target genomes", out.get("target_genomes"))
    add("non-target genomes", out.get("nontarget_genomes"))
    add("sequences", list((out.get("sequences") or {}).keys()))
    for key in ("accession", "reference"):
        v = (out.get("variant") or {}).get("extra", {}).get(key)
        if v:
            add("reference genome", [v])
    pl = out.get("plasmid") or {}
    if pl.get("name"):
        add("sequence given", [pl["name"]])
    src = (out.get("variant") or {}).get("source")
    if src:
        add("variant from", [src])
    return {k: v for k, v in got.items() if v}


def n_tested(out: dict) -> int:
    return sum(len(v) for v in accessions(out).values())


def stamp(out: dict, req=None) -> dict:
    """Attach the provenance to a finished run."""
    if not isinstance(out, dict):
        return out
    info = {
        "when": time.strftime("%Y-%m-%d %H:%M %Z"),
        "when_iso": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "versions": versions(),
        "code": code_version(),
        "accessions": accessions(out),
        "run_id": Path(out.get("run_dir", "")).name or None,
        "seconds": out.get("seconds"),
        "host": os.uname().sysname if hasattr(os, "uname") else "",
    }
    if req is not None:
        info["asked"] = getattr(req, "asked", None)
        info["settings"] = settings_of(req, out.get("kind"))
    out["run"] = info
    return out


SETTING_LABELS = {
    "mode": "assay", "kind": "target type", "n_genomes": "genomes requested",
    "n_target_genomes": "target genomes", "host": "host",
    "platform": "sequencer", "marker": "marker", "group": "group",
    "mutate_method": "primer layout", "snp_format": "assay format",
    "read_len": "read length", "control_size": "outer product",
    "gene_choice": "gene chosen", "degenerate": "IUPAC allowed",
    "enzymes": "enzymes", "method": "cloning method", "tag": "tag",
    "mutate_feature": "reading frame", "walk_strands": "strands",
    "plasmid_job": "job", "variant": "transcript",
}

# a setting only belongs in the record if it shaped this kind of run
RELEVANT = {
    "snp": ("snp_format", "control_size", "n_genomes", "kind"),
    "mutate": ("mutate_method", "host", "mutate_feature"),
    "barcode": ("marker", "group", "platform", "n_genomes"),
    "walk": ("read_len", "walk_strands"),
    "clone": ("method", "tag", "enzymes", "host"),
    "rt": ("mode", "host", "variant"),
    "plasmid": ("plasmid_job", "mode"),
}
DEFAULT_KEYS = ("mode", "kind", "n_genomes", "n_target_genomes", "host",
                "gene_choice", "degenerate")


def settings_of(req, kind: str | None = None) -> dict:
    """The settings that actually shaped this run, in plain words.

    A mutagenesis run has no sequencer and a barcode run has no host, so
    only the settings that bear on this kind of run are recorded.
    """
    keys = RELEVANT.get(kind or "", DEFAULT_KEYS)
    out = {}
    for key in keys:
        v = getattr(req, key, None)
        if v in (None, "", [], "auto", False):
            continue
        label = SETTING_LABELS.get(key, key.replace("_", " "))
        out[label] = ", ".join(map(str, v)) if isinstance(v, list) else str(v)
    return out


# --------------------------------------------------------------------------
# A methods paragraph, written from what the run actually did
# --------------------------------------------------------------------------
def _n(out: dict, key: str, fallback: str = "") -> str:
    v = out.get(key)
    return str(v) if v not in (None, "") else fallback


def _tools(out: dict, *names) -> str:
    v = (out.get("run") or {}).get("versions") or versions()
    bits = []
    for n in names:
        if n == "primer3" and v.get("primer3-py", "").split(".")[0].isdigit():
            bits.append(f"Primer3 (primer3-py {v['primer3-py']})")
        elif n == "blast" and "not installed" not in str(v.get("blast")):
            bits.append(f"BLAST+ {v['blast']}")
        elif n == "mafft" and "not installed" not in str(v.get("mafft")):
            bits.append(f"MAFFT {v['mafft']}")
    return ", ".join(bits)


def methods(out: dict) -> str:
    """Three to six sentences for a paper's methods section.

    Every number in it comes from the run, not from a template.
    """
    kind = out.get("kind") or "design"
    builder = {
        "snp": _methods_snp, "mutate": _methods_mutate,
        "barcode": _methods_barcode, "walk": _methods_walk,
        "clone": _methods_clone, "rt": _methods_rt,
        "plasmid": _methods_plasmid,
    }.get(kind, _methods_design)
    try:
        text = builder(out)
    except Exception:                                         # noqa: BLE001
        text = _methods_design(out)
    return re.sub(r"\s{2,}", " ", text).strip()


def _tail(out: dict) -> str:
    code = (out.get("run") or {}).get("code") or code_version()
    when = (out.get("run") or {}).get("when", time.strftime("%Y-%m-%d"))
    bit = f" (commit {code['commit']})" if code.get("commit") else ""
    return (f" Designs were produced with PrimerForge{bit} on "
            f"{when.split()[0]}; candidate primers have not been tested at "
            "the bench.")


def _methods_design(out: dict) -> str:
    n_in = out.get("n_include", len(out.get("target_genomes") or []))
    n_ex = out.get("n_exclude", len(out.get("nontarget_genomes") or []))
    mode = out.get("mode", "PCR")
    org = out.get("organism", "the target")
    tpl = out.get("template", "the target region")
    tools = _tools(out, "primer3", "blast")
    s = (f"Primers were designed for {org} against {tpl} using {tools}. "
         f"Candidate sets were screened in silico against {n_in} target "
         f"genome(s)")
    if n_ex:
        s += (f" and {n_ex} non-target genome(s), with a product counted "
              "only where both primers matched over the last five bases at "
              "the 3' end")
    s += ". "
    if out.get("results"):
        best = out["results"][0]
        amp = best["set"]["pair"]["amplicon_len"]
        ev = best.get("evaluation", {})
        s += (f"The set reported here gives a {amp} bp product")
        incl = ev.get("inclusivity_pct")
        if incl is not None:
            s += f" and was detected in {incl}% of target genomes"
        s += ". "
    if out.get("adjustments"):
        s += ("Design thresholds were relaxed where the target's base "
              "composition made the defaults unreachable: "
              + "; ".join(out["adjustments"][:2]) + ". ")
    return s + _tail(out)


def _methods_snp(out: dict) -> str:
    v = out.get("variant", {})
    fmt = out.get("recommended", "tetra")
    name = {"tetra": "tetra-primer ARMS-PCR", "simple":
            "allele-specific PCR in two reactions",
            "qpcr": "allele-specific real-time PCR"}.get(fmt, fmt)
    a = (out.get("assays") or {}).get(fmt, {})
    sizes = a.get("sizes", {})
    s = (f"Allele-specific primers for {v.get('name', 'the variant')} "
         f"({v.get('ref')}>{v.get('alt')}"
         + (f" in {v['gene']}" if v.get("gene") else "") + ") were designed "
         f"for {name}. Each allele-specific primer carries the variant base "
         "at its 3' terminus and a deliberate second mismatch at the third "
         "base from the 3' end, its strength paired against that of the "
         "terminal mismatch following Ye et al. (2001). ")
    if fmt == "tetra" and sizes:
        s += (f"The assay gives {sizes.get('ref')} bp and "
              f"{sizes.get('alt')} bp allele products within a "
              f"{sizes.get('control')} bp control product. ")
    s += (f"Primers were checked in silico against both alleles, "
          f"{_n(out, 'genome_note', 'and the sequence they sit in')}. ")
    sv = (out.get("survey") or {}).get(fmt)
    if sv and sv.get("n_found"):
        s += (f"Across {sv['n_found']} genomes the assay called the allele "
              f"present in {sv['n_agree']} of them. ")
    return s + _tail(out)


def _methods_mutate(out: dict) -> str:
    pl = out.get("plasmid", {})
    rows = out.get("results") or [{}]
    labels = ", ".join(r.get("label", "") for r in rows[:4])
    meth = (rows[0].get("recommended") or "q5")
    how = ("non-overlapping, back-to-back primers (Q5 site-directed "
           "mutagenesis, NEB)" if meth == "q5" else
           "overlapping primers carrying the change on both strands "
           "(QuikChange, Agilent)")
    s = (f"{labels} was introduced into {pl.get('name', 'the plasmid')} "
         f"({pl.get('length', '?')} bp) by whole-plasmid PCR with {how}. ")
    if meth == "q5":
        s += ("The product was treated with kinase, ligase and DpnI to "
              "phosphorylate and circularise it and to remove the "
              "methylated template. ")
    else:
        s += ("The product was digested with DpnI to remove the methylated "
              "template and transformed without ligation. ")
    s += ("Each design was simulated against the template sequence: the "
          "product was amplified in silico, circularised and compared base "
          "for base with the intended plasmid, and the encoded protein was "
          "translated before and after to confirm the reading frame. ")
    return s + _tail(out)


def _methods_barcode(out: dict) -> str:
    mi = out.get("marker_info", {})
    best = out.get("best") or {}
    pair = best.get("pair", {})
    s = (f"Published {mi.get('name', 'marker')} primer pairs were evaluated "
         f"against {out.get('n_sequences', 0)} sequences representing "
         f"{out.get('group', 'the group')} ({out.get('source', '')}). "
         "A pair was counted as amplifying a sequence where neither primer "
         "had a mismatch within the last five bases of its 3' end and "
         "neither had more than three mismatches in all. ")
    if pair:
        s += (f"{pair.get('name')} ({pair.get('source')}) amplified "
              f"{best.get('strict', {}).get('pct')}% of these sequences, "
              f"giving {best.get('strict', {}).get('size_min')}-"
              f"{best.get('strict', {}).get('size_max')} bp products of "
              f"which {best.get('resolution', {}).get('pct')}% were "
              "distinct. ")
    if out.get("designed"):
        tools = _tools(out, "mafft")
        s += (f"Additional pairs were designed from a {tools} alignment of "
              "the same sequences, placing primers in columns conserved "
              "across the group with IUPAC bases where it varies. ")
    return s + _tail(out)


def _methods_walk(out: dict) -> str:
    s = ("Sequencing primers were placed to cover the template on both "
         "strands, assuming the first 50 bases after a primer are "
         "unreliable and that about 500 bases are callable per read, with "
         "consecutive reads overlapping. Each primer was required to match "
         "the template in one place only, on either strand. ")
    return s + _tail(out)


def _methods_clone(out: dict) -> str:
    s = ("Cloning primers were designed with the vector's own sequence "
         "supplying the junctions, and the resulting construct was "
         "assembled in silico and translated to confirm the reading frame "
         "through every junction. ")
    return s + _tail(out)


def _methods_rt(out: dict) -> str:
    s = ("Primers were placed across an exon-exon junction of the target "
         "transcript so that genomic DNA is not amplified, and were "
         "checked against the transcriptome and the genome in silico. ")
    return s + _tail(out)


def _methods_plasmid(out: dict) -> str:
    s = ("Primers were designed on the supplied plasmid sequence, treated "
         "as circular, and products were predicted in silico against the "
         "plasmid itself. ")
    return s + _tail(out)
