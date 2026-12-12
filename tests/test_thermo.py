"""Regression tests from a real failure.

The app reported a blaVIM qPCR assay as detecting 97/97 alleles. Aligning
the alleles in MEGA showed the probe matched only 51 of them: it sat on a
column where alleles split ~51/39 between A and G, and one central mismatch
costs the probe 5.6 C of duplex Tm. Two causes: binding judged by percent
identity, and an allele counted as detected even when the probe failed.

tests/data/blaVIM_alleles.fna holds all 97 alleles from the NCBI AMR
catalogue, so this case is checked against the real data on every run.
"""
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from primerforge import design, ispcr, panel
from primerforge.rules import for_mode
from primerforge.targets import _consensus, _conservation

DATA = Path(__file__).parent / "data" / "blaVIM_alleles.fna"
OLD = {"F": "ATGGTGTTTGGTCGCATATC", "R": "CGCTGTATCAATCAAAAGCAAC",
       "P": "GTTTGATGGCGCAGTCTACCCG"}


def _alleles():
    seqs, name = {}, None
    for line in open(DATA):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = ""
        else:
            seqs[name] += line
    return seqs


# ---------------------------------------------------------------- thermo
def test_one_central_mismatch_costs_the_probe_over_5_C():
    perfect = ispcr.perfect_tm(OLD["P"])
    one_off = ispcr.duplex_tm(OLD["P"], "GTTTGATGGCGCGGTCTACCCG")
    assert perfect - one_off > 5.0


def test_identity_would_have_passed_it():
    """The old rule: 21/22 identical = 95.5%, well above the 85% bar."""
    assert 21 / 22 * 100 > for_mode("qpcr").ispcr_min_identity


def test_strict_rule_rejects_the_mismatched_probe():
    r = for_mode("qpcr")
    ref = {"F": 60.0, "R": 60.0, "primer_max": 60.0}
    hit = {"qseqid": "P", "oligo": OLD["P"], "qstart": 1, "qend": 22,
           "qseq": OLD["P"], "sseq": "GTTTGATGGCGCGGTCTACCCG"}
    assert not ispcr._binds_strict(hit, r, ref)
    hit_ok = {"qseqid": "P", "oligo": OLD["P"], "qstart": 1, "qend": 22,
              "qseq": OLD["P"], "sseq": OLD["P"]}
    assert ispcr._binds_strict(hit_ok, r, ref)


def test_primer_3prime_mismatch_still_blocks():
    r = for_mode("qpcr")
    f = OLD["F"]
    ref = {"F": ispcr.perfect_tm(f), "R": 60.0, "primer_max": 60.0}
    site = f[:-1] + ("A" if f[-1] != "A" else "C")
    hit = {"qseqid": "F", "oligo": f, "qstart": 1, "qend": len(f),
           "qseq": f, "sseq": site}
    assert not ispcr._binds_strict(hit, r, ref)


def test_unaligned_oligo_ends_count_as_mismatches():
    """BLAST stops before mismatched ends; those bases must not be ignored."""
    p = OLD["P"]
    hit = {"oligo": p, "qstart": 3, "qend": 20, "qseq": p[2:20],
           "sseq": p[2:20]}
    site, mm = ispcr._site_from_hit(hit)
    assert mm == 4 and len(site) == len(p)


# ---------------------------------------------------------------- masking
def test_conservation_finds_the_column_under_the_old_probe():
    seqs = list(_alleles().values())
    cons, var = _consensus(seqs), _conservation(seqs)
    i = cons.find(OLD["P"])
    assert i >= 0, "old probe should sit on the consensus"
    under = var[i:i + len(OLD["P"])]
    assert min(under) < 0.7, "a ~51/39 split column lies under the probe"


def test_masked_design_keeps_every_oligo_off_variable_columns():
    seqs = list(_alleles().values())
    cons, var = _consensus(seqs), _conservation(seqs)
    bad = [i for i, c in enumerate(var) if c < 0.95]
    d = design.design(cons, for_mode("qpcr"), "qpcr", max_sets=3,
                      variable_positions=bad)
    assert d["sets"], "VIM is designable with masking"
    badset = set(bad)
    for s in d["sets"]:
        for key in ("forward", "probe"):
            o = s[key]
            span = set(range(o["start"], o["start"] + o["len"]))
            assert not span & badset, f"{key} sits on a variable column"
        r = s["reverse"]                       # Primer3 gives its 3' end
        span = set(range(r["start"] - r["len"] + 1, r["start"] + 1))
        assert not span & badset, "reverse sits on a variable column"


# ---------------------------------------------------------------- end to end
needs_blast = pytest.mark.skipif(shutil.which("blastn") is None,
                                 reason="BLAST+ not installed")


def _evaluate(fwd, rev, probe, tmp):
    r = for_mode("qpcr")
    db, n = ispcr.build_db({"a": DATA}, Path(tmp), "vim", per_record=True)
    lenient = ispcr.amplicons(fwd, rev, db, r, None, strict=False)
    sizes = [p["size"] for p in lenient["products"]]
    exp = max(set(sizes), key=sizes.count)
    pset = {"forward": {"seq": fwd}, "reverse": {"seq": rev},
            "probe": {"seq": probe}, "pair": {"amplicon_len": exp}}
    return ispcr.evaluate(pset, db, None, r, n, 0, exp,
                          target_units=list(_alleles()))


@needs_blast
def test_the_old_vim_assay_is_no_longer_reported_as_100_percent(tmp_path):
    ev = _evaluate(OLD["F"], OLD["R"], OLD["P"], tmp_path)
    assert ev["inclusivity_pct"] < 60.0
    assert ev["oligos"]["probe"]["perfect"] == 51
    assert len(ev["amplified_without_probe"]) > 30


@needs_blast
def test_a_masked_vim_design_reaches_most_alleles(tmp_path):
    seqs = list(_alleles().values())
    cons, var = _consensus(seqs), _conservation(seqs)
    d = design.design(cons, for_mode("qpcr"), "qpcr", max_sets=5,
                      variable_positions=[i for i, c in enumerate(var)
                                          if c < 0.95])
    best = max(_evaluate(s["forward"]["seq"], s["reverse"]["seq"],
                         s["probe"]["seq"], tmp_path / str(k))["inclusivity_pct"]
               for k, s in enumerate(d["sets"]))
    assert best >= 90.0


# ---------------------------------------------------------------- panels
def test_overlapping_oligos_in_one_tube_are_flagged():
    """From the same screenshot: oxa-23.1-F and oxa-23.2-P share 23 nt."""
    a = panel.Assay("oxa-23.1", "TTTTCTTTCTGGTTGTACGGTTC",
                    "ATCACCTGATTATGTCCTTGAAC",
                    "AGCATAATTTAATAAATGAAACCCCGAGTCAGA", 120, 60, 60)
    b = panel.Assay("oxa-23.2", "TTTACTTGCTATGTGTTTGCTTC",
                    "TGATTATGTCCTTGAGCAATCTG",
                    "TTTTCTTTCTGGTTGTACGGTTCAGCA", 120, 60, 60)
    probs = panel.cross_check([a, b])["problems"]
    kinds = {(p["a"], p["b"]): p["kind"] for p in probs}
    assert kinds.get(("oxa-23.1-F", "oxa-23.2-P")) == "overlap"
    assert len(panel.group_into_tubes([a, b], probs)) == 2
