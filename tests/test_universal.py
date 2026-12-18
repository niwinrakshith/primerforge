"""Day 3: any organism, any gene, IUPAC degenerate design.

Offline tests: no NCBI calls. BLAST is used where noted (already required).
"""
from pathlib import Path

import pytest

from primerforge import degenerate as dg
from primerforge import fetch, genes, ispcr
from primerforge.prompt import parse
from primerforge.rules import for_mode


# ------------------------------------------------------------- degenerate
def test_expand_and_fold():
    assert dg.fold("ACGT") == 1
    assert dg.fold("ACRT") == 2
    assert dg.fold("NRY") == 16
    assert sorted(dg.expand("ARC")) == ["AAC", "AGC"]
    assert dg.rc("ACRT") == "AYGT"


def _rows(seqs_with_weights):
    return [(s, w) for s, w in seqs_with_weights]


def test_degenerate_only_where_variant_seen_twice():
    #            0123456789012345678901
    template = "ACGTACGTACGTACGTACGTAC"
    v1 = "ACGTACGTAAGTACGTACGTAC"      # pos 9 C->A, seen 3 times
    v2 = "ACGTACCTACGTACGTACGTAC"      # pos 6 G->C, seen once: ignored
    rows = _rows([(template, 10), (v1, 3), (v2, 1)])
    o = {"seq": template[:20], "start": 0, "len": 20}
    d = dg.degenerate_oligo("forward", o, rows)
    assert d["seq"][9] == "M"          # A/C
    assert d["seq"][6] == "G"          # single sighting not widened
    assert d["fold"] == 2


def test_no_degenerate_base_in_3prime_window():
    template = "ACGTACGTACGTACGTACGTAC"
    v = "ACGTACGTACGTACGTATGTAC"       # pos 17 in the last 5 nt of a 20-mer
    rows = _rows([(template, 5), (v, 5)])
    o = {"seq": template[:20], "start": 0, "len": 20}
    d = dg.degenerate_oligo("forward", o, rows)
    assert d["seq"] == template[:20]
    assert any(u["why"].startswith("3'") for u in d["unresolved"])


def test_reverse_primer_3prime_is_template_left_end():
    # a reverse primer's 3' end sits at the LEFT of its template span
    template = "TTTTTACGTACGTACGTACGTACGTTTTT"
    var = list(template)
    var[6] = "T"                       # 2nd base of the span = 3' region
    rows = _rows([(template, 5), ("".join(var), 5)])
    o = {"seq": dg.rc(template[5:25]), "start": 24, "len": 20}
    d = dg.degenerate_oligo("reverse", o, rows)
    assert d["seq"] == o["seq"]
    assert d["unresolved"] and d["unresolved"][0]["why"].startswith("3'")


def test_limits_three_positions_eightfold():
    template = "ACGTACGTACGTACGTACGTAC"
    rows = [(template, 10)]
    for pos in (1, 3, 5, 7, 9):
        v = list(template)
        v[pos] = "T" if template[pos] != "T" else "A"
        rows.append(("".join(v), 3))
    o = {"seq": template[:20], "start": 0, "len": 20}
    d = dg.degenerate_oligo("forward", o, rows)
    assert len(d["added"]) == 3
    assert d["fold"] <= 8
    assert sum(1 for u in d["unresolved"] if u["why"] == "position limit") == 2


def test_probe_at_most_one_degenerate_position():
    template = "ACGTACGTACGTACGTACGTAC"
    rows = [(template, 10)]
    for pos in (2, 8):
        v = list(template)
        v[pos] = "A" if template[pos] != "A" else "C"
        rows.append(("".join(v), 4))
    o = {"seq": template[:20], "start": 0, "len": 20}
    d = dg.degenerate_oligo("probe", o, rows)
    assert len(d["added"]) == 1


def test_predicted_coverage_counts_3prime_mismatch_as_fail():
    t = "ACGTACGTACGTACGTACGTAC"
    bad = t[:18] + "A" + t[19:]           # 3' window of a 20-mer
    ok = "T" + t[1:]                      # one 5' mismatch allowed
    rows = [(t, 1), (bad, 1), (ok, 1)]
    o = {"seq": t[:20], "start": 0, "len": 20}
    cov = dg.predicted_coverage({"forward": (o, o["seq"])}, rows)
    assert abs(cov - 2 / 3) < 1e-9


# ------------------------------------------------------------- genes
def _feat(name, product, start=1, end=900, typ="gene", locus=""):
    return {"type": typ, "seqid": "c1", "start": start, "end": end,
            "strand": "+", "name": name, "locus_tag": locus or f"LT_{start}",
            "product": product, "aliases": [], "pseudo": False, "biotype": ""}


FEATS = [
    _feat("ureA", "urease subunit alpha", 1, 700),
    _feat("ureB", "urease subunit beta", 800, 2500),
    _feat("glmM", "phosphoglucosamine mutase", 3000, 4300),
    _feat("", "16S ribosomal RNA", 5000, 6500, "rRNA", "LT_a"),
    _feat("", "16S ribosomal RNA", 9000, 10500, "rRNA", "LT_b"),
    _feat("IS6110-1", "insertion sequence:IS6110-1", 11000, 12354,
          "mobile_genetic_element"),
    _feat("IS6110-2", "insertion sequence:IS6110-2", 13000, 14354,
          "mobile_genetic_element"),
    _feat("23", "major head protein", 15000, 16500),
]


def test_exact_gene_name_wins():
    c = genes.gene_candidates(FEATS, "glmM")
    assert c[0]["key"] == "glmM" and c[0]["score"] == 100
    assert not genes.is_ambiguous(c)


def test_description_with_several_genes_is_ambiguous():
    c = genes.gene_candidates(FEATS, "urease gene", "Helicobacter pylori")
    assert {x["key"] for x in c} >= {"ureA", "ureB"}
    assert genes.is_ambiguous(c)


def test_precise_description_resolves():
    c = genes.gene_candidates(FEATS, "urease subunit beta")
    assert c[0]["key"] == "ureB"
    assert not genes.is_ambiguous(c)


def test_unnamed_copies_group_together():
    c = genes.gene_candidates(FEATS, "16S rRNA")
    assert len(c) == 1 and c[0]["copies"] == 2


def test_insertion_sequence_copies_group_under_one_name():
    c = genes.gene_candidates(FEATS, "IS6110")
    assert c[0]["key"] == "IS6110" and c[0]["copies"] == 2
    assert c[0]["score"] == 100


def test_legacy_name():
    c = genes.gene_candidates(FEATS, "ureC", "Helicobacter pylori")
    assert c[0]["key"] == "glmM"
    assert "older name" in c[0]["legacy"]


def test_interchangeable_words():
    c, used = genes.gene_candidates_any(FEATS, "major capsid protein")
    assert c and c[0]["key"] == "23"
    assert "head" in used


def test_profile_consensus_and_conservation():
    aligned = {"a": "ACGT-A", "b": "ACGTTA", "c": "ACCT-A"}
    pr = genes.profile(aligned, {"a": 2, "b": 1, "c": 1})
    assert pr["consensus"] == "ACGTA"          # gap-majority column dropped
    assert pr["conservation"][2] == 0.75       # C in 1 of 4 weight
    assert len(pr["rows"]) == 3 and len(pr["rows"][0][0]) == 5


# ------------------------------------------------------------- fetch
def test_pick_diverse_spreads_over_values():
    items = ([{"country": "A", "year": "2001", "study": "P1"}] * 5
             + [{"country": "B", "year": "2010", "study": "P2"},
                {"country": "C", "year": "2015", "study": "P3"}])
    got = fetch.pick_diverse(items, 3)
    assert {g["country"] for g in got} == {"A", "B", "C"}


def test_placeholder_country_ignored():
    assert fetch._country("missing") == ""
    assert fetch._country("Viet Nam: Hanoi") == "Viet Nam"


def test_species_name_filter():
    assert fetch._is_real_species("Mycobacterium avium")
    assert fetch._is_real_species("Corynebacterium diphtheriae")
    assert not fetch._is_real_species("Clostridiales bacterium")
    assert not fetch._is_real_species("Klebsiella pneumoniae complex")
    assert not fetch._is_real_species("Helicobacter sp. MIT 01")


# ------------------------------------------------------------- in-silico PCR
def test_mismatch_near_oligo_end_counted_once(tmp_path):
    """BLAST stops before a mismatch 3 nt from the end; the real bases must
    be read from the genome, not assumed to be mismatches."""
    ispcr.require_blast()
    import random
    random.seed(4)
    left = "".join(random.choice("ACGT") for _ in range(300))
    right = "".join(random.choice("ACGT") for _ in range(300))
    probe = "ACCCCGCATTACGTTTGGTGGACC"
    site = probe[:2] + ("T" if probe[2] != "T" else "A") + probe[3:]
    fa = tmp_path / "g.fna"
    fa.write_text(f">g1\n{left}{site}{right}\n")
    db, _ = ispcr.build_db({"g": fa}, tmp_path / "db", "t")
    r = for_mode("qpcr")
    hits = ispcr._blast({"P": probe}, db, r)
    assert hits
    h = max(hits, key=lambda x: x["bitscore"])
    h["oligo"], h["role"], h["db"] = probe, "P", db
    s, mm = ispcr._site_from_hit(h)
    assert mm == 1
    assert s == site


def test_degenerate_primer_variants_are_all_searched():
    q = ispcr.variants("F", "ACGTRYACGT")
    assert len(q) == 4 and all(k.startswith("F~") for k in q)
    assert ispcr.variants("R", "ACGT") == {"R": "ACGT"}


# ------------------------------------------------------------- prompt
@pytest.mark.parametrize("text,target,gene", [
    ("qpcr for H. pylori urease gene", "H. pylori", "urease"),
    ("conventional pcr for capsid protein of norovirus", "Norovirus", "capsid protein"),
    ("qPCR for SARS-CoV-2 N gene", "SARS-CoV-2", "N"),
    ("primers for T4 phage major capsid protein", "T4 phage", "major capsid protein"),
    ("qPCR primers for IS6110 of M. tuberculosis", "M. tuberculosis", "IS6110"),
    ("urease subunit beta of Helicobacter pylori", "Helicobacter pylori", "urease subunit beta"),
    ("qpcr for Dengue virus 2 envelope protein", "Dengue virus 2", "envelope protein"),
    ("Plasmodium falciparum 18S rRNA qpcr", "Plasmodium falciparum", "18S rRNA"),
])
def test_prompt_reads_any_organism_and_gene(text, target, gene):
    p = parse(text)
    assert p.target == target
    assert p.gene == gene


def test_genus_followed_by_gene_is_not_a_binomial():
    p = parse("qpcr for Helicobacter glmM")
    assert p.target == "Helicobacter"
    assert any("only a genus" in u for u in p.uncertain)


# ------------------------------------------------------------- ranking
def _res(pct, score, deg=False, excl=True):
    return {"degenerate": deg, "score": score,
            "evaluation": {"inclusivity_pct": pct, "exclusivity_ok": excl}}


def test_degenerate_promoted_when_it_detects_clearly_more():
    from primerforge.pipeline import Request, _promote_degenerate
    rs = [_res(93.8, 86.4), _res(95.9, 84.4, deg=True)]
    out = _promote_degenerate(rs, Request(target="x"), lambda *_: None)
    assert out[0]["degenerate"] and out[0]["promoted"]
    assert len(out) == 2


def test_degenerate_not_promoted_for_a_marginal_gain():
    from primerforge.pipeline import Request, _promote_degenerate
    rs = [_res(96.0, 90.0), _res(97.0, 88.0, deg=True)]
    out = _promote_degenerate(rs, Request(target="x"), lambda *_: None)
    assert not out[0]["degenerate"]


def test_degenerate_never_setting_respected():
    from primerforge.pipeline import Request, _promote_degenerate
    rs = [_res(80.0, 80.0), _res(99.0, 70.0, deg=True)]
    out = _promote_degenerate(rs, Request(target="x", degenerate="never"),
                              lambda *_: None)
    assert not out[0]["degenerate"]


def test_degenerate_that_breaks_specificity_not_promoted():
    from primerforge.pipeline import Request, _promote_degenerate
    rs = [_res(90.0, 88.0), _res(99.0, 70.0, deg=True, excl=False)]
    out = _promote_degenerate(rs, Request(target="x"), lambda *_: None)
    assert not out[0]["degenerate"]
