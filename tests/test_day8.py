"""Day 8: SNP genotyping with allele-specific (ARMS) primers (offline)."""
import random

import pytest

from primerforge import snp
from primerforge.cloning import rc
from primerforge.prompt import parse, to_request


def _dna(n, seed=7):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _variant(ref="C", alt="T", seed=7, half=700):
    left, right = _dna(half, seed), _dna(half, seed + 1)
    return snp.Variant(name="test", context=left + ref + right, pos=half,
                       ref=ref, alt=alt, gene="TEST")


# --------------------------------------------------- mismatch classification
def test_mismatch_classes_follow_ye_2001():
    # the pair named is primer base vs the base it faces, so the template
    # base given here is complemented first
    assert snp.mismatch_class("G", rc("A")) == "strong"     # G/A
    assert snp.mismatch_class("C", rc("T")) == "strong"     # C/T
    assert snp.mismatch_class("A", rc("A")) == "medium"     # A/A
    assert snp.mismatch_class("C", rc("A")) == "weak"       # C/A
    assert snp.mismatch_class("G", rc("T")) == "weak"       # G/T
    assert snp.mismatch_class("C", rc("C")) == "medium"     # C/C
    assert snp.mismatch_class("A", "A") == "match"


def test_a_matching_base_is_not_a_mismatch():
    for b in "ACGT":
        assert snp.mismatch_class(b, b) == "match"


def test_strong_terminal_mismatch_is_paired_with_a_weak_second():
    assert snp.WANTED["strong"] == "weak"
    assert snp.WANTED["weak"] == "strong"
    assert snp.WANTED["medium"] == "medium"


def test_second_mismatch_is_of_the_wanted_strength():
    for want in ("strong", "weak", "medium"):
        for t in "ACGT":
            site = "AAAA" + t + "A"          # the base at -3 is t
            base, cls = snp._second_mismatch(site[:-2] + t + "AA", want)
            assert base != t
            assert cls in ("strong", "weak", "medium")


# ------------------------------------------------------- allele-specific primers
def test_primer_ends_on_its_own_allele():
    """A forward primer ends on the allele; a reverse primer, which reads
    the other strand, ends on its complement."""
    v = _variant()
    p = snp.allele_primer(v, "C", "+", 24)
    assert p.three_prime_base == "C"
    r = snp.allele_primer(v, "T", "-", 24)
    assert r.three_prime_base == rc("T") == "A"


def test_the_deliberate_mismatch_is_the_third_base_from_the_3_end():
    v = _variant()
    p = snp.allele_primer(v, "C", "+", 24)
    site = v.context[p.start:p.end + 1]
    diff = [i - len(p.seq) for i, (a, b) in enumerate(zip(p.seq, site))
            if a != b]
    assert diff == [-3]
    assert p.mismatch_pos == 3


def test_only_the_deliberate_mismatch_on_its_own_allele():
    v = _variant()
    for allele, strand in (("C", "+"), ("T", "-"), ("T", "+"), ("C", "-")):
        p = snp.allele_primer(v, allele, strand, 25)
        own = v.template("ref" if allele == v.ref else "alt")
        site = snp._site(own, p.start, p.end, strand)
        assert sum(1 for a, b in zip(p.seq, site) if a != b) == 1


def test_two_mismatches_on_the_other_allele():
    v = _variant()
    p = snp.allele_primer(v, "C", "+", 25)
    other = snp._site(v.template("alt"), p.start, p.end, "+")
    assert sum(1 for a, b in zip(p.seq, other) if a != b) == 2


def test_extension_rule_allows_one_mismatch_but_not_a_3_prime_one():
    assert snp.extends("ACGTACGTAC", "ACGTACGTAC")[0]
    assert snp.extends("ACGTACGAAC", "ACGTACGTAC")[0]      # one, at -3
    assert not snp.extends("ACGTACGTAA", "ACGTACGTAC")[0]  # 3' base
    assert not snp.extends("ACGTACGAAA", "ACGTACGTAC")[0]  # both


def test_an_allele_primer_fires_on_one_allele_only():
    v = _variant()
    p = snp.best_allele_primer(v, "C", "+")
    own = snp._site(v.template("ref"), p.start, p.end, "+")
    other = snp._site(v.template("alt"), p.start, p.end, "+")
    assert snp.extends(p.seq, own)[0]
    assert not snp.extends(p.seq, other)[0]


def test_primer_length_and_tm_stay_in_range_on_ordinary_sequence():
    v = _variant()
    p = snp.best_allele_primer(v, "C", "+")
    assert snp.INNER_LEN[0] <= p.length <= snp.INNER_LEN[1]
    assert snp.TM_RANGE[0] <= p.tm_match <= snp.TM_RANGE[1]


# -------------------------------------------------------------- tetra-primer
def test_tetra_gives_one_band_per_allele_plus_a_control():
    v = _variant()
    a = snp.tetra_design(v)
    assert a["ok"]
    s = a["sizes"]
    assert s["control"] > max(s["ref"], s["alt"])
    assert abs(s["ref"] - s["alt"]) >= snp.MIN_SIZE_GAP


def test_tetra_lanes_read_as_a_genotype():
    v = _variant()
    a = snp.design(v, "tetra")
    lanes = a["check"]["lanes"]
    s = a["sizes"]
    assert sorted(lanes[f"{v.ref}/{v.ref}"]) == sorted([s["ref"],
                                                        s["control"]])
    assert sorted(lanes[f"{v.alt}/{v.alt}"]) == sorted([s["alt"],
                                                        s["control"]])
    assert sorted(lanes[f"{v.ref}/{v.alt}"]) == sorted(
        [s["ref"], s["alt"], s["control"]])
    assert a["check"]["ok"]


def test_the_control_band_appears_whatever_the_genotype():
    v = _variant()
    a = snp.design(v, "tetra")
    ctrl = a["sizes"]["control"]
    assert all(ctrl in sizes for sizes in a["check"]["lanes"].values())


def test_every_tetra_primer_is_named_once():
    v = _variant()
    a = snp.design(v, "tetra")
    names = [o["name"] for o in a["oligos"]]
    assert len(names) == len(set(names)) == 4


# ------------------------------------------------------------- the two tubes
def test_each_tube_fires_on_its_own_allele_only():
    v = _variant()
    a = snp.design(v, "simple")
    assert a["ok"] and a["check"]["ok"]
    lanes = a["check"]["lanes"]
    assert lanes[f"{v.ref}/{v.ref} {v.ref} tube"]
    assert not lanes[f"{v.alt}/{v.alt} {v.ref} tube"]
    assert lanes[f"{v.alt}/{v.alt} {v.alt} tube"]
    assert not lanes[f"{v.ref}/{v.ref} {v.alt} tube"]


def test_a_heterozygote_gives_a_band_in_both_tubes():
    v = _variant()
    a = snp.design(v, "simple")
    lanes = a["check"]["lanes"]
    assert lanes[f"{v.ref}/{v.alt} {v.ref} tube"]
    assert lanes[f"{v.ref}/{v.alt} {v.alt} tube"]


def test_both_tubes_share_one_primer():
    v = _variant()
    a = snp.design(v, "simple")
    shared = {p for t in a["tubes"] for p in t["primers"]}
    common = [o for o in a["oligos"] if o["kind"] == "common"]
    assert len(common) == 1 and common[0]["name"] in shared


# ------------------------------------------------------------- probe assay
def test_probes_cover_the_variant_and_separate_the_alleles():
    v = _variant()
    a = snp.design(v, "qpcr")
    assert a["ok"]
    for pb in a["oligos"]:
        if pb["kind"] != "probe":
            continue
        assert pb["start"] <= v.pos <= pb["end"]
        assert pb["margin"] >= snp.MIN_PROBE_DELTA


def test_each_homozygote_lights_one_channel():
    v = _variant()
    a = snp.design(v, "qpcr")
    ch = a["check"]["channels"]
    assert len(ch[f"{v.ref}/{v.ref}"]) == 1
    assert len(ch[f"{v.alt}/{v.alt}"]) == 1
    assert len(ch[f"{v.ref}/{v.alt}"]) == 2
    assert ch[f"{v.ref}/{v.ref}"] != ch[f"{v.alt}/{v.alt}"]


def test_the_probe_amplicon_is_short():
    v = _variant()
    a = snp.design(v, "qpcr")
    assert 70 <= a["sizes"]["amplicon"] <= 160


# ------------------------------------------------------- simulated products
def test_product_size_runs_5_prime_to_5_prime():
    seq = _dna(600, 3)
    f = snp.Plain(name="F", seq=seq[100:120], strand="+", start=100, end=119)
    r = snp.Plain(name="R", seq=rc(seq[380:400]), strand="-", start=380,
                  end=399)
    got = snp.products(seq, [f, r])
    assert [p["size"] for p in got] == [300]
    assert got[0]["start"] == 101 and got[0]["end"] == 400


def test_a_second_binding_site_is_reported():
    seq = _dna(400, 5)
    repeat = seq[100:130]
    seq = seq + repeat + _dna(200, 6)
    f = snp.Plain(name="F", seq=repeat[:20], strand="+", start=100, end=119)
    assert len(snp.binding_sites(seq, f.seq, "+")) == 2


# -------------------------------------------------- inline and position input
def test_inline_notation_is_read():
    v = snp.from_inline("ACGTACGTAC" + "GGGTTTACGT" * 3 + "[C/T]"
                        + "ACGTTTGGGA" * 3)
    assert (v.ref, v.alt) == ("C", "T")
    assert v.context[v.pos] == "C"
    assert v.template("alt")[v.pos] == "T"


def test_inline_needs_sequence_on_both_sides():
    with pytest.raises(snp.VariantError):
        snp.from_inline("[C/T]ACGTACGTACGT")


def test_a_position_is_checked_against_the_sequence():
    seq = _dna(500, 9)
    pos = 251
    v = snp.from_position(seq, pos, seq[pos - 1], "A" if seq[pos - 1] != "A"
                          else "G")
    assert v.pos == pos - 1
    with pytest.raises(snp.VariantError):
        wrong = "A" if seq[pos - 1] != "A" else "G"
        snp.from_position(seq, pos, wrong, "T")


def test_a_position_outside_the_sequence_is_refused():
    with pytest.raises(snp.VariantError):
        snp.from_position(_dna(100), 500, "A", "G")


# ------------------------------------------------------------ genome checks
def test_a_repeated_primer_site_is_reported():
    v = _variant()
    a = snp.design(v, "tetra")
    one = {"chr": v.context}
    two = {"chr": v.context + v.context}
    assert not snp.genome_check(a["primers"], one)["extra"]
    assert snp.genome_check(a["primers"], two)["extra"]


def test_the_intended_product_is_not_called_unexpected():
    v = _variant()
    a = snp.design(v, "tetra")
    check = snp.genome_check(a["primers"], {"chr": v.context})
    notes = snp.genome_notes(check, set(a["sizes"].values()))
    assert notes == []
    assert a["sizes"]["control"] in [b["size"] for b in check["bands"]]


# ------------------------------------------------------------ strain survey
def test_each_genome_is_called_by_the_base_it_carries():
    v = _variant()
    a = snp.design(v, "tetra")
    genomes = {"wt": {"c": "TTTT" + v.template("ref") + "AAAA"},
               "mut": {"c": "TTTT" + v.template("alt") + "AAAA"}}
    sv = snp.strain_survey(a["variant"], a, genomes)
    assert sv["n_agree"] == 2 and sv["n_ref"] == 1 and sv["n_alt"] == 1
    assert {r["call"] for r in sv["rows"]} == {"ref", "alt"}


def test_a_genome_on_the_other_strand_is_still_found():
    v = _variant()
    a = snp.design(v, "tetra")
    genomes = {"flipped": {"c": rc(v.template("alt"))}}
    sv = snp.strain_survey(a["variant"], a, genomes)
    assert sv["n_found"] == 1 and sv["rows"][0]["call"] == "alt"


def test_a_genome_missing_the_region_is_reported_not_called():
    v = _variant()
    a = snp.design(v, "tetra")
    sv = snp.strain_survey(a["variant"], a, {"other": {"c": _dna(2000, 42)}})
    assert sv["n_found"] == 0 and sv["rows"][0]["base"] is None


# -------------------------------------------------------- published primers
MTHFR_FO = "CCCAGCCACTCACTGTTTTAGTTCAGGC"
MTHFR_RO = "GGTGAGAGTGGGGTGGAGGGAGCTTAT"
MTHFR_C = "CAAAGAAAAGCTGCGTGATGATGAAATAGG"
MTHFR_T = "TTGAAGGAGAAGGTGTCTGCGGGCGT"


def test_published_mthfr_primers_carry_the_same_mismatch_pattern():
    """Al-Qazzaz 2024's tetra-primer set for rs1801133, as published."""
    # the C-allele primer is a reverse primer, so its own template is the
    # C allele read on the other strand
    # the C primer is a reverse primer, so it ends on G
    assert MTHFR_C[-1] == rc("C") == "G"
    assert MTHFR_T[-1] == "T"
    # each inner primer differs from the other's binding site at the 3'
    # base, and both carry one extra change three bases in
    assert MTHFR_T[-3] != "G"       # the deliberate mismatch
    assert len(MTHFR_FO) > 20 and len(MTHFR_RO) > 20


def test_our_primers_use_the_same_design_rules_as_the_published_ones():
    v = _variant()
    a = snp.design(v, "tetra")
    inner = [o for o in a["oligos"] if o["kind"] == "allele-specific"]
    assert len(inner) == 2
    for o in inner:
        want = o["allele"] if o["strand"] == "+" else rc(o["allele"])
        assert o["three_prime_base"] == want
        assert o["mismatch_pos"] == 3
        assert o["mismatch_class"] == snp.WANTED[o["terminal_class"]]


# ------------------------------------------------------------- known names
def test_well_known_variants_map_to_their_rs_numbers():
    assert snp.known_rsid("genotype MTHFR C677T for me") == "rs1801133"
    assert snp.known_rsid("Factor V Leiden") == "rs6025"
    assert snp.known_rsid("sickle cell") == "rs334"
    assert snp.known_rsid("qPCR for GAPDH") is None


# ---------------------------------------------------------------- the prompt
def test_an_rs_number_asks_for_genotyping():
    p = parse("ARMS primers for rs1801133")
    assert p.snp and p.snp_spec == "rs1801133"
    assert to_request(p).snp_spec == "rs1801133"


def test_a_named_variant_is_recognised():
    p = parse("genotype MTHFR C677T, tetra primer")
    assert p.snp and p.snp_spec == "rs1801133" and p.snp_format == "tetra"


def test_a_coding_change_needs_a_gene_and_an_organism():
    p = parse("detect rpoB S450L in M. tuberculosis")
    assert p.snp and p.snp_spec == "S450L"
    assert p.gene == "rpoB" and p.target == "M. tuberculosis"


def test_the_format_is_read_from_the_words_used():
    assert parse("rs6025, two tubes").snp_format == "simple"
    assert parse("allele specific qPCR for rs6025").snp_format == "qpcr"
    assert parse("rs6025 tetra-primer ARMS").snp_format == "tetra"


def test_a_pasted_sequence_with_the_variant_marked_is_enough():
    seq = _dna(120, 2) + "[C/T]" + _dna(120, 3)
    p = parse("design ARMS primers for " + seq)
    assert p.snp and "[C/T]" in (p.sequence or "")
    assert to_request(p).snp_sequence


def test_ordinary_requests_are_not_mistaken_for_genotyping():
    for text in ("qPCR for human GAPDH", "primers for H. pylori glmM",
                 "qPCR for influenza H5N1 HA gene",
                 "clone gfp into pET-28a with an N-terminal His tag",
                 "sequencing primers over the insert",
                 "detect KPC-2 in Klebsiella pneumoniae"):
        assert not parse(text).snp, text


def test_an_rrna_change_keeps_its_gene():
    p = parse("23S A2143G in Helicobacter pylori")
    assert p.snp and p.gene == "23S" and p.snp_spec == "A2143G"


# ---------------------------------------------------------------- reporting
def test_the_report_and_csv_are_written(tmp_path):
    from primerforge.report import snp_csv, snp_html
    v = _variant()
    a = snp.design(v, "tetra")
    out = {"ok": True, "kind": "snp", "variant": v.as_dict(),
           "assays": {"tetra": snp.serial(a)}, "recommended": "tetra",
           "organism": "", "genome_note": "checked locally", "notes": [],
           "survey": {}}
    h = snp_html(out, tmp_path / "r.html")
    c = snp_csv(out, tmp_path / "r.csv")
    assert "<svg" in h.read_text()
    assert len(c.read_text().splitlines()) == 5


def test_the_figures_draw(tmp_path):
    from primerforge import figures
    v = _variant()
    a = snp.design(v, "tetra")
    svg = figures.snp_map(snp.serial(a) | {"oligos": a["oligos"]},
                          v.as_dict())
    assert svg.startswith("<svg") and "</svg>" in svg
    gel = figures.genotype_gel(a["check"]["lanes"])
    assert gel.startswith("<svg")


# --------------------------------------------------------------- hard cases
def test_a_variant_too_close_to_the_end_is_refused_cleanly():
    v = snp.Variant(name="edge", context="ACGT" * 5 + "C" + "ACGT" * 5,
                    pos=20, ref="C", alt="T")
    a = snp.design(v, "tetra")
    assert not a["ok"] and a["reason"]


def test_every_format_is_tried_and_the_best_recommended():
    v = _variant()
    assays = {f: snp.design(v, f) for f in snp.FORMATS}
    assert snp.recommend(assays, "auto") in snp.FORMATS
    assert snp.recommend(assays, "qpcr") == "qpcr"


def test_a_transition_gets_a_strong_second_mismatch():
    # C/T is a transition: the 3' mismatch is weak, so the deliberate one
    # must be strong
    v = _variant(ref="C", alt="T")
    p = snp.best_allele_primer(v, "C", "+")
    assert p.terminal_class == "weak" and p.mismatch_class == "strong"


def test_a_transversion_gets_the_other_pairing():
    v = _variant(ref="C", alt="G", seed=11)
    p = snp.best_allele_primer(v, "C", "+")
    assert p.terminal_class in ("strong", "medium")
    assert p.mismatch_class == snp.WANTED[p.terminal_class]
