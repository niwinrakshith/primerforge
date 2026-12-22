"""Day 9: site-directed mutagenesis (offline)."""
import random
import re
from pathlib import Path

import pytest

from primerforge import mutate as mu
from primerforge.cloning import rc, translate
from primerforge.plasmid import read_plasmid
from primerforge.prompt import parse, to_request

DATA = Path(__file__).parent / "data"


def gfp_target():
    p = read_plasmid((DATA / "pET-28a-fuGFP.gb").read_text())
    return mu.target_from_plasmid(p, "fuGFP")


def pet_target():
    p = read_plasmid((DATA / "pET-28a.gb").read_text())
    return mu.target_from_plasmid(p)


def _dna(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def made_up_plasmid(seed=4, n=3000):
    """A circular sequence with one clean reading frame in it."""
    r = random.Random(seed)
    aa = "".join(r.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(240))
    cds = "ATG" + "".join(mu.best_codon(x, "e_coli") for x in aa) + "TAA"
    pad_a, pad_b = _dna(500, seed + 1), _dna(n - 500 - len(cds), seed + 2)
    seq = pad_a + cds + pad_b
    t = mu.Target(seq=seq, circular=True, name="made-up")
    t.cds_start, t.cds_end = len(pad_a), len(pad_a) + len(cds)
    t.cds_label = "test CDS"
    return t


# ------------------------------------------------------------ codon choice
def test_a_new_codon_is_the_one_nearest_what_is_there():
    # TTA (Leu) -> Ser: TCA is one base away, so it wins over the commoner AGC
    assert mu.codon_for("S", "e_coli", "TTA") == "TCA"
    # TTT (Phe) -> Leu: TTA and TTG are both one base away and equally
    # common in E. coli, so the choice only has to be one of them
    assert mu.codon_for("L", "e_coli", "TTT") in ("TTA", "TTG")
    assert mu.codon_for("L", "e_coli", "TTT") == mu.codon_for(
        "L", "e_coli", "TTT")                      # and always the same one


def test_with_no_codon_to_match_the_hosts_favourite_is_used():
    assert mu.best_codon("L", "e_coli") == "CTG"
    assert mu.best_codon("R", "e_coli") == "CGC"
    assert mu.best_codon("E", "human") == "GAG"


def test_each_host_table_covers_every_amino_acid():
    for host, table in mu.USAGE.items():
        got = set(table)
        want = set("ACDEFGHIKLMNPQRSTVWY*")
        assert want <= got, (host, want - got)
        for aa, codons in table.items():
            for codon in codons:
                assert mu.CODONS[codon] == aa, (host, aa, codon)


def test_host_names_are_recognised():
    assert mu.host_key("E. coli BL21") == "e_coli"
    assert mu.host_key("HEK293 cells") == "human"
    assert mu.host_key("S. cerevisiae") == "yeast"
    assert mu.host_key(None) == "e_coli"


# --------------------------------------------------------- reading the ask
def test_a_protein_change_is_checked_against_the_real_residue():
    t = gfp_target()
    e = mu.resolve_edit("T64S", t)[0]
    assert e.kind == "substitution" and e.protein["codon"] == 64
    with pytest.raises(mu.EditError) as x:
        mu.resolve_edit("K64R", t)
    assert "not K" in str(x.value)


def test_the_wrong_residue_is_refused_with_where_it_really_is():
    t = gfp_target()
    with pytest.raises(mu.EditError) as x:
        mu.resolve_edit("T70S", t)
    msg = str(x.value)
    assert "is Q, not T" in msg and "is at" in msg
    where = [int(n) for n in re.findall(r"\d+", msg.split("is at")[1])]
    prot = t.protein()
    assert where and all(prot[n - 1] == "T" for n in where)


def test_three_letter_names_are_understood():
    t = gfp_target()
    a = mu.resolve_edit("T64S", t)[0]
    b = mu.resolve_edit("Thr64Ser", t)[0]
    assert (a.start, a.end, a.new) == (b.start, b.end, b.new)


def test_a_residue_past_the_end_is_refused():
    t = gfp_target()
    with pytest.raises(mu.EditError):
        mu.resolve_edit("A900G", t)


def test_an_insertion_of_a_known_tag_is_in_frame():
    t = gfp_target()
    e = mu.resolve_edit("insert FLAG after residue 10", t)[0]
    assert e.kind == "insertion" and len(e.new) == 24
    assert translate(e.new) == "DYKDDDDK"


def test_residues_can_be_inserted_by_their_letters():
    t = gfp_target()
    e = mu.resolve_edit("insert GGSGGS after residue 20", t)[0]
    assert translate(e.new) == "GGSGGS"


def test_bases_can_be_inserted_as_written():
    t = gfp_target()
    e = mu.resolve_edit("insert ATGGCC at 300", t)[0]
    assert e.new == "ATGGCC" and e.start == 300


def test_an_insertion_too_long_for_an_oligo_is_refused():
    t = gfp_target()
    with pytest.raises(mu.EditError):
        mu.resolve_edit("insert " + "A" * 150 + " at 300", t)


def test_a_deletion_by_residue_lands_on_codon_boundaries():
    t = gfp_target()
    e = mu.resolve_edit("delete residues 100-110", t)[0]
    assert e.kind == "deletion" and len(e.old) == 33
    assert (e.start - t.cds_start) % 3 == 0


def test_a_deletion_by_base_is_taken_literally():
    t = gfp_target()
    e = mu.resolve_edit("delete bases 300-320", t)[0]
    assert e.start == 299 and e.end == 320 and len(e.old) == 21


def test_a_truncation_puts_in_a_stop_codon():
    t = gfp_target()
    e = mu.resolve_edit("truncate at 230", t)[0]
    assert e.new in mu.STOPS and e.protein["mut_aa"] == "*"


def test_an_alanine_scan_makes_one_edit_per_residue():
    t = gfp_target()
    edits = mu.resolve_edit("alanine scan of residues 40 to 48", t)
    assert 1 <= len(edits) <= 9
    assert all(e.protein["mut_aa"] == "A" for e in edits)


def test_an_enormous_scan_is_refused():
    t = gfp_target()
    with pytest.raises(mu.EditError):
        mu.resolve_edit("alanine scan of residues 1 to 200", t)


def test_nonsense_is_refused_with_examples():
    t = gfp_target()
    with pytest.raises(mu.EditError) as x:
        mu.resolve_edit("make it better", t)
    assert "S450L" in str(x.value)


# ------------------------------------------------------- the Agilent rules
def test_agilent_tm_matches_the_published_formula():
    seq = "GC" * 15                      # 30 nt, 100% GC
    assert mu.agilent_tm(seq) == round(81.5 + 0.41 * 100 - 675 / 30, 1)
    one = mu.agilent_tm("ATGC" * 8, 1)   # 32 nt, 50% GC, one mismatch
    assert one == round(81.5 + 0.41 * 50 - 675 / 32 - 100 / 32, 1)


def test_only_inserted_bases_shorten_n():
    """Agilent drop the inserted bases from N because they are in the
    primer but not the template; a deletion primer is template throughout."""
    seq = "ATGC" * 10
    assert mu.agilent_tm(seq, 0, 0) > mu.agilent_tm(seq, 0, 8)
    assert mu.agilent_tm(seq, 0, 0) == round(
        81.5 + 0.41 * gc_of(seq) - 675 / 40, 1)


def gc_of(s):
    return 100.0 * sum(1 for c in s if c in "GC") / len(s)


def test_overlapping_primers_are_exact_complements():
    t = gfp_target()
    e = mu.resolve_edit("T64S", t)[0]
    d = mu.quikchange_design(t, e)
    f, r = d["primers"]
    assert rc(f.seq) == r.seq
    assert mu.QC_LEN[0] <= len(f.seq) <= mu.QC_LEN_MAX


def test_the_change_sits_in_the_middle_with_correct_bases_either_side():
    t = gfp_target()
    e = mu.resolve_edit("T64S", t)[0]
    d = mu.quikchange_design(t, e)
    left, right = d["flanks"]
    assert left >= mu.QC_FLANK_MIN and right >= mu.QC_FLANK_MIN
    f = d["primers"][0]
    assert f.seq[:left] == t.seq[e.start - left:e.start]
    assert f.seq[len(f.seq) - right:] == t.seq[e.end:e.end + right]


# ------------------------------------------------------------ the Q5 rules
def test_back_to_back_primers_do_not_overlap():
    """If the two primers shared any template, or left a gap, the circle
    they close would not come out the length of the plasmid."""
    t = gfp_target()
    for spec in ("T64S", "delete residues 100-110",
                 "insert FLAG after residue 10"):
        e = mu.resolve_edit(spec, t)[0]
        d = mu.q5_design(t, e)
        got = mu.amplify(t, d["primers"])
        assert got["ok"], spec
        assert len(got["circle"]) == len(t.seq) + e.size, spec


def test_every_3_prime_end_has_enough_matching_sequence():
    t = gfp_target()
    for spec in ("T64S", "insert FLAG after residue 10",
                 "delete residues 100-110"):
        for e in mu.resolve_edit(spec, t):
            d = mu.q5_design(t, e)
            for o in d["primers"]:
                assert len(o.anneal) >= mu.ANNEAL_MIN, (spec, o.name)
                assert o.seq.endswith(o.anneal)


def test_a_short_insertion_rides_on_one_primer():
    t = gfp_target()
    e = mu.resolve_edit("insert ATGGCC at 300", t)[0]
    d = mu.q5_design(t, e)
    tails = [len(o.tail) for o in d["primers"]]
    assert sorted(tails) == [0, 6]


def test_a_long_insertion_is_split_over_both_primers():
    t = gfp_target()
    e = mu.resolve_edit("insert FLAG after residue 10", t)[0]
    d = mu.q5_design(t, e)
    tails = sorted(len(o.tail) for o in d["primers"])
    assert sum(tails) == 24 and min(tails) > 0


def test_a_deletion_uses_two_plain_primers():
    t = gfp_target()
    e = mu.resolve_edit("delete residues 100-110", t)[0]
    d = mu.q5_design(t, e)
    assert all(o.tail == "" for o in d["primers"])
    assert all(o.role == "flanking" for o in d["primers"])


# ------------------------------------------------- what actually comes out
@pytest.mark.parametrize("spec", [
    "T64S", "truncate at 230", "insert FLAG after residue 10",
    "insert GGSGGS after residue 20", "delete residues 100-110",
    "insert ATGGCC at 300", "delete bases 300-320",
])
def test_the_product_closes_to_exactly_the_plasmid_asked_for(spec):
    t = gfp_target()
    for e in mu.resolve_edit(spec, t):
        d = mu.design_one(t, e, "q5")
        assert d["ok"], d.get("reason")
        assert d["check"]["same_molecule"], spec
        assert d["check"]["problems"] == [], (spec, d["check"]["problems"])


def test_the_mutant_plasmid_carries_the_change_and_nothing_else():
    t = gfp_target()
    e = mu.resolve_edit("T64S", t)[0]
    d = mu.design_one(t, e, "q5")
    mutant = d["check"]["mutant"]
    assert len(mutant) == len(t.seq)
    diffs = [i for i, (a, b) in enumerate(zip(t.seq, mutant)) if a != b]
    assert all(e.start <= i < e.end for i in diffs)


def test_the_protein_changes_by_one_residue_only():
    t = gfp_target()
    d = mu.design_one(t, mu.resolve_edit("T64S", t)[0], "q5")
    prot = d["check"]["protein"]
    assert prot["changes"] == [(64, "T", "S")]
    assert prot["length_before"] == prot["length_after"]


def test_an_in_frame_insertion_lengthens_the_protein():
    t = gfp_target()
    d = mu.design_one(t, mu.resolve_edit("insert FLAG after residue 10",
                                         t)[0], "q5")
    prot = d["check"]["protein"]
    assert prot["length_after"] == prot["length_before"] + 8
    assert "DYKDDDDK" in prot["after"]


def test_the_natural_stop_codon_is_not_called_a_new_one():
    t = gfp_target()
    d = mu.design_one(t, mu.resolve_edit("insert FLAG after residue 10",
                                         t)[0], "q5")
    assert not any("stop codon appears" in x
                   for x in d["check"]["problems"])


def test_a_frame_shifting_insertion_is_caught():
    t = gfp_target()
    e = mu.resolve_edit("insert ATGG at 5200", t)[0]
    e.start = e.end = t.cds_start + 30          # put it inside the CDS
    d = mu.design_one(t, e, "q5")
    assert any("reading frame shifts" in x for x in d["check"]["problems"])


def test_a_change_outside_the_coding_sequence_leaves_the_protein_alone():
    t = gfp_target()
    e = mu.resolve_edit("delete bases 100-130", t)[0]
    d = mu.design_one(t, e, "q5")
    assert any("outside the coding sequence" in x
               for x in d["check"]["notes"])


def test_both_layouts_reach_the_same_mutant():
    t = gfp_target()
    e = mu.resolve_edit("T64S", t)[0]
    a = mu.design_one(t, e, "q5")
    b = mu.design_one(t, e, "quikchange")
    assert a["check"]["mutant"] == b["check"]["mutant"]
    assert a["check"]["ok"] and b["check"]["ok"]


def test_many_substitutions_round_trip(subtests=None):
    """Every third codon of a made-up gene, changed to alanine."""
    t = made_up_plasmid()
    prot = t.protein()
    done = 0
    for n in range(2, 60, 3):
        if prot[n - 1] == "A":
            continue
        e = mu._protein_edit(t, prot[n - 1], n, "A", "e_coli")
        d = mu.design_one(t, e, "q5", screen=False)
        assert d["ok"] and d["check"]["ok"], (n, d.get("reason"),
                                              d.get("check", {}).get(
                                                  "problems"))
        assert d["check"]["protein"]["changes"] == [(n, prot[n - 1], "A")]
        done += 1
    assert done >= 15


def test_a_primer_with_a_second_site_is_reported():
    t = made_up_plasmid()
    e = mu._protein_edit(t, t.protein()[29], 30, "A", "e_coli")
    d = mu.q5_design(t, e)
    f = d["primers"][0]
    doubled = mu.Target(seq=t.seq + f.anneal + "ACGT", circular=True,
                        name="x")
    doubled.cds_start, doubled.cds_end = t.cds_start, t.cds_end
    out = mu.verify(doubled, e, d["primers"])
    assert any("matches" in x and "places" in x for x in out["problems"])


# ------------------------------------------------------------- screening
def test_a_new_cut_site_is_noticed():
    from primerforge import enzymes as ez
    t = made_up_plasmid(seed=9)
    before = t.seq
    enz = next(e for e in (ez.get(n) for n in ez.ENZYMES)
               if e and not e.type_iis and not ez.sites(before, e, True))
    after = before[:1000] + enz.site + before[1000 + len(enz.site):]
    d = mu.digest_change(before, after, True)
    assert any(r["enzyme"] == enz.name and r["after"] >= 1
               for r in d["gained"])
    assert enz.name in d["clean"]


def test_a_lost_cut_site_is_noticed():
    from primerforge import enzymes as ez
    t = made_up_plasmid(seed=9)
    enz = next(e for e in (ez.get(n) for n in ez.ENZYMES)
               if e and not e.type_iis and not ez.sites(t.seq, e, True))
    before = t.seq[:1000] + enz.site + t.seq[1000 + len(enz.site):]
    d = mu.digest_change(before, t.seq, True)
    assert any(r["enzyme"] == enz.name for r in d["lost"])


def test_silent_screening_options_do_not_touch_the_protein():
    t = gfp_target()
    e = mu.resolve_edit("T64S", t)[0]
    opts = mu.silent_screen_options(t, e)
    base = e.apply(t.seq)
    for o in opts[:3]:
        a, b = t.codon_bounds(o["codon"])
        trial = base[:a] + (rc(o["to"]) if t.cds_strand == "-" else o["to"]) \
            + base[b:]
        assert translate(trial[t.cds_start:t.cds_end]) == \
            translate(base[t.cds_start:t.cds_end])


# ------------------------------------------------------------- the protocol
def test_the_q5_protocol_mentions_dpni_and_the_ligation_step():
    t = gfp_target()
    d = mu.design_one(t, mu.resolve_edit("T64S", t)[0], "q5")
    text = " ".join(d["protocol"]).lower()
    assert "dpni" in text and "kld" in text and "tm" in text


def test_the_quikchange_protocol_says_the_amplification_is_linear():
    t = gfp_target()
    d = mu.design_one(t, mu.resolve_edit("T64S", t)[0], "quikchange")
    text = " ".join(d["protocol"]).lower()
    assert "dpni" in text and "line" in text


# --------------------------------------------------------- no annotation
def test_a_reading_frame_is_found_when_the_file_has_none():
    p = read_plasmid((DATA / "pUC19_L09137.gb").read_text())
    t = mu.target_from_sequence(p["seq"], True, "pUC19")
    assert t.has_cds and len(t.protein()) > 250
    assert t.protein().startswith("MSIQHFRVALIPFFAAFCLPVFA")   # TEM-1


def test_the_found_frame_can_be_mutated():
    p = read_plasmid((DATA / "pUC19_L09137.gb").read_text())
    t = mu.target_from_sequence(p["seq"], True, "pUC19")
    d = mu.design_one(t, mu.resolve_edit("E102K", t)[0], "q5")
    assert d["ok"] and d["check"]["ok"]


def test_orfs_are_found_on_both_strands():
    body = "ATG" + "".join(mu.best_codon(x, "e_coli")
                           for x in "MKVLAWEDRTYIPQNSHGF" * 6) + "TAA"
    seq = _dna(400, 3) + rc(body) + _dna(400, 5)
    orfs = mu.find_orfs(seq, False, 60)
    minus = [o for o in orfs if o["strand"] == "-"]
    assert minus and any(o["residues"] == 115 for o in minus), \
        [(o["strand"], o["residues"]) for o in orfs]


# ---------------------------------------------------------------- prompt
def test_mutagenesis_is_recognised():
    p = parse("site-directed mutagenesis S450L in my plasmid")
    assert p.mutate and p.mutate_spec == "S450L"
    assert to_request(p).mutate_spec == "S450L"


def test_an_edit_written_out_needs_no_other_word():
    for text, want in (("insert a FLAG tag after residue 5", "insert"),
                       ("delete residues 100-120 from my construct",
                        "delete"),
                       ("truncate at 230", "truncate")):
        p = parse(text)
        assert p.mutate and want in (p.mutate_spec or ""), text


def test_the_layout_is_read_from_the_words_used():
    assert parse("QuikChange primers for E104K").mutate_method == "quikchange"
    assert parse("Q5 mutagenesis of T64S").mutate_method == "q5"


def test_the_host_is_read_for_codon_choice():
    p = parse("mutate T64S, human codons")
    assert p.mutate and p.host and mu.host_key(p.host) == "human"


def test_making_a_change_is_not_confused_with_detecting_one():
    assert parse("detect rpoB S450L in M. tuberculosis").snp
    assert not parse("detect rpoB S450L in M. tuberculosis").mutate
    assert parse("ARMS primers for rs1801133").snp


def test_cloning_and_walks_are_left_alone():
    for text in ("clone gfp into pET-28a with an N-terminal His tag",
                 "sequencing primers to cover my whole plasmid",
                 "colony PCR to check my insert in pET-28a",
                 "qPCR for human GAPDH"):
        assert not parse(text).mutate, text


# --------------------------------------------------------------- reporting
def test_the_report_and_csv_are_written(tmp_path):
    from primerforge.report import mutate_csv, mutate_html
    t = gfp_target()
    e = mu.resolve_edit("T64S", t)[0]
    d = mu.design_one(t, e, "q5")
    out = {"ok": True, "kind": "mutate", "notes": [],
           "plasmid": {"name": "p", "length": len(t.seq), "circular": True,
                       "cds": t.cds_label, "residues": len(t.protein())},
           "results": [{"label": e.label, "edit": e.as_dict(),
                        "by_method": {"q5": d}, "recommended": "q5"}]}
    h = mutate_html(out, tmp_path / "m.html")
    c = mutate_csv(out, tmp_path / "m.csv")
    assert "<svg" in h.read_text() and "DpnI" in h.read_text()
    assert len(c.read_text().splitlines()) == 3


def test_the_map_draws():
    from primerforge import figures
    t = gfp_target()
    e = mu.resolve_edit("insert FLAG after residue 10", t)[0]
    d = mu.design_one(t, e, "q5")
    svg = figures.mutate_map(d, e.as_dict())
    assert svg.startswith("<svg") and "</svg>" in svg


# ------------------------------------------------------------- hard cases
def test_an_edit_over_the_origin_still_works():
    t = made_up_plasmid(seed=11)
    e = mu.Edit(kind="substitution", start=1, end=2,
                new="A" if t.seq[1] != "A" else "C", old=t.seq[1],
                label="origin edit")
    d = mu.design_one(t, e, "q5", screen=False)
    assert d["ok"] and d["check"]["same_molecule"]


def test_a_deletion_of_half_the_plasmid_is_refused():
    t = made_up_plasmid()
    with pytest.raises(mu.EditError):
        mu.resolve_edit(f"delete bases 1-{len(t.seq) // 2 + 10}", t)


def test_a_silent_change_is_called_silent():
    t = made_up_plasmid(seed=13)
    a, b = t.codon_bounds(40)
    old = t.seq[a:b]
    alt = next(c for c in mu.synonyms(old))
    e = mu.Edit(kind="substitution", start=a, end=b, new=alt, old=old,
                label="silent")
    d = mu.design_one(t, e, "q5", screen=False)
    assert any("silent" in x for x in d["check"]["notes"])


def test_the_two_layouts_are_both_offered():
    t = gfp_target()
    out = mu.design(t, mu.resolve_edit("T64S", t), "q5")
    r = out["results"][0]
    assert set(r["by_method"]) == {"q5", "quikchange"}
    assert r["recommended"] in mu.METHODS


# ================================================================ published
# Agilent ship a control with the QuikChange kit: pWhitescript carries a
# TAA stop where beta-galactosidase should have the glutamine codon CAA at
# residue 9, and the two control primers put the CAA back. Both primers
# are given in the manual, so they can be run through this code as written.
AGILENT_1 = "CCATGATTACGCCAAGCGCGCAATTAACCCTCAC"
AGILENT_2 = "GTGAGGGTTAATTGCGCGCTTGGCGTAATCATGG"
AGILENT_MISMATCH = 13           # 1-based: the C that replaces the T


def whitescript_region():
    """A template carrying the control's target: the primer's own sequence
    with the one changed base put back to what pWhitescript has."""
    i = AGILENT_MISMATCH - 1
    region = AGILENT_1[:i] + "T" + AGILENT_1[i + 1:]
    assert region[i:i + 3] == "TAA"             # the stop that is there
    assert AGILENT_1[i:i + 3] == "CAA"          # the codon being put back
    return _dna(900, 21) + region + _dna(900, 22)


def test_the_agilent_control_primers_are_a_complementary_pair():
    assert rc(AGILENT_1) == AGILENT_2
    assert len(AGILENT_1) == len(AGILENT_2) == 34


def test_the_agilent_control_primers_meet_their_own_published_rules():
    assert mu.QC_LEN[0] <= len(AGILENT_1) <= mu.QC_LEN[1]
    assert mu.agilent_tm(AGILENT_1, 1) >= mu.QC_TM_MIN
    left = AGILENT_MISMATCH - 1
    right = len(AGILENT_1) - AGILENT_MISMATCH
    assert left >= mu.QC_FLANK_MIN and right >= mu.QC_FLANK_MIN


def test_our_checker_accepts_the_agilent_control_primers():
    seq = whitescript_region()
    t = mu.Target(seq=seq, circular=True, name="pWhitescript-like")
    at = seq.find("TAA", 900)
    e = mu.Edit(kind="substitution", start=at, end=at + 1, new="C", old="T",
                label="TAA>CAA")
    f = mu._make("ctrl-F", AGILENT_1, "+", AGILENT_1[AGILENT_MISMATCH:],
                 AGILENT_1[:AGILENT_MISMATCH])
    r = mu._make("ctrl-R", AGILENT_2, "-", rc(AGILENT_1[:AGILENT_MISMATCH - 1]),
                 rc(AGILENT_1[AGILENT_MISMATCH - 1:]))
    out = mu.verify_overlap(t, e, [f, r])
    assert out["ok"], out["problems"]
    assert out["mutant"][at:at + 3] == "CAA"


def test_our_own_design_for_that_change_follows_the_same_shape():
    seq = whitescript_region()
    t = mu.Target(seq=seq, circular=True, name="pWhitescript-like")
    at = seq.find("TAA", 900)
    e = mu.Edit(kind="substitution", start=at, end=at + 1, new="C", old="T",
                label="TAA>CAA")
    d = mu.quikchange_design(t, e)
    assert d["ok"]
    f = d["primers"][0]
    left, right = d["flanks"]
    assert mu.QC_LEN[0] <= len(f.seq) <= mu.QC_LEN_MAX
    assert left >= mu.QC_FLANK_MIN and right >= mu.QC_FLANK_MIN
    assert f.seq[left] == "C"                   # the change itself
    assert d["agilent_tm"] >= mu.QC_TM_MIN
    # and the same change by the other layout reaches the same plasmid
    q5 = mu.design_one(t, e, "q5", screen=False)
    assert q5["check"]["mutant"][at:at + 3] == "CAA"
