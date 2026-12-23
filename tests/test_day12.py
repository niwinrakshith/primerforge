"""Day 12: order sheets and bench protocols (offline)."""
import csv
from pathlib import Path

import pytest

from primerforge import mutate as mu, order, report
from primerforge.plasmid import read_plasmid

DATA = Path(__file__).parent / "data"


def primers(n=2, length=20, tm=60.0):
    return [order.Oligo(name=f"p{i}", seq="ACGT" * (length // 4),
                        tm=tm + i) for i in range(n)]


def probe(length=24):
    return order.Oligo(name="probe", seq="ACGT" * (length // 4),
                       role="probe", tm=68.0)


def mutate_run():
    p = read_plasmid((DATA / "pET-28a-fuGFP.gb").read_text())
    t = mu.target_from_plasmid(p, "fuGFP")
    e = mu.resolve_edit("T64S", t)[0]
    d = mu.design_one(t, e, "q5")
    return {"ok": True, "kind": "mutate", "notes": [], "run_dir": "runs/x",
            "plasmid": {"name": p["name"], "length": len(t.seq),
                        "circular": True, "cds": t.cds_label,
                        "residues": len(t.protein())},
            "results": [{"label": e.label, "edit": e.as_dict(),
                         "by_method": {"q5": d}, "recommended": "q5"}]}


# ------------------------------------------------------- scale and purity
def test_a_probe_is_never_ordered_unpurified():
    o = probe()
    order.label_probes([o])
    assert order.pick_purification(o) == "HPLC"


def test_a_plain_primer_is_desalted():
    assert order.pick_purification(primers(1)[0]) == "STD"


def test_a_long_oligo_is_purified_even_without_a_dye():
    assert order.pick_purification(order.Oligo("x", "A" * 50)) == "HPLC"
    assert order.pick_purification(order.Oligo("x", "A" * 70)) == "PAGE"


def test_the_scale_covers_the_work_asked_for():
    o = primers(1)[0]
    assert order.pick_scale(o, 10) == "25nm"
    big = order.pick_scale(o, 10000)
    assert order.SCALES[big]["yield_nmol"] >= order.SCALES["25nm"][
        "yield_nmol"]


def test_a_very_long_oligo_is_not_offered_at_the_smallest_scale():
    long_one = order.Oligo("x", "A" * 75)
    assert order.SCALES[order.pick_scale(long_one)]["max_len"] >= 75


def test_two_probes_in_one_tube_get_different_reporters():
    a, b = probe(), probe()
    a.name, b.name = "pA", "pB"
    order.label_probes([a, b])
    assert a.five_prime != b.five_prime
    assert a.channel != b.channel
    assert a.three_prime and b.three_prime


def test_a_single_probe_gets_fam():
    o = probe()
    order.label_probes([o])
    assert o.five_prime == "FAM" and o.three_prime == "BHQ1"


def test_modifications_are_written_into_the_sequence_for_ordering():
    o = probe()
    order.label_probes([o])
    assert o.ordered_sequence.startswith("/5FAM/")
    assert o.ordered_sequence.endswith("/3BHQ1/")
    assert o.seq in o.ordered_sequence


def test_a_degenerate_oligo_is_flagged_as_a_mix():
    o = order.Oligo("d", "ACGTRYACGTACGTACGTAC")
    order.dress([o])
    assert o.degenerate and "mixed base" in o.note


def test_inosine_is_not_called_a_mixture():
    o = order.Oligo("d", "ACGTIACGTACGTACGTACG")
    order.dress([o])
    assert "not a mixture" in o.note


# ------------------------------------------------------------- the sheet
def test_each_supplier_gets_its_own_columns():
    os_ = order.dress(primers(2) + [probe()])
    order.label_probes(os_)
    heads = {}
    for name in order.SUPPLIERS:
        head, rows = order.sheet(os_, name)
        heads[name] = head
        assert len(rows) == 3
        assert all(len(r) == len(head) for r in rows)
    assert heads["idt"] != heads["sigma"] != heads["eurofins"]


def test_the_idt_sheet_carries_modifications_inside_the_sequence():
    os_ = order.label_probes(order.dress([probe()]))
    head, rows = order.sheet(os_, "idt")
    assert head == ["Name", "Sequence", "Scale", "Purification"]
    assert "/5FAM/" in rows[0][1]


def test_sigma_keeps_modifications_in_their_own_columns():
    os_ = order.label_probes(order.dress([probe()]))
    head, rows = order.sheet(os_, "sigma")
    row = dict(zip(head, rows[0]))
    assert row["5' Modification"] == "FAM"
    assert "/5FAM/" not in row["Sequence (5'-3')"]


def test_an_unknown_supplier_falls_back_rather_than_failing():
    head, rows = order.sheet(order.dress(primers(1)), "nonsense")
    assert head and rows


def test_the_sheet_is_written_as_proper_csv(tmp_path):
    os_ = order.label_probes(order.dress(primers(2) + [probe()]))
    p = order.write_sheet(os_, tmp_path / "o.csv", "idt")
    rows = list(csv.reader(p.open()))
    assert len(rows) == 4 and len(rows[0]) == 4


# -------------------------------------------------------- the arithmetic
def test_resuspension_volume_is_the_yield_over_the_stock():
    o = order.Oligo("x", "A" * 20, scale="25nm")
    got = order.resuspend(o)
    # 8 nmol to 100 uM is 80 ul: 8 nmol / 80 ul = 0.1 nmol/ul = 100 uM
    assert got["buffer_uL"] == 80
    assert got["assume_nmol"] * 1000 / got["buffer_uL"] == \
        pytest.approx(100.0)


def test_a_different_stock_changes_the_volume_in_proportion():
    o = order.Oligo("x", "A" * 20, scale="100nm")
    assert order.resuspend(o, 100.0)["buffer_uL"] == 250
    assert order.resuspend(o, 50.0)["buffer_uL"] == 500


def test_the_working_dilution_adds_up():
    d = order.dilution(100.0, 10.0, 100.0)
    assert d["stock_uL"] + d["water_uL"] == 100.0
    assert d["stock_uL"] == 10.0


def test_the_master_mix_fills_the_reaction_exactly():
    os_ = order.label_probes(order.dress(primers(2) + [probe()]))
    m = order.mix(os_, 10, "qpcr")
    per = sum(r["per_reaction_uL"] for r in m["rows"]) + m["template_uL"]
    assert per == pytest.approx(m["volume_uL"], abs=0.01)
    assert m["mix_per_reaction_uL"] == pytest.approx(
        m["volume_uL"] - m["template_uL"], abs=0.01)


def test_the_mix_is_made_with_extra_for_pipetting():
    os_ = order.dress(primers(2))
    m = order.mix(os_, 10, "conventional")
    for r in m["rows"]:
        assert r["mix_uL"] == pytest.approx(r["per_reaction_uL"] * 11,
                                            abs=0.05)


def test_primer_volume_follows_the_concentration_wanted():
    os_ = order.dress(primers(1))
    m = order.mix(os_, 1, "qpcr")          # 0.4 uM in 20 ul from 10 uM
    row = next(r for r in m["rows"] if r["component"].startswith("p0"))
    assert row["per_reaction_uL"] == pytest.approx(0.8)


def test_a_probe_goes_in_at_half_the_primer_concentration():
    os_ = order.label_probes(order.dress(primers(2) + [probe()]))
    m = order.mix(os_, 1, "qpcr")
    pr = next(r for r in m["rows"] if r["component"].startswith("probe"))
    fw = next(r for r in m["rows"] if r["component"].startswith("p0"))
    assert pr["per_reaction_uL"] == pytest.approx(fw["per_reaction_uL"] / 2)


def test_no_probe_is_added_to_a_sybr_mix():
    os_ = order.label_probes(order.dress(primers(2) + [probe()]))
    m = order.mix(os_, 5, "sybr")
    assert not any("probe" in r["component"] for r in m["rows"])


def test_water_never_goes_negative():
    many = order.dress(primers(8))
    m = order.mix(many, 5, "qpcr")
    assert all(r["per_reaction_uL"] >= 0 for r in m["rows"])


# ------------------------------------------------------------- the cycling
def test_the_annealing_temperature_follows_the_lower_primer():
    os_ = [order.Oligo("a", "A" * 20, tm=58.0),
           order.Oligo("b", "A" * 20, tm=64.0)]
    assert order.anneal_temp(os_)["ta"] == 53          # 58 - 5
    assert order.anneal_temp(os_, "q5")["ta"] == 61    # 58 + 3


def test_a_probe_does_not_set_the_annealing_temperature():
    os_ = [order.Oligo("a", "A" * 20, tm=60.0),
           order.Oligo("p", "A" * 24, role="probe", tm=70.0)]
    assert order.anneal_temp(os_)["lowest_tm"] == 60.0


def test_without_any_tm_it_says_so_rather_than_guessing():
    got = order.anneal_temp([order.Oligo("a", "A" * 20)])
    assert not got["ok"] and "yourself" in got["note"]


def test_extension_time_follows_the_product_length():
    assert order.extension_seconds(500, "taq") == 30
    assert order.extension_seconds(3000, "taq") == 180
    assert order.extension_seconds(3000, "q5") == 90
    assert order.extension_seconds(50, "taq") >= 30     # a floor


def test_a_qpcr_programme_is_two_step_and_a_pcr_is_three():
    q = order.cycling("qpcr", 60, 120)
    c = order.cycling("conventional", 58, 500)
    assert any("anneal and extend" in s["step"] for s in q)
    assert {"denature", "anneal", "extend"} <= {s["step"] for s in c}


def test_a_sybr_run_ends_with_a_melt_curve():
    assert any("melt" in s["step"]
               for s in order.cycling("sybr", 60, 120))


def test_the_programme_carries_the_annealing_temperature_through():
    c = order.cycling("conventional", 57, 500)
    assert any("57 C" == s["temp"] for s in c)


# --------------------------------------------------------- the whole thing
def test_a_run_gets_everything_it_needs_to_be_ordered_and_run():
    pr = order.protocol(mutate_run(), 8)
    assert pr["recipe"] == "highfidelity"
    assert len(pr["oligos"]) == 2
    assert pr["mix"]["reactions"] == 8
    assert pr["cycling"] and pr["steps"] and pr["controls"]
    assert pr["order_header"] and pr["order_rows"]


def test_the_reaction_is_chosen_from_what_the_design_is_for():
    assert order.recipe_for({"kind": "mutate"}) == "highfidelity"
    assert order.recipe_for({"kind": "snp",
                             "recommended": "qpcr"}) == "qpcr"
    assert order.recipe_for({"kind": "snp",
                             "recommended": "tetra"}) == "conventional"
    assert order.recipe_for({"mode": "SYBR qPCR"}) == "sybr"
    assert order.recipe_for({"mode": "conventional"}) == "conventional"


def test_a_sequencing_walk_gets_no_master_mix():
    out = {"ok": True, "kind": "walk", "walk": {"forward": [
        {"name": "s1", "seq": "ACGTACGTACGTACGTACGT", "source": "designed",
         "tm": 58.0}], "reverse": []}}
    pr = order.protocol(out, 10)
    assert pr["mix"] is None and pr["cycling"] == []
    assert "own sequencing reaction" in pr["steps"][0]


def test_a_universal_primer_already_on_the_shelf_is_not_ordered():
    out = {"ok": True, "kind": "walk", "walk": {"forward": [
        {"name": "T7", "seq": "TAATACGACTCACTATAGGG",
         "source": "standard primer on the vector"},
        {"name": "s1", "seq": "ACGTACGTACGTACGTACGT",
         "source": "designed"}], "reverse": []}}
    names = [o.name for o in order.collect(out)]
    assert names == ["s1"]


def test_two_tube_genotyping_does_not_pool_the_allele_primers():
    out = {"ok": True, "kind": "snp", "recommended": "simple",
           "assays": {"simple": {
               "oligos": [{"name": "A-F", "seq": "ACGT" * 5,
                           "kind": "allele-specific"},
                          {"name": "B-F", "seq": "TGCA" * 5,
                           "kind": "allele-specific"},
                          {"name": "common-R", "seq": "GGCC" * 5,
                           "kind": "common"}],
               "tubes": [{"allele": "C", "primers": ["A-F", "common-R"],
                          "size": 200},
                         {"allele": "T", "primers": ["B-F", "common-R"],
                          "size": 200}],
               "sizes": {"ref": 200, "alt": 200}}}}
    pr = order.protocol(out, 10)
    assert pr["mix_note"] and "never share a mix" in pr["mix_note"]
    assert len(pr["tubes"]) == 2


def test_an_oligo_with_no_recorded_tm_gets_one_from_its_sequence():
    o = order.Oligo("x", "GTGYCAGCMGCCGCGGTAA")
    order.dress([o])
    assert 45 < o.tm < 75


def test_the_same_oligo_is_not_ordered_twice():
    out = {"ok": True, "kind": "snp", "recommended": "tetra",
           "assays": {"tetra": {"oligos": [
               {"name": "a", "seq": "ACGT" * 5, "kind": "outer"},
               {"name": "b", "seq": "ACGT" * 5, "kind": "outer"}]}}}
    assert len(order.collect(out)) == 1


def test_a_run_that_made_nothing_has_nothing_to_order():
    assert order.collect({"ok": False, "kind": "snp"}) == []
    pr = order.protocol({"ok": False, "kind": "snp"}, 10)
    assert pr["oligos"] == [] and pr["mix"] is None


# ------------------------------------------------------------- the report
def test_the_report_carries_the_order_and_the_protocol(tmp_path):
    out = mutate_run()
    out["protocol"] = order.protocol(out, 8, supplier="sigma")
    doc = report.mutate_html(out, tmp_path / "r.html").read_text()
    for must in ("What to order", "Sigma", "Master mix", "Cycling",
                 "Controls", "When the tubes arrive"):
        assert must in doc, must


def test_the_order_sheet_is_written_beside_the_report(tmp_path):
    out = mutate_run()
    out["protocol"] = order.protocol(out, 8)
    paths = report.write_report(out, tmp_path, "r")
    assert "order" in paths and paths["order"].exists()
    rows = list(csv.reader(paths["order"].open()))
    assert rows[0] == ["Name", "Sequence", "Scale", "Purification"]
    assert len(rows) == 3


def test_a_report_without_oligos_has_no_order_section(tmp_path):
    doc = report.shell_auto("<p>x</p>", {"kind": "design"})
    assert "What to order" not in doc


def test_the_order_section_prints_on_its_own_page():
    out = mutate_run()
    out["protocol"] = order.protocol(out, 8)
    doc = report.shell_auto("<p>x</p>", out)
    assert 'class=pagebreak>What to order' in doc
