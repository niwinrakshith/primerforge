"""Panel and multiplex checks. Offline: thermodynamics only, no network."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from primerforge import panel


def A(name, f, r, p=None, amp=120, tf=60.0, tr=60.0):
    return panel.Assay(name=name, forward=f, reverse=r, probe=p,
                       amplicon_len=amp, tm_f=tf, tm_r=tr)


REAL_F = "ACCAGTGACTATGAATAACGATG"
REAL_R = "AAAAATCCAAAATCCTCACTTGC"
REAL_P = "GCTGTGGATTTTGCTAGTGAGGTTGC"
STICKY_A = "GGGGGGGGGGCCCCCCCCCC"
STICKY_B = "GGGGGGGGGGCCCCCCCCCC"


def test_dimer_detects_self_complementary_pair():
    d = panel.dimer(STICKY_A, STICKY_B)
    assert d["found"]
    assert d["tm"] > 50, "a fully complementary pair must show a high dimer Tm"
    assert d["dg"] < -15


def test_dimer_clears_a_real_primer_pair():
    d = panel.dimer(REAL_F, REAL_R)
    assert d["dg"] is None or d["dg"] > -9.0


def test_cross_check_counts_every_pair():
    """n oligos means n(n-1)/2 pairs. Two assays with probes is 6 oligos,
    15 pairs — the number a person would otherwise check by hand."""
    assays = [A("one", REAL_F, REAL_R, REAL_P),
              A("two", REAL_F[::-1], REAL_R[::-1], REAL_P[::-1])]
    cc = panel.cross_check(assays)
    assert cc["n_oligos"] == 6
    assert cc["n_pairs"] == 15


def test_cross_check_flags_a_bad_cross_pair():
    assays = [A("one", STICKY_A, REAL_R), A("two", STICKY_B, REAL_F)]
    cc = panel.cross_check(assays)
    cross = [p for p in cc["problems"] if not p["same_assay"]]
    assert cross, "a sticky pair across two assays must be reported"
    assert any("one-F" in (p["a"], p["b"]) for p in cross)


def test_same_assay_dimers_are_separated_from_cross_dimers():
    assays = [A("one", STICKY_A, STICKY_B)]
    cc = panel.cross_check(assays)
    assert all(p["same_assay"] for p in cc["problems"])


def test_tm_spread_flags_a_wide_panel():
    ok = panel.tm_spread([A("a", REAL_F, REAL_R, tf=60.0, tr=60.5),
                          A("b", REAL_F, REAL_R, tf=59.5, tr=61.0)])
    assert ok["ok"] and ok["spread"] <= 3.0
    bad = panel.tm_spread([A("a", REAL_F, REAL_R, tf=55.0, tr=56.0),
                           A("b", REAL_F, REAL_R, tf=64.0, tr=65.0)])
    assert not bad["ok"]


def test_size_separation_flags_indistinguishable_products():
    res = panel.size_separation([A("a", REAL_F, REAL_R, amp=100),
                                 A("b", REAL_F, REAL_R, amp=105)])
    assert not res["ok"] and res["clashes"][0]["gap"] == 5
    res2 = panel.size_separation([A("a", REAL_F, REAL_R, amp=100),
                                  A("b", REAL_F, REAL_R, amp=300)])
    assert res2["ok"]


def test_tube_grouping_separates_incompatible_assays():
    a = A("one", STICKY_A, REAL_R)
    b = A("two", STICKY_B, REAL_F)
    probs = panel.cross_check([a, b])["problems"]
    tubes = panel.group_into_tubes([a, b], probs)
    assert len(tubes) == 2, "assays that cross-dimerise must not share a tube"


def test_tube_grouping_keeps_compatible_assays_together():
    a = A("one", REAL_F, REAL_R, REAL_P)
    b = A("two", "CACACTTCCTATCTCGACATG", "ATCTCCTGCTTGATCCAGTTG",
          "CGGTTTGATCGTCAGGGATGGC")
    probs = panel.cross_check([a, b])["problems"]
    tubes = panel.group_into_tubes([a, b], probs)
    assert len(tubes) == 1


def test_tube_cap_respects_channel_count():
    assays = [A(f"a{i}", REAL_F, REAL_R, REAL_P) for i in range(6)]
    tubes = panel.group_into_tubes(assays, [], max_per_tube=4)
    assert len(tubes) == 2 and len(tubes[0]) == 4


def test_channels_are_assigned_in_order_and_are_distinct():
    tube = [A(f"a{i}", REAL_F, REAL_R, REAL_P) for i in range(4)]
    ch = panel.assign_channels(tube)
    names = [c["channel"] for c in ch]
    assert names[0] == "FAM"
    assert len(set(names)) == 4


def test_evaluate_panel_reports_a_usable_verdict():
    a = A("one", REAL_F, REAL_R, REAL_P)
    b = A("two", "CACACTTCCTATCTCGACATG", "ATCTCCTGCTTGATCCAGTTG",
          "CGGTTTGATCGTCAGGGATGGC")
    res = panel.evaluate_panel([a, b], mode="qpcr")
    assert res["n_assays"] == 2 and res["n_oligos"] == 6
    assert res["verdict"]
    assert res["tubes"][0]["channels"][0]["channel"] == "FAM"


def test_qpcr_panel_ignores_amplicon_size_clashes():
    """Sizes only matter on a gel; in probe qPCR the dye separates them."""
    a = A("one", REAL_F, REAL_R, REAL_P, amp=100)
    b = A("two", "CACACTTCCTATCTCGACATG", "ATCTCCTGCTTGATCCAGTTG",
          "CGGTTTGATCGTCAGGGATGGC", amp=102)
    assert panel.evaluate_panel([a, b], mode="qpcr")["sizes"] is None
    conv = panel.evaluate_panel([a, b], mode="conventional")
    assert conv["sizes"] is not None and not conv["sizes"]["ok"]
