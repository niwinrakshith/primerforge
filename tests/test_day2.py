"""Day 2: multi-gene parsing, clarifying questions, panel reselection.
Offline: no network, no BLAST."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from primerforge import clarify, panel
from primerforge.pipeline import _reselect_for_dimers
from primerforge.prompt import looks_like_amr, parse

CRO = ("i need qpcr primers for Enterobacteriaceae panel - blandm , blakpc , "
       "oxa-48like , ctx-m . nfgnb panel - oxa-23 , vim")


# ---------------------------------------------------------------- parsing
def test_every_gene_in_a_panel_prompt_is_found():
    p = parse(CRO)
    assert p.genes == ["blandm", "blakpc", "oxa-48like", "ctx-m",
                       "oxa-23", "vim"]


def test_panels_are_grouped_and_named():
    p = parse(CRO)
    assert [pl["name"] for pl in p.panels] == ["Enterobacteriaceae", "nfgnb"]
    assert p.panels[1]["genes"] == ["oxa-23", "vim"]


def test_resistance_genes_set_the_kind():
    assert parse(CRO).kind == "amr"


def test_a_resistance_gene_is_never_the_organism():
    p = parse("qPCR for blaNDM and blaKPC")
    assert p.target is None
    assert p.genes == ["blaNDM", "blaKPC"]


def test_phage_name_and_host_are_kept_whole():
    p = parse("primers for Staphylococcus phage K, host Staphylococcus aureus")
    assert p.kind == "virus"
    assert p.target == "Staphylococcus phage K"
    assert p.host == "Staphylococcus aureus"


def test_amr_vocabulary():
    for g in ("blaNDM", "blandm", "oxa-48like", "CTX-M", "vim", "mcr-1"):
        assert looks_like_amr(g), g
    for g in ("hipO", "rcsA", "Campylobacter"):
        assert not looks_like_amr(g), g


# ---------------------------------------------------------------- questions
def _keys(prompt):
    return [q.key for q in clarify.questions_for(parse(prompt), Path("."),
                                                 probe_data=False)]


def test_a_complete_prompt_asks_nothing():
    assert _keys("qpcr for Campylobacter jejuni hipO gene") == []


def test_a_contentless_prompt_asks_what_the_target_is():
    assert _keys("help me design primers") == ["kind"]


def test_missing_assay_type_is_asked():
    assert "mode" in _keys("primers for Campylobacter jejuni hipO")


def test_genus_only_asks_for_a_species():
    assert "target" in _keys("qpcr for Campylobacter")


def test_amr_panel_does_not_ask_which_species():
    """For a resistance gene the organism is only background."""
    assert "target" not in _keys(CRO)


def test_phage_without_host_asks_for_host():
    assert "host" in _keys("qpcr for Staphylococcus phage K")


def test_several_genes_without_panel_word_ask_about_a_panel():
    assert "panel" in _keys("qpcr for blaNDM and blaKPC")


def test_answers_are_applied():
    p = parse("primers for Campylobacter jejuni hipO")
    p = clarify.apply_answers(p, {"mode": "conventional"})
    assert p.mode == "conventional" and p.uncertain == []


def test_coverage_answer_maps_to_settings():
    assert clarify.coverage_from_answers({"coverage": "90"}) == (True, 90.0)
    assert clarify.coverage_from_answers({"coverage": "0"})[0] is False
    assert clarify.coverage_from_answers({}) == (True, 95.0)


# ---------------------------------------------------------------- reselection
def _res(f, r, p, n_hit=10):
    return {"set": {"forward": {"seq": f, "tm": 60.0},
                    "reverse": {"seq": r, "tm": 60.0},
                    "probe": {"seq": p, "tm": 68.0},
                    "pair": {"amplicon_len": 120}, "warnings": []},
            "evaluation": {"inclusivity_pct": 50.0, "inclusivity_n": n_hit}}


def test_reselection_never_duplicates_another_assay():
    """The bug: a sub-assay was swapped for a runner-up from another group,
    giving two identical assays and leaving one group uncovered."""
    sticky = "GGGGGGGGGGCCCCCCCCCC"
    a1 = panel.Assay("fam.1", "ACCAGTGACTATGAATAACGATG",
                     "AAAAATCCAAAATCCTCACTTGC", "GCTGTGGATTTTGCTAGTGAGGTTGC",
                     120, 60, 60)
    a2 = panel.Assay("fam.2", sticky, "CACACTTCCTATCTCGACATG",
                     "CGGTTTGATCGTCAGGGATGGC", 120, 60, 60)
    a3 = panel.Assay("other", sticky, "ATCTCCTGCTTGATCCAGTTG", None, 120, 60, 60)
    # the only runner-up for fam.2 is a copy of fam.1
    a2.alts = [_res(a1.forward, a1.reverse, a1.probe)]
    assays = [a1, a2, a3]
    check = panel.evaluate_panel(assays)
    _reselect_for_dimers(assays, [], check, None, lambda *_: None)
    pairs = [(a.forward, a.reverse) for a in assays]
    assert len(pairs) == len(set(pairs))


def test_reselection_uses_only_the_assays_own_pool():
    sticky = "GGGGGGGGGGCCCCCCCCCC"
    good = ("TAGTTCTGCTGTCTTGTCTCTC", "GAGTTTAGCGAATGGTTCCG",
            "CCGCTGGCTGGCTTTTCTGC")
    a1 = panel.Assay("x", sticky, "AAAAATCCAAAATCCTCACTTGC", None, 120, 60, 60)
    a2 = panel.Assay("y", sticky, "CACACTTCCTATCTCGACATG", None, 120, 60, 60)
    a1.alts = [_res(*good)]
    a2.alts = []
    assays = [a1, a2]
    check = panel.evaluate_panel(assays)
    assert check["cross_dimers"] or check["separated"]
    changed = _reselect_for_dimers(assays, [], check, None, lambda *_: None)
    assert changed
    assert assays[0].forward == good[0]
