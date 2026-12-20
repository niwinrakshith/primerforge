"""Day 6: cloning primers — restriction, Gibson, Golden Gate (offline)."""
import random
from pathlib import Path

import pytest

from primerforge import cloning as cl
from primerforge import enzymes as ez
from primerforge import plasmid as pm
from primerforge.prompt import parse, to_request

DATA = Path(__file__).parent / "data"


def _filler(n, seed=1, avoid=("BsaI", "BsmBI", "EcoRI", "BamHI", "HindIII",
                              "XhoI", "NdeI", "SalI")):
    r = random.Random(seed)
    while True:
        s = "".join(r.choice("ACGT") for _ in range(n))
        if not any(ez.count(s, ez.get(a)) for a in avoid):
            return s


# ------------------------------------------------------------- enzymes
def test_cut_geometry_and_overhangs():
    s = "AAAAGGATCCTTTT"
    site = ez.sites(s, ez.get("BamHI"))[0]
    assert (site["cut_top"], site["cut_bottom"]) == (5, 9)
    assert ez.overhang_seq(s, ez.get("BamHI"), site) == "GATC"
    assert ez.get("BamHI").overhang == "5"
    k = "AAGGTACCTT"
    assert ez.overhang_seq(k, ez.get("KpnI"), ez.sites(k, ez.get("KpnI"))[0]) == "GTAC"
    assert ez.get("KpnI").overhang == "3"
    assert ez.get("EcoRV").overhang == "blunt"


def test_type_iis_cuts_outside_its_site():
    s = "AAAGGTCTCAGGAGTTTTT"
    site = ez.sites(s, ez.get("BsaI"))[0]
    assert ez.get("BsaI").type_iis
    assert ez.overhang_seq(s, ez.get("BsaI"), site) == "GGAG"


def test_reverse_strand_site_found():
    s = "AAAACTCCTGAGACCTTTT"            # BsaI on the minus strand
    sites = ez.sites(s, ez.get("BsaI"))
    assert len(sites) == 1 and sites[0]["strand"] == "-"
    assert sites[0]["cut_top"] < sites[0]["start"]


def test_site_across_the_origin_only_when_circular():
    s = "GATCC" + "A" * 20 + "G"
    assert ez.sites(s, ez.get("BamHI"), circular=False) == []
    assert len(ez.sites(s, ez.get("BamHI"), circular=True)) == 1


@pytest.mark.parametrize("name,expect", [
    ("EcoRI-HF", "EcoRI"), ("bsmbi-v2", "BsmBI"), ("BamH1", "BamHI"),
    ("Hind III", "HindIII"), ("bsa1", "BsaI"), ("nonsense", None)])
def test_enzyme_names(name, expect):
    got = ez.get(name)
    assert (got.name if got else None) == expect


def test_clamp_sizes_follow_neb():
    assert ez.get("NotI").clamp == 8 and ez.get("XbaI").clamp == 8
    assert ez.get("EcoRI").clamp == 6


# ------------------------------------------------------------- basics
def test_translation_and_stops():
    assert cl.translate("ATGGGCCATCATCATTAA") == "MGHHH*"
    assert len(cl.CODONS) == 64
    assert cl.trailing_stops("ATGAAATAATGA") == 2
    assert cl.trailing_stops("ATGAAAGGG") == 0


def test_pcr_product_keeps_the_tails():
    tpl = _filler(400, seed=2)
    fwd = "GGGGGG" + tpl[:20]
    rev = "CCCCCC" + ez.rc(tpl[300:320])
    prod = cl.pcr_product(fwd, rev, tpl)
    assert prod == "GGGGGG" + tpl[:320] + "GGGGGG"
    assert cl.pcr_product("ACGTACGTACGTACGT", rev, "TTTT") is None


def test_build_construct_puts_the_insert_between_the_cuts():
    vec = "A" * 100 + "C" * 50 + "G" * 100
    assert cl.build_construct(vec, (100, 150), "TTT") == "A" * 100 + "TTT" + "G" * 100


# ------------------------------------------------------------- orientation
def test_vector_is_read_in_its_promoter_direction():
    v = pm.read_plasmid((DATA / "pET-28a.gb").read_text())
    o, flipped = cl.oriented(v, "His")
    assert flipped
    centre = cl._mcs_centre(o)
    start = cl.orf_start_in_vector(o, centre, "His")
    assert o["seq"][start:start + 3] == "ATG"
    # the real pET-28a leader
    assert cl.translate(o["seq"][start:start + 60]) == "MGSSHHHHHHSSGLVPRGSH"


def test_flip_is_reversible():
    v = pm.read_plasmid((DATA / "pET-28a.gb").read_text())
    back = cl.flip(cl.flip(v))
    assert back["seq"] == v["seq"]
    assert [f["start"] for f in back["features"]] == [f["start"] for f in v["features"]]


# ------------------------------------------------------------- restriction
@pytest.fixture(scope="module")
def pet_gfp():
    vec = pm.read_plasmid((DATA / "pET-28a.gb").read_text())
    con = pm.read_plasmid((DATA / "pET-28a-fuGFP.gb").read_text())
    g = pm.find_feature(con, "fuGFP")
    return vec, con["seq"][g["start"] - 1:g["end"]]


def test_restriction_n_terminal_fusion_is_in_frame(pet_gfp):
    vec, insert = pet_gfp
    ds = cl.restriction_designs(insert, vec, tag="His", max_designs=2)
    assert ds
    d = ds[0]
    assert d.frame.in_frame and not d.frame.stop_before_insert_end
    assert d.frame.protein.startswith("MGSSHHHHHHSSGLVPRGSH")
    assert "MVSSGE" in d.frame.protein          # the insert follows the tag
    for name in d.enzymes:
        assert ez.count(insert, ez.get(name)) == 0


def test_restriction_c_terminal_fusion_reaches_the_vector_tag(pet_gfp):
    vec, insert = pet_gfp
    d = cl.restriction_designs(insert, vec, tag="His", drop_stop=True,
                               max_designs=1)[0]
    assert d.frame.c_tag and d.frame.c_tag_in_frame
    assert d.frame.protein.endswith("HHHHHH*")
    assert not d.warnings or "stops before" not in " ".join(d.warnings)


def test_tails_carry_the_site_and_the_clamp(pet_gfp):
    vec, insert = pet_gfp
    d = cl.restriction_designs(insert, vec, tag="His", max_designs=1)[0]
    ea, eb = (ez.get(n) for n in d.enzymes)
    assert ea.site in d.forward["tail"] and eb.site in d.reverse["tail"]
    assert len(d.forward["tail"]) >= len(ea.site) + ea.clamp
    assert d.forward["anneal"] == insert[:d.forward["anneal_len"]]


def test_an_enzyme_that_cuts_the_insert_is_not_used():
    ins = _filler(300, seed=5) + "GAATTC" + _filler(300, seed=6)
    vec = {"name": "v", "circular": True, "features": [],
           "seq": _filler(900, seed=7) + "GAATTC" + _filler(60, seed=8)
                  + "GGATCC" + _filler(900, seed=9)}
    names = {e["enzyme"].name for e in cl.usable_enzymes(vec, ins)}
    assert "EcoRI" not in names and "BamHI" in names


# ------------------------------------------------------------- Gibson
def test_gibson_arms_are_the_vector_s_own_ends(pet_gfp):
    vec, insert = pet_gfp
    d = cl.gibson_designs(insert, vec, enzymes=["NdeI", "XhoI"], tag="His",
                          max_designs=1)[0]
    ov, _ = cl.oriented(vec, "His")
    assert d.forward["tail"] in ov["seq"]
    assert ez.rc(d.reverse["tail"]) in ov["seq"]
    assert d.frame.in_frame
    # the canonical pET-28a NdeI fusion: ...LVPRGSH then the insert's Met
    assert "VPRGSHMVSS" in d.frame.protein


def test_gibson_c_terminal_fusion(pet_gfp):
    vec, insert = pet_gfp
    d = cl.gibson_designs(insert, vec, enzymes=["NdeI", "XhoI"], tag="His",
                          drop_stop=True, max_designs=1)[0]
    assert d.frame.c_tag_in_frame and d.frame.protein.endswith("LEHHHHHH*")


def test_overlap_length_grows_until_it_is_warm_enough():
    assert cl.overlap_length("GC" * 40) == cl.GIBSON_OVERLAP[0]
    # an AT-rich end never gets warm enough: the arm is capped, not endless
    assert cl.overlap_length("AT" * 40) == cl.GIBSON_OVERLAP[1]
    mixed = "ACGTTGCAAGCTTGCATGCCATGGTACCATGGCATGCA"
    n = cl.overlap_length(mixed)
    assert cl.GIBSON_OVERLAP[0] <= n <= cl.GIBSON_OVERLAP[1]
    assert cl.tm(mixed[-n:]) >= cl.GIBSON_OVERLAP_TM


# ------------------------------------------------------------- Golden Gate
def _dest_vector(seed=7):
    f = _filler(1200, seed), _filler(300, seed + 1), _filler(900, seed + 2)
    seq = (f[0] + "AATG" + "T" + ez.rc("GGTCTC") + f[1] + "GGTCTC" + "A"
           + "GCTT" + f[2])
    return {"name": "pDest", "seq": seq, "circular": True, "features": [
        {"type": "rep_origin", "label": "ori", "start": 2300, "end": 2600,
         "strand": "+"}]}


def test_destination_vector_overhangs():
    got = cl.vector_overhangs(_dest_vector(), ez.get("BsaI"))
    assert got["left"] == "AATG" and got["right"] == "GCTT"
    assert got["dropout"] < 400


def test_sites_facing_the_wrong_way_are_refused():
    f = _filler(1200, 7), _filler(300, 8), _filler(900, 9)
    seq = (f[0] + "GGTCTC" + "A" + "AATG" + f[1] + "GCTT" + "A"
           + ez.rc("GGTCTC") + f[2])
    v = {"name": "x", "seq": seq, "circular": True, "features": [
        {"type": "rep_origin", "label": "ori", "start": 2300, "end": 2600,
         "strand": "+"}]}
    assert "error" in cl.vector_overhangs(v, ez.get("BsaI"))


def test_very_at_rich_vector_end_is_flagged():
    at_end = "AT" * 40
    vec = {"name": "v", "circular": True, "features": [],
           "seq": _filler(600, 21) + at_end + "GGATCC" + at_end + _filler(600, 22)}
    insert = "ATG" + _filler(300, 23) + "TAA"
    d = cl.gibson_designs(insert, vec, enzymes=["BamHI"], max_designs=1)[0]
    assert any("homology arm reaches only" in w for w in d.warnings)


def test_golden_gate_removes_its_own_sites_and_keeps_one_start_codon():
    vec = _dest_vector()
    insert = "ATGGTCAGCAAAGGTGAAGAACTG" + _filler(450, 11) + "TAA"
    d = cl.goldengate_designs(insert, vec, "BsaI")[0]
    assert not d.warnings
    assert ez.count(d.construct, ez.get("BsaI"), True) == 0
    assert "AATGGTCAGC" in d.construct          # AATG supplies the ATG once
    assert d.forward["anneal"].startswith("GTCAGC")


def test_golden_gate_flags_an_internal_site():
    vec = _dest_vector()
    insert = ("ATGGTCAGCAAAGGTGAAGAACTG" + _filler(200, 12) + "GGTCTC"
              + _filler(200, 13) + "TAA")
    d = cl.goldengate_designs(insert, vec, "BsaI")[0]
    assert any("domesticate" in w for w in d.warnings)


# ------------------------------------------------------------- prompt
@pytest.mark.parametrize("text,method,vector,tag,pos,enz", [
    ("clone my gene into pET-28a with an N-terminal His tag",
     None, "pET-28a", "His", "n", []),
    ("Gibson cloning of GFP into pUC19", "gibson", "pUC19", None, None, []),
    ("cloning primers for rcsA into pET-28a, C-terminal His",
     None, "pET-28a", "His", "c", []),
    ("clone lacZ into pET-28a using NdeI and XhoI",
     "restriction", "pET-28a", None, None, ["NdeI", "XhoI"]),
    ("Golden Gate primers with BsaI for my insert",
     "goldengate", None, None, None, ["BsaI"]),
])
def test_clone_prompts(text, method, vector, tag, pos, enz):
    p = parse(text)
    assert p.clone and p.clone_method == method and p.vector_name == vector
    assert p.tag == tag and p.tag_position == pos and p.enzymes == enz
    assert to_request(p).clone


@pytest.mark.parametrize("text", [
    "qPCR for Helicobacter pylori glmM gene",
    "RT-qPCR for human GAPDH",
    "colony PCR to check insert in pET-28a",
    "qpcr primers for Enterobacteriaceae panel - blandm, ctx-m",
])
def test_other_prompts_are_not_cloning(text):
    assert parse(text).clone is False
