"""Day 5: RT-qPCR across exon junctions (offline)."""
import pytest

from primerforge import rna
from primerforge.prompt import parse, to_request
from primerforge.rules import for_mode


# ------------------------------------------------------------- rules
def test_sybr_mode_has_qpcr_sized_amplicon_and_no_probe():
    r = for_mode("sybr")
    assert r.amplicon == (70, 200)
    from primerforge import design
    d = design.design("".join("ACGTTGCA"[i % 8] for i in range(600))
                      .replace("ACGTTGCA" * 3, "ACGTTGCA"), r, "sybr", max_sets=1)
    for s in d["sets"]:
        assert s["probe"] is None


def test_mode_labels():
    from primerforge.pipeline import mode_label
    assert mode_label("sybr") == "sybr"
    assert mode_label("qPCR") == "qpcr"
    assert mode_label("conventional") == "conventional"


# ------------------------------------------------------------- exon map
def _mk(locus_exons, introns):
    """Build a locus and its transcript from exon/intron lengths."""
    import random
    random.seed(11)
    parts, tx = [], []
    for i, n in enumerate(locus_exons):
        e = "".join(random.choice("ACGT") for _ in range(n))
        parts.append(e)
        tx.append(e)
        if i < len(introns):
            parts.append("GT" + "".join(random.choice("ACGT")
                                        for _ in range(introns[i] - 4)) + "AG")
    return "".join(parts), "".join(tx)


def test_exon_map_and_junctions():
    locus, tx = _mk([300, 250, 400], [500, 800])
    exons = rna.exon_map(tx, locus)
    assert [e["t1"] - e["t0"] + 1 for e in exons] == [300, 250, 400]
    js = rna.junctions(exons)
    assert [j["pos"] for j in js] == [300, 550]
    assert [j["intron"] for j in js] == [500, 800]
    assert [j["exons"] for j in js] == [(1, 2), (2, 3)]


def test_short_first_exon_recovered():
    """A 9 nt first exon (yeast ACT1) is too short for BLAST."""
    locus, tx = _mk([9, 900], [300])
    exons = rna.exon_map(tx, locus)
    assert len(exons) == 2 and exons[0]["t0"] == 1 and exons[0]["t1"] == 9
    assert rna.junctions(exons)[0]["intron"] == 300


def test_intronless_gene_has_no_junctions():
    locus, tx = _mk([900], [])
    assert len(rna.exon_map(tx, locus)) == 1
    assert rna.junctions(rna.exon_map(tx, locus)) == []


def test_tiny_gap_is_not_called_an_intron():
    locus, tx = _mk([200, 200], [12])
    assert rna.junctions(rna.exon_map(tx, locus)) == []


# ------------------------------------------------------------- junctions
def _ps(f_start, f_len, r_end, r_len):
    return {"forward": {"seq": "A" * f_len, "start": f_start, "len": f_len},
            "reverse": {"seq": "A" * r_len, "start": r_end, "len": r_len},
            "probe": None}


def test_primer_counted_as_spanning_only_with_enough_on_each_side():
    js = [{"pos": 100, "intron": 500, "exons": (1, 2)}]
    assert rna._junction_crossed(_ps(90, 20, 300, 20), js)["primer"] == "forward"
    # junction 2 nt from the primer's end: not spanning
    assert rna._junction_crossed(_ps(82, 20, 300, 20), js) is None
    assert rna._junction_crossed(_ps(10, 20, 300, 20), js) is None


def test_reverse_primer_span_uses_its_own_footprint():
    js = [{"pos": 290, "intron": 500, "exons": (3, 4)}]
    got = rna._junction_crossed(_ps(10, 20, 299, 20), js)
    assert got and got["primer"] == "reverse"


# ------------------------------------------------------------- variants
def test_shared_positions_masks_a_variant_specific_exon():
    import random
    random.seed(3)
    a = "".join(random.choice("ACGT") for _ in range(300))
    extra = "".join(random.choice("ACGT") for _ in range(200))
    b = "".join(random.choice("ACGT") for _ in range(250))
    ref = a + extra + b
    other = a + b
    keep = rna.shared_positions(ref, [("v2", "", other)])
    assert all(keep[:280]) and all(keep[-230:])
    assert not any(keep[310:480])


def test_excluded_runs():
    assert rna._excluded_runs([True, False, False, True, True, False]) == [[1, 2], [5, 1]]
    assert rna._excluded_runs([True, True]) == []


# ------------------------------------------------------------- placing primers
def test_place_pair_positions_and_amplicon():
    import random
    random.seed(5)
    seq = "".join(random.choice("ACGT") for _ in range(400))
    from primerforge.degenerate import rc
    f, r = seq[50:70], rc(seq[200:220])
    ps = rna.place_pair(f, r, seq)
    assert ps["forward"]["start"] == 50 and ps["reverse"]["start"] == 219
    assert ps["pair"]["amplicon_len"] == 170
    assert rna.place_pair("ACGTACGTACGTACGTACGT", r, "TTTT") is None


# ------------------------------------------------------------- common names
def test_common_names_resolve():
    assert rna.organism_name("human") == "Homo sapiens"
    assert rna.organism_name("mice") == "Mus musculus"
    assert rna.organism_name("yeast") == "Saccharomyces cerevisiae"
    assert rna.organism_name("Candida albicans") == "Candida albicans"


# ------------------------------------------------------------- prompt
@pytest.mark.parametrize("text,target,gene,mode", [
    ("RT-qPCR for human GAPDH", "Human", "GAPDH", "qpcr"),
    ("RT-qPCR for mouse Actb", "Mouse", "Actb", "qpcr"),
    ("qPCR for mouse Il6 mRNA", "Mouse", "Il6", "qpcr"),
    ("expression of TNF in human, sybr", "Human", "TNF", "sybr"),
    ("RT-qPCR for Candida albicans ACT1", "Candida albicans", "ACT1", "qpcr"),
    ("mRNA expression of yeast ACT1", "Yeast", "ACT1", "qpcr"),
])
def test_rt_prompts(text, target, gene, mode):
    p = parse(text)
    assert p.rt and p.target == target and p.gene == gene
    assert to_request(p).mode == mode and to_request(p).rt


def test_variant_read_from_prompt():
    p = parse("RT-qPCR for human GAPDH variant NM_002046.7")
    assert p.variant == "NM_002046.7" and p.gene == "GAPDH"


@pytest.mark.parametrize("text", [
    "qPCR for Helicobacter pylori glmM gene",
    "colony PCR to check insert in pET-28a",
    "qpcr primers for Enterobacteriaceae panel - blandm, ctx-m",
    "qPCR for SARS-CoV-2 N gene",
    "primers for Candida auris",
])
def test_non_rt_prompts_unaffected(text):
    assert parse(text).rt is False


def test_sybr_recognised_in_prompt():
    assert parse("SYBR green qPCR for human ACTB").mode == "sybr"
    assert parse("qPCR without probe for human ACTB").mode == "sybr"
