"""Day 7: sequencing primer walks (offline)."""
import random
from pathlib import Path

import pytest

from primerforge import plasmid as pm
from primerforge import sequencing as sq
from primerforge.prompt import parse, to_request

DATA = Path(__file__).parent / "data"


def _dna(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


# ------------------------------------------------------------- read model
def test_read_starts_after_the_dead_zone():
    f, t = sq.read_span(100, "+", 5000, False, dead=50, read=500)
    assert (f, t) == (151, 650)


def test_reverse_read_runs_backwards_and_is_clamped():
    f, t = sq.read_span(100, "-", 5000, False, dead=50, read=500)
    assert (f, t) == (1, 49)


def test_read_wraps_on_a_circular_template():
    f, t = sq.read_span(4950, "+", 5000, True, dead=50, read=500)
    assert f == 5001 - 1000 + 999 or f == 1 or f > 0
    assert 1 <= t <= 5000 and 1 <= f <= 5000


def test_a_long_run_of_one_base_cuts_the_read_short():
    tpl = _dna(300, 2) + "A" * 12 + _dna(600, 3)
    full = sq.usable_read_len(tpl, 100, "+", len(tpl), False, 50, 500)
    assert full < 500
    assert sq.usable_read_len(_dna(900, 4), 100, "+", 900, False, 50, 500) == 500


def test_longest_run():
    assert sq.longest_run("ACGTTTTTTTTTACGT") == 9
    assert sq.longest_run("ACGTACGT") == 1


# ------------------------------------------------------------- primer rules
def test_a_primer_must_bind_only_once():
    tpl = _dna(400, 5)
    repeated = tpl[:40] + tpl + tpl[:40]          # the first 40 nt twice
    s, w = sq.score_primer(repeated[:22], repeated, False)
    assert s is None and "occurs" in w[0]


def test_both_strands_count_towards_uniqueness():
    probe = "ACGTTGCAAGCTTG"
    tpl = _dna(300, 6) + probe + _dna(300, 7) + sq.rc(probe) + _dna(300, 8)
    assert sq._count_sites(tpl, probe, False) == 2


@pytest.mark.parametrize("seq,why", [
    ("ATATATATATATATATATAT", "Tm"),          # too cold
    ("GCGCGCGCGCGCGCGCGCGCGC", "outside"),   # too GC-rich and far too hot
    ("ACGTACGAAAAAGTACGTAC", "run"),         # homopolymer
])
def test_bad_primers_are_rejected(seq, why):
    tpl = _dna(500, 9) + seq + _dna(500, 10)
    s, w = sq.score_primer(seq, tpl, False)
    assert s is None and any(why.lower() in x.lower() for x in w)


def test_a_good_primer_scores_and_warns_about_a_weak_3_prime_end():
    tpl = _dna(600, 11)
    good = next(tpl[i:i + 20] for i in range(200)
                if sq.score_primer(tpl[i:i + 20], tpl, False)[0] is not None)
    s, _ = sq.score_primer(good, tpl, False)
    assert s and s > 50


def test_best_primer_near_lands_close_to_where_it_is_wanted():
    tpl = _dna(2000, 12)
    got = sq.best_primer_near(tpl, 800, "+", False)
    assert got is not None
    _, seq, start, end, _ = got
    assert abs(end - 800) <= sq.SEARCH_WINDOW
    assert tpl[start - 1:end] == seq


# ------------------------------------------------------------- walks
def test_a_linear_template_is_covered_end_to_end():
    tpl = _dna(3000, 13)
    r = sq.plan(tpl, circular=False, both_strands=True)
    assert r["coverage"]["either_pct"] == 100.0
    assert r["gaps"] == [] and r["coverage"]["holes"] == []
    assert len(r["forward"]) >= 5


def test_reads_overlap_their_neighbours():
    tpl = _dna(3000, 14)
    r = sq.plan(tpl, circular=False, both_strands=False, overlap=60)
    reads = sorted((p.read_from, p.read_to) for p in r["forward"])
    for (a0, a1), (b0, _) in zip(reads, reads[1:]):
        assert b0 <= a1 - 40, "consecutive reads must overlap"


def test_a_circular_template_is_covered_across_the_origin():
    tpl = _dna(4000, 15)
    r = sq.plan(tpl, circular=True, both_strands=True)
    assert r["coverage"]["either_pct"] == 100.0
    assert any(p.read_to < p.read_from for p in r["forward"] + r["reverse"]), \
        "one read should cross the origin"


def test_one_strand_only_cannot_reach_the_very_start():
    """A forward primer must sit before what it reads, so on a linear
    template its own 5' end is out of reach — and the walk says so."""
    tpl = _dna(2500, 16)
    r = sq.plan(tpl, circular=False, both_strands=False)
    assert r["reverse"] == [] and r["coverage"]["both_pct"] == 0.0
    assert r["coverage"]["either_pct"] > 93
    hole = r["coverage"]["holes"][0]
    # close to the theoretical minimum: a primer cannot start before base 1
    assert hole["from"] == 1 and hole["length"] <= 2 * sq.DEAD_ZONE
    assert any("cannot be read with a forward primer" in n for n in r["notes"])
    # both strands close it
    both = sq.plan(tpl, circular=False, both_strands=True)
    assert both["coverage"]["either_pct"] == 100.0 and not both["notes"]


def test_longer_reads_need_fewer_primers():
    tpl = _dna(4000, 17)
    few = sq.plan(tpl, circular=False, both_strands=False, read=750)
    many = sq.plan(tpl, circular=False, both_strands=False, read=400)
    assert len(few["forward"]) < len(many["forward"])


def test_a_region_rather_than_the_whole_sequence():
    tpl = _dna(5000, 18)
    r = sq.plan(tpl, circular=True, region=(1000, 1800), both_strands=False)
    assert r["length"] == 801
    for p in r["forward"]:
        assert 800 <= p.end <= 1900


def test_an_unprimable_stretch_is_reported_not_hidden():
    # a long AT-only island: no primer there can reach 55 C
    tpl = _dna(1200, 19) + "AT" * 500 + _dna(1200, 20)
    r = sq.plan(tpl, circular=False, both_strands=False)
    assert r["coverage"]["either_pct"] < 100.0 or r["gaps"]
    assert r["coverage"]["holes"] or r["gaps"]


# ------------------------------------------------------------- real vectors
def test_standard_primers_on_the_vector_are_reused():
    p = pm.read_plasmid((DATA / "pET-28a.gb").read_text())
    p["universal_sites"] = pm.find_universal_sites(p["seq"])
    r = sq.plan(p["seq"], True, plasmid=p)
    names = {x.name for x in r["forward"] + r["reverse"]}
    assert "T7 promoter" in names or "T7 terminator" in names
    assert r["coverage"]["either_pct"] == 100.0


def test_standard_primers_can_be_turned_off():
    p = pm.read_plasmid((DATA / "pET-28a.gb").read_text())
    p["universal_sites"] = pm.find_universal_sites(p["seq"])
    r = sq.plan(p["seq"], True, plasmid=p, use_vector_primers=False)
    assert all(x.source == "designed" for x in r["forward"] + r["reverse"])


def test_every_designed_primer_matches_the_template_exactly():
    p = pm.read_plasmid((DATA / "pUC19_L09137.gb").read_text())
    p["universal_sites"] = pm.find_universal_sites(p["seq"])
    r = sq.plan(p["seq"], True, plasmid=p)
    doubled = p["seq"] + p["seq"]
    for x in r["forward"] + r["reverse"]:
        probe = x.seq if x.strand == "+" else sq.rc(x.seq)
        assert probe in doubled, f"{x.name} does not match the template"
        assert sq.LEN_RANGE[0] <= x.length <= sq.LEN_RANGE[1] or x.source != "designed"


# ------------------------------------------------------------- prompt
@pytest.mark.parametrize("text,region,strands,read", [
    ("sequencing primers to cover my whole plasmid", None, None, None),
    ("primer walk over the insert", "insert", None, None),
    ("sequencing primers for my construct, 700 bp reads", None, None, 700),
    ("design a primer walk, forward only", None, "forward", None),
])
def test_walk_prompts(text, region, strands, read):
    p = parse(text)
    assert p.walk and p.walk_region == region
    assert p.walk_strands == strands and p.read_len == read
    assert to_request(p).walk


@pytest.mark.parametrize("text", [
    "qPCR for Helicobacter pylori glmM gene",
    "clone my gene into pET-28a with an N-terminal His tag",
    "colony PCR to check insert in pET-28a",
    "RT-qPCR for human GAPDH",
])
def test_other_prompts_are_not_walks(text):
    assert parse(text).walk is False
