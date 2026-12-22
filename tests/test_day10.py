"""Day 10: metabarcoding and universal primers (offline)."""
import random

import pytest

from primerforge import barcode as bc
from primerforge.cloning import rc
from primerforge.prompt import parse, to_request


def _dna(n, seed=1):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def fake_group(n=12, seed=3, var=0.18):
    """A group of related sequences: two conserved anchors, a variable
    middle, and a different name for each."""
    r = random.Random(seed)
    left, right = _dna(60, seed + 1), _dna(60, seed + 2)
    fwd_site = "GTGCCAGCAGCCGCGGTAA"
    rev_site = "ATTAGATACCCTGGTAGTCC"
    middle = _dna(260, seed + 3)
    out = {}
    genera = ["Alpha", "Beta", "Gamma", "Delta"]
    rev_primer = rc(rev_site)
    for i in range(n):
        body = "".join(
            (r.choice("ACGT") if r.random() < var else b) for b in middle)
        name = f"{genera[i % len(genera)]} species{i} [ACC{i}]"
        out[name] = left + fwd_site + body + rev_site + right
    return out, fwd_site, rev_primer


# ------------------------------------------------------------- the catalogue
def test_every_catalogued_pair_is_well_formed():
    for p in bc.PAIRS:
        assert p.marker in bc.MARKERS, p.name
        for seq in (p.forward, p.reverse):
            assert seq and set(seq) <= set("ACGTRYKMSWBDHVNI"), p.name
            assert 15 <= len(seq) <= 30, (p.name, seq)
        assert p.source and p.region and p.note


def test_degeneracy_stays_workable():
    for p in bc.PAIRS:
        for seq in (p.forward, p.reverse):
            assert bc.fold(seq) <= 256, (p.name, seq, bc.fold(seq))


def test_inosine_is_one_base_not_a_mixture():
    """jgHCO2198 carries three inosines. Counted as N they would make it
    a 2048-fold mixture; it is one oligo with a base that pairs with
    anything."""
    jg = bc.find_pair("mlCOIintF/jgHCO2198").reverse
    assert "I" in jg
    assert bc.fold(jg) == bc.fold(jg.replace("I", "G"))
    assert bc.bases_of("I") == set("ACGT")
    assert bc.as_dna(jg).count("G") == jg.count("G") + 3


def test_pairs_can_be_found_by_name():
    assert bc.find_pair("515F/806R").name == "515F/806R"
    assert bc.find_pair("515f 806r").name == "515F/806R"
    assert bc.find_pair("ITS1F").name == "ITS1F/ITS2"
    assert bc.find_pair("LCO1490").name == "LCO1490/HCO2198"
    assert bc.find_pair("nonsense") is None


def test_a_marker_is_chosen_from_the_group():
    assert bc.pick_marker("bacteria") == "16S"
    assert bc.pick_marker("fungi") == "ITS"
    assert bc.pick_marker("insects") == "COI"
    assert bc.pick_marker("plankton") == "18S"
    assert bc.pick_marker("plants") == "rbcL"
    assert bc.pick_marker("anything", "COI") == "COI"


# ------------------------------------------------------------ matching
def test_a_perfect_match_is_found():
    seqs, fwd, rev = fake_group()
    seq = next(iter(seqs.values()))
    hit = bc.best_match(fwd, seq, "+")
    assert hit["found"] and hit["mismatches"] == 0
    assert seq[hit["start"]:hit["end"] + 1] == fwd


def test_iupac_letters_match_what_they_stand_for():
    seq = _dna(100, 8) + "GTGTCAGCAGCCGCGG" + _dna(100, 9)
    assert bc.best_match("GTGCCAGCAGCCGCGG", seq, "+")["mismatches"] == 1
    assert bc.best_match("GTGYCAGCAGCCGCGG", seq, "+")["mismatches"] == 0
    assert bc.best_match("GTGICAGCAGCCGCGG", seq, "+")["mismatches"] == 0


def test_a_reverse_primer_is_matched_on_the_other_strand():
    seqs, fwd, rev = fake_group()
    seq = next(iter(seqs.values()))
    hit = bc.best_match(rev, seq, "-")
    assert hit["found"] and hit["mismatches"] == 0
    assert rc(seq[hit["start"]:hit["end"] + 1]) == rev


def test_a_3_prime_mismatch_stops_a_primer_priming():
    seqs, fwd, rev = fake_group()
    seq = next(iter(seqs.values()))
    broken = fwd[:-1] + ("A" if fwd[-1] != "A" else "C")
    hit = bc.best_match(broken, seq, "+")
    assert hit["mismatches"] == 1 and hit["near_3p"] == 1
    assert not bc.primes(hit)              # strict: nothing near the 3' end
    assert bc.primes(hit, **bc.RELAXED)    # relaxed allows one


def test_a_mismatch_far_from_the_3_prime_end_is_tolerated():
    seqs, fwd, rev = fake_group()
    seq = next(iter(seqs.values()))
    broken = ("A" if fwd[0] != "A" else "C") + fwd[1:]
    hit = bc.best_match(broken, seq, "+")
    assert hit["mismatches"] == 1 and hit["near_3p"] == 0
    assert bc.primes(hit)


# ------------------------------------------------------------- coverage
def test_a_pair_that_fits_covers_everything():
    seqs, fwd, rev = fake_group()
    cov = bc.coverage(fwd, rev, seqs)
    assert cov["pct"] == 100.0 and cov["hit"] == len(seqs)
    assert cov["size_min"] and cov["size_min"] == cov["size_max"]


def test_a_group_member_with_a_changed_site_is_counted_as_missed():
    seqs, fwd, rev = fake_group()
    name = next(iter(seqs))
    seqs[name] = seqs[name].replace(
        fwd, fwd[:-1] + ("A" if fwd[-1] != "A" else "C"), 1)
    cov = bc.coverage(fwd, rev, seqs)
    assert cov["hit"] == len(seqs) - 1
    assert name in cov["missed"]
    assert cov["why"].get("forward only") == 1


def test_the_reason_for_each_miss_is_recorded():
    seqs, fwd, rev = fake_group()
    site = rc(rev)                      # what the reverse primer sits on
    for name in list(seqs)[:2]:
        seqs[name] = seqs[name].replace(site, "A" * len(site), 1)
    cov = bc.coverage(fwd, rev, seqs)
    assert cov["n_missed"] == 2
    assert sum(cov["why"].values()) == 2


def test_a_whole_genus_being_missed_is_called_out():
    seqs, fwd, rev = fake_group()
    broken = fwd[:-2] + "".join("C" if b != "C" else "G" for b in fwd[-2:])
    for name in [k for k in seqs if k.startswith("Delta")]:
        seqs[name] = seqs[name].replace(fwd, broken, 1)
    cov = bc.coverage(fwd, rev, seqs)
    assert "Delta" in cov["genera_lost"]


def test_mismatches_are_counted_by_distance_from_the_3_prime_end():
    seqs, fwd, rev = fake_group()
    name = next(iter(seqs))
    seqs[name] = seqs[name].replace(
        fwd, fwd[:-1] + ("A" if fwd[-1] != "A" else "C"), 1)
    detail = bc.mismatch_detail(fwd, rev, seqs)
    assert detail["forward"].get(1) == 1       # one sequence, last base


# ----------------------------------------------------------- resolution
def test_identical_amplicons_cannot_be_told_apart():
    seqs, fwd, rev = fake_group(n=6, var=0.0)      # no variation at all
    pieces = bc.amplicons(fwd, rev, seqs)
    res = bc.resolution(pieces)
    assert res["distinct"] == 1 and res["pct"] < 20


def test_a_variable_middle_separates_everything():
    seqs, fwd, rev = fake_group(n=10, var=0.3)
    res = bc.resolution(bc.amplicons(fwd, rev, seqs))
    assert res["pct"] == 100.0 and res["n_clashes"] == 0


def test_clashes_are_split_by_whether_they_are_the_same_species():
    seqs, fwd, rev = fake_group(n=4, var=0.0)
    same = {f"Alpha beta [{i}]": v for i, v in enumerate(seqs.values())}
    res = bc.resolution(bc.amplicons(fwd, rev, same))
    assert res["clashes_within_a_species"] == 1
    assert res["clashes_across_species"] == 0


def test_the_amplicon_excludes_the_primers():
    seqs, fwd, rev = fake_group()
    pieces = bc.amplicons(fwd, rev, seqs)
    piece = next(iter(pieces.values()))
    assert not piece.startswith(fwd) and not piece.endswith(rc(rev))
    cov = bc.coverage(fwd, rev, seqs)
    assert len(piece) == cov["size_min"] - len(fwd) - len(rev)


# ------------------------------------------------------------- platforms
def test_a_long_amplicon_will_not_merge_on_short_reads():
    fit = bc.platform_fit(560, 580, "miseq-2x300")
    assert fit["ok"]                              # 600 of read, 20 to spare
    assert bc.platform_fit(560, 600, "miseq-2x300")["ok"] is False
    assert not bc.platform_fit(464, 466, "nextseq-2x150")["ok"]


def test_an_overlap_that_is_only_just_enough_is_flagged():
    fit = bc.platform_fit(540, 555, "miseq-2x300")
    assert fit["ok"] and any("overlap" in n for n in fit["notes"])


def test_long_read_platforms_only_care_about_length():
    assert bc.platform_fit(1400, 1500, "pacbio")["ok"]
    assert bc.platform_fit(1400, 1500, "nanopore")["ok"]
    assert not bc.platform_fit(1400, 1500, "sanger")["ok"]


def test_v4_fits_a_miseq_and_v3_v4_only_just():
    assert bc.platform_fit(290, 295, "miseq-2x300")["ok"]
    v34 = bc.platform_fit(460, 470, "miseq-2x300")
    assert v34["ok"] and v34["overlap_min"] == 600 - 470


def test_adapters_are_added_without_touching_the_primer():
    ad = bc.with_adapters("ACGTACGTACGTACGTA", "TTTTGGGGCCCCAAAAT")
    assert ad["forward"].endswith("ACGTACGTACGTACGTA")
    assert ad["forward"].startswith(bc.ADAPTERS["forward"])
    assert ad["reverse"].startswith(bc.ADAPTERS["reverse"])


def test_a_heterogeneity_spacer_is_explained():
    ad = bc.with_adapters("ACGTACGTACGTACGTA", "TTTTGGGGCCCCAAAAT", 2)
    assert "NN" in ad["forward"] and "spacer" in ad["note"]


# ---------------------------------------------------------------- design
def test_conserved_columns_are_read_off_an_alignment():
    seqs, fwd, rev = fake_group(n=8, var=0.0)
    cols = bc.columns(seqs)                 # equal length, so no gaps
    letter, share, gaps = bc.column_code(cols[0], 0.97)
    assert share == 1.0 and gaps == 0.0 and letter in "ACGT"


def test_a_two_base_column_becomes_one_iupac_letter():
    counts = {"C": 6, "T": 4}
    letter, share, _ = bc.column_code(counts, 0.97)
    assert letter == "Y" and share == 1.0


def test_a_rare_base_is_left_out_of_the_code():
    counts = {"C": 99, "T": 1}
    letter, share, _ = bc.column_code(counts, 0.97)
    assert letter == "C" and share == 0.99


def test_variability_is_zero_where_nothing_differs():
    assert bc.entropy({"A": 10}) == 0.0
    assert bc.entropy({"A": 5, "C": 5}) == pytest.approx(0.5, abs=0.01)


def test_designed_pairs_cover_the_group_they_came_from(tmp_path):
    seqs, fwd, rev = fake_group(n=10, var=0.12)
    pairs = bc.design_pairs(seqs, tmp_path, (200, 400), "miseq-2x300", 2)
    assert pairs
    for c in pairs:
        assert c["coverage"]["pct"] >= 80
        assert c["fit"]["ok"]
        assert c["forward"]["seq"] and c["reverse"]["seq"]


def test_a_designed_primer_ends_on_a_base_the_whole_group_shares(tmp_path):
    seqs, fwd, rev = fake_group(n=10, var=0.12)
    pairs = bc.design_pairs(seqs, tmp_path, (200, 400), "miseq-2x300", 2)
    for c in pairs:
        for side in ("forward", "reverse"):
            assert side in c
            assert c[side]["worst_column"] >= 0.9


def test_design_needs_more_than_a_handful_of_sequences(tmp_path):
    seqs, _, _ = fake_group(n=3)
    assert bc.design_pairs(seqs, tmp_path) == []


# ------------------------------------------------------------- the ask
def test_metabarcoding_is_recognised():
    p = parse("16S metabarcoding of soil bacteria, MiSeq 2x300")
    assert p.barcode and p.marker == "16S" and p.platform == "miseq-2x300"
    assert p.group == "bacteria"
    assert to_request(p).barcode


def test_the_group_is_taken_from_the_sentence_not_the_jargon():
    for text, want in (("metabarcoding of Enterobacteriaceae",
                        "Enterobacteriaceae"),
                       ("ITS metabarcoding of fungi", "fungi"),
                       ("universal primers for insects, COI", "insects"),
                       ("eDNA primers for fish on a NextSeq", "fish")):
        assert parse(text).group == want, text


def test_a_named_pair_is_picked_up():
    p = parse("how well does 515F/806R cover Bifidobacterium")
    assert p.barcode_pair == "515F/806R" and p.marker == "16S"
    assert p.group == "Bifidobacterium"
    assert parse("Folmer primers across Diptera").barcode_pair == \
        "LCO1490/HCO2198"
    assert parse("Earth Microbiome primers").barcode_pair == "515F/806R"


def test_the_sequencer_is_read_from_the_words_used():
    assert parse("16S metabarcoding on PacBio").platform == "pacbio"
    assert parse("ITS metabarcoding, 2x250").platform == "miseq-2x250"
    assert parse("COI metabarcoding on nanopore").platform == "nanopore"


def test_other_kinds_of_request_are_left_alone():
    for text in ("qPCR for human GAPDH", "mutate T64S",
                 "ARMS primers for rs1801133",
                 "clone gfp into pET-28a",
                 "sequencing primers to cover my whole plasmid",
                 "primers for H. pylori glmM"):
        assert not parse(text).barcode, text


# ----------------------------------------------------------------- FASTA
def test_a_pasted_fasta_is_read():
    text = ">one a\nACGT\nACGT\n>two b\nTTTTGGGG\n"
    got = bc.read_fasta_text(text)
    assert got == {"one a": "ACGTACGT", "two b": "TTTTGGGG"}


def test_rna_letters_are_taken_as_dna():
    got = bc.read_fasta_text(">x\nACGUACGU\n")
    assert got["x"] == "ACGTACGT"


def test_species_and_genus_come_off_the_label():
    assert bc.species_of("Escherichia coli [GCF_1]") == "Escherichia coli"
    assert bc.genus_of("Escherichia coli [GCF_1]") == "Escherichia"
    assert bc.genus_of("Lactobacillus") == "Lactobacillus"


# --------------------------------------------------------------- reports
def test_the_report_and_csv_are_written(tmp_path):
    from primerforge.report import barcode_csv, barcode_html
    seqs, fwd, rev = fake_group(n=8, var=0.15)
    rows = bc.assess(seqs, "16S", "miseq-2x300")
    out = {"ok": True, "kind": "barcode", "group": "test group",
           "marker": "16S", "marker_info": bc.MARKERS["16S"],
           "platform": "miseq-2x300", "notes": [],
           "n_sequences": len(seqs), "source": "a made-up group",
           "published": rows, "best": bc.best_of(rows), "designed": []}
    h = barcode_html(out, tmp_path / "b.html")
    c = barcode_csv(out, tmp_path / "b.csv")
    assert "<svg" in h.read_text()
    assert len(c.read_text().splitlines()) == 1 + 2 * len(rows)


def test_the_figures_draw():
    from primerforge import figures
    seqs, fwd, rev = fake_group(n=8, var=0.15)
    cols = bc.columns(seqs)
    ent = [bc.entropy(c) for c in cols]
    svg = figures.variability_plot(
        ent, [{"start": 60, "end": 78, "label": "F", "strand": "+"}])
    assert svg.startswith("<svg") and "</svg>" in svg
    rows = bc.assess(seqs, "16S", "miseq-2x300")
    assert figures.coverage_bars(rows).startswith("<svg")
