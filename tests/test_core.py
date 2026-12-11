"""Offline unit tests — no network, no BLAST. Run: python3 -m pytest tests -q"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from primerforge import design, fetch, ispcr
from primerforge.rules import Rules, adapt_to_template, for_mode, template_gc

AT_RICH = ("ATGAATCCAAGCCAAATACTTGAAAATTTAAAAAAAGAATTAAGTGAAAACGAATACGAAAAC"
           "TATTTATCAAATTTAAAATTCAACGAAAAACAAAGCTTGTTTTAGATTTATTAAAAGAATTA"
           "TTTGAATATGCAAAAGAAAATAATTTAAAAGTTTTAGAAGAAAATTTAAATTTAAATTTAAA")
GC_RICH = ("GCCGCCGGCCTGGCCGAGCTGGCCCGCGAGCTGGGCGCCGCGCTGGGCGAGGCGCTGCGCGCC"
           "GGCCTGGCCGAGCTGGCCCGCGAGCTGGGCGCCGCGCTGGGCGAGGCGCTGCGCGCCGGCCTG")


def test_revcomp():
    assert fetch.revcomp("ATGCGTACCTGA") == "TCAGGTACGCAT"
    assert fetch.revcomp("acgtN") == "Nacgt"


def test_template_gc():
    assert template_gc("GGCC") == 100.0
    assert template_gc("ATAT") == 0.0
    assert 10 < template_gc(AT_RICH) < 25
    assert template_gc(GC_RICH) > 70


def test_mode_amplicon_ranges():
    assert for_mode("qpcr").amplicon == (70, 150)
    assert for_mode("conventional").amplicon == (100, 800)


def test_adapt_widens_gc_window_for_at_rich():
    r, notes = adapt_to_template(Rules(), AT_RICH)
    assert r.primer_gc[0] < 40.0, "GC floor must drop for an AT-rich template"
    assert r.primer_len[2] >= 30, "oligos must be allowed to lengthen"
    assert any("GC" in n for n in notes)


def test_adapt_shortens_for_gc_rich():
    r, notes = adapt_to_template(Rules(), GC_RICH)
    assert r.primer_gc[2] > 60.0
    assert r.primer_len[2] <= 25


def test_adapt_noop_for_balanced():
    r, notes = adapt_to_template(Rules(), "ATGC" * 40)
    assert r.primer_gc == Rules().primer_gc
    assert notes == []


def test_parse_pasted_sequence():
    assert fetch.parse_accession_or_sequence("ATGC" * 20) is not None
    assert fetch.parse_accession_or_sequence(">x\n" + "ATGC" * 20) is not None
    assert fetch.parse_accession_or_sequence("hipO") is None
    assert fetch.parse_accession_or_sequence("GCF_000009085.1") is None


def test_rna_input_becomes_dna():
    s = fetch.parse_accession_or_sequence("AUGC" * 20)
    assert "U" not in s and "T" in s


def test_3prime_mismatch_blocks_binding():
    """A primer with a mismatched 3' end does not prime. This is the check
    that separates a real binding site from chance similarity."""
    r = Rules()
    good = {"pident": 100.0, "length": 20, "qlen": 20, "qend": 20,
            "qseq": "ACGTACGTACGTACGTACGT", "sseq": "ACGTACGTACGTACGTACGT"}
    bad_end = dict(good, qseq="ACGTACGTACGTACGTACGT",
                   sseq="ACGTACGTACGTACGTACGA")
    short = dict(good, qend=17)
    assert ispcr._valid_binding(good, r)
    assert not ispcr._valid_binding(bad_end, r)
    assert not ispcr._valid_binding(short, r)


def test_low_identity_blocks_binding():
    r = Rules()
    h = {"pident": 70.0, "length": 20, "qlen": 20, "qend": 20,
         "qseq": "A" * 20, "sseq": "A" * 20}
    assert not ispcr._valid_binding(h, r)


def test_probe_checks_flag_5p_g_and_g_rich():
    bad = design._probe_checks("GGGGTTTTAAAACCGGTTAA", 68.0, 60.0, Rules())
    assert any("starts with G" in b for b in bad)
    assert any("C=" in b for b in bad)


def test_probe_tm_gate():
    fails = design._probe_checks("CCCCTTTTAAAAGGTTAACC", 62.0, 60.0, Rules())
    assert any("Tm only" in f for f in fails)


def test_design_returns_sets_on_at_rich_template():
    """The regression that mattered: fixed rules returned zero sets here."""
    tmpl = AT_RICH * 4
    out = design.design(tmpl, for_mode("conventional"), "conventional",
                        max_sets=2)
    assert out["sets"], f"no sets; primer3 said {out['explain']}"
    s = out["sets"][0]
    assert 100 <= s["pair"]["amplicon_len"] <= 800


def test_find_gene_by_name_and_product(tmp_path):
    gff = tmp_path / "g.gff"
    gff.write_text(
        "##gff-version 3\n"
        "c1\tRefSeq\tgene\t10\t40\t.\t+\t.\tID=g1;Name=abcD;locus_tag=X_001\n"
        "c1\tRefSeq\trRNA\t50\t80\t.\t-\t.\tID=r1;locus_tag=X_002;"
        "product=16S ribosomal RNA\n")
    assert fetch.find_gene(gff, "abcD")["start"] == 10
    assert fetch.find_gene(gff, "X_001")["locus_tag"] == "X_001"
    hit = fetch.find_gene(gff, "16S ribosomal RNA")
    assert hit and hit["strand"] == "-"
    assert fetch.find_gene(gff, "nosuchgene") is None


def test_extract_gene_revcomps_minus_strand(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text(">c1\n" + "ATGCGTACCTGA" + "A" * 48 + "\n")
    gff = tmp_path / "g.gff"
    gff.write_text("c1\tRefSeq\tgene\t1\t12\t.\t-\t.\tID=g;Name=z;locus_tag=T\n")
    g = fetch.extract_gene_sequence(fa, gff, "z")
    assert g["sequence"] == "TCAGGTACGCAT"


def test_junk_taxa_rejected():
    assert not fetch._is_real_species("unclassified Campylobacter")
    assert not fetch._is_real_species("Candidatus Campylobacter infans")
    assert not fetch._is_real_species("environmental samples")
    assert not fetch._is_real_species("Campylobacter sp. RM1221")
    assert fetch._is_real_species("Campylobacter coli")
    assert fetch._is_real_species("Klebsiella quasipneumoniae")


# ---------------------------------------------------------------- prompt
from primerforge.prompt import parse as _parse  # noqa: E402


def test_prompt_organism_gene_and_mode():
    p = _parse("qPCR with probe for Campylobacter jejuni, hipO gene")
    assert p.target == "Campylobacter jejuni"
    assert p.gene == "hipO"
    assert p.mode == "qpcr"


def test_prompt_conventional_wins_when_stated():
    p = _parse("conventional PCR for Klebsiella pneumoniae rcsA")
    assert p.mode == "conventional"
    assert p.gene == "rcsA"


def test_prompt_mode_words_are_not_genes():
    """'stx1 gene conventional pcr' must not read 'conventional' as the gene."""
    p = _parse("design primers for Escherichia coli stx1 gene conventional pcr")
    assert p.gene == "stx1"
    assert p.mode == "conventional"


def test_prompt_taxid_is_not_a_gene():
    p = _parse("primers for taxid 573")
    assert p.target == "573"
    assert p.gene is None


def test_prompt_exclusions():
    p = _parse("qPCR for Listeria monocytogenes, exclude Listeria innocua")
    assert p.target == "Listeria monocytogenes"
    assert "Listeria innocua" in p.extra_nontargets


def test_prompt_counts():
    p = _parse("qpcr for Salmonella enterica using 10 genomes and 8 relatives")
    assert p.n_target_genomes == 10
    assert p.n_nontarget_species == 8


def test_prompt_no_gene_is_allowed():
    p = _parse("qPCR for Campylobacter jejuni")
    assert p.target == "Campylobacter jejuni"
    assert p.gene is None          # triggers the automatic region search


def test_prompt_pasted_sequence_wins():
    p = _parse("design a qpcr assay for this: " + "ATGCGTACCTGA" * 6)
    assert p.sequence and len(p.sequence) == 72


# ---------------------------------------------------------------- figures
from primerforge import figures as _fig  # noqa: E402


def _fake_set(with_probe=True):
    s = {
        "forward": {"seq": "A" * 20, "tm": 60.0, "gc": 50.0, "len": 20,
                    "start": 0},
        "reverse": {"seq": "T" * 20, "tm": 60.0, "gc": 50.0, "len": 20,
                    "start": 119},
        "pair": {"amplicon_len": 120, "amplicon_start": 0,
                 "amplicon_seq": "A" * 120, "penalty": 1.0},
        "probe": None, "warnings": [],
    }
    if with_probe:
        s["probe"] = {"seq": "C" * 22, "tm": 68.0, "gc": 55.0, "len": 22,
                      "start": 50}
    return s


def test_binding_map_renders_each_oligo():
    svg = _fig.binding_map(_fake_set())
    assert svg.startswith("<svg") and svg.endswith("</svg>")
    for label in ("Forward", "Reverse", "Probe"):
        assert label in svg


def test_binding_map_without_probe():
    svg = _fig.binding_map(_fake_set(with_probe=False))
    assert "Probe" not in svg


def test_gel_includes_every_product_size():
    sets = [{"set": _fake_set()}, {"set": {**_fake_set(),
             "pair": {**_fake_set()["pair"], "amplicon_len": 450}}}]
    svg = _fig.gel(sets)
    assert ">120<" in svg and ">450<" in svg


def test_coverage_bar_states_both_checks():
    ev = {"inclusivity_pct": 100.0, "inclusivity_n": 4, "inclusivity_total": 4,
          "nontarget_total": 6, "exclusivity_ok": True, "nontarget_products": []}
    svg = _fig.coverage_bar(ev)
    assert "4/4 targets" in svg and "no cross-reaction" in svg
