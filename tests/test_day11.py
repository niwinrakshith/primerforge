"""Day 11: one report for every mode, with its provenance (offline)."""
import re
from pathlib import Path

import pytest

from primerforge import mutate as mu, report, runinfo
from primerforge.plasmid import read_plasmid

DATA = Path(__file__).parent / "data"


def gfp_run():
    """A finished mutagenesis run, the cheapest real `out` to build."""
    p = read_plasmid((DATA / "pET-28a-fuGFP.gb").read_text())
    t = mu.target_from_plasmid(p, "fuGFP")
    e = mu.resolve_edit("T64S", t)[0]
    d = mu.design_one(t, e, "q5")
    return {"ok": True, "kind": "mutate", "notes": [], "seconds": 4,
            "run_dir": "runs/20261222-121500", "organism": "",
            "plasmid": {"name": p["name"], "length": len(t.seq),
                        "circular": True, "cds": t.cds_label,
                        "residues": len(t.protein())},
            "results": [{"label": e.label, "edit": e.as_dict(),
                         "by_method": {"q5": d}, "recommended": "q5"}]}


class FakeReq:
    asked = "mutate T64S in my GFP plasmid"
    mutate_method = "q5"
    mutate_feature = "fuGFP"
    host = "e_coli"
    mode = "qpcr"
    kind = None
    n_genomes = 50
    platform = "miseq-2x300"
    marker = None
    group = None


# ------------------------------------------------------------- versions
def test_the_tools_that_did_the_work_are_recorded():
    v = runinfo.versions()
    assert v["python"].startswith("3.")
    for tool in ("primer3-py", "blast", "mafft"):
        assert tool in v and v[tool]


def test_versions_are_looked_up_once():
    runinfo.CACHE.pop("versions", None)
    first = runinfo.versions()
    assert runinfo.versions() is first


def test_the_commit_is_recorded_when_there_is_one():
    code = runinfo.code_version()
    assert set(code) == {"commit", "dirty", "date"}
    if code["commit"]:
        assert re.fullmatch(r"[0-9a-f]{7,40}", code["commit"])


# ------------------------------------------------------------ the stamp
def test_a_run_is_stamped_with_when_and_what():
    out = runinfo.stamp(gfp_run(), FakeReq())
    info = out["run"]
    assert info["when"] and info["when_iso"]
    assert info["run_id"] == "20261222-121500"
    assert info["asked"] == FakeReq.asked
    assert info["versions"]["python"]


def test_only_the_settings_that_shaped_the_run_are_kept():
    """A mutagenesis run has no sequencer and no genome count."""
    got = runinfo.settings_of(FakeReq(), "mutate")
    assert "reading frame" in got
    assert "sequencer" not in got and "genomes requested" not in got
    bar = runinfo.settings_of(FakeReq(), "barcode")
    assert "sequencer" in bar and "reading frame" not in bar


def test_stamping_something_that_is_not_a_run_changes_nothing():
    assert runinfo.stamp(None) is None
    assert runinfo.stamp("no") == "no"


def test_accessions_are_gathered_from_wherever_they_sit():
    out = {"target_genomes": ["GCF_000005845.2", "GCF_000195955.2"],
           "nontarget_genomes": ["GCA_000006945.2"],
           "variant": {"extra": {"accession": "GCF_000195955.2"},
                       "source": "NC_000962.3:761155"}}
    got = runinfo.accessions(out)
    assert got["target genomes"] == ["GCF_000005845.2", "GCF_000195955.2"]
    assert got["non-target genomes"] == ["GCA_000006945.2"]
    assert runinfo.n_tested(out) == 5


def test_an_accession_is_not_listed_twice():
    got = runinfo.accessions({"target_genomes": ["GCF_1.1", "GCF_1.1"]})
    assert got["target genomes"] == ["GCF_1.1"]


# ----------------------------------------------------------- the methods
def test_the_methods_paragraph_uses_this_run_s_numbers():
    out = runinfo.stamp(gfp_run(), FakeReq())
    text = runinfo.methods(out)
    assert "T64S" in text and "6034 bp" in text
    assert "DpnI" in text
    assert "not been tested at the bench" in text
    assert 200 < len(text) < 1600


def test_each_mode_gets_its_own_methods_paragraph():
    seen = set()
    for kind in ("snp", "mutate", "barcode", "walk", "clone", "rt",
                 "plasmid", "design"):
        text = runinfo.methods({"kind": kind})
        assert text and text.endswith(".") or "bench" in text
        seen.add(text[:40])
    assert len(seen) >= 7            # not one template with the name swapped


def test_the_methods_name_the_layout_that_was_used():
    out = gfp_run()
    q5 = runinfo.methods(out)
    out["results"][0]["recommended"] = "quikchange"
    qc = runinfo.methods(out)
    assert "NEB" in q5 and "Agilent" in qc
    assert "kinase, ligase and DpnI" in q5
    assert "without ligation" in qc


def test_a_broken_run_still_yields_a_paragraph():
    assert runinfo.methods({"kind": "snp"})          # nothing else in it
    assert runinfo.methods({})


# ------------------------------------------------------------- the shell
def test_the_shell_makes_a_whole_document():
    doc = report.shell("Title", "subtitle", "<p>body</p>", gfp_run())
    assert doc.startswith("<!DOCTYPE html>") and doc.endswith("</html>")
    assert "<title>Title - PrimerForge</title>" in doc
    assert "<p>body</p>" in doc


def test_every_report_can_be_printed_to_pdf():
    doc = report.shell("T", "", "<p>x</p>")
    assert "@media print" in doc
    assert "break-inside:avoid" in doc       # tables are not split
    assert "@page" in doc
    assert ".noprint" in doc


def test_the_title_is_taken_from_the_body_when_there_is_one():
    doc = report.shell_auto("<h1>Found it</h1><div class=meta>sub</div>"
                            "<p>rest</p>")
    assert "<title>Found it - PrimerForge</title>" in doc
    assert doc.count("<h1>") == 1            # not repeated in the body
    assert "sub" in doc and "<p>rest</p>" in doc


def test_a_body_with_no_heading_still_works():
    doc = report.shell_auto("<p>just this</p>")
    assert "<title>PrimerForge - PrimerForge</title>" in doc
    assert "<p>just this</p>" in doc


def test_the_limits_are_always_stated():
    doc = report.shell_auto("<p>x</p>")
    assert "not been tested at the bench" in doc
    assert "absent from the data could not be checked" in doc


def test_notes_from_the_run_reach_the_page():
    out = gfp_run()
    out["notes"] = ["something worth knowing"]
    doc = report.shell_auto("<p>x</p>", out)
    assert "something worth knowing" in doc


# ---------------------------------------------------- every mode, one shape
def test_every_mode_writes_the_same_shape_of_document(tmp_path):
    out = runinfo.stamp(gfp_run(), FakeReq())
    paths = report.write_report(out, tmp_path, "r")
    doc = paths["html"].read_text()
    for must in ("<!DOCTYPE html>", "@media print", "class=stamp",
                 "Methods, for a paper", "class=note"):
        assert must in doc, must
    assert paths["csv"].exists()


def test_the_writer_is_chosen_by_the_kind_of_run():
    assert report.writers_for({"kind": "snp"})[0] is report.snp_html
    assert report.writers_for({"kind": "barcode"})[0] is report.barcode_html
    assert report.writers_for({})[0] is report.html_report


def test_file_names_say_what_the_run_was():
    out = gfp_run()
    name = report.suggested_name(out)
    assert "T64S" in name and "mutate" in name
    assert "/" not in name and " " not in name


def test_a_file_name_survives_awkward_characters():
    assert report.safe_name("E. coli (K-12)", "16S/V4") == \
        "E._coli_K-12_16S_V4"
    assert report.safe_name("") == "primerforge"


# ---------------------------------------------------------- the provenance
def test_the_report_says_when_and_with_what_it_ran(tmp_path):
    out = runinfo.stamp(gfp_run(), FakeReq())
    doc = report.mutate_html(out, tmp_path / "r.html").read_text()
    assert "Asked for" in doc and "mutate T64S" in doc
    assert "primer3-py" in doc
    assert out["run"]["when"].split()[0] in doc


def test_the_appendix_lists_what_was_tested(tmp_path):
    out = gfp_run()
    out["target_genomes"] = ["GCF_000005845.2"]
    out["nontarget_genomes"] = ["GCA_000006945.2"]
    runinfo.stamp(out, FakeReq())
    doc = report.mutate_html(out, tmp_path / "r.html").read_text()
    assert "Appendix" in doc
    assert "GCF_000005845.2" in doc and "GCA_000006945.2" in doc


def test_a_run_with_nothing_to_list_has_no_appendix(tmp_path):
    doc = report.shell_auto("<p>x</p>", {"kind": "design"})
    assert "Appendix" not in doc


def test_the_report_loads_nothing_from_the_internet(tmp_path):
    """A report has to open years later, offline, from a shared drive."""
    out = runinfo.stamp(gfp_run(), FakeReq())
    doc = report.mutate_html(out, tmp_path / "r.html").read_text()
    for tag in ("<script", "<img", "<link", "@import", "src=", "url("):
        assert tag not in doc, tag


def test_the_whole_document_is_one_file(tmp_path):
    out = runinfo.stamp(gfp_run(), FakeReq())
    paths = report.write_report(out, tmp_path, "r")
    assert list(tmp_path.iterdir())
    doc = paths["html"].read_text()
    assert "<style>" in doc and "<svg" in doc        # css and figures inline
