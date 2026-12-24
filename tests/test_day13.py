"""Day 13: saved projects, searching and comparing runs (offline)."""
import json
from pathlib import Path

import pytest

from primerforge import projects as pj


def write_run(root: Path, run_id: str, out: dict) -> Path:
    d = root / run_id
    d.mkdir(parents=True, exist_ok=True)
    out = dict(out)
    out.setdefault("ok", True)
    out["run_dir"] = str(d)
    (d / "result.json").write_text(json.dumps(out))
    return d


def snp_run(ref="C", alt="T", fmt="tetra", sizes=None):
    return {"kind": "snp", "organism": "Homo sapiens",
            "recommended": fmt,
            "variant": {"name": "rs1801133", "ref": ref, "alt": alt,
                        "gene": "MTHFR"},
            "assays": {fmt: {"sizes": sizes or {"ref": 180, "alt": 280,
                                                "control": 450},
                             "oligos": [
                                 {"name": "MTHFR-C-F", "seq": "ACGT" * 5,
                                  "kind": "allele-specific"},
                                 {"name": "MTHFR-T-R", "seq": "TTGC" * 5,
                                  "kind": "allele-specific"},
                                 {"name": "MTHFR-outer-F", "seq": "GGCA" * 5,
                                  "kind": "outer"},
                                 {"name": "MTHFR-outer-R", "seq": "CCAT" * 5,
                                  "kind": "outer"}]}},
            "run": {"asked": "ARMS primers for rs1801133",
                    "when": "2026-12-01 10:00",
                    "settings": {"assay format": fmt}}}


def design_run(incl=95.9, organism="Pseudomonas aeruginosa"):
    return {"kind": "amr", "organism": organism, "mode": "qpcr",
            "template": "blaVIM consensus of 97 alleles, 801 bp",
            "n_include": 20,
            "results": [{"evaluation": {"inclusivity_pct": incl,
                                        "nontarget_hits": 0},
                         "set": {"forward": {"seq": "ATGGTCTCATTGTCCGTGATG",
                                             "tm": 60.0},
                                 "reverse": {"seq": "GTCATGAAAGTGCGTGGAG",
                                             "tm": 59.0},
                                 "probe": {"seq": "GCTTTTGATTGATACAGCTTGGG",
                                           "tm": 68.0},
                                 "pair": {"amplicon_len": 120}}}],
            "run": {"asked": "qPCR for blaVIM", "when": "2026-12-02 11:00"}}


@pytest.fixture
def store(tmp_path):
    write_run(tmp_path, "20261201-100000", snp_run())
    write_run(tmp_path, "20261202-110000", design_run())
    return pj.Store(tmp_path)


# ---------------------------------------------------------------- the store
def test_runs_on_disk_are_picked_up_without_being_told(store):
    assert len(store.entries) == 2
    assert {e.kind for e in store.sorted()} == {"snp", "amr"}


def test_the_newest_run_comes_first(store):
    assert [e.run_id for e in store.sorted()][0] == "20261202-110000"


def test_a_run_is_described_by_what_it_designed(store):
    e = store.get("20261201-100000")
    assert e.title == "rs1801133 C>T in MTHFR"
    assert e.headline == "tetra-primer ARMS"
    assert e.organism == "Homo sapiens"


def test_the_headline_of_a_design_is_its_coverage(store):
    assert store.get("20261202-110000").headline == "95.9% of targets"


def test_a_long_template_line_does_not_become_the_title(store):
    e = store.get("20261202-110000")
    assert "801 bp" not in e.title and len(e.title) < 60


def test_the_index_survives_being_deleted(tmp_path, store):
    store.label("20261201-100000", name="my assay", project="CRO")
    (tmp_path / pj.INDEX).unlink()
    again = pj.Store(tmp_path)
    assert len(again.entries) == 2           # rebuilt from the runs
    assert again.get("20261201-100000").name == ""   # the name was in it


def test_a_name_and_project_are_remembered(tmp_path, store):
    store.label("20261201-100000", name="MTHFR genotyping",
                project="CRO panel", tags=["validated"])
    again = pj.Store(tmp_path)
    e = again.get("20261201-100000")
    assert e.name == "MTHFR genotyping" and e.project == "CRO panel"
    assert e.tags == ["validated"]


def test_the_label_falls_back_to_what_the_run_was(store):
    assert store.get("20261201-100000").label == "rs1801133 C>T in MTHFR"
    store.label("20261201-100000", name="Assay 3")
    assert store.get("20261201-100000").label == "Assay 3"


def test_a_run_deleted_from_disk_leaves_the_index(tmp_path, store):
    import shutil
    shutil.rmtree(tmp_path / "20261201-100000")
    again = pj.Store(tmp_path)
    assert "20261201-100000" not in again.entries
    assert len(again.entries) == 1


def test_forgetting_a_run_keeps_its_files_unless_asked(tmp_path, store):
    assert store.forget("20261201-100000")
    assert (tmp_path / "20261201-100000").exists()
    assert not store.forget("nonsense")


def test_forgetting_can_delete_the_files_too(tmp_path, store):
    store.forget("20261201-100000", delete_files=True)
    assert not (tmp_path / "20261201-100000").exists()


def test_a_folder_with_no_result_is_skipped(tmp_path, store):
    (tmp_path / "20261203-000000").mkdir()
    again = pj.Store(tmp_path)
    assert "20261203-000000" not in again.entries


def test_unreadable_json_does_not_stop_the_rest(tmp_path, store):
    d = tmp_path / "20261204-000000"
    d.mkdir()
    (d / "result.json").write_text("{not json")
    again = pj.Store(tmp_path)
    assert len(again.entries) == 2


def test_runs_group_into_projects(store):
    store.label("20261201-100000", project="CRO panel")
    got = store.projects()
    assert [e.run_id for e in got["CRO panel"]] == ["20261201-100000"]
    assert len(got[""]) == 1                 # the unfiled one


def test_the_date_is_read_from_the_folder_name_if_absent(tmp_path):
    out = design_run()
    out.pop("run")
    write_run(tmp_path, "20260115-093000", out)
    e = pj.Store(tmp_path).get("20260115-093000")
    assert e.when == "2026-01-15 09:30"


# ---------------------------------------------------------------- search
def test_a_word_finds_the_run_it_belongs_to(store):
    assert [e.run_id for e in pj.search(store, "rs1801133")] == \
        ["20261201-100000"]
    assert [e.run_id for e in pj.search(store, "blaVIM")] == \
        ["20261202-110000"]


def test_every_word_has_to_match(store):
    assert pj.search(store, "rs1801133 blaVIM") == []
    assert len(pj.search(store, "MTHFR rs1801133")) == 1


def test_searching_is_not_case_sensitive(store):
    assert pj.search(store, "MTHFR") and pj.search(store, "mthfr")


def test_a_primer_sequence_finds_its_run(store):
    hit = pj.search(store, "ATGGTCTCATTGTCCGTGATG")
    assert [e.run_id for e in hit] == ["20261202-110000"]


def test_the_other_strand_finds_it_too(store):
    want = pj.rc("ATGGTCTCATTGTCCGTGATG")
    assert [e.run_id for e in pj.search(store, want)] == ["20261202-110000"]


def test_part_of_a_primer_is_enough(store):
    assert pj.search(store, "TCTCATTGTCCGTGATG")


def test_a_short_string_is_read_as_words_not_a_sequence(store):
    # "CAT" is three bases but nobody means a sequence by it
    assert pj.search(store, "CAT") == []


def test_search_can_be_narrowed_by_kind_and_project(store):
    store.label("20261201-100000", project="CRO panel")
    assert len(pj.search(store, kind="snp")) == 1
    assert len(pj.search(store, project="CRO panel")) == 1
    assert pj.search(store, "blaVIM", project="CRO panel") == []


def test_starred_runs_can_be_singled_out(store):
    store.label("20261202-110000", starred=True)
    assert [e.run_id for e in pj.search(store, starred=True)] == \
        ["20261202-110000"]


def test_an_empty_search_returns_everything_newest_first(store):
    assert len(pj.search(store, "")) == 2


def test_the_reverse_complement_handles_iupac():
    assert pj.rc("ACGTRYKMSWN") == "NWSKMRYACGT"
    assert pj.rc(pj.rc("ACGTRYKM")) == "ACGTRYKM"


# --------------------------------------------------------------- comparing
def test_two_identical_runs_agree_completely(store):
    a = store.result("20261201-100000")
    c = pj.compare(a, dict(a))
    assert not c["only_a"] and not c["only_b"]
    assert "agree completely" in c["verdict"]


def test_a_changed_number_is_reported_with_the_same_oligos(tmp_path):
    write_run(tmp_path, "20260101-000000", design_run(incl=95.9))
    write_run(tmp_path, "20260102-000000", design_run(incl=88.2))
    s = pj.Store(tmp_path)
    c = pj.compare(s.result("20260101-000000"), s.result("20260102-000000"))
    assert not c["only_a"] and not c["only_b"]
    row = next(n for n in c["numbers"] if n["what"] == "inclusivity (%)")
    assert row["a"] == 95.9 and row["b"] == 88.2
    assert row["delta"] == pytest.approx(-7.7, abs=0.01)
    assert "figure" in c["verdict"]


def test_oligos_are_matched_by_sequence_not_by_name(tmp_path):
    a = design_run()
    b = design_run()
    b["organism"] = "Pseudomonas putida"       # changes the generated names
    write_run(tmp_path, "20260101-000000", a)
    write_run(tmp_path, "20260102-000000", b)
    s = pj.Store(tmp_path)
    c = pj.compare(s.result("20260101-000000"), s.result("20260102-000000"))
    assert len(c["shared_oligos"]) == 3 and not c["only_a"]
    assert all(o["renamed"] for o in c["shared_oligos"])


def test_a_design_that_changed_shows_what_went_and_what_came(tmp_path):
    a = design_run()
    b = design_run()
    b["results"][0]["set"]["reverse"]["seq"] = "TTTTGGGGCCCCAAAATTTT"
    write_run(tmp_path, "20260101-000000", a)
    write_run(tmp_path, "20260102-000000", b)
    s = pj.Store(tmp_path)
    c = pj.compare(s.result("20260101-000000"), s.result("20260102-000000"))
    assert len(c["only_a"]) == 1 and len(c["only_b"]) == 1
    assert len(c["shared_oligos"]) == 2
    assert "in common" in c["verdict"]


def test_two_different_kinds_of_run_share_nothing(store):
    c = pj.compare(store.result("20261201-100000"),
                   store.result("20261202-110000"))
    assert not c["same_kind"] and not c["shared_oligos"]
    assert "different designs" in c["verdict"]


def test_settings_that_differ_are_listed(tmp_path):
    a, b = snp_run(fmt="tetra"), snp_run(fmt="simple")
    write_run(tmp_path, "20260101-000000", a)
    write_run(tmp_path, "20260102-000000", b)
    s = pj.Store(tmp_path)
    c = pj.compare(s.result("20260101-000000"), s.result("20260102-000000"))
    assert any(x["what"] == "assay format" for x in c["settings"])


def test_the_products_of_a_genotyping_assay_are_compared(tmp_path):
    a = snp_run(sizes={"ref": 180, "alt": 280, "control": 450})
    b = snp_run(sizes={"ref": 200, "alt": 300, "control": 500})
    write_run(tmp_path, "20260101-000000", a)
    write_run(tmp_path, "20260102-000000", b)
    s = pj.Store(tmp_path)
    c = pj.compare(s.result("20260101-000000"), s.result("20260102-000000"))
    changed = {n["what"]: n["delta"] for n in c["numbers"] if n["changed"]}
    assert changed["ref product (bp)"] == 20
    assert changed["control product (bp)"] == 50


# ----------------------------------------------------------------- export
def test_a_project_is_written_out_as_one_folder(tmp_path, store):
    store.label("20261201-100000", project="CRO panel", name="MTHFR")
    store.label("20261202-110000", project="CRO panel")
    got = pj.export(store, "CRO panel", tmp_path / "out")
    assert got["ok"] and len(got["runs"]) == 2
    index = Path(got["index"])
    assert index.exists()
    text = index.read_text()
    assert "MTHFR" in text and "CRO panel" in text


def test_each_run_gets_its_report_and_its_order_sheet(tmp_path, store):
    store.label("20261202-110000", project="p")
    got = pj.export(store, "p", tmp_path / "out")
    files = got["runs"][0]["files"]
    assert "report_order.csv" in files and "result.json" in files
    folder = tmp_path / "out" / got["runs"][0]["folder"]
    assert (folder / "result.json").exists()


def test_a_run_whose_report_fails_is_still_exported(tmp_path, store):
    """A thin or damaged result must not vanish from a handover."""
    store.label("20261201-100000", project="p")
    broken = store.result("20261201-100000")
    broken["variant"] = {}                      # the report needs more
    write_run(tmp_path, "20261201-100000", broken)
    s2 = pj.Store(tmp_path)
    s2.label("20261201-100000", project="p")
    got = pj.export(s2, "p", tmp_path / "out")
    assert got["ok"] and len(got["runs"]) == 1
    assert got["failed"] and "could not be built" in got["failed"][0]["why"]
    folder = tmp_path / "out" / got["runs"][0]["folder"]
    assert (folder / "result.json").exists()


def test_every_oligo_in_the_project_lands_in_one_table(tmp_path, store):
    store.label("20261201-100000", project="p")
    store.label("20261202-110000", project="p")
    got = pj.export(store, "p", tmp_path / "out")
    assert got["oligos"] == 7                 # 4 from the SNP, 3 from qPCR
    rows = (tmp_path / "out" / "all_oligos.csv").read_text().splitlines()
    assert len(rows) == 8                     # a header and seven oligos


def test_an_empty_project_says_so_rather_than_writing_nothing(tmp_path,
                                                              store):
    got = pj.export(store, "nothing here", tmp_path / "out")
    assert not got["ok"] and "no runs" in got["reason"]


def test_everything_can_be_exported_at_once(tmp_path, store):
    got = pj.export(store, "all", tmp_path / "out", every=True)
    assert got["ok"] and len(got["runs"]) == 2


def test_the_export_names_folders_safely(tmp_path, store):
    store.label("20261201-100000", project="p", name="E. coli / V4 (test)")
    got = pj.export(store, "p", tmp_path / "out")
    folder = got["runs"][0]["folder"]
    assert "/" not in folder and " " not in folder
    assert (tmp_path / "out" / folder).is_dir()


# -------------------------------------------------------------- the describe
def test_each_kind_of_run_is_described_without_blowing_up():
    for kind in ("snp", "mutate", "barcode", "walk", "clone", "rt",
                 "plasmid", "design", ""):
        got = pj.describe({"kind": kind})
        assert got["title"]
        assert set(got) == {"kind", "organism", "target", "title",
                            "headline", "mode"}


def test_a_walk_is_described_by_how_much_it_covers():
    out = {"kind": "walk", "plasmid": {"name": "pET-28a"},
           "walk": {"coverage": {"both_pct": 97.5, "either_pct": 100.0}}}
    assert pj.describe(out)["headline"] == "97.5% covered on both strands"


def test_a_metabarcoding_run_is_described_by_its_best_pair():
    out = {"kind": "barcode", "group": "bacteria", "marker": "16S",
           "best": {"pair": {"name": "515F/806R"}, "strict": {"pct": 96.7}}}
    assert pj.describe(out)["headline"] == "515F/806R covers 96.7%"


def test_a_run_that_failed_is_still_indexed(tmp_path):
    write_run(tmp_path, "20260101-000000",
              {"kind": "snp", "ok": False, "reason": "no primers"})
    e = pj.Store(tmp_path).get("20260101-000000")
    assert e is not None and e.ok is False


def test_dict_valued_fields_do_not_break_search():
    from primerforge.projects import Entry, _text
    e = Entry(run_id="r1", kind="design", target={"name": "glmM"},
              organism={"name": "H. pylori"}, tags=["a", {"x": 1}])
    assert "glmm" in e.haystack()
    assert _text({"name": "x"}) == "x" and _text(None) == ""
