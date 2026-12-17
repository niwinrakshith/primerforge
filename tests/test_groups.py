"""Group-based design for diverse resistance families.

Checked against a real failure: the CTX-M assays were designed on a
consensus of all 267 alleles. CTX-M is five groups (1, 9, 2, 25, 8) that
differ at exactly the sites primers need, so that consensus was a chimera:
the first primer matched group 1 only, and 4 assays reached 87.6% with no
indication of which group each covered. Aligned in MEGA, the primer
visibly skipped whole blocks of rows.

tests/data/blaCTX-M_alleles.fna holds all 267 CTX-M alleles from the NCBI
AMR catalogue.
"""
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from primerforge import clarify, targets
from primerforge.prompt import parse

DATA = Path(__file__).parent / "data"


def _alleles(name):
    out, cur = [], None
    for line in open(DATA / name):
        line = line.strip()
        if line.startswith(">"):
            cur = {"allele": line[1:], "seq": ""}
            out.append(cur)
        else:
            cur["seq"] += line
    return out


CTX = _alleles("blaCTX-M_alleles.fna")
VIM = _alleles("blaVIM_alleles.fna")


def test_ctxm_splits_into_its_named_groups():
    g = targets.allele_groups("blaCTX-M", CTX)
    sizes = {x["label"]: len(x["members"]) for x in g}
    assert sizes["CTX-M-1 group"] == 132
    assert sizes["CTX-M-9 group"] == 77
    assert sizes["CTX-M-2 group"] == 28
    assert sizes["CTX-M-25 group"] == 14
    assert sizes["CTX-M-8 group"] == 4


def test_groups_are_named_after_the_family_not_an_odd_member():
    """The CTX-M-8 cluster contains KLUG-1, which has a lower number."""
    labels = [x["label"] for x in targets.allele_groups("blaCTX-M", CTX)]
    assert "CTX-M-8 group" in labels and "KLUG-1 group" not in labels


def test_known_alleles_land_in_their_group():
    g = {x["label"]: set(x["members"])
         for x in targets.allele_groups("blaCTX-M", CTX)}
    assert "blaCTX-M-15" in g["CTX-M-1 group"]
    assert "blaCTX-M-14" in g["CTX-M-9 group"]
    assert "blaCTX-M-27" in g["CTX-M-9 group"]


def test_vim_splits_into_vim2_and_vim1_groups():
    g = targets.allele_groups("blaVIM", VIM)
    top = [(x["label"], len(x["members"])) for x in g[:2]]
    assert top == [("VIM-2 group", 52), ("VIM-1 group", 39)]


def test_group_selection():
    g = targets.allele_groups("blaCTX-M", CTX)
    main = [x["label"] for x in targets.select_groups(g, 267, "main")]
    assert main == ["CTX-M-1 group", "CTX-M-9 group", "CTX-M-2 group",
                    "CTX-M-25 group"]
    assert len(targets.select_groups(g, 267, "top2")) == 2
    assert len(targets.select_groups(g, 267, "all")) == len(g)
    picked = targets.select_groups(g, 267, ["CTX-M-1", "CTX-M-9 group"])
    assert [x["label"] for x in picked] == ["CTX-M-1 group", "CTX-M-9 group"]


def test_group_answers_map_per_gene():
    a = {"groups:ctx-m": "top2", "groups:vim": "all", "mode": "qpcr"}
    assert clarify.groups_from_answers(a) == {"ctx-m": "top2", "vim": "all"}


# ---------------------------------------------------------------- end to end
needs_blast = pytest.mark.skipif(shutil.which("blastn") is None,
                                 reason="BLAST+ not installed")


@needs_blast
def test_each_ctxm_group_gets_its_own_assay(tmp_path):
    from primerforge import ispcr
    from primerforge.pipeline import Request, _design_masked, _group_plan
    from primerforge.rules import for_mode
    from primerforge import design as _d

    rules = for_mode("qpcr")
    src = tmp_path / "src"
    src.mkdir()
    fa = src / "ctx.fna"
    fa.write_text("".join(f">{a['allele']}\n{a['seq']}\n" for a in CTX))
    tgt = targets.Target(kind="amr", name="blaCTX-M",
                         include={"alleles": fa})
    tgt.groups = targets.allele_groups("blaCTX-M", CTX)
    db, n = ispcr.build_db(tgt.include, tmp_path, "t", per_record=True)
    units = [a["allele"] for a in CTX]
    seqs = [a["seq"] for a in CTX]
    cons = targets._consensus(seqs)
    first, _ = _design_masked({"seq": cons, "meta": {
        "conservation": targets._conservation(seqs)}}, rules, "qpcr", 3)
    assert first["sets"]
    results = []
    for s in first["sets"]:
        ev = ispcr.evaluate(s, db, None, rules, n, 0,
                            s["pair"]["amplicon_len"], target_units=units)
        results.append({"set": s, "evaluation": ev, "score": 0.0})
    req = Request(target="", gene="CTX-M", kind="amr", amr_groups="main",
                  max_sets=8)
    cp, gp = _group_plan(tgt, results, req, rules, tmp_path, tmp_path, db,
                         None, 0, units, lambda *_: None)
    per = {g["group"]: g for g in gp["groups"]}
    for name in ("CTX-M-1 group", "CTX-M-9 group", "CTX-M-2 group",
                 "CTX-M-25 group"):
        g = per[name]
        assert g["detected"] / g["alleles"] >= 0.90, name
    labels = sorted(a["label"] for a in gp["assays"])
    assert labels == ["CTX-M-1", "CTX-M-2", "CTX-M-25", "CTX-M-9"]
