"""Day 4: specificity-aimed design and plasmid primers (offline)."""
from pathlib import Path

import pytest

from primerforge import plasmid as pm
from primerforge import specific
from primerforge.design import tandem_repeat
from primerforge.prompt import parse, to_request

DATA = Path(__file__).parent / "data"


# ------------------------------------------------------------- specificity
def _o(seq, start, role):
    if role == "reverse":
        return {"seq": seq, "start": start, "len": len(seq)}
    return {"seq": seq, "start": start, "len": len(seq)}


TPL = "AAAACCCCGGGGTTTTACGTACGTACGTACGTAAAACCCCGGGGTTTTACGTACGTACGT"


def _set(fstart=0, flen=20, rend=59, rlen=20):
    from primerforge.degenerate import rc
    f = TPL[fstart:fstart + flen]
    r = rc(TPL[rend - rlen + 1:rend + 1])
    return {"forward": _o(f, fstart, "forward"),
            "reverse": {"seq": r, "start": rend, "len": rlen},
            "probe": None, "pair": {"penalty": 1.0}}


def test_relative_blocked_by_3prime_difference():
    ps = _set()
    rel = list(TPL)
    rel[18] = "A" if TPL[18] != "A" else "C"      # in forward's last 5 nt
    assert specific.copy_blocked(ps, "".join(rel))


def test_relative_not_blocked_by_single_5prime_difference():
    ps = _set()
    rel = list(TPL)
    rel[2] = "G"
    assert not specific.copy_blocked(ps, "".join(rel))


def test_relative_with_one_open_copy_is_not_blocked():
    ps = _set()
    blocked = list(TPL)
    blocked[18] = "A" if TPL[18] != "A" else "C"
    rows = [("relA", "".join(blocked)), ("relA", TPL)]
    b, o = specific.blocked_units(ps, rows)
    assert "relA" in o and not b


def test_rank_prefers_candidates_blocking_more_relatives():
    good, bad = _set(), _set(fstart=6)   # bad: position 18 not in its 3' end
    rel = list(TPL)
    rel[18] = "A" if TPL[18] != "A" else "C"
    ranked = specific.rank([bad, good], [("r1", "".join(rel))])
    assert ranked[0][0] is good and ranked[0][1] == 1


# ------------------------------------------------------------- repeats
def test_tandem_repeat_detected():
    assert tandem_repeat("ATCATCATCATCATCACAGCAG") == "(ATC)x5"
    assert tandem_repeat("ACGTTGCAAGCTTGCATGCC") is None
    assert tandem_repeat("AAAAAAAACGT") is None     # poly-X is Primer3's job


# ------------------------------------------------------------- plasmids
def test_genbank_parsed_with_features_and_topology():
    p = pm.read_plasmid((DATA / "pET-28a.gb").read_text())
    assert len(p["seq"]) == 5369 and p["circular"]
    kan = pm.find_feature(p, "KanR")
    assert kan and kan["start"] == 3995 and kan["end"] == 4810
    assert pm.find_feature(p, "mcs")["label"] == "MCS"


def test_fasta_and_raw_sequence_read_as_circular():
    p = pm.read_plasmid(">x\n" + "ACGT" * 50)
    assert p["circular"] and len(p["seq"]) == 200
    with pytest.raises(ValueError):
        pm.read_plasmid("not a sequence")


def test_universal_primer_sites_found_both_strands():
    p = pm.read_plasmid((DATA / "pUC19_L09137.gb").read_text())
    names = {s["name"]: s for s in pm.find_universal_sites(p["seq"])}
    assert "M13 fwd (-20)" in names and "M13 rev" in names
    assert names["M13 fwd (-20)"]["strand"] != names["M13 rev"]["strand"]


def test_rotation_puts_region_mid_sequence_and_wraps():
    seq = "".join("ACGT"[i % 4] for i in range(1000))
    rot, rs, off = pm.rotate_to_centre(seq, 950, 49)      # crosses origin
    assert pm.span(950, 49, 1000) == 100
    assert rot[rs:rs + 100] == seq[949:] + seq[:49]
    assert 400 < rs < 500


def test_remove_region_gives_empty_vector():
    seq = "A" * 100 + "C" * 50 + "G" * 100
    empty = pm.remove_region(seq, 101, 150)
    assert len(empty) == 200 and "C" not in empty


def test_overlap_with_wrapping_feature():
    assert pm._overlaps(990, 20, 5, 10, 1000)
    assert not pm._overlaps(100, 200, 300, 400, 1000)


def test_insert_check_band_sizes(tmp_path):
    from primerforge import ispcr
    ispcr.require_blast()
    p = pm.read_plasmid((DATA / "pET-28a-fuGFP.gb").read_text())
    p["universal_sites"] = pm.find_universal_sites(p["seq"])
    g = pm.find_feature(p, "fuGFP")
    r = pm.insert_check(p, g["start"], g["end"], host=None, cache=tmp_path,
                        workdir=tmp_path / "w")
    assert r["flanking"]
    b = r["flanking"][0]["set"]["bands"]
    n = g["end"] - g["start"] + 1
    assert b["with_insert"][0] - b["empty_vector"][0] == n
    o = r["orientation"][0]["set"]["bands"]
    assert o["with_insert"] and not o["empty_vector"] and not o["reversed_insert"]
    t7 = [x for x in r["standard"] if x["left"] == "T7 promoter"]
    assert t7 and t7[0]["with_insert"] - t7[0]["empty_vector"] == n


# ------------------------------------------------------------- prompt
@pytest.mark.parametrize("text,job,ins,mode", [
    ("colony PCR to check my 1.2 kb insert in pET-28a", "insert", 1200, "conventional"),
    ("primers to detect pUC19 by qPCR", "detect", None, "qpcr"),
    ("verify insert orientation in my pcDNA3.1 construct", "insert", None, "conventional"),
    ("check insert of 850 bp in my plasmid", "insert", 850, "conventional"),
])
def test_plasmid_prompts(text, job, ins, mode):
    p = parse(text)
    assert p.kind == "plasmid" and p.plasmid_job == job and p.insert_len == ins
    assert to_request(p).mode == mode


def test_organism_prompt_not_mistaken_for_plasmid():
    assert parse("qPCR for Helicobacter pylori glmM gene").kind != "plasmid"
    assert parse("qpcr primers for Enterobacteriaceae panel - blandm, ctx-m").kind == "amr"
