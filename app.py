"""PrimerForge web app.  Run it with:  streamlit run app.py"""
from __future__ import annotations

import json
import re
import time
import traceback
from pathlib import Path

import streamlit as st

from primerforge import clarify, figures, ui
from primerforge.ispcr import BlastMissing, require_blast
from primerforge.pipeline import Request, run, run_panel
from primerforge.prompt import parse, to_request
from primerforge.report import csv_report, html_report, text_report

st.set_page_config(page_title="PrimerForge", page_icon="\U0001f9ec",
                   layout="wide", initial_sidebar_state="expanded")

# ------------------------------------------------------------ optional password
# For a hosted copy: set PRIMERFORGE_PASSWORD (environment variable or the
# host's secrets) and the app asks for it first. Unset, nothing changes.
import os as _os


def _gate() -> None:
    want = _os.environ.get("PRIMERFORGE_PASSWORD", "")
    if not want:
        try:
            want = str(st.secrets.get("PRIMERFORGE_PASSWORD", ""))
        except Exception:                                   # noqa: BLE001
            want = ""
    if not want or st.session_state.get("_authed"):
        return
    st.markdown(ui.CSS, unsafe_allow_html=True)
    st.markdown(ui.HERO, unsafe_allow_html=True)
    got = st.text_input("Password", type="password")
    if got and got == want:
        st.session_state["_authed"] = True
        st.rerun()
    elif got:
        st.error("That is not the password.")
    st.stop()


_gate()

REPORTS = Path("reports")
RUNS = Path("runs")

EXAMPLES = [(t[1], t[3]) for t in ui.TILES]

st.markdown(ui.CSS, unsafe_allow_html=True)
st.markdown(ui.HERO, unsafe_allow_html=True)

# ---------------------------------------------------------------- BLAST check
try:
    require_blast()
except BlastMissing as e:
    st.error(str(e))
    st.stop()

# ---------------------------------------------------------------- the prompt
if "prompt" not in st.session_state:
    st.session_state.prompt = EXAMPLES[0][1]

st.markdown('<div class="pf-label">1 &nbsp;·&nbsp; Say what you need</div>',
            unsafe_allow_html=True)
st.text_area(
    "What do you want to design?",
    key="prompt",
    height=96,
    label_visibility="collapsed",
    placeholder="e.g. qPCR for Helicobacter pylori glmM gene",
    help="Plain language. Name the organism, and a gene if you have one. "
         "Leave the gene out and a specific region is found automatically.")


def _use_example(text: str) -> None:
    st.session_state.prompt = text


st.markdown('<div class="pf-label">or start from a template</div>',
            unsafe_allow_html=True)
for row in range(0, len(ui.TILES), 5):
    cols = st.columns(5)
    for k, (c, (ico, title, desc, ex)) in enumerate(
            zip(cols, ui.TILES[row:row + 5])):
        with c.container(key=f"tile_{row + k}"):
            st.markdown(f'<div class="pf-tile-ico">{ico}</div>'
                        f'<div class="pf-tile-t">{title}</div>'
                        f'<div class="pf-tile-d">{desc}</div>',
                        unsafe_allow_html=True)
            st.button("Use", key=f"use_{row + k}", on_click=_use_example,
                      args=(ex,), width="stretch", help=ex)

p = parse(st.session_state.prompt)
st.markdown(ui.chips([("Understood as", p.summary())]),
            unsafe_allow_html=True)

CACHE = Path("cache/genomes")
if st.session_state.get("_q_for") != st.session_state.prompt:
    try:
        st.session_state["_questions"] = clarify.questions_for(p, CACHE)
    except Exception as exc:                                # noqa: BLE001
        st.session_state["_questions"] = []
        st.session_state["_q_error"] = str(exc)
    st.session_state["_q_for"] = st.session_state.prompt
    st.session_state["_answers"] = {}

questions = st.session_state.get("_questions") or []
answers = st.session_state.setdefault("_answers", {})

if questions:
    st.info("A few things would change the result. Anything you leave alone "
            "uses the recommended option.", icon="\u2753")
    for q in questions:
        labels = [o.label for o in q.options]
        if q.allow_other:
            labels = labels + ["Other\u2026"]
        idx = 0
        if q.default is not None:
            for k, o in enumerate(q.options):
                if o.value == q.default:
                    idx = k
                    break
        pick = st.radio(q.question, labels, index=idx, key=f"q_{q.key}",
                        help=q.why or None)
        if pick == "Other\u2026":
            answers[q.key] = st.text_input("Your answer",
                                           key=f"qo_{q.key}").strip()
        else:
            answers[q.key] = next(o.value for o in q.options
                                  if o.label == pick)
        detail = next((o.detail for o in q.options if o.label == pick), "")
        if detail:
            st.caption(detail)
    p = clarify.apply_answers(p, answers)
    st.markdown(ui.chips([("Now reads as", p.summary())]),
                unsafe_allow_html=True)
else:
    for u in p.uncertain:
        st.caption(f"\u26a0\ufe0f {u}")

# ---------------------------------------------------------------- overrides
with st.expander("Settings"):
    c1, c2 = st.columns(2)
    organism = c1.text_input("Organism, gene family or taxid",
                             value=p.target or (p.genes[0] if p.genes else ""))
    gene = c2.text_input(
        "Gene or genes, comma separated (blank = find a region)",
        value="" if p.sequence else ", ".join(p.genes))
    mode = c1.selectbox(
        "Assay", ["qpcr", "sybr", "conventional"],
        index=["qpcr", "sybr", "conventional"].index(p.mode if p.mode in ("qpcr", "sybr", "conventional") else "qpcr"),
        format_func=lambda m: ("qPCR with probe" if m == "qpcr" else
                               "qPCR, SYBR Green (no probe)" if m == "sybr"
                               else "Conventional PCR"))
    sets = c2.slider("Candidate sets", 1, 10, 5)
    n_t = c1.slider("Target genomes", 3, 50, min(50, p.n_target_genomes or 50),
                    help="Picked to spread across countries, years and "
                         "studies. More is a stronger inclusivity test; large "
                         "genomes are capped by download size.")
    n_r = c2.slider("Close relatives as non-targets", 0, 15,
                    p.n_nontarget_species if p.n_nontarget_species is not None
                    else 6,
                    help="This is what decides specificity. Zero means no "
                         "exclusivity check at all.")
    extra = st.text_input(
        "Also exclude (comma separated)",
        value=", ".join(p.extra_nontargets),
        help="Organisms the taxonomy walk would not pick up, e.g. "
             "Helicobacter pylori for a Campylobacter assay.")
    window = st.slider("Region scan window (bp)", 200, 800, 400, step=50,
                       help="Only used when no gene is given.")
    host = st.text_input("Host to avoid amplifying (phage and virus assays)",
                         value=p.host or "")
    DEG = {"auto": "When needed (coverage below 95%)", "never": "Never",
           "always": "Always try"}
    degen = c1.selectbox("IUPAC degenerate bases", list(DEG),
                         format_func=DEG.get,
                         help="Degenerate bases are added only at positions "
                              "where real variants sit (seen in 2+ sequences), "
                              "never in the last 5 nt of a primer's 3' end, "
                              "at most 3 per primer (8-fold) and 1 in the probe.")

plasmid_text, pjob, pfeat, ins_len = None, "auto", None, None
walk_text, walk_region, walk_strands, read_len, walk_std = None, None, "both", 500, True
if p.walk:
    st.markdown("**The sequence to cover** — GenBank keeps the feature names "
                "and lets the walk reuse standard primers on the vector.")
    wu = st.file_uploader("Upload the sequence",
                          type=["gb", "gbk", "genbank", "fa", "fasta", "fna",
                                "txt", "seq"], key="walk_up")
    wp = st.text_area("…or paste it", height=90, key="walk_paste")
    walk_text = (wu.getvalue().decode("utf-8", "replace") if wu
                 else (wp if wp.strip() else None))
    wfeats = []
    if walk_text:
        try:
            from primerforge import plasmid as _wpm
            _wp = _wpm.read_plasmid(walk_text)
            wfeats = sorted({f["label"] for f in _wp["features"]})
            st.caption(f"{_wp['name']} · {len(_wp['seq'])} bp · "
                       f"{'circular' if _wp['circular'] else 'linear'}")
        except ValueError as e:
            st.error(str(e))
            walk_text = None
    w1, w2, w3 = st.columns(3)
    choices = ["(the whole sequence)"] + wfeats
    pick = w1.selectbox("Cover", choices,
                        index=choices.index(p.walk_region)
                        if p.walk_region in choices else 0)
    walk_region = None if pick.startswith("(") else pick
    walk_strands = w2.radio("Strands", ["both", "forward"], horizontal=True,
                            index=0 if (p.walk_strands or "both") == "both" else 1,
                            help="Reading both strands is what most labs "
                                 "accept as a verified sequence.")
    read_len = w3.slider("Good bases per read", 300, 800,
                         int(p.read_len or 500), step=50,
                         help="Peaks stay sharp for about 500 bases and are "
                              "readable out to about 750.")
    walk_std = st.checkbox("Use standard primers already on the vector "
                           "(M13, T7, SP6 …)", value=True)

bc_group, bc_marker, bc_platform, bc_pair, bc_fasta, bc_design = (
    None, None, "miseq-2x300", None, None, True)
if p.barcode:
    from primerforge import barcode as _bc
    st.markdown("**One primer pair for a whole group** — the published "
                "pairs are measured against real sequences for the group "
                "you name, and a new pair is designed from them.")
    b1, b2, b3 = st.columns([2, 1, 1])
    bc_group = b1.text_input("Group to cover", value=p.group or "",
                             help="bacteria · fungi · insects · "
                                  "Enterobacteriaceae · Aspergillus").strip()
    MK = {k: f"{v['name']} — {v['for']}" for k, v in _bc.MARKERS.items()}
    guess = p.marker or _bc.pick_marker(bc_group)
    bc_marker = b2.selectbox("Marker", list(MK), format_func=MK.get,
                             index=list(MK).index(guess)
                             if guess in MK else 0)
    PL = {k: v["name"] for k, v in _bc.PLATFORMS.items()}
    bc_platform = b3.selectbox(
        "Sequencer", list(PL), format_func=PL.get,
        index=list(PL).index(p.platform) if p.platform in PL else 0,
        help="Decides whether the amplicon is short enough for the reads "
             "to meet and be merged.")
    st.caption(_bc.MARKERS[bc_marker]["note"])
    b4, b5 = st.columns([2, 1])
    names = ["(all of them)"] + [x.name for x in _bc.pairs_for(bc_marker)]
    want = p.barcode_pair if p.barcode_pair in names else "(all of them)"
    pick = b4.selectbox("Look at one pair first", names,
                        index=names.index(want))
    bc_pair = None if pick.startswith("(") else pick
    bc_design = b5.checkbox("Design a new pair too", value=True,
                            help="Built from the alignment of this group's "
                                 "own sequences.")
    with st.expander("Use my own reference sequences instead of NCBI's"):
        bu = st.file_uploader("FASTA of the marker (a SILVA, UNITE or BOLD "
                              "export works)",
                              type=["fa", "fasta", "fna", "txt"],
                              key="bc_up")
        bp = st.text_area("…or paste it", height=80, key="bc_paste")
        bc_fasta = (bu.getvalue().decode("utf-8", "replace") if bu
                    else (bp if bp.strip() else None))
        if bc_fasta:
            got = _bc.read_fasta_text(bc_fasta)
            st.caption(f"{len(got)} sequences, "
                       f"{min((len(v) for v in got.values()), default=0)}-"
                       f"{max((len(v) for v in got.values()), default=0)} bp")

with st.expander("Ordering and bench settings"):
    from primerforge.order import SUPPLIERS as _SUP
    oc1, oc2 = st.columns(2)
    reactions = oc1.number_input(
        "Reactions to make mix for", min_value=1, max_value=384, value=10,
        help="The master mix table is worked out for this many, plus 10% "
             "for pipetting losses.")
    supplier = oc2.selectbox(
        "Order sheet layout", list(_SUP), format_func=_SUP.get,
        help="The columns each supplier's upload form expects.")

mut_text, mut_spec, mut_method, mut_feature, mut_host = None, None, "auto", None, None
if p.mutate:
    st.markdown("**The sequence to change** — GenBank keeps the feature "
                "names, so residue numbers can be counted in the right "
                "reading frame.")
    mu_up = st.file_uploader("Upload the plasmid or sequence",
                             type=["gb", "gbk", "genbank", "fa", "fasta",
                                   "fna", "txt", "seq"], key="mut_up")
    mu_paste = st.text_area("…or paste it", height=90, key="mut_paste")
    mut_text = (mu_up.getvalue().decode("utf-8", "replace") if mu_up
                else (mu_paste if mu_paste.strip() else None))
    mfeats = []
    if mut_text:
        try:
            from primerforge import mutate as _mut
            from primerforge import plasmid as _mpm
            _mp = _mpm.read_plasmid(mut_text)
            mfeats = sorted({f["label"] for f in _mp["features"]})
            _mt = (_mut.target_from_plasmid(_mp) if _mp["features"]
                   else _mut.target_from_sequence(_mp["seq"],
                                                  _mp["circular"],
                                                  _mp["name"]))
            st.caption(
                f"{_mp['name']} · {len(_mp['seq'])} bp · "
                f"{'circular' if _mp['circular'] else 'linear'}"
                + (f" · counting residues in {_mt.cds_label} "
                   f"({len(_mt.protein())} aa)" if _mt.has_cds else
                   " · no reading frame found, so give base positions"))
        except ValueError as e:
            st.error(str(e))
            mut_text = None
    m1, m2 = st.columns([2, 1])
    mut_spec = m1.text_input("The change", value=p.mutate_spec or "",
                             help="S450L · Ser450Leu · c.742G>A · "
                                  "insert FLAG after residue 5 · "
                                  "delete residues 100-120 · "
                                  "truncate at 250 · alanine scan 40-48"
                             ).strip()
    LAY = {"auto": "Pick the better one", "q5": "Back-to-back (NEB Q5)",
           "quikchange": "Overlapping (QuikChange)"}
    mut_method = m2.selectbox(
        "Primer layout", list(LAY), format_func=LAY.get,
        index=list(LAY).index(p.mutate_method) if p.mutate_method in LAY
        else 0,
        help="Back-to-back primers amplify exponentially and are what NEB "
             "advise; the overlapping layout is the classic QuikChange "
             "one and amplifies in a line.")
    m3, m4 = st.columns(2)
    choices = ["(work it out)"] + mfeats
    pick = m3.selectbox("Count residues in", choices,
                        index=choices.index(mut_feature)
                        if mut_feature in choices else 0,
                        help="Which coding sequence a residue number "
                             "refers to.")
    mut_feature = None if pick.startswith("(") else pick
    HOSTS = {"e. coli": "E. coli", "human": "Human", "yeast": "Yeast"}
    mut_host = m4.selectbox(
        "Codon usage", list(HOSTS), format_func=HOSTS.get,
        index=list(HOSTS).index(p.host.lower()) if p.host
        and p.host.lower() in HOSTS else 0,
        help="Which codon to use for a new residue, and for a tag.")

snp_spec, snp_sequence, snp_format, control_size = None, None, "auto", 450
if p.snp:
    st.markdown("**The variant** — an rs number, a mutation in a gene "
                "(with the organism and gene in Settings), or a sequence "
                "with the variant written in as `[C/T]`.")
    s1, s2 = st.columns([2, 1])
    snp_spec = s1.text_input("Variant", value=p.snp_spec or "",
                             help="rs1801133 · rpoB S450L · 23S A2143G · "
                                  "412 C>T").strip()
    FMT = {"auto": "Pick the best one", "tetra": "Tetra-primer, one tube",
           "simple": "Two tubes, one per allele",
           "qpcr": "qPCR, one probe per allele"}
    snp_format = s2.selectbox(
        "Format", list(FMT), format_func=FMT.get,
        index=list(FMT).index(p.snp_format) if p.snp_format in FMT else 0,
        help="Tetra-primer gives a genotype in one gel lane. Two tubes is "
             "more robust when the sequence either side of the variant "
             "differs a lot in GC.")
    sp = st.text_area("Your own sequence (optional) — mark the variant as "
                      "[C/T], or give its position above",
                      value=p.sequence if (p.snp and p.sequence) else "",
                      height=80, key="snp_seq")
    snp_sequence = sp.strip() or None
    if snp_format in ("auto", "tetra"):
        control_size = st.slider("Outer product (tetra-primer only)", 250,
                                 900, 450, step=25,
                                 help="The control band. The two allele "
                                      "bands are fitted inside it, far "
                                      "enough apart to tell on a gel.")

insert_text, vector_text, clone_method = None, None, "auto"
tag_name, tag_pos, clone_enzymes = None, "none", []
if p.clone:
    st.markdown("**The fragment to clone** — paste or upload it, or name an "
                "organism and gene above and leave this empty.")
    ci1, ci2 = st.columns(2)
    up_i = ci1.file_uploader("Insert file (GenBank or FASTA)",
                             type=["gb", "gbk", "genbank", "fa", "fasta",
                                   "fna", "txt", "seq"], key="ins_up")
    pasted_i = ci2.text_area("…or paste the insert", height=90, key="ins_paste")
    insert_text = (up_i.getvalue().decode("utf-8", "replace") if up_i
                   else (pasted_i if pasted_i.strip() else None))
    ifeat = None
    if insert_text:
        try:
            from primerforge import plasmid as _pm
            _ip = _pm.read_plasmid(insert_text)
            labels = sorted({f["label"] for f in _ip["features"]})
            ci1.caption(f"{_ip['name']} · {len(_ip['seq'])} bp"
                        + (f" · {len(labels)} features" if labels else ""))
            if labels:
                ifeat = ci1.selectbox("Which feature is the insert?",
                                      ["(the whole sequence)"] + labels)
                ifeat = None if ifeat.startswith("(") else ifeat
        except ValueError as e:
            st.error(str(e))
            insert_text = None
    st.markdown("**The destination vector**")
    cv1, cv2 = st.columns(2)
    up_v = cv1.file_uploader("Vector file (GenBank keeps the feature names)",
                             type=["gb", "gbk", "genbank", "fa", "fasta",
                                   "fna", "txt", "seq"], key="vec_up")
    pasted_v = cv2.text_area("…or paste the vector", height=90, key="vec_paste")
    vector_text = (up_v.getvalue().decode("utf-8", "replace") if up_v
                   else (pasted_v if pasted_v.strip() else None))
    if vector_text:
        try:
            from primerforge import plasmid as _pm2
            _vp = _pm2.read_plasmid(vector_text)
            cv1.caption(f"{_vp['name']} · {len(_vp['seq'])} bp · "
                        f"{'circular' if _vp['circular'] else 'linear'}")
        except ValueError as e:
            st.error(str(e))
            vector_text = None
    METHODS = {"auto": "Pick the best for this vector",
               "restriction": "Restriction sites",
               "gibson": "Gibson / NEBuilder / In-Fusion",
               "goldengate": "Golden Gate (BsaI, BsmBI…)"}
    cm1, cm2, cm3 = st.columns(3)
    clone_method = cm1.selectbox("Method", list(METHODS),
                                 index=list(METHODS).index(p.clone_method or "auto"),
                                 format_func=METHODS.get)
    POS = {"none": "No tag", "n": "N-terminal", "c": "C-terminal"}
    tag_pos = cm2.selectbox("Fuse to a vector tag", list(POS),
                            index=list(POS).index(p.tag_position or "none"),
                            format_func=POS.get,
                            help="The construct is translated to check the "
                                 "fusion is in frame.")
    tag_name = cm3.text_input("Tag name in the vector", value=p.tag or "His") \
        if tag_pos != "none" else None
    clone_enzymes = [x.strip() for x in
                     st.text_input("Enzymes to use (optional, comma separated)",
                                   value=", ".join(p.enzymes)).split(",")
                     if x.strip()]
if p.kind == "plasmid":
    st.markdown("**Your plasmid**: GenBank (.gb) keeps the feature names; "
                "FASTA works too. From SnapGene or Benchling: *Export \u2192 GenBank*.")
    up = st.file_uploader("Upload plasmid file",
                          type=["gb", "gbk", "genbank", "ape", "fa", "fasta",
                                "fna", "txt", "seq"])
    pasted = st.text_area("\u2026or paste it here", height=100, key="plasmid_paste")
    if up is not None:
        plasmid_text = up.getvalue().decode("utf-8", "replace")
    elif pasted.strip():
        plasmid_text = pasted
    feats = []
    if plasmid_text:
        try:
            from primerforge import plasmid as _pm
            _pp = _pm.read_plasmid(plasmid_text)
            feats = sorted({f["label"] for f in _pp["features"]})
            st.caption(f"{_pp['name']} \u00b7 {len(_pp['seq'])} bp \u00b7 "
                       f"{'circular' if _pp['circular'] else 'linear'} \u00b7 "
                       f"{len(feats)} labelled features")
        except ValueError as e:
            st.error(str(e))
            plasmid_text = None
    JOBS = {"insert": "Check an insert (colony PCR)",
            "detect": "Detect this plasmid",
            "feature": "Amplify one feature"}
    words = st.session_state.prompt.lower()
    # a feature named in the request (KanR, fuGFP ...)
    named = next((f for f in feats if len(f) >= 3 and f.lower() in words), None)
    default_job = p.plasmid_job or ("feature" if (p.gene or named) else "insert")
    pjob = st.radio("What do you need?", list(JOBS), format_func=JOBS.get,
                    index=list(JOBS).index(default_job), horizontal=True)
    if pjob in ("insert", "feature") and feats:
        guess = named
        if pjob == "insert" and not guess:
            guess = next((f for f in feats if f.lower() in ("mcs", "multiple cloning site")), None)
        label = ("Insert (or the cloning site of an empty vector)"
                 if pjob == "insert" else "Feature")
        pfeat = st.selectbox(label, feats,
                             index=feats.index(guess) if guess in feats else 0)
    if pjob == "insert":
        ins_len = st.number_input(
            "Expected insert size, bp (only for an empty vector)",
            min_value=0, max_value=20000, value=int(p.insert_len or 0), step=50,
            help="If the file is the finished construct, leave 0: the insert "
                 "is read from the file.") or None
    seq_text = ""
else:
    seq_text = st.text_area(
        "Or paste a target sequence (FASTA or raw) — overrides the gene",
        value=p.sequence or "", height=80)

st.markdown('<div class="pf-label">2 &nbsp;·&nbsp; Design it</div>',
            unsafe_allow_html=True)
go = st.button("\u26a1  Design primers", type="primary", width="stretch")

# ---------------------------------------------------------------- run
if go:
    if p.barcode and not (bc_group or bc_fasta):
        st.error("Name the group to cover, or upload your own sequences.")
        st.stop()
    if p.mutate and not mut_text:
        st.error("Upload or paste the sequence to change first.")
        st.stop()
    if p.mutate and not mut_spec:
        st.error("Say what to change, for example S450L.")
        st.stop()
    if p.snp and not (snp_spec or snp_sequence):
        st.error("Name the variant first, or paste a sequence with it "
                 "marked as [C/T].")
        st.stop()
    if p.walk and not walk_text:
        st.error("Upload or paste the sequence to cover first.")
        st.stop()
    if p.clone and not vector_text:
        st.error("Upload or paste the destination vector first.")
        st.stop()
    if p.kind == "plasmid" and not plasmid_text:
        st.error("Upload or paste the plasmid first.")
        st.stop()
    if not organism.strip() and not p.snp and not p.mutate and not p.barcode:
        st.error("Name an organism, gene family or sequence first.")
        st.stop()

    gene_list = [g.strip() for g in gene.split(",") if g.strip()]
    cover_family, cover_pct = clarify.coverage_from_answers(answers)
    group_choice = clarify.groups_from_answers(answers)

    req = Request(
        asked=st.session_state.prompt.strip(),
        reactions=reactions,
        supplier=supplier,
        target=organism.strip(),
        gene=(seq_text.strip() or (gene_list[0] if gene_list else None)),
        mode=mode,
        kind=(p.kind or "auto"),
        host=(mut_host if p.mutate else (host.strip() or None)),
        n_target_genomes=min(n_t, 20),
        n_genomes=n_t,
        degenerate=degen,
        n_nontarget_species=n_r,
        extra_nontargets=[x.strip() for x in extra.split(",") if x.strip()],
        max_sets=sets,
        window=window,
        cover_family=cover_family,
        cover_target_pct=cover_pct,
        amr_groups=group_choice.get(gene_list[0] if gene_list else "", "main"),
        plasmid_text=plasmid_text,
        plasmid_job=pjob,
        plasmid_feature=pfeat,
        insert_len=ins_len,
        rt=p.rt,
        variant=p.variant,
        clone=p.clone,
        clone_method=clone_method,
        insert_text=insert_text,
        insert_feature=(ifeat if p.clone else None),
        vector_text=vector_text,
        tag=(tag_name if tag_pos != "none" else None),
        tag_position=tag_pos,
        enzymes=clone_enzymes,
        walk=p.walk,
        walk_region=walk_region,
        walk_strands=walk_strands,
        read_len=read_len,
        walk_vector_primers=walk_std,
        barcode=p.barcode,
        group=bc_group,
        marker=bc_marker,
        platform=bc_platform,
        barcode_pair=bc_pair,
        barcode_fasta=bc_fasta,
        design_new=bc_design,
        mutate=p.mutate,
        mutate_spec=mut_spec,
        mutate_method=mut_method,
        mutate_feature=mut_feature,
        snp=p.snp,
        snp_spec=snp_spec,
        snp_sequence=snp_sequence,
        snp_format=snp_format,
        control_size=control_size,
    )
    if p.walk:
        req.plasmid_text = walk_text
    if p.mutate and mut_text:
        req.plasmid_text = mut_text
    if p.kind == "plasmid":
        req.host = host.strip() or "Escherichia coli"

    status = st.status("Working\u2026", expanded=True)

    def progress(msg: str) -> None:
        status.write(msg)

    t0 = time.time()
    try:
        groups = p.panels or ([{"name": "panel", "genes": gene_list}]
                              if len(gene_list) > 1 else [])
        if groups and not seq_text.strip() and p.kind != "plasmid":
            outs = []
            for grp in groups:
                status.write(f"=== {grp['name']} ===")
                spec = [{"name": g, "gene": g,
                         "amr_groups": group_choice.get(g, "main")}
                        for g in grp["genes"]]
                o = run_panel(spec, req, progress=progress)
                o["panel_name"] = grp["name"]
                outs.append(o)
            out = outs[0] if len(outs) == 1 else {
                "ok": any(o.get("ok") for o in outs),
                "is_multi": True, "panels": outs, "mode": req.mode,
            }
        else:
            out = run(req, progress=progress)
    except Exception as e:                                  # noqa: BLE001
        status.update(label="Failed", state="error")
        st.error(str(e))
        with st.expander("Details"):
            st.code(traceback.format_exc())
        st.stop()

    status.update(label=f"Done in {time.time() - t0:.0f}s", state="complete",
                  expanded=False)
    st.session_state["last"] = out
    st.session_state["last_req"] = dict(req.__dict__)


def _run_with_choice(choice: str) -> None:
    """Re-run the last request with the gene the user picked."""
    kw = dict(st.session_state["last_req"])
    kw["gene_choice"] = choice
    req2 = Request(**kw)
    status = st.status("Working\u2026", expanded=True)
    t1 = time.time()
    try:
        o = run(req2, progress=lambda m: status.write(m))
    except Exception as e:                                  # noqa: BLE001
        status.update(label="Failed", state="error")
        st.error(str(e))
        st.stop()
    status.update(label=f"Done in {time.time() - t1:.0f}s", state="complete",
                  expanded=False)
    st.session_state["last"] = o
    st.session_state["last_req"] = dict(req2.__dict__)
    st.rerun()

# ---------------------------------------------------------------- results
def _render_panel(out) -> None:
    """A panel is reported as one reaction, not as a list of designs."""
    pc = out["panel"]
    name = out.get("panel_name", "Panel")
    st.subheader(f"{name} \u00b7 {pc['n_assays']} assays")
    st.caption(f"{pc['n_oligos']} oligos, {pc['n_pairs_checked']} oligo pairs "
               f"checked \u00b7 primer Tm {pc['tm']['min']}-{pc['tm']['max']} "
               f"\u00b0C")
    for v in pc["verdict"]:
        st.markdown(f"- {v}")

    for tube in pc["tubes"]:
        with st.container(border=True):
            st.markdown(f"**Tube {tube['tube']}**")
            rows = []
            for a in out["assays"]:
                if a["name"] not in tube["assays"]:
                    continue
                chan = next((c["channel"] for c in (tube["channels"] or [])
                             if c["assay"] == a["name"]), "")
                rows.append({
                    "Assay": a["name"], "Channel": chan,
                    "Detects % (of its target)": a["coverage_pct"],
                    "Forward": a["forward"], "Reverse": a["reverse"],
                    "Probe": a["probe"] or "",
                    "Amplicon": a["amplicon_len"],
                })
            st.dataframe(rows, hide_index=True, width="stretch")

    if pc["cross_dimers"]:
        st.warning(f"{len(pc['cross_dimers'])} problem(s) remain inside a tube:")
        for d in pc["cross_dimers"]:
            st.markdown(f"- `{d['a']}` \u00d7 `{d['b']}` \u2014 {d['why']}")
    else:
        st.success("No dimers or overlapping oligos inside any tube.")
    if pc.get("separated"):
        with st.expander(f"{len(pc['separated'])} problem(s) avoided by "
                         "separate tubes"):
            for d in pc["separated"]:
                st.markdown(f"- `{d['a']}` \u00d7 `{d['b']}` \u2014 {d['why']}")

    if out.get("failures"):
        for f in out["failures"]:
            st.error(f"{f['name']}: {f['error']}")

    with st.expander("Log"):
        st.code("\n".join(out.get("log", [])))


out = st.session_state.get("last")
if out and out.get("is_multi"):
    for sub in out["panels"]:
        if sub.get("ok"):
            _render_panel(sub)
        else:
            st.error(sub.get("reason", "panel failed"))
    st.caption(
        "Specificity is reported only against the sequences tested. These "
        "are candidate designs and have not been validated at the bench.")
    st.stop()

if out and out.get("is_panel"):
    _render_panel(out)
    st.caption(
        "Specificity is reported only against the sequences tested. These "
        "are candidate designs and have not been validated at the bench.")
    st.stop()

def _oligo_table(s_set: dict) -> list:
    rows = []
    for label, key in (("Forward", "forward"), ("Reverse", "reverse"),
                       ("Probe", "probe")):
        o = s_set.get(key)
        if o:
            rows.append({"Oligo": label, "Sequence (5'\u21923')": o["seq"],
                         "Tm (\u00b0C)": f"{o['tm']}", "GC (%)": o["gc"],
                         "Length (nt)": o["len"]})
    return rows


def render_plasmid(out: dict) -> None:
    from primerforge.figures import gel_lanes
    pl = out["plasmid"]
    st.subheader(f"{out['organism']} \u00b7 {out['length']} bp")
    bits = []
    if pl.get("markers"):
        bits.append("resistance: " + ", ".join(m["name"] for m in pl["markers"]))
    if pl.get("universal_sites"):
        bits.append("standard primer sites: "
                    + ", ".join(sorted({u["name"] for u in pl["universal_sites"]})))
    if out.get("host"):
        bits.append(f"checked against {out['host']} genome")
    st.caption(" \u00b7 ".join(bits))
    for n_ in out.get("notes", []):
        st.caption("\u2022 " + n_)
    if out["job"] == "insert":
        reg = out["region"]
        st.markdown(f"**Insert check around {reg['label']}** "
                    f"({reg['start']}\u2013{reg['end']}, {reg['length']} bp)")
        if out.get("standard"):
            st.markdown("Standard primers you may already have:")
            st.dataframe([{"Primers": f"{x['left']} + {x['right']}",
                           "Band with insert (bp)": x["with_insert"],
                           "Band, empty vector (bp)": x["empty_vector"]}
                          for x in out["standard"]], hide_index=True, width="stretch")
        for title, key, lanes_of in (
                ("Flanking primers (band size shows the insert)", "flanking",
                 lambda b: [("insert", b["with_insert"]), ("empty", b["empty_vector"])]),
                ("Orientation primers (band only if the insert is in and the right way round)",
                 "orientation",
                 lambda b: [("insert", b["with_insert"]), ("empty", b["empty_vector"]),
                            ("reversed", b.get("reversed_insert", []))])):
            rs = out.get(key) or []
            if not rs:
                continue
            st.markdown(f"#### {title}")
            for i, r in enumerate(rs, 1):
                with st.container(border=True):
                    ev = r["evaluation"]
                    b = r["set"]["bands"]
                    st.markdown(f"**Set {i}**"
                                + (" \u00b7 \u26a0\ufe0f " + "; ".join(r["set"]["warnings"])
                                   if r["set"].get("warnings") else "")
                                + (f" \u00b7 {len(ev['nontarget_products'])} product(s) "
                                   "in the host genome" if ev["nontarget_products"] else ""))
                    st.dataframe(_oligo_table(r["set"]), hide_index=True, width="stretch")
                    st.html(gel_lanes(lanes_of(b)))
    else:
        reg = out.get("region")
        st.markdown("**Primers inside " + (reg["label"] if reg else "the plasmid") + "**")
        for i, r in enumerate(out.get("sets") or [], 1):
            with st.container(border=True):
                s_ = r["set"]
                ev = r["evaluation"]
                st.markdown(f"**Set {i}** \u00b7 {s_['pair']['amplicon_len']} bp at "
                            f"{s_['plasmid_pos'][0]}\u2013{s_['plasmid_pos'][1]} \u00b7 "
                            f"overlaps: {', '.join(s_['overlaps']) or 'no labelled feature'}"
                            + (" \u00b7 shared backbone" if r.get("backbone") else "")
                            + (f" \u00b7 {len(ev['nontarget_products'])} product(s) in the host"
                               if ev["nontarget_products"] else " \u00b7 no host products"))
                st.dataframe(_oligo_table(s_), hide_index=True, width="stretch")
    from primerforge.report import plasmid_csv, plasmid_html
    rd = Path(out["run_dir"])
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_") or "plasmid"
    hp = plasmid_html(out, rd / "report.html")
    cp = plasmid_csv(out, rd / "primers.csv")
    d1, d2 = st.columns(2)
    d1.download_button("HTML report", hp.read_bytes(), file_name=f"{safe}_report.html",
                       mime="text/html", width="stretch")
    d2.download_button("CSV for ordering", cp.read_bytes(),
                       file_name=f"{safe}_primers.csv", mime="text/csv",
                       width="stretch")
    with st.expander("Features in the file"):
        st.dataframe([{"Feature": f["label"], "Type": f["type"],
                       "Start": f["start"], "End": f["end"],
                       "From": f.get("source", "file")} for f in pl["features"]],
                     hide_index=True, width="stretch")


def render_rt(out: dict) -> None:
    g = out["gene"]
    st.subheader(f"{g['symbol']} \u00b7 {g['organism']}")
    bits = [g["description"], f"GeneID {g['gene_id']}",
            {"qpcr": "RT-qPCR with probe", "sybr": "RT-qPCR, SYBR Green"}.get(
                out["mode"], "RT-PCR"),
            f"designed on {out['reference']}",
            f"{len(out['exons'])} exons, {len(out['junctions'])} junctions"]
    st.caption(" \u00b7 ".join(b for b in bits if b))
    if len(out["all_variants"]) > 1:
        st.caption("Transcript variants: " + ", ".join(out["all_variants"]))
    for n_ in out.get("notes", []):
        st.caption("\u2022 " + n_)
    for i, r in enumerate(out["results"], 1):
        s_ = r["set"]
        ev = r["evaluation"]
        rt = s_["rt"]
        with st.container(border=True):
            st.markdown(
                f"**Set {i}** \u00b7 score {r['score']} \u00b7 "
                f"{s_['pair']['amplicon_len']} bp"
                + ("  \u2b50 best" if i == 1 else ""))
            st.markdown(("\u2705 " if rt["junction"] or not rt["gdna_products"]
                         else "\u26a0\ufe0f ") + rt["how"])
            st.dataframe(_oligo_table(s_), hide_index=True, width="stretch")
            line = [f"detects {ev['inclusivity_n']}/{ev['inclusivity_total']} "
                    "transcript variant(s)"]
            line.append("genomic DNA: "
                        + (", ".join(f"{x} bp" for x in rt["gdna_products"])
                           if rt["gdna_products"] else "no product"))
            if ev["nontarget_products"]:
                others = sorted({q["genome"].split("|")[0]
                                 for q in ev["nontarget_products"]})
                line.append("also amplifies " + ", ".join(others[:5])
                            + (" \u2026" if len(others) > 5 else ""))
            elif out.get("transcriptome_checked", True):
                line.append("no other transcript of this organism")
            st.caption(" \u00b7 ".join(line))
            for w in s_.get("warnings", []):
                st.caption("\u26a0\ufe0f " + w)
    with st.expander("Exon map"):
        st.dataframe([{"Exon": i, "On the transcript": f"{e['t0']}\u2013{e['t1']}",
                       "Length (nt)": e["t1"] - e["t0"] + 1}
                      for i, e in enumerate(out["exons"], 1)],
                     hide_index=True, width="stretch")
        if out["junctions"]:
            st.dataframe([{"Junction": f"exon {j['exons'][0]}\u2013{j['exons'][1]}",
                           "At transcript position": j["pos"],
                           "Intron (bp)": j["intron"]} for j in out["junctions"]],
                         hide_index=True, width="stretch")


def render_clone(out: dict) -> None:
    ins, vec = out["insert"], out["vector"]
    st.subheader(f"{ins['name']} → {vec['name']}")
    bits = [f"insert {ins['length']} bp from {ins['source']}",
            f"vector {vec['length']} bp"]
    if out.get("tag"):
        bits.append(f"{out['tag_position'].upper()}-terminal {out['tag']} fusion")
    bits.append("tried: " + ", ".join(out["methods_tried"]))
    st.caption(" · ".join(bits))
    for n_ in out.get("notes", []):
        st.caption("• " + n_)
    NAMES = {"restriction": "Restriction cloning", "gibson": "Gibson assembly",
             "goldengate": "Golden Gate"}
    for i, d in enumerate(out["designs"], 1):
        with st.container(border=True):
            head = f"**{i}. {NAMES.get(d['method'], d['method'])}**"
            if d["enzymes"]:
                head += " · " + " + ".join(d["enzymes"])
            head += f" · score {d['score']} · product {d['product_len']} bp"
            if d["construct_len"]:
                head += f" · construct {d['construct_len']} bp"
            st.markdown(head)
            rows = []
            for o in (d["forward"], d["reverse"]):
                rows.append({
                    "Primer": o["role"].title(),
                    "Sequence (5'→3')": o["seq"],
                    "Tail": o["tail"] or "—",
                    "Anneals": o["anneal"],
                    "Anneal Tm (°C)": o["tm_anneal"],
                    "Length (nt)": o["len"]})
            st.dataframe(rows, hide_index=True, width="stretch")
            fr = d["frame"]
            if fr.get("checked"):
                ok = fr["in_frame"] and not fr["stop_before_insert_end"]
                st.markdown(("✅ " if ok else "⚠️ ")
                            + ("in frame with the vector's "
                               f"{out.get('tag', 'tag')}" if fr["in_frame"]
                               else "NOT in frame with the vector's tag"))
                cols = st.columns(2)
                cols[0].caption(f"N junction: …{fr['junction_n']}…")
                if fr.get("c_tag"):
                    cols[1].caption(
                        f"C junction: …{fr['junction_c']}… · "
                        f"{fr['c_tag']} "
                        + ("in frame" if fr["c_tag_in_frame"] else "OUT of frame"))
                if fr.get("protein"):
                    with st.expander("Predicted protein"):
                        st.code("\n".join(fr["protein"][k:k + 60]
                                          for k in range(0, len(fr["protein"]), 60)))
            for w in d["warnings"]:
                st.caption("⚠️ " + w)
            for n_ in d["notes"]:
                st.caption("• " + n_)


def render_walk(out: dict) -> None:
    from primerforge.figures import walk_map
    w = out["walk"]
    cov = w["coverage"]
    st.subheader(f"{out['organism']} · {out['label']}")
    st.caption(f"{w['length']} bp of a {out['template_len']} bp "
               f"{'circular' if w['circular'] else 'linear'} sequence · "
               f"{w['read']} bp reads, {w['dead']} bp dead zone, "
               f"{w['overlap']} bp overlap · "
               f"{out['n_new']} primers to order"
               + (f", {out['n_standard']} standard" if out["n_standard"] else ""))
    c1, c2, c3 = st.columns(3)
    c1.metric("Covered", f"{cov['either_pct']}%")
    c2.metric("On both strands", f"{cov['both_pct']}%")
    c3.metric("Primers", len(w["forward"]) + len(w["reverse"]))
    st.html(walk_map(_WalkView(w), out["plasmid"]["features"]))
    for n_ in out.get("notes", []):
        st.caption("⚠️ " + n_)
    rows = []
    for x in w["forward"] + w["reverse"]:
        rows.append({
            "Primer": x["name"],
            "Sequence (5'→3')": x["seq"],
            "Direction": "forward" if x["strand"] == "+" else "reverse",
            "Binds at": x["start"],
            "Reads": f"{x['read_from']}–{x['read_to']}",
            "Tm (°C)": x["tm"], "GC (%)": x["gc"], "nt": x["length"],
            "Order?": "already standard" if x["source"] != "designed" else "yes",
            "Notes": "; ".join(x["warnings"])})
    st.dataframe(rows, hide_index=True, width="stretch")


class _WalkView:
    """Lets the figure read a saved walk the same way as a fresh one."""
    class _P:
        def __init__(self, d):
            self.__dict__.update(d)

    def __init__(self, w):
        self._w = dict(w)
        self._w["forward"] = [self._P(x) for x in w["forward"]]
        self._w["reverse"] = [self._P(x) for x in w["reverse"]]

    def __getitem__(self, k):
        return self._w[k]


def render_order(out: dict) -> None:
    """What to order and how to run it, the same for every mode."""
    pr = out.get("protocol")
    if not pr or not pr.get("oligos"):
        return
    st.divider()
    st.markdown("### What to order")
    head, rows = pr["order_header"], pr["order_rows"]
    st.dataframe([dict(zip(head, r)) for r in rows], hide_index=True,
                 width="stretch")
    st.caption(f"Laid out for {pr['supplier_label']}. A probe is HPLC "
               "because unpurified chains carry the reporter without the "
               "quencher and lift the background of every well.")
    for n in dict.fromkeys(o["note"] for o in pr["oligos"] if o.get("note")):
        st.caption(n)
    rd = Path(out["run_dir"])
    from primerforge.report import order_csv
    op = order_csv(out, rd / "order.csv", pr["supplier"])
    st.download_button("Order sheet (CSV)", op.read_bytes(),
                       file_name=f"{pr['supplier']}_order.csv",
                       mime="text/csv", width="stretch", key="ordercsv")
    c1, c2 = st.columns(2)
    with c1:
        st.markdown("**When the tubes arrive**")
        st.dataframe([{"Oligo": r["name"],
                       "TE for a 100 uM stock": f"{r['buffer_uL']} ul",
                       "if the tube says": f"{r['assume_nmol']:.0f} nmol"}
                      for r in pr["resuspension"]], hide_index=True,
                     width="stretch")
        d = pr["dilution"]
        st.caption(f"Working stock: {d['stock_uL']} ul of that into "
                   f"{d['water_uL']} ul water gives {d['total_uL']} ul at "
                   f"{d['working_uM']} uM.")
    with c2:
        if pr.get("mix"):
            m = pr["mix"]
            st.markdown(f"**Master mix — {m['reactions']} reactions "
                        f"({m['label']})**")
            st.dataframe([{"Component": r["component"],
                           "Per reaction": f"{r['per_reaction_uL']} ul",
                           f"×{m['reactions']}+{m['excess_pct']}%":
                           f"{r['mix_uL']} ul"} for r in m["rows"]],
                         hide_index=True, width="stretch")
            st.caption(f"{m['mix_per_reaction_uL']} ul per tube, then "
                       f"{m['template_uL']} ul template: "
                       f"{m['template_note']}.")
    if pr.get("mix_note"):
        st.warning(pr["mix_note"])
    for tube in pr.get("tubes") or []:
        st.caption(f"Tube {tube['allele']}: "
                   + ", ".join(tube["primers"])
                   + f" → {tube['product_bp']} bp")
    if pr.get("cycling"):
        st.markdown("**Cycling**")
        st.dataframe([{"Step": c["step"], "Temp": c["temp"],
                       "Time": c["time"], "": c["note"]}
                      for c in pr["cycling"]], hide_index=True,
                     width="stretch")
        if pr["anneal"].get("ok"):
            a = pr["anneal"]
            st.caption(f"Annealing at {a['ta']} °C — {a['why']} "
                       f"({a['lowest_tm']} °C); the primers are "
                       f"{a['spread']} °C apart. First time out, try "
                       f"{a['gradient'][0]}–{a['gradient'][-1]} °C.")
    with st.expander("Running it, controls, and what to do if it fails"):
        for i, step in enumerate(pr["steps"], 1):
            st.markdown(f"{i}. {step}")
        if pr.get("controls"):
            st.markdown("**Controls**")
            st.dataframe([{"Control": a, "What": b, "Why": c}
                          for a, b, c in pr["controls"]], hide_index=True,
                         width="stretch")
        if pr.get("trouble"):
            st.markdown("**If it does not work**")
            for what, why in pr["trouble"]:
                st.markdown(f"- **{what}** — {why}")


def render_barcode(out: dict) -> None:
    from primerforge.barcode import PLATFORMS, with_adapters
    from primerforge.report import barcode_csv, barcode_html
    mi = out["marker_info"]
    st.subheader(f"{out['group']} · {mi['name']}")
    st.caption(f"{out['source']} · measured for "
               f"{PLATFORMS.get(out['platform'], {}).get('name', out['platform'])}")
    st.caption(mi["note"])
    for n in out.get("notes", []):
        st.info(n)
    best = out.get("best")
    if best:
        st.success(
            f"{best['pair']['name']} covers {best['strict']['pct']:.1f}% of "
            f"this group and tells {best['resolution']['pct']:.1f}% of its "
            "sequences apart"
            + ("." if best["fit"]["ok"] else ", but does not fit the run."))
    st.markdown("**Published pairs, measured on this group**")
    st.html(figures.coverage_bars(out["published"]))
    rows = []
    for r in out["published"]:
        pr, stx = r["pair"], r["strict"]
        rows.append({
            "Pair": pr["name"], "Region": pr["region"],
            "Covers": f"{stx['pct']:.1f}%",
            "Relaxed": f"{r['relaxed']['pct']:.1f}%",
            "Amplicon": (f"{stx['size_min']}-{stx['size_max']} bp"
                         if stx["size_min"] else "—"),
            "Tells apart": f"{r['resolution']['pct']:.1f}%",
            "On this run": "fits" if r["fit"]["ok"]
            else "; ".join(r["fit"]["notes"]),
            "From": pr["source"]})
    st.dataframe(rows, hide_index=True, width="stretch")
    st.caption("Covers: amplified with no mismatch in the last five bases "
               "and at most three anywhere. Tells apart: the share of "
               "sequences whose amplicon differs from every other — the "
               "ceiling on what the sequencing can resolve.")
    for r in out["published"]:
        if r["strict"]["genera_lost"]:
            st.warning(f"{r['pair']['name']} misses these genera outright: "
                       + ", ".join(r["strict"]["genera_lost"]))
    with st.expander("The oligos"):
        orows = []
        for r in out["published"]:
            pr = r["pair"]
            pos = r.get("ecoli") or {}
            for role, name, seq, fold in (
                    ("forward", pr["fname"], pr["forward"], pr["fold"][0]),
                    ("reverse", pr["rname"], pr["reverse"], pr["fold"][1])):
                orows.append({"Pair": pr["name"], "Primer": name,
                              "Sequence (5'→3')": seq, "nt": len(seq),
                              "Mixtures": f"{fold}×",
                              "E. coli position": pos.get(role) or "—"})
        st.dataframe(orows, hide_index=True, width="stretch")
    if out.get("designed"):
        st.markdown("**Designed from this group's own alignment**")
        drows = []
        for i, d in enumerate(out["designed"], 1):
            drows.append({
                "#": i, "Forward": d["forward"]["seq"],
                "Reverse": d["reverse"]["seq"],
                "Mixtures": f"{d['forward']['fold']}× / "
                            f"{d['reverse']['fold']}×",
                "Covers": f"{d['coverage']['pct']:.1f}%",
                "Amplicon": f"{d['coverage']['size_min']}-"
                            f"{d['coverage']['size_max']} bp",
                "Tells apart": f"{d['resolution']['pct']:.1f}%",
                "On this run": "fits" if d["fit"]["ok"] else "too long"})
        st.dataframe(drows, hide_index=True, width="stretch")
        st.caption("Built from this group's sequences, so they fit it "
                   "better than a pair meant for all bacteria — and they "
                   "have been tested on nothing else.")
    chosen = best or (out["published"][0] if out["published"] else None)
    if chosen:
        with st.expander("Ordering, with Illumina overhangs"):
            ad = with_adapters(chosen["pair"]["forward"],
                               chosen["pair"]["reverse"])
            st.code(ad["forward"] + "\n" + ad["reverse"], language=None)
            st.caption(ad["note"])
    st.caption("Coverage is measured against the sequences above and "
               "nothing else. A group is only as well represented as the "
               "genomes NCBI holds for it.")
    rd = Path(out["run_dir"])
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_",
                  f"{out['group']}_{out['marker']}").strip("_")
    hp = barcode_html(out, rd / "report.html")
    cp = barcode_csv(out, rd / "primers.csv")
    c1, c2 = st.columns(2)
    c1.download_button("HTML report", hp.read_bytes(),
                       file_name=f"{safe}.html", mime="text/html",
                       width="stretch", key="bch")
    c2.download_button("CSV for ordering", cp.read_bytes(),
                       file_name=f"{safe}.csv", mime="text/csv",
                       width="stretch", key="bcc")


def render_mutate(out: dict) -> None:
    from primerforge.report import METHOD_LABEL
    pl = out["plasmid"]
    st.subheader(pl["name"])
    st.caption(f"{pl['length']} bp · "
               f"{'circular' if pl['circular'] else 'linear'}"
               + (f" · residues counted in {pl['cds']} "
                  f"({pl['residues']} aa)" if pl.get("cds") else ""))
    for n in out.get("notes", []):
        st.info(n)
    for i, r in enumerate(out["results"]):
        if len(out["results"]) > 1:
            st.markdown(f"### {r['label']}")
        if not r["recommended"]:
            why = next((d.get("reason") for d in r["by_method"].values()
                        if d.get("reason")), "could not be designed")
            st.warning(why)
            continue
        order = [r["recommended"]] + [m for m in r["by_method"]
                                      if m != r["recommended"]]
        labels = [METHOD_LABEL[m] + (" — recommended"
                                     if m == r["recommended"] else "")
                  for m in order]
        for tab, m in zip(st.tabs(labels), order):
            with tab:
                _render_edit(out, r, m, i)


def _render_edit(out: dict, r: dict, method: str, idx: int) -> None:
    from primerforge.report import mutate_csv, mutate_html
    d = r["by_method"][method]
    if not d.get("ok"):
        st.warning(d.get("reason", "could not be designed"))
        return
    st.html(figures.mutate_map(d, r["edit"]))
    rows = []
    for o in d["oligos"]:
        note = []
        if o["tail"]:
            note.append(f"5' {len(o['tail'])} nt carry the change")
        note += o["warnings"]
        rows.append({"Primer": o["name"], "Sequence (5'→3')": o["seq"],
                     "nt": o["length"], "Tm": f"{o['tm']:.1f} °C",
                     "GC": f"{o['gc']:.0f}%", "Notes": "; ".join(note)})
    st.dataframe(rows, hide_index=True, width="stretch")
    st.caption(d["layout"])
    chk = d["check"]
    if chk.get("same_molecule") and not chk["problems"]:
        st.success(f"The {chk['product_len']} bp product closes to exactly "
                   "the plasmid asked for.")
    for n in chk.get("notes", []):
        st.caption(n)
    for n in chk.get("problems", []):
        st.error(n)
    dg = d.get("digest") or {}
    with st.expander("Screening the colonies"):
        if dg.get("gained") or dg.get("lost"):
            st.dataframe(
                [{"Enzyme": x["enzyme"], "Sites before": x["before"],
                  "Sites after": x["after"],
                  "Change": "gained" if x["after"] > x["before"] else "lost"}
                 for x in (dg.get("gained", []) + dg.get("lost", []))[:12]],
                hide_index=True, width="stretch")
        else:
            st.caption("No enzyme changes its cutting, so screen by "
                       "sequencing or colony PCR.")
        for sopt in d.get("screen", [])[:4]:
            st.caption(f"A silent {sopt['from']}>{sopt['to']} at codon "
                       f"{sopt['codon']} would add a unique "
                       f"{sopt['enzyme']} site without touching the "
                       "protein.")
    with st.expander("At the bench"):
        for step in d.get("protocol", []):
            st.markdown(f"- {step}")
    rd = Path(out["run_dir"])
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", r["label"]).strip("_") or "edit"
    hp = mutate_html(out, rd / f"report_{idx}_{method}.html", idx, method)
    cp = mutate_csv(out, rd / f"primers_{idx}_{method}.csv", method)
    c1, c2 = st.columns(2)
    c1.download_button("HTML report", hp.read_bytes(),
                       file_name=f"{safe}_{method}.html", mime="text/html",
                       width="stretch", key=f"mh_{idx}_{method}")
    c2.download_button("CSV for ordering", cp.read_bytes(),
                       file_name=f"{safe}_{method}.csv", mime="text/csv",
                       width="stretch", key=f"mc_{idx}_{method}")


def render_snp(out: dict) -> None:
    from primerforge.report import FORMAT_NAME
    v = out["variant"]
    head = f"{v['ref']}>{v['alt']}"
    if v.get("gene"):
        head += f" in {v['gene']}"
    if out.get("organism"):
        head += f" · {out['organism']}"
    st.subheader(v["name"])
    st.caption(head + " · from " + v["source"])
    st.code(f"{v['flank_left']}[{v['ref']}/{v['alt']}]{v['flank_right']}",
            language=None)
    for n in out.get("notes", []):
        st.info(n)
    names = [f for f in ("tetra", "simple", "qpcr")
             if out["assays"].get(f, {}).get("ok")]
    order = ([out["recommended"]] +
             [f for f in names if f != out["recommended"]])
    labels = [FORMAT_NAME[f] + (" — recommended" if f == out["recommended"]
                                else "") for f in order]
    for tab, fmt in zip(st.tabs(labels), order):
        with tab:
            _render_assay(out, fmt)
    bad = [f for f in ("tetra", "simple", "qpcr")
           if not out["assays"].get(f, {}).get("ok")]
    for f in bad:
        st.caption(f"{FORMAT_NAME[f]}: {out['assays'][f].get('reason', '')}")


def _render_assay(out: dict, fmt: str) -> None:
    a = out["assays"][fmt]
    v = out["variant"]
    for w in a.get("warnings", []):
        st.warning(w)
    st.html(figures.snp_map(a, v))
    rows = []
    for o in a["oligos"]:
        role = {"allele-specific": f"specific for {o.get('allele', '')}",
                "outer": "outer", "common": "common",
                "probe": f"probe for {o.get('allele', '')}"}.get(o["kind"],
                                                                 o["kind"])
        rows.append({"Oligo": o["name"], "Sequence (5'→3')": o["seq"],
                     "Role": role,
                     "Tm": f"{o.get('tm_match') or o['tm']:.1f} °C",
                     "GC": f"{o['gc']:.0f}%", "nt": o["length"],
                     "Notes": "; ".join(o["warnings"])})
    st.dataframe(rows, hide_index=True, width="stretch")
    mm = [o for o in a["oligos"] if o["kind"] == "allele-specific"]
    if mm:
        st.caption("Each allele-specific primer ends on its own allele and "
                   "carries a deliberate " + mm[0]["mismatch_class"] +
                   " mismatch at the third base from the 3' end, so the "
                   "other allele has two mismatches and does not amplify.")
    if fmt == "qpcr":
        st.markdown("**What you should see**")
        st.dataframe([{"Genotype": g, "Channels": ", ".join(c) or "none"}
                      for g, c in a["check"]["channels"].items()],
                     hide_index=True, width="stretch")
    else:
        st.markdown("**Expected gel**")
        st.html(figures.genotype_gel(a["check"]["lanes"]))
    for n in a["check"]["notes"]:
        st.caption("⚠️ " + n)
    for n in a["check"]["problems"]:
        st.error(n)
    st.caption(out["genome_note"])
    sv = (out.get("survey") or {}).get(fmt)
    if sv and sv["n_found"]:
        st.markdown(f"**Across {sv['n']} genomes** — {sv['n_agree']} of "
                    f"{sv['n_found']} called the allele the genome carries "
                    f"({sv['n_ref']} {v['ref']}, {sv['n_alt']} {v['alt']})")
        with st.expander("Per genome"):
            st.dataframe([{"Genome": r["genome"], "Base": r["base"] or "—",
                           "Call": r["call"] or r["note"],
                           "Bands": ", ".join(str(b) for b in r["bands"])}
                          for r in sv["rows"]], hide_index=True,
                         width="stretch")
    from primerforge.report import snp_csv, snp_html
    rd = Path(out["run_dir"])
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", v["name"]).strip("_") or "snp"
    hp = snp_html(out, rd / f"report_{fmt}.html", fmt)
    cp = snp_csv(out, rd / f"primers_{fmt}.csv", fmt)
    d1, d2 = st.columns(2)
    d1.download_button("HTML report", hp.read_bytes(),
                       file_name=f"{safe}_{fmt}.html", mime="text/html",
                       width="stretch", key=f"h_{fmt}")
    d2.download_button("CSV for ordering", cp.read_bytes(),
                       file_name=f"{safe}_{fmt}.csv", mime="text/csv",
                       width="stretch", key=f"c_{fmt}")


if out and out.get("kind") == "barcode":
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing designed"))
    else:
        render_barcode(out)
        render_order(out)
    st.stop()


if out and out.get("kind") == "mutate":
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing designed"))
    else:
        render_mutate(out)
        render_order(out)
    st.stop()


if out and out.get("kind") == "snp":
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing designed"))
    else:
        render_snp(out)
        render_order(out)
    st.stop()


if out and out.get("kind") == "walk":
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing designed"))
    else:
        render_walk(out)
        from primerforge.report import walk_csv, walk_html
        rd = Path(out["run_dir"])
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_") or "walk"
        hp = walk_html(out, rd / "report.html")
        cp = walk_csv(out, rd / "primers.csv")
        d1, d2 = st.columns(2)
        d1.download_button("HTML report", hp.read_bytes(),
                           file_name=f"{safe}_walk.html", mime="text/html",
                           width="stretch")
        d2.download_button("CSV for ordering", cp.read_bytes(),
                           file_name=f"{safe}_walk.csv", mime="text/csv",
                           width="stretch")
        render_order(out)
    st.stop()


if out and out.get("kind") == "clone":
    if out.get("needs_choice"):
        st.warning(out["reason"])
        st.caption("Genes found: "
                   + ", ".join(c["key"] for c in out.get("candidates", [])))
    elif not out.get("ok"):
        st.warning(out.get("reason", "nothing designed"))
    else:
        render_clone(out)
        from primerforge.report import clone_csv, clone_html
        rd = Path(out["run_dir"])
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_") or "clone"
        hp = clone_html(out, rd / "report.html")
        cp = clone_csv(out, rd / "primers.csv")
        d1, d2 = st.columns(2)
        d1.download_button("HTML report", hp.read_bytes(),
                           file_name=f"{safe}_report.html", mime="text/html",
                           width="stretch")
        d2.download_button("CSV for ordering", cp.read_bytes(),
                           file_name=f"{safe}_primers.csv", mime="text/csv",
                           width="stretch")
        render_order(out)
    st.stop()


if out and out.get("kind") == "rt":
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing designed"))
    else:
        render_rt(out)
        from primerforge.report import rt_csv, rt_html
        rd = Path(out["run_dir"])
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", out["organism"]).strip("_") or "rt"
        hp = rt_html(out, rd / "report.html")
        cp = rt_csv(out, rd / "primers.csv")
        d1, d2 = st.columns(2)
        d1.download_button("HTML report", hp.read_bytes(),
                           file_name=f"{safe}_report.html", mime="text/html",
                           width="stretch")
        d2.download_button("CSV for ordering", cp.read_bytes(),
                           file_name=f"{safe}_primers.csv", mime="text/csv",
                           width="stretch")
        render_order(out)
    st.stop()


if out and out.get("kind") == "plasmid":
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing designed"))
        if out.get("feature_names"):
            st.caption("Features in this file: " + ", ".join(out["feature_names"]))
    else:
        render_plasmid(out)
        render_order(out)
    st.stop()

if out and out.get("needs_choice"):
    cands = out.get("candidates") or []
    st.warning(f"**{out['reason']}.** Which one do you want?", icon="\u2753")
    labels = []
    for c in cands:
        bits = [c["key"]]
        if c["product"] and c["product"] != c["key"]:
            bits.append(c["product"])
        extra_bits = f"{c['length']} bp"
        if c["copies"] > 1:
            extra_bits += f", {c['copies']} copies"
        sep = " \u2014 "
        labels.append(f"{sep.join(bits)} ({extra_bits})")
    labels.append("Other\u2026")
    pick = st.radio(f"Genes in the {out['organism']} annotation", labels,
                    key="gene_pick")
    if pick == "Other\u2026":
        choice = st.text_input("Gene name or locus tag", key="gene_other").strip()
    else:
        choice = cands[labels.index(pick)]["key"]
    if st.button("Design with this gene", type="primary", width="stretch") and choice:
        _run_with_choice(choice)
    st.stop()

if out:
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing passed"))
        with st.expander("What Primer3 said"):
            st.json(out.get("explain", {}))
        st.stop()

    st.subheader(out["organism"])
    st.caption(
        f"{out['mode']} · {out['template']} · {out['template_gc']}% GC "
        f"· tested against {out.get('n_include', len(out['target_genomes']))} "
        f"{out.get('include_unit', 'target genomes')} and "
        f"{out.get('n_exclude', len(out['nontarget_genomes']))} "
        f"{out.get('exclude_unit', 'non-target genomes')} "
        f"· {out['seconds']}s")
    for n_ in out.get("notes", []):
        st.caption("\u2022 " + n_)

    plain_best = max((r["evaluation"]["inclusivity_pct"] for r in out["results"]
                      if not r.get("degenerate")), default=None)
    deg_best = max((r["evaluation"]["inclusivity_pct"] for r in out["results"]
                    if r.get("degenerate")), default=None)
    if deg_best is not None:
        st.info(f"Plain primers reach **{plain_best}%** of "
                f"{out.get('include_unit', 'targets')}; with IUPAC degenerate "
                f"bases **{deg_best}%**. Both are listed below so you can "
                "choose. A degenerate primer is a mix: each exact variant is a "
                "fraction of the total concentration.", icon="\U0001f9ec")

    for adj in out["adjustments"]:
        st.info(f"Rule adjusted: {adj}", icon="⚙️")

    if out.get("region_note"):
        st.caption(out["region_note"])

    gp = out.get("group_plan")
    if gp:
        cp = out["coverage_plan"]
        st.markdown(f"**{cp['n_assays']} assay(s) detect {cp['covered']}/"
                    f"{cp['total']} alleles ({cp['pct']}%)**")
        st.dataframe([{
            "Group": g["group"].replace(" group", ""),
            "Alleles": g["alleles"],
            "Detected": f"{g['detected']}/{g['alleles']}",
            "Covered by choice": "yes" if g["selected"] else "not selected",
        } for g in gp["groups"]], hide_index=True, width="stretch")
        st.dataframe([{
            "Assay": a["label"], "Forward": a["forward"],
            "Reverse": a["reverse"], "Probe": a["probe"] or "",
            "Detects": ", ".join(f"{k.replace(' group', '')} {v}"
                                 for k, v in a["by_group"].items()),
        } for a in gp["assays"]], hide_index=True, width="stretch")

    # downloads
    REPORTS.mkdir(exist_ok=True)
    safe = "".join(c if c.isalnum() or c in "-_" else "_"
                   for c in f"{out['organism']}_{out['mode']}")
    hp = html_report(out, REPORTS / f"{safe}.html")
    cp = csv_report(out, REPORTS / f"{safe}.csv")
    d1, d2, d3 = st.columns(3)
    d1.download_button("HTML report", hp.read_bytes(), file_name=hp.name,
                       mime="text/html", width="stretch")
    if cp.exists():
        d2.download_button("CSV for ordering", cp.read_bytes(),
                           file_name=cp.name, mime="text/csv",
                           width="stretch")
    d3.download_button("result.json",
                       json.dumps(out, indent=2, default=str).encode(),
                       file_name=f"{safe}.json", mime="application/json",
                       width="stretch")

    # ---- headline numbers and an interactive comparison of the sets
    _b = out["results"][0]
    _bev, _bs = _b["evaluation"], _b["set"]
    _incl = _bev.get("inclusivity_pct")
    _nt = _bev.get("nontarget_total") or 0
    _ex_ok = _bev.get("exclusivity_ok")
    _tms = [o["tm"] for o in (_bs.get("forward"), _bs.get("reverse"))
            if o and isinstance(o.get("tm"), (int, float))]
    st.markdown(ui.stats([
        (f"{_incl}%" if _incl is not None else "n/a", "of targets detected",
         ui.tone(_incl, 95, 80)),
        (("clean" if _ex_ok else "cross-reacts") if _nt else "not tested",
         f"against {_nt} non-targets" if _nt else "specificity",
         ("good" if _ex_ok else "bad") if _nt else "warn"),
        (f"{_bs['pair']['amplicon_len']} bp", "amplicon", ""),
        (f"{min(_tms):.1f}\u2013{max(_tms):.1f} \u00b0C" if _tms else "n/a",
         "primer Tm", ""),
        (str(len(out["results"])), "candidate sets", ""),
    ]), unsafe_allow_html=True)

    if len(out["results"]) > 1:
        try:
            import altair as alt
            import pandas as pd
            _rows = [{"Set": f"Set {n}",
                      "Amplicon (bp)": x["set"]["pair"]["amplicon_len"],
                      "Targets detected (%)": x["evaluation"].get(
                          "inclusivity_pct") or 0,
                      "Score": x["score"],
                      "Type": "IUPAC" if x.get("degenerate") else "plain",
                      "Clean vs non-targets": (
                          "yes" if x["evaluation"].get("exclusivity_ok")
                          else "no")}
                     for n, x in enumerate(out["results"], 1)]
            _ch = (alt.Chart(pd.DataFrame(_rows))
                   .mark_circle(opacity=.9, stroke="#0b1220", strokeWidth=2)
                   .encode(
                       x=alt.X("Amplicon (bp):Q",
                               scale=alt.Scale(zero=False)),
                       y=alt.Y("Targets detected (%):Q",
                               scale=alt.Scale(domain=[
                                   max(0, min(r_["Targets detected (%)"]
                                              for r_ in _rows) - 5), 101])),
                       size=alt.Size("Score:Q", legend=None,
                                     scale=alt.Scale(range=[200, 900])),
                       color=alt.Color("Type:N", scale=alt.Scale(
                           domain=["plain", "IUPAC"],
                           range=["#2dd4bf", "#f59e0b"])),
                       tooltip=["Set", "Amplicon (bp)",
                                "Targets detected (%)", "Score", "Type",
                                "Clean vs non-targets"])
                   .properties(height=230)
                   .configure(background="transparent")
                   .configure_axis(labelColor="#9fb0c6", titleColor="#9fb0c6",
                                   gridColor="#243049", domainColor="#334155")
                   .configure_legend(labelColor="#9fb0c6",
                                     titleColor="#9fb0c6")
                   .interactive())
            with st.expander("Compare the candidate sets (hover for "
                             "details)", expanded=True):
                st.altair_chart(_ch, width="stretch")
        except Exception as _exc:                           # noqa: BLE001
            st.caption(f"(comparison chart unavailable: {_exc})")

    st.markdown('<div class="pf-label">Candidate sets</div>',
                unsafe_allow_html=True)
    for i, r in enumerate(out["results"], 1):
        s_set, ev = r["set"], r["evaluation"]
        _star = "\u2b50 " if i == 1 else ""
        _title = (f"{_star}Set {i} \u00b7 "
                  f"{s_set['pair']['amplicon_len']} bp \u00b7 "
                  f"{ev.get('inclusivity_pct')}% detected \u00b7 "
                  f"{'IUPAC' if r.get('degenerate') else 'plain'}")
        with st.expander(_title, expanded=(i == 1)):
            is_deg = bool(r.get("degenerate"))
            st.markdown(
                f"**Set {i}** \u00b7 score {r['score']} \u00b7 "
                f"{s_set['pair']['amplicon_len']} bp amplicon"
                + (" \u00b7 **IUPAC degenerate** "
                   f"({s_set['degenerate']['total_fold']}-fold primer mix)"
                   if is_deg else " \u00b7 plain")
                + ("  \u2b50 best" if i == 1 else "")
                + (" \u2014 ranked first because it detects more targets "
                   "than any plain set" if r.get("promoted") else ""))

            _present = [(lab, s_set.get(k)) for lab, k in
                        (("Forward", "forward"), ("Reverse", "reverse"),
                         ("Probe", "probe")) if s_set.get(k)]
            for _col, (_lab, _o) in zip(st.columns(len(_present)), _present):
                with _col:
                    st.markdown(ui.oligo_card(_lab, _o["seq"], _o["tm"],
                                              _o["gc"], _o["len"]),
                                unsafe_allow_html=True)
                    st.code(_o["seq"], language=None)

            table = []
            for label, key in (("Forward", "forward"), ("Reverse", "reverse"),
                               ("Probe", "probe")):
                o = s_set.get(key)
                if not o:
                    continue
                tm = (f"{o['tm_range'][0]}\u2013{o['tm_range'][1]}"
                      if o.get("tm_range") else f"{o['tm']}")
                row = {"Oligo": label,
                       "Sequence (5'\u21923')": o["seq"],
                       "Tm (\u00b0C)": tm, "GC (%)": o["gc"],
                       "Length (nt)": o["len"]}
                if is_deg:
                    row["Fold"] = o.get("fold", 1)
                table.append(row)
            st.dataframe(table, hide_index=True, width="stretch")
            if is_deg:
                miss = []
                for key in ("forward", "reverse", "probe"):
                    o = s_set.get(key) or {}
                    for u in o.get("unresolved", []):
                        if u.get("why") != "insertion/deletion":
                            miss.append(f"{key} position {u['pos'] + 1}: "
                                        f"{u['why']}")
                if miss:
                    st.caption("Variants left uncovered: " + "; ".join(miss[:6]))

            st.markdown(figures.binding_map(s_set), unsafe_allow_html=True)
            st.markdown(figures.coverage_bar(ev), unsafe_allow_html=True)

            orep = ev.get("oligos")
            if orep:
                st.caption("How each oligo matches the target sequences "
                           "(Tm drop = cost of the mismatches)")
                st.dataframe([{
                    "Oligo": k.capitalize(),
                    "Perfect": f"{o['perfect']}/{o['total']}",
                    "1 mismatch": o["one_mismatch"],
                    "2+ mismatches": o["two_plus"],
                    "Not found": o["absent"],
                    "Binds well": f"{o['binds']}/{o['total']}",
                    "Median Tm drop (\u00b0C)": o["median_tm_drop"],
                } for k, o in orep.items()], hide_index=True,
                    width="stretch")
            if ev.get("amplified_without_probe"):
                n_np = len(ev["amplified_without_probe"])
                st.warning(f"{n_np} target(s) amplify but the probe would "
                           "not bind: no signal, so not counted as detected.")

            if ev["nontarget_total"] and not ev["exclusivity_ok"]:
                names: dict = {}
                for q in ev["nontarget_products"]:
                    acc, _, nm = q["genome"].partition(":")
                    names.setdefault(nm.replace("_", " ") or acc,
                                     []).append(q["size"])
                st.markdown("**Also amplifies:**")
                for nm, sizes in sorted(names.items()):
                    extra_n = f" \u00d7{len(sizes)}" if len(sizes) > 1 else ""
                    st.markdown(
                        f"- {nm} \u2014 "
                        + ", ".join(f"{x} bp" for x in sorted(set(sizes)))
                        + extra_n)

            if ev["off_target_in_targets"]:
                st.warning(f"{len(ev['off_target_in_targets'])} additional "
                           "product(s) inside the target genomes.")
            if ev["probe_binds_all"] is False:
                st.warning("The probe does not bind inside every amplicon.")
            for w in s_set.get("warnings", []):
                st.warning(w)
            alt = (s_set.get("probe") or {}).get("alt_strand_seq")
            if alt:
                st.markdown(
                    "Alternative probe strand (C-rich): "
                    f"<span class='pf-seq'>{alt}</span>",
                    unsafe_allow_html=True)
            with st.expander("Amplicon sequence"):
                st.code(s_set["pair"]["amplicon_seq"], language=None)

    if out["mode"] == "conventional":
        st.subheader("Expected gel")
        st.markdown(figures.gel(out["results"][:5]), unsafe_allow_html=True)
        st.caption("Simulated from predicted product sizes; migration is "
                   "approximate.")

    if out.get("regions"):
        with st.expander("Regions found by the automatic search"):
            st.dataframe(
                [{"Region": r["id"],
                  "Present in": f"{r['present_in']}/{r['of_targets']}",
                  "Mean identity (%)": r["mean_identity"],
                  "GC (%)": r["gc"]} for r in out["regions"]],
                hide_index=True, width="stretch")

    with st.expander("Log"):
        st.code("\n".join(out["log"]))

    st.caption(
        "Specificity is reported only against the genomes tested; a strain "
        "absent from NCBI cannot be checked. These are candidate designs and "
        "have not been validated at the bench.")
    render_order(out)

# ------------------------------------------------------- projects, history
from primerforge.projects import Store, compare as compare_runs
from primerforge.projects import export as export_project
from primerforge.projects import search as search_runs

store = Store(RUNS)
store.save()

with st.sidebar:
    st.markdown('<div class="pf-brand">Primer<span>Forge</span></div>',
                unsafe_allow_html=True)
    st.caption("Your saved runs")
    query = st.text_input("Search", placeholder="gene, variant, plasmid, "
                                                "or a primer sequence",
                          key="run_search",
                          help="A sequence is matched against the primers "
                               "themselves, either strand, so a tube you "
                               "cannot place leads back to its run.")
    kinds = sorted({e.kind for e in store.sorted()})
    pick_kind = st.selectbox("Kind", ["any"] + kinds, key="run_kind")
    projects = sorted(p for p in store.projects() if p)
    pick_proj = st.selectbox("Project", ["any"] + projects, key="run_proj")
    rows = search_runs(store, query,
                       kind="" if pick_kind == "any" else pick_kind,
                       project="" if pick_proj == "any" else pick_proj,
                       limit=40)
    st.caption(f"{len(rows)} run{'s' if len(rows) != 1 else ''}"
               + (f" of {len(store.entries)}" if query or
                  pick_kind != "any" or pick_proj != "any" else ""))
    for e in rows[:25]:
        when = e.when[5:16] if e.when else e.run_id
        line = f"{'★ ' if e.starred else ''}{when} · {e.label[:34]}"
        if st.button(line, key=f"open_{e.run_id}", width="stretch",
                     help=e.headline or e.kind):
            got = store.result(e.run_id)
            if got:
                st.session_state["last"] = got
                st.session_state["opened"] = e.run_id
                st.rerun()

    opened = st.session_state.get("opened")
    if opened and store.get(opened):
        e = store.get(opened)
        with st.expander("Name this run", expanded=False):
            nm = st.text_input("Name", value=e.name, key="lab_name")
            pj = st.text_input("Project", value=e.project, key="lab_proj")
            star = st.checkbox("Star it", value=e.starred, key="lab_star")
            if st.button("Save", key="lab_save", width="stretch"):
                store.label(opened, name=nm, project=pj, starred=star)
                st.success("Saved.")
                st.rerun()

    with st.expander("Compare two runs"):
        ids = [e.run_id for e in store.sorted()]
        if len(ids) < 2:
            st.caption("Two runs are needed.")
        else:
            def _lab(rid):
                x = store.get(rid)
                return f"{rid[4:13]} {x.label[:26]}" if x else rid
            ca = st.selectbox("First", ids, key="cmp_a",
                              format_func=_lab)
            cb = st.selectbox("Second", ids, index=min(1, len(ids) - 1),
                              key="cmp_b", format_func=_lab)
            if st.button("Compare", key="cmp_go", width="stretch"):
                st.session_state["compare"] = (ca, cb)
                st.rerun()

    with st.expander("Export a project"):
        choices = (projects or []) + ["everything"]
        which = st.selectbox("Project", choices, key="exp_which")
        if st.button("Write it out", key="exp_go", width="stretch"):
            folder = RUNS / "exports" / re.sub(r"[^A-Za-z0-9._-]+", "_",
                                               which)
            got = export_project(store, which, folder,
                                 every=which == "everything")
            if got["ok"]:
                st.success(f"{len(got['runs'])} run(s), {got['oligos']} "
                           f"oligos written to {got['folder']}")
                st.caption(f"Open {got['index']}")
            else:
                st.warning(got.get("reason", "nothing to export"))


# ------------------------------------------------------------ comparison
pair = st.session_state.get("compare")
if pair:
    ra, rb = pair
    oa, ob = store.result(ra), store.result(rb)
    st.divider()
    st.subheader("Two runs, side by side")
    if not (oa and ob):
        st.warning("One of those runs no longer has a result on disk.")
    else:
        c = compare_runs(oa, ob)
        ea, eb = store.get(ra), store.get(rb)
        h1, h2 = st.columns(2)
        h1.markdown(f"**{ea.label if ea else ra}**  \n"
                    f"<span class=meta>{ra} · {c['kind_a']}</span>",
                    unsafe_allow_html=True)
        h2.markdown(f"**{eb.label if eb else rb}**  \n"
                    f"<span class=meta>{rb} · {c['kind_b']}</span>",
                    unsafe_allow_html=True)
        st.info(c["verdict"])
        if c["shared_oligos"]:
            st.markdown("**Oligos in both**")
            st.dataframe([{"Sequence": o["seq"],
                           "In the first": o["name_a"],
                           "In the second": o["name_b"],
                           "": "renamed" if o["renamed"] else ""}
                          for o in c["shared_oligos"]], hide_index=True,
                         width="stretch")
        o1, o2 = st.columns(2)
        for col, side, rid in ((o1, "only_a", ra), (o2, "only_b", rb)):
            if c[side]:
                with col:
                    st.markdown(f"**Only in {rid[4:13]}**")
                    st.dataframe([{"Name": o["name"],
                                   "Sequence": o["seq"]}
                                  for o in c[side]], hide_index=True,
                                 width="stretch")
        changed = [n for n in c["numbers"] if n["changed"]]
        if changed:
            st.markdown("**What moved**")
            st.dataframe([{"": n["what"], "First": n["a"],
                           "Second": n["b"],
                           "Change": (f"{n['delta']:+}"
                                      if isinstance(n["delta"],
                                                    (int, float)) else "")}
                          for n in changed], hide_index=True,
                         width="stretch")
        if c["settings"]:
            st.markdown("**Settings that differed**")
            st.dataframe([{"": n["what"], "First": n["a"],
                           "Second": n["b"]} for n in c["settings"]],
                         hide_index=True, width="stretch")
        if c["asked_a"] or c["asked_b"]:
            st.caption(f"Asked: “{c['asked_a']}” · “{c['asked_b']}”")
    if st.button("Close the comparison", width="stretch"):
        del st.session_state["compare"]
        st.rerun()
