"""PrimerForge web app.  Run it with:  streamlit run app.py"""
from __future__ import annotations

import json
import time
import traceback
from pathlib import Path

import streamlit as st

from primerforge import figures
from primerforge.ispcr import BlastMissing, require_blast
from primerforge.pipeline import Request, run
from primerforge.prompt import parse, to_request
from primerforge.report import csv_report, html_report, text_report

st.set_page_config(page_title="PrimerForge", page_icon="\U0001f9ec",
                   layout="centered")

REPORTS = Path("reports")
RUNS = Path("runs")

EXAMPLES = [
    ("Named gene, qPCR",
     "qPCR with probe for Campylobacter jejuni, hipO gene"),
    ("Named gene, gel",
     "conventional PCR for Klebsiella pneumoniae, rcsA gene"),
    ("Exclude a relative",
     "qPCR assay specific to Listeria monocytogenes, exclude Listeria innocua"),
    ("No gene \u2014 find one",
     "qPCR for Campylobacter jejuni"),
]

st.markdown("""
<style>
.block-container{max-width:880px;padding-top:2.2rem}
.pf-card{border:1px solid rgba(128,128,128,.28);border-radius:10px;
padding:16px 18px;margin:12px 0}
.pf-best{border-color:#00a86b;border-width:2px}
.pf-seq{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:13px;
word-break:break-all}
.pf-ok{color:#00794f;font-weight:600}
.pf-bad{color:#c1121f;font-weight:600}
.pf-note{font-size:13px;opacity:.75}
</style>
""", unsafe_allow_html=True)

st.title("PrimerForge")
st.caption("Primer and probe design for any organism, checked against close "
           "relatives by in-silico PCR.")

# ---------------------------------------------------------------- BLAST check
try:
    require_blast()
except BlastMissing as e:
    st.error(str(e))
    st.stop()

# ---------------------------------------------------------------- the prompt
if "prompt" not in st.session_state:
    st.session_state.prompt = EXAMPLES[0][1]

st.text_area(
    "What do you want to design?",
    key="prompt",
    height=90,
    help="Plain language. Name the organism, and a gene if you have one. "
         "Leave the gene out and a specific region is found automatically.")

cols = st.columns(len(EXAMPLES))
for c, (label, ex) in zip(cols, EXAMPLES):
    if c.button(label, use_container_width=True, help=ex):
        st.session_state.prompt = ex
        st.rerun()

p = parse(st.session_state.prompt)
st.markdown(f"**Understood as:** {p.summary()}")
for u in p.uncertain:
    st.caption(f"⚠️ {u}")

# ---------------------------------------------------------------- overrides
with st.expander("Settings"):
    c1, c2 = st.columns(2)
    organism = c1.text_input("Organism or taxid", value=p.target or "")
    gene = c2.text_input(
        "Gene (blank = find a region automatically)",
        value="" if p.sequence else (p.gene or ""))
    mode = c1.selectbox(
        "Assay", ["qpcr", "conventional"],
        index=0 if p.mode == "qpcr" else 1,
        format_func=lambda m: ("qPCR with probe" if m == "qpcr"
                               else "Conventional PCR"))
    sets = c2.slider("Candidate sets", 1, 10, 5)
    n_t = c1.slider("Target genomes", 1, 20, p.n_target_genomes or 5,
                    help="More genomes is a stronger inclusivity test and a "
                         "slower first run.")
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

seq_text = st.text_area(
    "Or paste a target sequence (FASTA or raw) — overrides the gene",
    value=p.sequence or "", height=80)

go = st.button("Design", type="primary", use_container_width=True)

# ---------------------------------------------------------------- run
if go:
    if not organism.strip():
        st.error("Name an organism first.")
        st.stop()

    req = Request(
        target=organism.strip(),
        gene=(seq_text.strip() or gene.strip() or None),
        mode=mode,
        n_target_genomes=n_t,
        n_nontarget_species=n_r,
        extra_nontargets=[x.strip() for x in extra.split(",") if x.strip()],
        max_sets=sets,
        window=window,
    )

    status = st.status("Working…", expanded=True)
    lines: list[str] = []

    def progress(msg: str) -> None:
        lines.append(msg)
        status.write(msg)

    t0 = time.time()
    try:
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

# ---------------------------------------------------------------- results
out = st.session_state.get("last")
if out:
    if not out.get("ok"):
        st.warning(out.get("reason", "nothing passed"))
        with st.expander("What Primer3 said"):
            st.json(out.get("explain", {}))
        st.stop()

    st.subheader(out["organism"])
    st.caption(
        f"{out['mode']} · {out['template']} · {out['template_gc']}% GC "
        f"· tested against {len(out['target_genomes'])} target and "
        f"{len(out['nontarget_genomes'])} non-target genomes "
        f"· {out['seconds']}s")

    for adj in out["adjustments"]:
        st.info(f"Rule adjusted: {adj}", icon="⚙️")

    if out.get("region_note"):
        st.caption(out["region_note"])

    # downloads
    REPORTS.mkdir(exist_ok=True)
    safe = "".join(c if c.isalnum() or c in "-_" else "_"
                   for c in f"{out['organism']}_{out['mode']}")
    hp = html_report(out, REPORTS / f"{safe}.html")
    cp = csv_report(out, REPORTS / f"{safe}.csv")
    d1, d2, d3 = st.columns(3)
    d1.download_button("HTML report", hp.read_bytes(), file_name=hp.name,
                       mime="text/html", use_container_width=True)
    if cp.exists():
        d2.download_button("CSV for ordering", cp.read_bytes(),
                           file_name=cp.name, mime="text/csv",
                           use_container_width=True)
    d3.download_button("result.json",
                       json.dumps(out, indent=2, default=str).encode(),
                       file_name=f"{safe}.json", mime="application/json",
                       use_container_width=True)

    for i, r in enumerate(out["results"], 1):
        s_set, ev = r["set"], r["evaluation"]
        with st.container(border=True):
            st.markdown(
                f"**Set {i}** \u00b7 score {r['score']} \u00b7 "
                f"{s_set['pair']['amplicon_len']} bp amplicon"
                + ("  \u2b50 best" if i == 1 else ""))

            table = []
            for label, key in (("Forward", "forward"), ("Reverse", "reverse"),
                               ("Probe", "probe")):
                o = s_set.get(key)
                if not o:
                    continue
                table.append({"Oligo": label,
                              "Sequence (5'\u21923')": o["seq"],
                              "Tm (\u00b0C)": o["tm"], "GC (%)": o["gc"],
                              "Length (nt)": o["len"]})
            st.dataframe(table, hide_index=True, use_container_width=True)

            st.markdown(figures.binding_map(s_set), unsafe_allow_html=True)
            st.markdown(figures.coverage_bar(ev), unsafe_allow_html=True)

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
                hide_index=True, use_container_width=True)

    with st.expander("Log"):
        st.code("\n".join(out["log"]))

    st.caption(
        "Specificity is reported only against the genomes tested; a strain "
        "absent from NCBI cannot be checked. These are candidate designs and "
        "have not been validated at the bench.")

# ---------------------------------------------------------------- history
with st.sidebar:
    st.header("Previous runs")
    rs = sorted(RUNS.glob("*/result.json"), reverse=True)[:15]
    if not rs:
        st.caption("Nothing yet.")
    for f in rs:
        try:
            d = json.loads(f.read_text())
        except Exception:                                   # noqa: BLE001
            continue
        if not d.get("ok"):
            continue
        stamp = f.parent.name
        when = f"{stamp[4:6]}/{stamp[6:8]} {stamp[9:11]}:{stamp[11:13]}"
        label = f"{when} · {d['organism']} · {d['mode']}"
        if st.button(label, key=str(f), use_container_width=True):
            st.session_state["last"] = d
            st.rerun()
