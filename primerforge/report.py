"""S6: text and HTML reports."""
from __future__ import annotations

import csv
import html
import json
import re
from pathlib import Path

from . import figures


def _pretty(label: str) -> str:
    """GCF_008245025.1:Campylobacter_lari -> Campylobacter lari (GCF_008245025.1)"""
    acc, _, name = label.partition(":")
    name = name.replace("_", " ").strip()
    return f"{name} ({acc})" if name else acc


def _group_nontarget(products: list) -> list:
    """One line per genome, not one per binding site. Several identical hits
    usually mean a multi-copy locus (rRNA operons), not several problems."""
    by: dict = {}
    for q in products:
        by.setdefault(q["genome"], []).append(q["size"])
    return [(_pretty(k), len(v), sorted(set(v))) for k, v in sorted(by.items())]


def _tm(o) -> str:
    r = o.get("tm_range")
    return f"{r[0]}-{r[1]}" if r else f"{o['tm']}"


def _kind(r) -> str:
    if r.get("degenerate"):
        return f"IUPAC degenerate, {r['set']['degenerate']['total_fold']}-fold primer mix"
    return "plain"


def _summary(out) -> str | None:
    plain = [r["evaluation"]["inclusivity_pct"] for r in out["results"]
             if not r.get("degenerate")]
    deg = [r["evaluation"]["inclusivity_pct"] for r in out["results"]
           if r.get("degenerate")]
    if not deg:
        return None
    return (f"Plain primers reach {max(plain) if plain else 0}% of "
            f"{out.get('include_unit', 'targets')}; with IUPAC degenerate bases "
            f"{max(deg)}%. A degenerate primer is ordered as a mixed-base oligo "
            "(R = A/G, Y = C/T ...); each exact variant is a fraction of the "
            "total, so use it only where the extra coverage matters.")


def _oligo_rows(s):
    rows = [("Forward", s["forward"]), ("Reverse", s["reverse"])]
    if s.get("probe"):
        rows.append(("Probe", s["probe"]))
    return rows


def text_report(out: dict, top: int = 3) -> str:
    if not out.get("ok"):
        return (f"No primer sets passed.\nReason: {out.get('reason')}\n"
                + json.dumps(out.get("explain", {}), indent=2))
    L = []
    A = L.append
    A(f"PrimerForge — {out['mode']} design")
    A(f"Organism : {out['organism']} (taxid {out['taxid']})")
    A(f"Template : {out['template']}")
    A(f"GC       : {out['template_gc']}%")
    for adj in out["adjustments"]:
        A(f"  adjusted: {adj}")
    A(f"Tested   : {out.get('n_include', len(out['target_genomes']))} "
      f"{out.get('include_unit', 'target genomes')}, "
      f"{out.get('n_exclude', len(out['nontarget_genomes']))} "
      f"{out.get('exclude_unit', 'non-target genomes')}")
    for n in out.get("notes", []):
        A(f"Note     : {n}")
    if _summary(out):
        A(f"IUPAC    : {_summary(out)}")
    A("")
    for i, r in enumerate(out["results"][:top], 1):
        s, ev = r["set"], r["evaluation"]
        A(f"--- Set {i}   score {r['score']}  "
          f"amplicon {s['pair']['amplicon_len']} bp  ({_kind(r)}) ---")
        for label, o in _oligo_rows(s):
            A(f"  {label:<8} {o['seq']}")
            A(f"  {'':<8} Tm {_tm(o)} C   GC {o['gc']}%   {o['len']} nt")
        A(f"  Inclusivity : {ev['inclusivity_n']}/{ev['inclusivity_total']} "
          f"{out.get('include_unit', 'target genomes')} "
          f"({ev['inclusivity_pct']}%)")
        if ev["nontarget_total"]:
            A(f"  Exclusivity : "
              + (f"clean — no product in any of "
                 f"{ev['nontarget_total']} {out.get('exclude_unit', 'non-targets')}"
                 if ev["exclusivity_ok"]
                 else f"FAILS — amplifies {len(ev['nontarget_products'])} "
                      f"non-target site(s)"))
            for nm, n, sizes in _group_nontarget(ev["nontarget_products"]):
                sz = ", ".join(f"{x} bp" for x in sizes)
                A(f"                {nm} - {sz}" + (f" x{n}" if n > 1 else ""))
        for k, o in (ev.get("oligos") or {}).items():
            A(f"  {k.capitalize():<11} : perfect {o['perfect']}/{o['total']}, "
              f"1 mismatch {o['one_mismatch']}, 2+ {o['two_plus']}, "
              f"binds well {o['binds']}/{o['total']}")
        if ev.get("amplified_without_probe"):
            A(f"  No signal   : {len(ev['amplified_without_probe'])} amplify but "
              "the probe would not bind")
        if ev["off_target_in_targets"]:
            A(f"  Off-target  : {len(ev['off_target_in_targets'])} extra "
              f"product(s) inside target genomes")
        if ev["probe_binds_all"] is False:
            A("  Probe       : does NOT bind inside every amplicon")
        for w in s.get("warnings", []):
            A(f"  Warning     : {w}")
        if (s.get("probe") or {}).get("alt_strand_seq"):
            A(f"  Alt probe   : {s['probe']['alt_strand_seq']}  "
              f"(reverse complement — use this strand)")
        A("")
    A("Specificity is only ever 'against the genomes tested'. "
      "A strain absent from NCBI cannot be checked here.")
    A("These are candidate designs. Validate at the bench before use.")
    return "\n".join(L)


CSS = """
body{font:15px/1.6 -apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
max-width:960px;margin:0 auto;padding:28px 20px;color:#14110f;background:#fff}
h1{font-size:26px;margin:0 0 4px}h2{font-size:18px;margin:28px 0 8px}
.meta{color:#5d574f;font-size:14px;margin-bottom:18px}
.card{border:1px solid #ddd8d0;border-radius:8px;padding:16px;margin:14px 0}
.card.best{border-color:#00a86b;border-width:2px}
table{border-collapse:collapse;width:100%;margin:8px 0}
th,td{text-align:left;padding:6px 8px;border-bottom:1px solid #eee;font-size:14px}
th{color:#5d574f;font-weight:600}
code,.seq{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:13px;
word-break:break-all}
.ok{color:#00794f;font-weight:600}.bad{color:#c1121f;font-weight:600}
.warn{background:#fff6e5;border-left:3px solid #d08700;padding:8px 10px;
margin:8px 0;font-size:14px}
.note{color:#5d574f;font-size:13px;margin-top:24px;border-top:1px solid #eee;
padding-top:12px}
.bar{height:8px;background:#eee;border-radius:4px;overflow:hidden;margin-top:4px}
.bar>i{display:block;height:100%;background:#00a86b}
.adj{background:#f1f6ff;border-left:3px solid #2f6fd0;padding:8px 10px;
margin:6px 0;font-size:13px}
.fig{margin:14px 0 6px}
.legend{display:flex;gap:16px;flex-wrap:wrap;font-size:13px;color:#5d574f;
margin:2px 0 10px}
.legend i{display:inline-block;width:11px;height:11px;border-radius:3px;
margin-right:5px;vertical-align:-1px}
.head{border-bottom:2px solid var(--ink,#14110f);padding-bottom:10px;
margin-bottom:6px}
.stamp{display:flex;flex-wrap:wrap;gap:4px 22px;font-size:12.5px;
color:#5d574f;margin:10px 0 20px}
.stamp b{color:#14110f;font-weight:600}
.methods{background:#f7f6f4;border-radius:8px;padding:14px 16px;
font-size:14px;margin:10px 0}
.methods p{margin:0}
details{margin:10px 0}summary{cursor:pointer;font-size:14px;color:#5d574f}
.pagebreak{break-before:page}
@media print{
 body{max-width:none;padding:0;font-size:11.5pt;color:#000;background:#fff}
 h1{font-size:19pt}h2{font-size:13pt;break-after:avoid}
 table,figure,svg,.card{break-inside:avoid}
 tr{break-inside:avoid}
 .card{border-color:#999}
 details{display:block}details>summary{display:none}
 .noprint{display:none}
 a[href^="http"]:after{content:" (" attr(href) ")";font-size:9pt;
 color:#444}
 @page{margin:16mm 14mm}
}
:root{--s1:#257de0;--s2:#f47230;--s3:#00b894;--ink:#14110f;--mut:#5d574f;
--line:#ddd8d0;--bg:#fff;--box:#f5f3f0}
@media(prefers-color-scheme:dark){:root{--s1:#338ced;--s2:#e76624;
--s3:#00a888;--ink:#ece7e1;--mut:#9c9c9c;--line:#332e28;--bg:#12100e;
--box:#1b1815}body{background:#12100e;color:#ece7e1}
.card{border-color:#332e28}th,td{border-color:#262220}.bar{background:#262220}
.warn{background:#2a2113}.adj{background:#111b2b}.note{border-color:#262220}}
"""


# ==========================================================================
# The shell every report is built in
# ==========================================================================
def _stamp_html(out: dict) -> str:
    """The run's provenance: when, from what, with which versions."""
    from .runinfo import stamp
    e = html.escape
    info = out.get("run") or stamp(dict(out)).get("run") or {}
    bits = []
    if info.get("when"):
        bits.append(f"<span><b>Run</b> {e(info['when'])}</span>")
    if info.get("run_id"):
        bits.append(f"<span><b>Id</b> {e(str(info['run_id']))}</span>")
    code = info.get("code") or {}
    if code.get("commit"):
        mark = " + uncommitted changes" if code.get("dirty") else ""
        bits.append(f"<span><b>PrimerForge</b> {e(code['commit'])}"
                    f"{e(mark)}</span>")
    v = info.get("versions") or {}
    tools = ", ".join(f"{k} {val}" for k, val in v.items()
                      if "not installed" not in str(val))
    if tools:
        bits.append(f"<span><b>Tools</b> {e(tools)}</span>")
    if info.get("seconds") is not None:
        bits.append(f"<span><b>Took</b> {e(str(info['seconds']))} s</span>")
    row = f"<div class=stamp>{''.join(bits)}</div>" if bits else ""
    asked = info.get("asked")
    if asked:
        row += (f"<p class=meta>Asked for: <i>{e(str(asked))}</i></p>")
    sets = info.get("settings") or {}
    if sets:
        row += ("<p class=meta>Settings: "
                + "; ".join(f"{e(k)} {e(val)}" for k, val in sets.items())
                + "</p>")
    return row


def _order_html(out: dict) -> str:
    """What to order and how to run it, if the run produced oligos."""
    e = html.escape
    pr = out.get("protocol")
    if not pr or not pr.get("oligos"):
        return ""
    p = ["<h2 class=pagebreak>What to order</h2>"]
    p.append(f"<p class=meta>Laid out for {e(pr['supplier_label'])}. "
             "Scale and purification are picked per oligo: a probe is "
             "HPLC because unpurified chains carry the reporter without "
             "the quencher and raise every well's background.</p>")
    head, rows = pr["order_header"], pr["order_rows"]
    p.append("<table><tr>"
             + "".join(f"<th>{e(str(h))}</th>" for h in head) + "</tr>")
    for r in rows:
        cells = "".join(
            f"<td class={'seq' if i == 1 else 'x'}>{e(str(c))}</td>"
            for i, c in enumerate(r))
        p.append(f"<tr>{cells}</tr>")
    p.append("</table>")
    notes = [o["note"] for o in pr["oligos"] if o.get("note")]
    for n in dict.fromkeys(notes):
        p.append(f"<p class=meta>{e(n)}</p>")
    p.append("<h2>When the tubes arrive</h2>")
    p.append("<table><tr><th>Oligo</th><th>Buffer for a 100 uM stock</th>"
             "</tr>")
    for r in pr["resuspension"]:
        p.append(f"<tr><td>{e(r['name'])}</td>"
                 f"<td>{r['buffer_uL']} ul TE "
                 f"<span class=meta>(if the tube says "
                 f"{r['assume_nmol']:.0f} nmol)</span></td></tr>")
    p.append("</table>")
    d = pr["dilution"]
    p.append(f"<p class=meta>Working stock: {d['stock_uL']} ul of the "
             f"100 uM stock into {d['water_uL']} ul of water gives "
             f"{d['total_uL']} ul at {d['working_uM']} uM, which is what "
             "the mix below assumes.</p>")
    if pr.get("mix"):
        m = pr["mix"]
        p.append(f"<h2>Master mix, {m['reactions']} reactions "
                 f"({m['label']})</h2>")
        p.append("<table><tr><th>Component</th><th>Per reaction</th>"
                 f"<th>For {m['reactions']} + {m['excess_pct']}%</th></tr>")
        for r in m["rows"]:
            p.append(f"<tr><td>{e(r['component'])}</td>"
                     f"<td>{r['per_reaction_uL']} ul</td>"
                     f"<td>{r['mix_uL']} ul</td></tr>")
        p.append(f"<tr><td><b>mix per tube</b></td><td colspan=2>"
                 f"<b>{m['mix_per_reaction_uL']} ul</b>, then "
                 f"{m['template_uL']} ul template "
                 f"({e(m['template_note'])})</td></tr>")
        p.append("</table>")
    if pr.get("mix_note"):
        p.append(f"<div class=adj>{e(pr['mix_note'])}</div>")
    for tube in pr.get("tubes") or []:
        p.append(f"<p class=meta>Tube {e(str(tube['allele']))}: "
                 + ", ".join(e(x) for x in tube["primers"])
                 + f" &rarr; {tube['product_bp']} bp</p>")
    if pr.get("cycling"):
        p.append("<h2>Cycling</h2><table><tr><th>Step</th><th>Temp</th>"
                 "<th>Time</th><th></th></tr>")
        for c in pr["cycling"]:
            p.append(f"<tr><td>{e(c['step'])}</td><td>{e(c['temp'])}</td>"
                     f"<td>{e(c['time'])}</td>"
                     f"<td class=meta>{e(c['note'])}</td></tr>")
        p.append("</table>")
        if pr["anneal"].get("ok"):
            a = pr["anneal"]
            p.append(f"<p class=meta>Annealing at {a['ta']} C: "
                     f"{e(a['why'])} ({a['lowest_tm']} C). The primers are "
                     f"{a['spread']} C apart. First time out, try "
                     f"{a['gradient'][0]}-{a['gradient'][-1]} C.</p>")
    p.append("<h2>Running it</h2><ol>")
    for step in pr["steps"]:
        p.append(f"<li>{e(step)}</li>")
    p.append("</ol>")
    if pr.get("controls"):
        p.append("<h2>Controls</h2><table><tr><th>Control</th><th>What</th>"
                 "<th>Why</th></tr>")
        for name, what, why in pr["controls"]:
            p.append(f"<tr><td>{e(name)}</td><td>{e(what)}</td>"
                     f"<td class=meta>{e(why)}</td></tr>")
        p.append("</table>")
    if pr.get("trouble"):
        p.append("<details><summary>If it does not work</summary>")
        for what, why in pr["trouble"]:
            p.append(f"<p><b>{e(what)}</b><br><span class=meta>{e(why)}"
                     "</span></p>")
        p.append("</details>")
    return "".join(p)


def _methods_html(out: dict) -> str:
    from .runinfo import methods
    text = methods(out)
    if not text:
        return ""
    return ("<h2>Methods, for a paper</h2>"
            f"<div class=methods><p>{html.escape(text)}</p></div>"
            "<p class=meta>Written from this run's own numbers. Check it "
            "against what you actually did at the bench before using it."
            "</p>")


def _appendix_html(out: dict) -> str:
    from .runinfo import accessions
    e = html.escape
    got = accessions(out)
    if not got:
        return ""
    p = ["<details class=pagebreak><summary>Appendix: everything tested "
         "in this run</summary>"]
    for group, items in got.items():
        p.append(f"<h2>{e(group.title())} ({len(items)})</h2>"
                 "<p class=meta>" + "<br>".join(e(x) for x in items[:400])
                 + "</p>")
    p.append("</details>")
    return "".join(p)


LIMITS = ("Candidate designs, screened in silico and documented. They have "
          "not been tested at the bench. Specificity is only ever against "
          "the sequences listed here: a strain, allele or species absent "
          "from the data could not be checked.")


def shell(title: str, subtitle: str, body: str, out: dict | None = None,
          limits: str = LIMITS) -> str:
    """One document for every mode: same header, same footer, same print
    rules, whatever the design was."""
    e = html.escape
    out = out or {}
    p = ["<!DOCTYPE html><html><head><meta charset='utf-8'>"
         "<meta name='viewport' content='width=device-width,"
         "initial-scale=1'>"
         f"<title>{e(_plain(title))} - PrimerForge</title>"
         f"<style>{CSS}</style></head><body>"]
    p.append(f"<div class=head><h1>{title}</h1>"
             + (f"<div class=meta>{subtitle}</div>" if subtitle else "")
             + "</div>")
    p.append(_stamp_html(out))
    for n in out.get("notes", []) or []:
        p.append(f"<div class=adj>{e(str(n))}</div>")
    p.append(body)
    p.append(_order_html(out))
    p.append(_methods_html(out))
    p.append(_appendix_html(out))
    p.append(f"<p class=note>{e(limits)}</p>")
    p.append("<p class=note noprint>Print this page to PDF from your "
             "browser (Cmd-P) if you need a copy to attach or sign.</p>")
    p.append("</body></html>")
    return "".join(p)


TAG_RE = re.compile(r"<[^>]+>")


def _plain(markup: str) -> str:
    """Tags out, entities left alone: for a page title."""
    return TAG_RE.sub("", markup or "").strip()


HEAD_RE = re.compile(r"<h1>(.*?)</h1>", re.S)
SUB_RE = re.compile(r"\s*<(?:div|p) class=meta>(.*?)</(?:div|p)>", re.S)


def shell_auto(body: str, out: dict | None = None,
               limits: str = LIMITS) -> str:
    """The same document, taking its title from the body it is given, so
    each mode writes its own content and nothing else."""
    title, subtitle = "PrimerForge", ""
    m = HEAD_RE.search(body)
    if m:
        title = m.group(1).strip()
        body = body[:m.start()] + body[m.end():]
        sm = SUB_RE.match(body, m.start())
        if sm:
            subtitle = sm.group(1).strip()
            body = body[:sm.start()] + body[sm.end():]
    return shell(title, subtitle, body, out, limits)


def html_report(out: dict, path: Path, top: int = 5) -> Path:
    e = html.escape
    p = []
    A = p.append
    if not out.get("ok"):
        A(f"<h1>No primer sets passed</h1><p>{e(str(out.get('reason')))}</p>"
          f"<pre>{e(json.dumps(out.get('explain', {}), indent=2))}</pre>"
          "")
        path.write_text(shell_auto("".join(p), out))
        return path

    A(f"<h1>{e(out['organism'])}</h1>")
    A(f"<div class=meta>{e(out['mode'])} design &middot; {e(out['template'])}"
      f" &middot; {out['template_gc']}% GC &middot; tested against "
      f"{out.get('n_include', len(out['target_genomes']))} "
      f"{e(out.get('include_unit', 'target genomes'))} and "
      f"{out.get('n_exclude', len(out['nontarget_genomes']))} "
      f"{e(out.get('exclude_unit', 'non-target genomes'))}</div>")
    for n in out.get("notes", []):
        A(f"<div class=adj>{e(n)}</div>")
    for adj in out["adjustments"]:
        A(f"<div class=adj>Rule adjusted: {e(adj)}</div>")
    if _summary(out):
        A(f"<div class=adj>{e(_summary(out))}</div>")

    for i, r in enumerate(out["results"][:top], 1):
        s, ev = r["set"], r["evaluation"]
        best = " best" if i == 1 else ""
        A(f"<div class='card{best}'>")
        A(f"<h2>Set {i} &middot; score {r['score']} &middot; "
          f"{s['pair']['amplicon_len']} bp amplicon &middot; {e(_kind(r))}</h2>")
        A("<table><tr><th>Oligo</th><th>Sequence (5'&rarr;3')</th>"
          "<th>Tm</th><th>GC</th><th>Length</th></tr>")
        for label, o in _oligo_rows(s):
            A(f"<tr><td>{label}</td><td class=seq>{e(o['seq'])}</td>"
              f"<td>{_tm(o)} &deg;C</td><td>{o['gc']}%</td>"
              f"<td>{o['len']} nt</td></tr>")
        A("</table>")
        A(f"<div class=fig>{figures.binding_map(s)}</div>")
        leg = [("Forward", "var(--s1)"), ("Reverse", "var(--s2)")]
        if s.get("probe"):
            leg.append(("Probe", "var(--s3)"))
        A("<div class=legend>" + "".join(
            f"<span><i style='background:{c}'></i>{n}</span>" for n, c in leg)
          + "</div>")
        A(f"<div class=fig>{figures.coverage_bar(ev)}</div>")
        if ev["nontarget_total"] and not ev["exclusivity_ok"]:
            A("<p>Also amplifies in:</p><ul>")
            for nm, n, sizes in _group_nontarget(ev["nontarget_products"]):
                sz = ", ".join(f"{x} bp" for x in sizes)
                copies = f" &times;{n}" if n > 1 else ""
                A(f"<li>{e(nm)} — {e(sz)}{copies}</li>")
            A("</ul>")
        if ev["off_target_in_targets"]:
            A(f"<div class=warn>{len(ev['off_target_in_targets'])} additional "
              "product(s) inside the target genomes — check for a second "
              "binding site.</div>")
        if ev["probe_binds_all"] is False:
            A("<div class=warn>The probe does not bind inside every "
              "amplicon.</div>")
        for w in s.get("warnings", []):
            A(f"<div class=warn>{e(w)}</div>")
        alt = (s.get("probe") or {}).get("alt_strand_seq")
        if alt:
            A(f"<p>Alternative probe strand (reverse complement, C-rich): "
              f"<code>{e(alt)}</code></p>")
        A(f"<p class=seq style='color:#5d574f'>Amplicon: "
          f"{e(s['pair']['amplicon_seq'])}</p>")
        A("</div>")

    if out["mode"] == "conventional":
        A("<h2>Expected gel</h2>")
        A(f"<div class=fig>{figures.gel(out['results'][:top])}</div>")
        A("<p class=meta>Simulated from the predicted product sizes; "
          "migration is approximate.</p>")
    if out.get("regions"):
        A("<h2>Regions searched</h2><table><tr><th>Region</th>"
          "<th>Present in</th><th>Mean identity</th><th>GC</th></tr>")
        for rg in out["regions"]:
            A(f"<tr><td class=seq>{e(rg['id'])}</td>"
              f"<td>{rg['present_in']}/{rg['of_targets']} targets</td>"
              f"<td>{rg['mean_identity']}%</td><td>{rg['gc']}%</td></tr>")
        A("</table>")
    A("<div class=note>Specificity is reported only against the genomes "
      "tested; a strain absent from NCBI cannot be checked. These are "
      "candidate designs and have not been validated at the bench."
      "<br>Non-target genomes tested: "
      + e(", ".join(_pretty(x) for x in out["nontarget_genomes"]))
      + "</div>")
    path.write_text(shell_auto("".join(p), out))
    return path


def csv_report(out: dict, path: Path) -> Path:
    """Flat table for ordering oligos."""
    rows = []
    for i, r in enumerate(out.get("results", []), 1):
        s, ev = r["set"], r["evaluation"]
        base = {
            "set": i,
            "score": r["score"],
            "organism": out["organism"],
            "template": r.get("template", out.get("template", "")),
            "amplicon_bp": s["pair"]["amplicon_len"],
            "type": "degenerate" if r.get("degenerate") else "plain",
            "inclusivity": f'{ev["inclusivity_n"]}/{ev["inclusivity_total"]}',
            "exclusivity_clean": ev["exclusivity_ok"],
            "warnings": "; ".join(s.get("warnings", [])),
        }
        for role, o in _oligo_rows(s):
            rows.append({**base, "oligo": role, "sequence": o["seq"],
                         "tm_C": _tm(o), "gc_pct": o["gc"], "length_nt": o["len"],
                         "fold": o.get("fold", 1)})
    if not rows:
        return path
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return path


# ==========================================================================
# Plasmid reports
# ==========================================================================
def _plasmid_sets(out: dict):
    """(section title, job, result) for every set in a plasmid result."""
    if out.get("job") == "insert":
        for r in out.get("flanking") or []:
            yield "Flanking primers (band size shows the insert)", "flanking", r
        for r in out.get("orientation") or []:
            yield ("Orientation primers (band only with the insert in the "
                   "right orientation)"), "orientation", r
    else:
        title = "Primers inside " + ((out.get("region") or {}).get("label") or "the plasmid")
        for r in out.get("sets") or []:
            yield title, out.get("job", "detect"), r


def plasmid_html(out: dict, path: Path) -> Path:
    from .figures import gel_lanes
    e = html.escape
    p = []
    A = p.append
    pl = out["plasmid"]
    A(f"<h1>{e(out['organism'])} &middot; {out['length']} bp</h1>")
    meta = [f"{'circular' if pl.get('circular') else 'linear'}",
            {'qpcr': 'qPCR', 'sybr': 'qPCR, SYBR Green'}.get(out['mode'], 'conventional PCR')]
    if pl.get("markers"):
        meta.append("resistance: " + ", ".join(m["name"] for m in pl["markers"]))
    if out.get("host"):
        meta.append(f"checked against the {out['host']} genome")
    A(f"<p class=meta>{e(' · '.join(meta))}</p>")
    for n in out.get("notes", []):
        A(f"<div class=adj>{e(n)}</div>")
    if out.get("job") == "insert":
        reg = out["region"]
        A(f"<h2>Insert check around {e(reg['label'])} "
          f"({reg['start']}&ndash;{reg['end']}, {reg['length']} bp)</h2>")
        if out.get("standard"):
            A("<p>Standard primers you may already have:</p><table>"
              "<tr><th>Primers</th><th>With insert</th><th>Empty vector</th></tr>")
            for x in out["standard"]:
                A(f"<tr><td>{e(x['left'])} + {e(x['right'])}</td>"
                  f"<td>{x['with_insert']} bp</td><td>{x['empty_vector']} bp</td></tr>")
            A("</table>")
    last = None
    i = 0
    for title, job, r in _plasmid_sets(out):
        if title != last:
            A(f"<h2>{e(title)}</h2>")
            last, i = title, 0
        i += 1
        s = r["set"]
        A(f"<h3>Set {i}</h3><table><tr><th>Oligo</th><th>Sequence (5'&rarr;3')</th>"
          "<th>Tm</th><th>GC</th><th>nt</th></tr>")
        for label, o in _oligo_rows(s):
            A(f"<tr><td>{label}</td><td class=seq>{e(o['seq'])}</td>"
              f"<td>{o['tm']} &deg;C</td><td>{o['gc']}%</td><td>{o['len']}</td></tr>")
        A("</table>")
        for w in s.get("warnings", []):
            A(f"<div class=adj>{e(w)}</div>")
        b = s.get("bands")
        if b:
            lanes = [("insert", b["with_insert"]), ("empty", b["empty_vector"])]
            if "reversed_insert" in b:
                lanes.append(("reversed", b["reversed_insert"]))
            A(gel_lanes(lanes))
        else:
            A(f"<p class=meta>{s['pair']['amplicon_len']} bp at "
              f"{s['plasmid_pos'][0]}&ndash;{s['plasmid_pos'][1]}; overlaps "
              f"{e(', '.join(s['overlaps']) or 'no labelled feature')}</p>")
        ev = r["evaluation"]
        A(f"<p class=meta>Host genome: "
          f"{len(ev['nontarget_products'])} product(s)</p>")
    A("<p class=meta>In-silico predictions; confirm on the bench.</p>")
    path.write_text(shell_auto("".join(p), out))
    return path


def plasmid_csv(out: dict, path: Path) -> Path:
    rows = []
    for title, job, r in _plasmid_sets(out):
        s = r["set"]
        b = s.get("bands") or {}
        for role, o in _oligo_rows(s):
            rows.append({"job": job, "oligo": role, "sequence": o["seq"],
                         "tm_C": o["tm"], "gc_pct": o["gc"], "length_nt": o["len"],
                         "band_with_insert": ";".join(map(str, b.get("with_insert", []))),
                         "band_empty_vector": ";".join(map(str, b.get("empty_vector", []))),
                         "amplicon_bp": s["pair"]["amplicon_len"]})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["job"])
        w.writeheader()
        w.writerows(rows)
    return path


# ==========================================================================
# RT-qPCR reports
# ==========================================================================
def rt_html(out: dict, path: Path) -> Path:
    e = html.escape
    p = []
    A = p.append
    g = out["gene"]
    A(f"<h1>{e(g['symbol'])} &middot; {e(g['organism'])}</h1>")
    label = {"qpcr": "RT-qPCR with probe", "sybr": "RT-qPCR, SYBR Green"}.get(
        out["mode"], "RT-PCR")
    A(f"<p class=meta>{e(g['description'])} &middot; GeneID {g['gene_id']} "
      f"&middot; {label} &middot; designed on {e(out['reference'])} &middot; "
      f"{len(out['exons'])} exons, {len(out['junctions'])} exon-exon junctions</p>")
    if len(out["all_variants"]) > 1:
        A(f"<p class=meta>Transcript variants: "
          f"{e(', '.join(out['all_variants']))}</p>")
    for n in out.get("notes", []):
        A(f"<div class=adj>{e(n)}</div>")
    for i, r in enumerate(out["results"], 1):
        s = r["set"]
        ev = r["evaluation"]
        rt = s["rt"]
        A(f"<h2>Set {i} &middot; score {r['score']} &middot; "
          f"{s['pair']['amplicon_len']} bp</h2>")
        A(f"<p><strong>{e(rt['how'])}</strong></p>")
        A("<table><tr><th>Oligo</th><th>Sequence (5'&rarr;3')</th><th>Tm</th>"
          "<th>GC</th><th>nt</th></tr>")
        for lab, o in _oligo_rows(s):
            A(f"<tr><td>{lab}</td><td class=seq>{e(o['seq'])}</td>"
              f"<td>{o['tm']} &deg;C</td><td>{o['gc']}%</td><td>{o['len']}</td></tr>")
        A("</table>")
        gd = (", ".join(f"{x} bp" for x in rt["gdna_products"])
              if rt["gdna_products"] else "no product")
        A(f"<p class=meta>Detects {ev['inclusivity_n']}/"
          f"{ev['inclusivity_total']} transcript variant(s) &middot; "
          f"genomic DNA: {gd}</p>")
        if ev["nontarget_products"]:
            others = sorted({q["genome"].split("|")[0]
                             for q in ev["nontarget_products"]})
            A(f"<div class=adj>Also amplifies: {e(', '.join(others[:8]))}</div>")
        for w in s.get("warnings", []):
            A(f"<div class=adj>{e(w)}</div>")
    A("<h2>Exon map</h2><table><tr><th>Exon</th><th>On the transcript</th>"
      "<th>Length (nt)</th></tr>")
    for i, x in enumerate(out["exons"], 1):
        A(f"<tr><td>{i}</td><td>{x['t0']}&ndash;{x['t1']}</td>"
          f"<td>{x['t1'] - x['t0'] + 1}</td></tr>")
    A("</table>")
    if out["junctions"]:
        A("<table><tr><th>Junction</th><th>Transcript position</th>"
          "<th>Intron (bp)</th></tr>")
        for j in out["junctions"]:
            A(f"<tr><td>exon {j['exons'][0]}&ndash;{j['exons'][1]}</td>"
              f"<td>{j['pos']}</td><td>{j['intron']}</td></tr>")
        A("</table>")
    A("<p class=meta>In-silico predictions; confirm on the bench. Always run a "
      "no-RT control.</p>")
    path.write_text(shell_auto("".join(p), out))
    return path


def rt_csv(out: dict, path: Path) -> Path:
    rows = []
    for i, r in enumerate(out["results"], 1):
        s = r["set"]
        rt = s["rt"]
        for role, o in _oligo_rows(s):
            rows.append({
                "set": i, "gene": out["gene"]["symbol"],
                "organism": out["gene"]["organism"], "oligo": role,
                "sequence": o["seq"], "tm_C": o["tm"], "gc_pct": o["gc"],
                "length_nt": o["len"], "amplicon_bp": s["pair"]["amplicon_len"],
                "gdna_control": rt["how"],
                "gdna_product_bp": ";".join(str(x) for x in rt["gdna_products"]),
                "variants_detected": r["evaluation"]["inclusivity_n"],
                "variants_total": r["evaluation"]["inclusivity_total"]})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["set"])
        w.writeheader()
        w.writerows(rows)
    return path


# ==========================================================================
# Cloning reports
# ==========================================================================
_CLONE_NAMES = {"restriction": "Restriction cloning",
                "gibson": "Gibson assembly", "goldengate": "Golden Gate"}


def clone_html(out: dict, path: Path) -> Path:
    e = html.escape
    p = []
    A = p.append
    ins, vec = out["insert"], out["vector"]
    A(f"<h1>{e(ins['name'])} &rarr; {e(vec['name'])}</h1>")
    meta = [f"insert {ins['length']} bp from {e(ins['source'])}",
            f"vector {vec['length']} bp"]
    if out.get("tag"):
        meta.append(f"{out['tag_position'].upper()}-terminal "
                    f"{e(out['tag'])} fusion")
    A(f"<p class=meta>{' &middot; '.join(meta)}</p>")
    for n in out.get("notes", []):
        A(f"<div class=adj>{e(n)}</div>")
    for i, d in enumerate(out["designs"], 1):
        title = _CLONE_NAMES.get(d["method"], d["method"])
        if d["enzymes"]:
            title += " &middot; " + " + ".join(e(x) for x in d["enzymes"])
        A(f"<h2>{i}. {title} &middot; score {d['score']}</h2>")
        A(f"<p class=meta>PCR product {d['product_len']} bp"
          + (f" &middot; construct {d['construct_len']} bp"
             if d["construct_len"] else "") + "</p>")
        A("<table><tr><th>Primer</th><th>Sequence (5'&rarr;3')</th>"
          "<th>Tail</th><th>Anneals to</th><th>Anneal Tm</th><th>nt</th></tr>")
        for o in (d["forward"], d["reverse"]):
            A(f"<tr><td>{o['role'].title()}</td>"
              f"<td class=seq>{e(o['seq'])}</td>"
              f"<td class=seq>{e(o['tail']) or '&mdash;'}</td>"
              f"<td class=seq>{e(o['anneal'])}</td>"
              f"<td>{o['tm_anneal']} &deg;C</td><td>{o['len']}</td></tr>")
        A("</table>")
        fr = d.get("frame") or {}
        if fr.get("checked"):
            ok = fr["in_frame"] and not fr["stop_before_insert_end"]
            A(f"<p><strong>{'In frame' if ok else 'NOT in frame'}</strong> "
              f"with the vector's {e(str(out.get('tag') or 'tag'))} &middot; "
              f"N junction &hellip;{e(fr['junction_n'])}&hellip;")
            if fr.get("c_tag"):
                A(f" &middot; {e(fr['c_tag'])} "
                  + ("in frame" if fr["c_tag_in_frame"] else "out of frame"))
            A("</p>")
            if fr.get("protein"):
                A(f"<p class=meta>predicted protein, {len(fr['protein'])} aa"
                  f"</p><p class=seq>{e(fr['protein'])}</p>")
        for w in d["warnings"]:
            A(f"<div class=adj>{e(w)}</div>")
        for n in d["notes"]:
            A(f"<p class=meta>{e(n)}</p>")
    A("<p class=meta>Predicted from the sequences given; check the construct "
      "by sequencing.</p>")
    path.write_text(shell_auto("".join(p), out))
    return path


def clone_csv(out: dict, path: Path) -> Path:
    rows = []
    for i, d in enumerate(out["designs"], 1):
        for o in (d["forward"], d["reverse"]):
            rows.append({
                "design": i, "method": d["method"],
                "enzymes": "+".join(d["enzymes"]),
                "primer": o["role"], "sequence": o["seq"],
                "length_nt": o["len"], "tail": o["tail"],
                "anneal": o["anneal"], "anneal_tm_C": o["tm_anneal"],
                "product_bp": d["product_len"],
                "construct_bp": d["construct_len"],
                "in_frame": (d.get("frame") or {}).get("in_frame", ""),
                "warnings": "; ".join(d["warnings"])})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["design"])
        w.writeheader()
        w.writerows(rows)
    return path


# ==========================================================================
# Sequencing walk reports
# ==========================================================================
class _WalkRows:
    """Figure-friendly view of a saved walk."""
    class _P:
        def __init__(self, d):
            self.__dict__.update(d)

    def __init__(self, w):
        self._w = dict(w)
        self._w["forward"] = [self._P(x) for x in w["forward"]]
        self._w["reverse"] = [self._P(x) for x in w["reverse"]]

    def __getitem__(self, k):
        return self._w[k]


def walk_html(out: dict, path: Path) -> Path:
    from .figures import walk_map
    e = html.escape
    w = out["walk"]
    cov = w["coverage"]
    p = []
    A = p.append
    A(f"<h1>{e(out['organism'])} &middot; {e(out['label'])}</h1>")
    A(f"<p class=meta>{w['length']} bp of a {out['template_len']} bp "
      f"{'circular' if w['circular'] else 'linear'} sequence &middot; "
      f"{w['read']} bp reads &middot; {w['dead']} bp after each primer not "
      f"called &middot; {w['overlap']} bp overlap &middot; "
      f"covered {cov['either_pct']}% ({cov['both_pct']}% on both strands)</p>")
    A(f"<p class=meta>{out['n_new']} primers to order"
      + (f", {out['n_standard']} standard primers you may already have"
         if out["n_standard"] else "") + "</p>")
    for n in out.get("notes", []):
        A(f"<div class=adj>{e(n)}</div>")
    A(walk_map(_WalkRows(w), out["plasmid"]["features"]))
    A("<table><tr><th>Primer</th><th>Sequence (5'&rarr;3')</th><th>Direction</th>"
      "<th>Binds at</th><th>Reads</th><th>Tm</th><th>GC</th><th>nt</th>"
      "<th>Order?</th></tr>")
    for x in w["forward"] + w["reverse"]:
        A(f"<tr><td>{e(x['name'])}</td><td class=seq>{e(x['seq'])}</td>"
          f"<td>{'forward' if x['strand'] == '+' else 'reverse'}</td>"
          f"<td>{x['start']}</td><td>{x['read_from']}&ndash;{x['read_to']}</td>"
          f"<td>{x['tm']} &deg;C</td><td>{x['gc']}%</td><td>{x['length']}</td>"
          f"<td>{'standard' if x['source'] != 'designed' else 'yes'}</td></tr>")
        if x["warnings"]:
            A(f"<tr><td></td><td colspan=8 class=meta>"
              f"{e('; '.join(x['warnings']))}</td></tr>")
    A("</table>")
    A("<p class=meta>Read lengths are what a good Sanger reaction gives; a "
      "poor template reads shorter. Confirm coverage against the traces you "
      "get back.</p>")
    path.write_text(shell_auto("".join(p), out))
    return path


def walk_csv(out: dict, path: Path) -> Path:
    w = out["walk"]
    rows = []
    for x in w["forward"] + w["reverse"]:
        rows.append({
            "name": x["name"], "sequence": x["seq"],
            "direction": "forward" if x["strand"] == "+" else "reverse",
            "binds_at": x["start"], "tm_C": x["tm"], "gc_pct": x["gc"],
            "length_nt": x["length"], "reads_from": x["read_from"],
            "reads_to": x["read_to"],
            "order": "no (standard primer)" if x["source"] != "designed" else "yes",
            "notes": "; ".join(x["warnings"])})
    with open(path, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["name"])
        wr.writeheader()
        wr.writerows(rows)
    return path


# ==========================================================================
# SNP genotyping
# ==========================================================================
FORMAT_NAME = {"tetra": "tetra-primer ARMS, one tube",
               "simple": "ARMS, one tube per allele",
               "qpcr": "allele-specific qPCR, two probes"}


def _snp_header(out: dict) -> str:
    v = out["variant"]
    bits = [f"{v['ref']}&gt;{v['alt']}"]
    if v.get("gene"):
        bits.append(v["gene"])
    if out.get("organism"):
        bits.append(out["organism"])
    return " &middot; ".join(bits)


def snp_html(out: dict, path: Path, fmt: str | None = None) -> Path:
    from .figures import genotype_gel, snp_map
    e = html.escape
    v = out["variant"]
    fmt = fmt or out["recommended"]
    a = out["assays"][fmt]
    p = []
    A = p.append
    A(f"<h1>{e(v['name'])}</h1>")
    A(f"<p class=meta>{_snp_header(out)} &middot; {e(FORMAT_NAME[fmt])} "
      f"&middot; from {e(v['source'])}</p>")
    A(f"<p class=meta>context: {e(v['flank_left'])}<b>[{e(v['ref'])}/"
      f"{e(v['alt'])}]</b>{e(v['flank_right'])}</p>")
    for n in out.get("notes", []) + a.get("warnings", []):
        A(f"<div class=adj>{e(n)}</div>")
    A(snp_map(a, v))
    A("<table><tr><th>Oligo</th><th>Sequence (5'&rarr;3')</th><th>Role</th>"
      "<th>Tm</th><th>GC</th><th>nt</th><th>Notes</th></tr>")
    for o in a["oligos"]:
        role = {"allele-specific": f"specific for {o.get('allele', '')}",
                "outer": "outer", "common": "common",
                "probe": f"probe for {o.get('allele', '')}"}.get(
                    o["kind"], o["kind"])
        extra = []
        if o["kind"] == "allele-specific":
            extra.append(
                f"3' base = {o['allele']}; deliberate {o['mismatch_class']} "
                f"mismatch to {o['mismatch_base']} at the third base from "
                "the 3' end (Ye's position -2)")
        extra += o["warnings"]
        A(f"<tr><td>{e(o['name'])}</td><td class=seq>{e(o['seq'])}</td>"
          f"<td>{e(role)}</td>"
          f"<td>{o.get('tm_match') or o['tm']} &deg;C</td>"
          f"<td>{o['gc']}%</td><td>{o['length']}</td>"
          f"<td class=meta>{e('; '.join(extra))}</td></tr>")
    A("</table>")
    lanes = a["check"]["lanes"]
    if fmt == "qpcr":
        A("<h2>What you should see</h2><table><tr><th>Genotype</th>"
          "<th>Channels</th></tr>")
        for g, chans in a["check"]["channels"].items():
            A(f"<tr><td>{e(g)}</td><td>{e(', '.join(chans) or 'none')}</td>"
              f"</tr>")
        A("</table>")
    else:
        A("<h2>Expected gel</h2>")
        A(genotype_gel({k: v2 for k, v2 in lanes.items()}))
        A("<table><tr><th>Genotype</th><th>Bands</th></tr>")
        for g, sizes in lanes.items():
            A(f"<tr><td>{e(g)}</td><td>"
              f"{e(', '.join(f'{s} bp' for s in sizes) or 'no band')}</td></tr>")
        A("</table>")
    A("<h2>Checks</h2><ul>")
    for row in a["check"]["cross"]:
        A(f"<li>{e(row['primer'])}: fires on {e(row['allele'])} "
          f"({row['mismatches_own']} mismatch), "
          f"{'FIRES' if row['fires_on_the_other_allele'] else 'refractory'} "
          f"on the other allele ({row['mismatches_other']} mismatches)</li>")
    A(f"<li>{e(out['genome_note'])}</li>")
    for n in a["check"]["notes"]:
        A(f"<li>{e(n)}</li>")
    for n in a["check"]["problems"]:
        A(f"<li><b>{e(n)}</b></li>")
    A("</ul>")
    sv = (out.get("survey") or {}).get(fmt)
    if sv and sv["n_found"]:
        A(f"<h2>Across {sv['n']} genomes</h2><p class=meta>"
          f"{sv['n_agree']} of {sv['n_found']} called the allele the genome "
          f"actually carries ({sv['n_ref']} {e(v['ref'])}, {sv['n_alt']} "
          f"{e(v['alt'])}).</p>")
        A("<table><tr><th>Genome</th><th>Base</th><th>Call</th>"
          "<th>Bands</th></tr>")
        for r in sv["rows"]:
            A(f"<tr><td>{e(r['genome'])}</td><td>{e(r['base'] or '-')}</td>"
              f"<td>{e(r['call'] or e(r['note']))}</td><td>"
              f"{e(', '.join(str(b) for b in r['bands']))}</td></tr>")
        A("</table>")
    A("<p class=meta>Allele-specific PCR depends on the annealing "
      "temperature: run a gradient first and use the highest temperature "
      "that still gives the right band, since that is where the wrong "
      "allele stays silent. Include a known heterozygote where you can."
      "</p>")
    path.write_text(shell_auto("".join(p), out))
    return path


def snp_csv(out: dict, path: Path, fmt: str | None = None) -> Path:
    fmt = fmt or out["recommended"]
    a = out["assays"][fmt]
    v = out["variant"]
    rows = []
    for o in a["oligos"]:
        rows.append({
            "name": o["name"], "sequence": o["seq"], "role": o["kind"],
            "allele": o.get("allele", ""),
            "tm_C": o.get("tm_match") or o["tm"], "gc_pct": o["gc"],
            "length_nt": o["length"],
            "deliberate_mismatch": (
                f"{o['mismatch_base']} at the 3rd base from the 3' end "
                f"({o['mismatch_class']} mismatch)"
                if o["kind"] == "allele-specific" else ""),
            "variant": f"{v['name']} {v['ref']}>{v['alt']}",
            "format": fmt,
            "notes": "; ".join(o["warnings"])})
    with open(path, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["name"])
        wr.writeheader()
        wr.writerows(rows)
    return path


# ==========================================================================
# Site-directed mutagenesis
# ==========================================================================
METHOD_LABEL = {"q5": "back-to-back primers (NEB Q5 style)",
                "quikchange": "overlapping primers (QuikChange style)"}


def _strip(before: str, after: str, pos: int, size: int, pad: int = 21) -> str:
    """The sequence either side of the edit, before and after."""
    e = html.escape
    a0 = max(0, pos - pad)
    b_before = before[a0:pos]
    b_after = before[pos + size:pos + size + pad]
    mid_old = before[pos:pos + size]
    grown = len(after) - len(before)
    mid_new = after[pos:pos + size + grown]
    return (f"<pre class=strip>wild type {e(b_before)}"
            f"<b class=old>{e(mid_old) or '-'}</b>{e(b_after)}\n"
            f"mutant    {e(b_before)}"
            f"<b class=new>{e(mid_new) or '-'}</b>{e(b_after)}</pre>")


def mutate_html(out: dict, path: Path, which: int = 0,
                method: str | None = None) -> Path:
    from .figures import mutate_map
    e = html.escape
    r = out["results"][which]
    method = method or r["recommended"]
    d = r["by_method"][method]
    pl = out["plasmid"]
    p = []
    A = p.append
    A(f"<h1>{e(r['label'])}</h1>")
    A(f"<p class=meta>{e(pl['name'])} &middot; {pl['length']} bp &middot; "
      f"{'circular' if pl['circular'] else 'linear'}"
      + (f" &middot; {e(pl['cds'])}, {pl['residues']} residues"
         if pl.get("cds") else "")
      + f" &middot; {e(METHOD_LABEL[method])}</p>")
    for n in out.get("notes", []):
        A(f"<div class=adj>{e(n)}</div>")
    A(mutate_map(d, r["edit"]))
    A("<table><tr><th>Primer</th><th>Sequence (5'&rarr;3')</th>"
      "<th>Length</th><th>Tm</th><th>GC</th><th>Notes</th></tr>")
    for o in d["oligos"]:
        note = []
        if o["tail"]:
            note.append(f"5' {len(o['tail'])} bases carry the change")
        note += o["warnings"]
        A(f"<tr><td>{e(o['name'])}</td><td class=seq>{e(o['seq'])}</td>"
          f"<td>{o['length']} nt</td><td>{o['tm']} &deg;C</td>"
          f"<td>{o['gc']}%</td><td class=meta>{e('; '.join(note))}</td></tr>")
    A("</table>")
    A(f"<p class=meta>{e(d['layout'])}</p>")
    chk = d["check"]
    prot = chk.get("protein") or {}
    A("<h2>What comes out</h2>")
    A(f"<p>The product is {chk.get('product_len', 0)} bp"
      + (", and closing it gives exactly the plasmid asked for."
         if chk.get("same_molecule") else ".") + "</p>")
    if prot.get("before"):
        A(f"<p class=meta>protein: {prot['length_before']} residues "
          f"&rarr; {prot['length_after']}</p>")
    for n in chk.get("notes", []):
        A(f"<p class=meta>{e(n)}</p>")
    for n in chk.get("problems", []):
        A(f"<div class=adj><b>{e(n)}</b></div>")
    A("<h2>Screening the colonies</h2><ul>")
    dg = d.get("digest", {})
    if dg.get("gained") or dg.get("lost"):
        for row in dg.get("gained", [])[:6]:
            A(f"<li>{e(row['enzyme'])}: {row['before']} site(s) before, "
              f"{row['after']} after &mdash; gained</li>")
        for row in dg.get("lost", [])[:6]:
            A(f"<li>{e(row['enzyme'])}: {row['before']} site(s) before, "
              f"{row['after']} after &mdash; lost</li>")
    else:
        A("<li>no enzyme in the table changes its cutting, so screen by "
          "sequencing or colony PCR</li>")
    for sopt in d.get("screen", [])[:4]:
        A(f"<li>a silent {e(sopt['from'])}&gt;{e(sopt['to'])} at codon "
          f"{sopt['codon']} would add a unique {e(sopt['enzyme'])} site, "
          f"{sopt['extra_bases']} extra base change(s), without touching "
          "the protein</li>")
    A("</ul>")
    A("<h2>At the bench</h2><ol>")
    for step in d.get("protocol", []):
        A(f"<li>{e(step)}</li>")
    A("</ol>")
    other = [m for m in r["by_method"] if m != method
             and r["by_method"][m].get("ok")]
    if other:
        A("<p class=meta>The other layout was designed too: "
          + ", ".join(e(METHOD_LABEL[m]) for m in other) + ".</p>")
    path.write_text(shell_auto("".join(p), out))
    return path


def mutate_csv(out: dict, path: Path, method: str | None = None) -> Path:
    rows = []
    for r in out["results"]:
        m = method or r["recommended"]
        d = r["by_method"].get(m) or {}
        if not d.get("ok"):
            continue
        for o in d["oligos"]:
            rows.append({
                "name": o["name"], "sequence": o["seq"],
                "length_nt": o["length"], "tm_C": o["tm"], "gc_pct": o["gc"],
                "role": o["role"], "change": r["label"], "method": m,
                "tail_nt": len(o["tail"]),
                "notes": "; ".join(o["warnings"])})
    with open(path, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows
                            else ["name"])
        wr.writeheader()
        wr.writerows(rows)
    return path


# ==========================================================================
# Metabarcoding
# ==========================================================================
def _pct(x) -> str:
    return f"{x:.1f}%" if isinstance(x, (int, float)) else "-"


def barcode_html(out: dict, path: Path) -> Path:
    from .figures import coverage_bars
    e = html.escape
    mi = out["marker_info"]
    p = []
    A = p.append
    A(f"<h1>{e(out['group'])} &middot; {e(mi['name'])}</h1>")
    A(f"<p class=meta>{e(out['source'])} &middot; measured for "
      f"{e(out['platform'])}</p>")
    A(f"<p class=meta>{e(mi['note'])}</p>")
    for n in out.get("notes", []):
        A(f"<div class=adj>{e(n)}</div>")
    best = out.get("best")
    if best:
        A(f"<p><b>{e(best['pair']['name'])}</b> covers "
          f"{_pct(best['strict']['pct'])} of this group and tells "
          f"{_pct(best['resolution']['pct'])} of its sequences apart"
          + ("." if best["fit"]["ok"]
             else ", but does not fit the run.") + "</p>")
    A("<h2>Published pairs on this group</h2>")
    A(coverage_bars(out["published"]))
    A("<table><tr><th>Pair</th><th>Region</th><th>Covers</th>"
      "<th>Relaxed</th><th>Amplicon</th><th>Tells apart</th>"
      "<th>On this run</th><th>From</th></tr>")
    for r in out["published"]:
        pr, st = r["pair"], r["strict"]
        size = (f"{st['size_min']}-{st['size_max']} bp"
                if st["size_min"] else "-")
        fit = "fits" if r["fit"]["ok"] else "; ".join(r["fit"]["notes"])
        A(f"<tr><td>{e(pr['name'])}</td><td>{e(pr['region'])}</td>"
          f"<td>{_pct(st['pct'])}</td><td>{_pct(r['relaxed']['pct'])}</td>"
          f"<td>{e(size)}</td><td>{_pct(r['resolution']['pct'])}</td>"
          f"<td>{e(fit)}</td><td class=meta>{e(pr['source'])}</td></tr>")
    A("</table>")
    A("<p class=meta>Covers: the share of this group's sequences the pair "
      "amplifies with no mismatch in the last five bases and at most three "
      "anywhere. Relaxed allows one mismatch near the 3' end and four in "
      "all, which some polymerases tolerate. Tells apart: the share of "
      "sequences whose amplicon differs from every other, which is the "
      "ceiling on what the sequencing can resolve.</p>")
    for r in out["published"]:
        if r["strict"]["genera_lost"]:
            A(f"<div class=adj>{e(r['pair']['name'])} misses these genera "
              f"outright: {e(', '.join(r['strict']['genera_lost']))}</div>")
    A("<h2>The oligos</h2>")
    A("<table><tr><th>Pair</th><th>Primer</th><th>Sequence (5'&rarr;3')</th>"
      "<th>nt</th><th>Mixtures</th></tr>")
    for r in out["published"]:
        pr = r["pair"]
        pos = r.get("ecoli") or {}
        for role, name, seq, f in (("forward", pr["fname"], pr["forward"],
                                    pr["fold"][0]),
                                   ("reverse", pr["rname"], pr["reverse"],
                                    pr["fold"][1])):
            at = pos.get(role)
            A(f"<tr><td>{e(pr['name'])}</td><td>{e(name)}"
              + (f" <span class=meta>E. coli {at}</span>" if at else "")
              + f"</td><td class=seq>{e(seq)}</td><td>{len(seq)}</td>"
              f"<td>{f}&times;</td></tr>")
    A("</table>")
    if out.get("designed"):
        A("<h2>Designed from this group</h2>")
        A("<table><tr><th>#</th><th>Forward</th><th>Reverse</th>"
          "<th>Covers</th><th>Amplicon</th><th>Tells apart</th>"
          "<th>On this run</th></tr>")
        for i, d in enumerate(out["designed"], 1):
            f, r2, cov = d["forward"], d["reverse"], d["coverage"]
            A(f"<tr><td>{i}</td>"
              f"<td class=seq>{e(f['seq'])}<br>"
              f"<span class=meta>{f['fold']}&times;, Tm {f['tm']} &deg;C"
              f"</span></td>"
              f"<td class=seq>{e(r2['seq'])}<br>"
              f"<span class=meta>{r2['fold']}&times;, Tm {r2['tm']} &deg;C"
              f"</span></td>"
              f"<td>{_pct(cov['pct'])}</td>"
              f"<td>{cov['size_min']}-{cov['size_max']} bp</td>"
              f"<td>{_pct(d['resolution']['pct'])}</td>"
              f"<td>{'fits' if d['fit']['ok'] else 'too long'}</td></tr>")
        A("</table>")
        A("<p class=meta>These were built from the alignment of this "
          "group's own sequences, so they fit it better than a pair meant "
          "for all bacteria; equally, they have been tested on nothing "
          "else, and will miss anything outside the group.</p>")
    A("<h2>Ordering</h2>")
    chosen = best or (out["published"][0] if out["published"] else None)
    if chosen:
        from .barcode import with_adapters
        ad = with_adapters(chosen["pair"]["forward"],
                           chosen["pair"]["reverse"])
        A(f"<p class=meta>{e(chosen['pair']['name'])} with Illumina's "
          "two-step overhangs:</p>")
        A(f"<pre class=seq>{e(ad['forward'])}\n{e(ad['reverse'])}</pre>")
        A(f"<p class=meta>{e(ad['note'])}</p>")
    A("<p class=meta>Coverage here is measured against the sequences "
      "listed above and nothing else. A group is only as well represented "
      "as the genomes NCBI holds for it, and the uncultured majority is "
      "not in them at all.</p>")
    path.write_text(shell_auto("".join(p), out))
    return path


def barcode_csv(out: dict, path: Path) -> Path:
    rows = []
    for r in out["published"]:
        pr, st = r["pair"], r["strict"]
        for role, name, seq in (("forward", pr["fname"], pr["forward"]),
                                ("reverse", pr["rname"], pr["reverse"])):
            rows.append({
                "pair": pr["name"], "primer": name, "sequence": seq,
                "role": role, "length_nt": len(seq),
                "mixtures": pr["fold"][0 if role == "forward" else 1],
                "marker": pr["marker"], "region": pr["region"],
                "source": pr["source"],
                "covers_pct": st["pct"], "relaxed_pct": r["relaxed"]["pct"],
                "amplicon_min": st["size_min"], "amplicon_max": st["size_max"],
                "distinct_pct": r["resolution"]["pct"],
                "fits_run": r["fit"]["ok"],
                "origin": "published"})
    for i, d in enumerate(out.get("designed", []), 1):
        for role, side in (("forward", d["forward"]),
                           ("reverse", d["reverse"])):
            rows.append({
                "pair": f"designed-{i}", "primer": f"designed-{i}-"
                + ("F" if role == "forward" else "R"),
                "sequence": side["seq"], "role": role,
                "length_nt": len(side["seq"]), "mixtures": side["fold"],
                "marker": out["marker"], "region": "", "source": "this run",
                "covers_pct": d["coverage"]["pct"], "relaxed_pct": "",
                "amplicon_min": d["coverage"]["size_min"],
                "amplicon_max": d["coverage"]["size_max"],
                "distinct_pct": d["resolution"]["pct"],
                "fits_run": d["fit"]["ok"], "origin": "designed here"})
    with open(path, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows
                            else ["pair"])
        wr.writeheader()
        wr.writerows(rows)
    return path


# ==========================================================================
# One way in
# ==========================================================================
WRITERS = {
    "snp": (snp_html, snp_csv),
    "mutate": (mutate_html, mutate_csv),
    "barcode": (barcode_html, barcode_csv),
    "walk": (walk_html, walk_csv),
    "clone": (clone_html, clone_csv),
    "rt": (rt_html, rt_csv),
    "plasmid": (plasmid_html, plasmid_csv),
}


def writers_for(out: dict) -> tuple:
    """The pair of writers for whatever kind of run this was."""
    return WRITERS.get(out.get("kind") or "", (html_report, csv_report))


def write_report(out: dict, folder, stem: str = "report") -> dict:
    """Write the HTML and the CSV for any run, whatever mode produced it."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    make_html, make_csv = writers_for(out)
    paths = {}
    paths["html"] = make_html(out, folder / f"{stem}.html")
    try:
        paths["csv"] = make_csv(out, folder / f"{stem}.csv")
    except Exception:                                         # noqa: BLE001
        pass                      # a run with nothing to order has no CSV
    if (out.get("protocol") or {}).get("oligos"):
        paths["order"] = order_csv(out, folder / f"{stem}_order.csv",
                                   out["protocol"]["supplier"])
    return paths


def safe_name(*bits) -> str:
    """A file name from whatever the run was about."""
    raw = "_".join(str(b) for b in bits if b)
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", raw)
    name = re.sub(r"_{2,}", "_", name).strip("_")
    return (name or "primerforge")[:80]


def suggested_name(out: dict) -> str:
    """What to call the files for this run."""
    kind = out.get("kind") or "design"
    who = (out.get("organism") or out.get("group")
           or (out.get("plasmid") or {}).get("name")
           or (out.get("variant") or {}).get("name") or "")
    extra = ""
    if kind == "mutate" and out.get("results"):
        extra = out["results"][0].get("label", "")
    elif kind == "barcode":
        extra = out.get("marker", "")
    elif kind == "snp":
        extra = (out.get("variant") or {}).get("name", "")
        who = out.get("organism") or ""
    return safe_name(who, extra, kind)


def order_csv(out: dict, path: Path, supplier: str = "idt") -> Path:
    """The order sheet on its own, to upload to the supplier."""
    from . import order as _order
    pr = out.get("protocol")
    if pr and pr.get("supplier") == supplier:
        head, rows = pr["order_header"], pr["order_rows"]
    else:
        head, rows = _order.sheet(_order.for_order(out), supplier)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        w.writerows(rows)
    return Path(path)
