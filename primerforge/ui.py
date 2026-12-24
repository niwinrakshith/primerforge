"""Look and feel for the web app: one stylesheet and a few small helpers.

Kept apart from app.py so the design can change without touching the
design engines. Everything here is plain HTML and CSS; nothing is fetched
from the network, so the app looks the same offline.
"""
from __future__ import annotations

import html
import re

CSS = """
<style>
:root{--ink:#e6edf7;--mut:#9fb0c6;--line:#334155;--s1:#60a5fa;--s2:#fb923c;--s3:#2dd4bf;--pf-accent:#2dd4bf;--pf-accent2:#60a5fa;--pf-card:#131c2e;
--pf-line:rgba(148,163,184,.18);--pf-dim:#94a3b8}
.block-container{max-width:1180px;padding-top:1.4rem;padding-bottom:4rem}
header[data-testid="stHeader"]{background:transparent}
h1,h2,h3{letter-spacing:-.01em}

/* hero */
.pf-hero{position:relative;overflow:hidden;border-radius:18px;
padding:30px 34px;margin:4px 0 22px;border:1px solid var(--pf-line);
background:radial-gradient(900px 260px at 85% -20%,rgba(45,212,191,.28),transparent 60%),
radial-gradient(700px 260px at 0% 120%,rgba(96,165,250,.22),transparent 60%),#0f1830}
.pf-hero h1{margin:0;font-size:2.15rem;font-weight:800;color:#f1f5f9;padding:0}
.pf-hero h1 span{background:linear-gradient(90deg,#2dd4bf,#60a5fa);
-webkit-background-clip:text;background-clip:text;color:transparent}
.pf-hero p{margin:.45rem 0 0;color:#b6c2d6;font-size:1.02rem;max-width:760px}
.pf-pills{margin-top:16px;display:flex;flex-wrap:wrap;gap:8px}
.pf-pill{font-size:12.5px;padding:4px 11px;border-radius:999px;
border:1px solid rgba(45,212,191,.35);color:#9ff3e6;background:rgba(45,212,191,.08)}

/* section label */
.pf-label{font-size:12px;font-weight:700;letter-spacing:.12em;
text-transform:uppercase;color:var(--pf-dim);margin:22px 0 8px}

/* mode tiles */
[class*="st-key-tile_"]{border:1px solid var(--pf-line);border-radius:14px;
background:var(--pf-card);padding:12px 14px 8px;transition:all .16s ease;
min-height:128px}
[class*="st-key-tile_"]:hover{border-color:var(--pf-accent);
transform:translateY(-2px);box-shadow:0 8px 24px rgba(45,212,191,.12)}
[class*="st-key-tile_"] .pf-tile-ico{font-size:22px;line-height:1}
[class*="st-key-tile_"] .pf-tile-t{font-weight:700;margin:6px 0 2px;font-size:14.5px}
[class*="st-key-tile_"] .pf-tile-d{font-size:12.2px;color:var(--pf-dim);line-height:1.35}
[class*="st-key-tile_"] button{padding:2px 10px;font-size:12.5px;min-height:0}
.pf-tile-on{border-color:var(--pf-accent)!important;
box-shadow:0 0 0 1px var(--pf-accent) inset}

/* understood-as chips */
.pf-chips{display:flex;flex-wrap:wrap;gap:8px;margin:8px 0 4px}
.pf-chip{font-size:13px;padding:5px 12px;border-radius:10px;
background:#17233b;border:1px solid var(--pf-line);color:#dbe6f5}
.pf-chip b{color:var(--pf-accent);font-weight:600;margin-right:6px;
font-size:11px;letter-spacing:.08em;text-transform:uppercase}

/* stat strip */
.pf-stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));
gap:12px;margin:14px 0 18px}
.pf-stat{border:1px solid var(--pf-line);border-radius:14px;padding:14px 16px;
background:linear-gradient(180deg,#16213a,#121b2f)}
.pf-stat .v{font-size:1.65rem;font-weight:800;color:#f1f5f9;line-height:1.1}
.pf-stat .k{font-size:11.5px;letter-spacing:.09em;text-transform:uppercase;
color:var(--pf-dim);margin-top:6px}
.pf-stat.good .v{color:#34d399}.pf-stat.warn .v{color:#fbbf24}
.pf-stat.bad .v{color:#f87171}

/* oligo cards */
.pf-oligo{border:1px solid var(--pf-line);border-left:4px solid var(--pf-accent);
border-radius:12px;padding:10px 14px;background:#101a2e;margin-bottom:8px}
.pf-oligo.rev{border-left-color:var(--pf-accent2)}
.pf-oligo.probe{border-left-color:#f59e0b}
.pf-oligo .h{display:flex;justify-content:space-between;font-size:12px;
color:var(--pf-dim);text-transform:uppercase;letter-spacing:.08em;font-weight:700}
.pf-oligo .m{font-size:12.5px;color:#b6c2d6;margin-top:2px}

/* generic */
.pf-card{border:1px solid var(--pf-line);border-radius:12px;padding:16px 18px;margin:12px 0}
.pf-best{border-color:#00a86b;border-width:2px}
.pf-seq{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:13px;word-break:break-all}
.pf-ok{color:#34d399;font-weight:600}.pf-bad{color:#f87171;font-weight:600}
.pf-note{font-size:13px;opacity:.75}
div[data-testid="stExpander"]{border-radius:12px;border-color:var(--pf-line)}
div[data-testid="stTextArea"] textarea{font-size:15px;border-radius:12px}
button[kind="primary"]{font-weight:700;letter-spacing:.02em;border-radius:12px;
padding:.65rem 1rem;background:linear-gradient(90deg,#14b8a6,#3b82f6);border:0}
button[kind="primary"]:hover{filter:brightness(1.1)}
section[data-testid="stSidebar"]{background:#0e1626;border-right:1px solid var(--pf-line)}
.pf-brand{font-weight:800;font-size:1.15rem;margin-bottom:2px}
.pf-brand span{color:var(--pf-accent)}
div[data-testid="stTabs"] button[role="tab"]{font-weight:600}
</style>
"""

HERO = """
<div class="pf-hero">
  <h1>Primer<span>Forge</span></h1>
  <p>Describe the assay you need in plain words. PrimerForge finds the target,
  designs the oligos, and tests them against real genomes by in-silico PCR.</p>
  <div class="pf-pills">
    <span class="pf-pill">any organism</span>
    <span class="pf-pill">any gene</span>
    <span class="pf-pill">IUPAC when needed</span>
    <span class="pf-pill">checked against relatives</span>
    <span class="pf-pill">order-ready sheets</span>
  </div>
</div>
"""

# icon, title, one line, example prompt
TILES = [
    ("🦠", "Gene assay", "qPCR or PCR for a gene in any organism",
     "qPCR for Helicobacter pylori glmM gene"),
    ("🔎", "Find a region", "No gene named: scan for a conserved one",
     "qPCR for Candida auris"),
    ("🧪", "RT-qPCR", "mRNA assays across exon junctions",
     "RT-qPCR for human GAPDH"),
    ("🧬", "Cloning", "Restriction, Gibson or Golden Gate",
     "clone my gene into pET-28a with an N-terminal His tag"),
    ("📏", "Sequencing walk", "Cover a whole plasmid or insert",
     "sequencing primers to cover my whole plasmid"),
    ("🎯", "SNP genotyping", "ARMS, tetra-primer or allele-specific qPCR",
     "ARMS primers for rs1801133"),
    ("✂️", "Mutagenesis", "Site-directed changes in your plasmid",
     "site-directed mutagenesis S450L in my plasmid"),
    ("🌍", "Metabarcoding", "One pair for a whole group, 16S to COI",
     "16S metabarcoding of soil bacteria, MiSeq 2x300"),
    ("💊", "Resistance mutation", "Detect a known drug-resistance change",
     "detect rpoB S450L in M. tuberculosis"),
    ("📚", "By description", "Name the gene by what it does",
     "conventional PCR for the urease gene of H. pylori"),
]


def esc(x) -> str:
    return html.escape(str(x))


def _md(x) -> str:
    """Escape, then turn **bold** into <strong> so a summary written for
    markdown still reads right inside a chip."""
    return re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", esc(x))


def chips(pairs: list) -> str:
    """[(label, value), ...] as a row of small chips."""
    body = "".join(f'<span class="pf-chip"><b>{esc(k)}</b>{_md(v)}</span>'
                   for k, v in pairs if v not in (None, "", [], False))
    return f'<div class="pf-chips">{body}</div>'


def stats(items: list) -> str:
    """[(value, label, tone), ...] as a strip of stat cards."""
    cells = "".join(
        f'<div class="pf-stat {esc(t)}"><div class="v">{esc(v)}</div>'
        f'<div class="k">{esc(k)}</div></div>' for v, k, t in items)
    return f'<div class="pf-stats">{cells}</div>'


def oligo_card(role: str, seq: str, tm, gc, n) -> str:
    cls = {"Reverse": "rev", "Probe": "probe"}.get(role, "")
    return (f'<div class="pf-oligo {cls}"><div class="h"><span>{esc(role)}'
            f'</span><span>{esc(n)} nt</span></div>'
            f'<div class="m">Tm {esc(tm)} °C · GC {esc(gc)}%</div></div>')


def tone(value, good: float, ok: float) -> str:
    """good/warn/bad for a percentage."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return ""
    return "good" if v >= good else "warn" if v >= ok else "bad"
