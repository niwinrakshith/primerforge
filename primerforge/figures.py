"""Report figures, drawn as inline SVG.

SVG rather than a plotting library: no extra dependency, scales cleanly, and
works in both light and dark themes through CSS variables.
"""
from __future__ import annotations

import html
import math

# Categorical slots, validated for both surfaces (OKLab CVD separation
# dE >= 12.6 light / 12.8 dark, normal-vision >= 27). Every mark is also
# directly labelled, which is what the light-mode contrast warning requires.
F_COLOR = "var(--s1,#257de0)"
R_COLOR = "var(--s2,#f47230)"
P_COLOR = "var(--s3,#00b894)"
INK = "var(--ink,#191919)"
MUTED = "var(--mut,#666666)"
RULE = "var(--line,#d9d9d9)"


def _e(s) -> str:
    return html.escape(str(s))


def binding_map(pset: dict, width: int = 840) -> str:
    """Where each oligo sits on the amplicon."""
    amp = pset["pair"]["amplicon_len"]
    amp_start = pset["pair"]["amplicon_start"]
    f, r = pset["forward"], pset["reverse"]
    probe = pset.get("probe")

    pad, h = 28, 150
    w = width - 2 * pad

    def x(pos_in_amp: float) -> float:
        return pad + w * max(0.0, min(1.0, pos_in_amp / amp))

    f_rel = 0
    f_len = f["len"]
    r_rel = amp - r["len"]
    rows = [
        ("Forward", f_rel, f_len, F_COLOR, 64, f["seq"], f["tm"]),
        ("Reverse", r_rel, r["len"], R_COLOR, 96, r["seq"], r["tm"]),
    ]
    if probe:
        p_rel = max(0, probe["start"] - amp_start)
        rows.append(("Probe", p_rel, probe["len"], P_COLOR, 80,
                     probe["seq"], probe["tm"]))

    p = [f'<svg viewBox="0 0 {width} {h}" width="100%" '
         f'role="img" aria-label="primer binding map" '
         f'style="font:13px ui-sans-serif,system-ui">']
    # amplicon backbone
    p.append(f'<rect x="{pad}" y="74" width="{w}" height="4" rx="2" '
             f'fill="{RULE}"/>')
    p.append(f'<text x="{pad}" y="24" fill="{MUTED}">Amplicon '
             f'{amp} bp</text>')
    # scale ticks
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        tx = pad + w * frac
        p.append(f'<line x1="{tx:.1f}" y1="118" x2="{tx:.1f}" y2="124" '
                 f'stroke="{RULE}" stroke-width="2"/>')
        p.append(f'<text x="{tx:.1f}" y="140" fill="{MUTED}" '
                 f'text-anchor="middle">{int(amp * frac)}</text>')

    for label, start, length, color, y, seq, tm in rows:
        x0, x1 = x(start), x(start + length)
        bw = max(6.0, x1 - x0)
        p.append(f'<rect x="{x0:.1f}" y="{y}" width="{bw:.1f}" height="14" '
                 f'rx="4" fill="{color}"/>')
        # 2px surface ring keeps overlapping marks separable
        p.append(f'<rect x="{x0:.1f}" y="{y}" width="{bw:.1f}" height="14" '
                 f'rx="4" fill="none" stroke="var(--bg,#fff)" '
                 f'stroke-width="2"/>')
        anchor = "start" if x0 < width * 0.6 else "end"
        lx = x0 + 2 if anchor == "start" else x1 - 2
        ly = y - 5
        p.append(f'<text x="{lx:.1f}" y="{ly}" fill="{INK}" '
                 f'text-anchor="{anchor}">{_e(label)} '
                 f'<tspan fill="{MUTED}">{length} nt, {tm} &#176;C</tspan>'
                 f'</text>')
    p.append("</svg>")
    return "".join(p)


def gel(sets: list[dict], width: int = 560) -> str:
    """Simulated agarose gel. Conventional PCR only — a qPCR product is not
    read on a gel, so the report does not draw one."""
    ladder = [100, 200, 300, 500, 700, 1000, 1500, 3000]
    sizes = [s["set"]["pair"]["amplicon_len"] for s in sets]
    if not sizes:
        return ""
    lo = min(min(sizes), min(ladder))
    hi = max(max(sizes), max(ladder))
    top, bot, pad = 38, 300, 56
    lane_w = 46

    def y(size: int) -> float:
        # migration is roughly linear in log(size), inverted
        t = (math.log10(size) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
        return bot - t * (bot - top)

    n = len(sizes) + 1
    w = max(width, pad * 2 + lane_w * n)
    p = [f'<svg viewBox="0 0 {w} {bot + 40}" width="100%" role="img" '
         f'aria-label="simulated gel" style="font:12px ui-sans-serif,system-ui">']
    p.append(f'<rect x="{pad - 18}" y="{top - 20}" '
             f'width="{lane_w * n + 24}" height="{bot - top + 46}" rx="6" '
             f'fill="var(--box,#f5f5f5)"/>')
    # ladder
    lx = pad
    p.append(f'<text x="{lx + lane_w / 2}" y="{top - 6}" fill="{MUTED}" '
             f'text-anchor="middle">ladder</text>')
    for b in ladder:
        yy = y(b)
        p.append(f'<rect x="{lx}" y="{yy:.1f}" width="{lane_w - 10}" '
                 f'height="3" rx="1.5" fill="{MUTED}" opacity="0.55"/>')
        p.append(f'<text x="{lx - 6}" y="{yy + 4:.1f}" fill="{MUTED}" '
                 f'text-anchor="end">{b}</text>')
    for i, size in enumerate(sizes, start=1):
        x0 = pad + lane_w * i
        yy = y(size)
        p.append(f'<text x="{x0 + lane_w / 2 - 5}" y="{top - 6}" fill="{MUTED}" '
                 f'text-anchor="middle">set {i}</text>')
        p.append(f'<rect x="{x0}" y="{yy - 2:.1f}" width="{lane_w - 10}" '
                 f'height="6" rx="3" fill="{F_COLOR}"/>')
        p.append(f'<text x="{x0 + lane_w / 2 - 5}" y="{yy - 8:.1f}" '
                 f'fill="{INK}" text-anchor="middle">{size}</text>')
    p.append("</svg>")
    return "".join(p)


def coverage_bar(ev: dict, width: int = 560) -> str:
    """Inclusivity and exclusivity as one compact row."""
    inc = ev["inclusivity_pct"]
    h = 46
    p = [f'<svg viewBox="0 0 {width} {h}" width="100%" role="img" '
         f'aria-label="coverage" style="font:12px ui-sans-serif,system-ui">']
    bw = width - 150
    p.append(f'<rect x="0" y="10" width="{bw}" height="10" rx="5" '
             f'fill="{RULE}"/>')
    p.append(f'<rect x="0" y="10" width="{bw * inc / 100:.1f}" height="10" '
             f'rx="5" fill="{P_COLOR}"/>')
    unit = ev.get("unit", "targets")
    p.append(f'<text x="{bw + 10}" y="19" fill="{INK}">'
             f'{ev["inclusivity_n"]}/{ev["inclusivity_total"]} {_e(unit)}</text>')
    if ev["nontarget_total"]:
        ok = ev["exclusivity_ok"]
        msg = ("no cross-reaction" if ok
               else f'amplifies {len(ev["nontarget_products"])} relative site(s)')
        col = P_COLOR if ok else R_COLOR
        p.append(f'<circle cx="5" cy="36" r="4" fill="{col}"/>')
        p.append(f'<text x="16" y="40" fill="{MUTED}">{_e(msg)} '
                 f'(of {ev["nontarget_total"]} background sequences)</text>')
    p.append("</svg>")
    return "".join(p)


def gel_lanes(lanes: list, width: int = 560) -> str:
    """Simulated gel with named lanes, each holding 0+ band sizes.

    For plasmid checks: the same primers on the construct, the empty vector
    and a reversed insert, side by side. An empty lane means no band.
    """
    ladder = [100, 200, 300, 500, 700, 1000, 1500, 3000]
    sizes = [s for _, ss in lanes for s in ss]
    lo = min(sizes + ladder)
    hi = max(sizes + ladder)
    top, bot, pad = 52, 300, 56
    lane_w = 74

    def y(size: int) -> float:
        t = (math.log10(size) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
        return bot - t * (bot - top)

    n = len(lanes) + 1
    w = max(width, pad * 2 + lane_w * n)
    p = [f'<svg viewBox="0 0 {w} {bot + 40}" width="100%" role="img" '
         f'aria-label="simulated gel" style="font:12px ui-sans-serif,system-ui;max-width:440px">']
    p.append(f'<rect x="{pad - 18}" y="{top - 34}" width="{lane_w * n + 24}" '
             f'height="{bot - top + 60}" rx="6" fill="var(--box,#f5f5f5)"/>')
    lx = pad
    p.append(f'<text x="{lx + lane_w / 2 - 5}" y="{top - 16}" fill="{MUTED}" '
             f'text-anchor="middle">ladder</text>')
    for b in ladder:
        yy = y(b)
        p.append(f'<rect x="{lx}" y="{yy:.1f}" width="{lane_w - 14}" '
                 f'height="3" rx="1.5" fill="{MUTED}" opacity="0.55"/>')
        p.append(f'<text x="{lx - 6}" y="{yy + 4:.1f}" fill="{MUTED}" '
                 f'text-anchor="end">{b}</text>')
    for i, (label, ss) in enumerate(lanes, start=1):
        x0 = pad + lane_w * i
        p.append(f'<text x="{x0 + lane_w / 2 - 7}" y="{top - 16}" fill="{MUTED}" '
                 f'text-anchor="middle">{_e(label)}</text>')
        if not ss:
            p.append(f'<text x="{x0 + lane_w / 2 - 7}" y="{(top + bot) / 2:.0f}" '
                     f'fill="{MUTED}" text-anchor="middle">no band</text>')
        for size in ss:
            yy = y(size)
            p.append(f'<rect x="{x0}" y="{yy - 2:.1f}" width="{lane_w - 14}" '
                     f'height="6" rx="3" fill="{F_COLOR}"/>')
            p.append(f'<text x="{x0 + lane_w / 2 - 7}" y="{yy - 8:.1f}" '
                     f'fill="{INK}" text-anchor="middle">{size}</text>')
    p.append("</svg>")
    return "".join(p)


def walk_map(res: dict, features: list | None = None, width: int = 760) -> str:
    """The template as a bar, with each sequencing read drawn as an arrow:
    forward reads above it, reverse reads below."""
    n = res["length"]
    r0 = res["region"][0]
    L = res["template_len"]
    rows_f = res["forward"]
    rows_r = res["reverse"]
    lane_h = 15
    top_lanes = max(1, len(rows_f))
    bot_lanes = max(1, len(rows_r))
    pad_l, pad_r = 86, 18
    bar_y = 30 + top_lanes * lane_h
    height = bar_y + 34 + bot_lanes * lane_h + 24
    plot_w = width - pad_l - pad_r

    def x(off):
        return pad_l + plot_w * min(max(off, 0), n) / max(n, 1)

    def off(pos):
        return (pos - r0) % L

    p = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" '
         f'aria-label="sequencing coverage" '
         f'style="font:11px ui-sans-serif,system-ui">']
    # the template
    p.append(f'<rect x="{pad_l}" y="{bar_y}" width="{plot_w}" height="12" '
             f'rx="3" fill="var(--box,#e9e9e9)"/>')
    for f in (features or [])[:14]:
        a, b = off(f["start"]), off(f["end"])
        if b < a:
            b = n - 1
        if b - a < n * 0.012:
            continue
        p.append(f'<rect x="{x(a):.1f}" y="{bar_y}" width="{x(b) - x(a):.1f}" '
                 f'height="12" rx="3" fill="{MUTED}" opacity="0.35"/>')
        p.append(f'<text x="{(x(a) + x(b)) / 2:.1f}" y="{bar_y + 26}" '
                 f'fill="{MUTED}" text-anchor="middle">{_e(f["label"][:16])}</text>')
    p.append(f'<text x="{pad_l}" y="{bar_y - 4 + 24}" fill="{MUTED}">1</text>')
    p.append(f'<text x="{pad_l + plot_w}" y="{bar_y + 20}" fill="{MUTED}" '
             f'text-anchor="end">{n} bp</text>')

    def arrow(rows, above):
        for i, pr in enumerate(rows):
            a, b = off(pr.read_from), off(pr.read_to)
            wrap = b < a
            segs = [(a, n - 1), (0, b)] if wrap else [(a, b)]
            y = (bar_y - 10 - i * lane_h) if above else (bar_y + 36 + i * lane_h)
            colour = F_COLOR if above else R_COLOR
            dash = "" if pr.source == "designed" else ' stroke-dasharray="4 2"'
            for (s0, s1) in segs:
                x0, x1 = x(s0), x(s1)
                if x1 - x0 < 2:
                    continue
                if above:
                    tip = f"{x1:.1f},{y + 3} {x1 - 6:.1f},{y} {x1 - 6:.1f},{y + 6}"
                else:
                    tip = f"{x0:.1f},{y + 3} {x0 + 6:.1f},{y} {x0 + 6:.1f},{y + 6}"
                p.append(f'<line x1="{x0:.1f}" y1="{y + 3}" x2="{x1:.1f}" '
                         f'y2="{y + 3}" stroke="{colour}" stroke-width="3"'
                         f'{dash}/>')
                p.append(f'<polygon points="{tip}" fill="{colour}"/>')
            p.append(f'<text x="{pad_l - 6}" y="{y + 7}" fill="{MUTED}" '
                     f'text-anchor="end">{_e(pr.name[:13])}</text>')

    arrow(rows_f, True)
    arrow(rows_r, False)
    for h in res["coverage"]["holes"]:
        a, b = off(h["from"]), off(h["to"])
        if b < a:
            b = n - 1
        p.append(f'<rect x="{x(a):.1f}" y="{bar_y - 2}" '
                 f'width="{max(2, x(b) - x(a)):.1f}" height="16" rx="3" '
                 f'fill="none" stroke="{P_COLOR}" stroke-width="2"/>')
    p.append(f'<text x="{pad_l}" y="{height - 6}" fill="{MUTED}">'
             f'solid = order it, dashed = standard primer you may already have'
             f'</text>')
    p.append("</svg>")
    return "".join(p)


def snp_map(assay: dict, variant: dict, width: int = 760) -> str:
    """Where each oligo sits around the variant, drawn to scale."""
    oligos = assay["oligos"]
    pos = variant["pos"]
    lo = min(min(o["start"] for o in oligos), pos) - 20
    hi = max(max(o["end"] for o in oligos), pos) + 20
    span = max(hi - lo, 1)
    pad_l, pad_r = 14, 14
    plot_w = width - pad_l - pad_r
    lanes = len(oligos)
    bar_y = 44
    height = bar_y + 26 + lanes * 18 + 26

    def x(p):
        return pad_l + plot_w * (p - lo) / span

    p = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" '
         f'aria-label="primer positions around the variant" '
         f'style="font:11px ui-sans-serif,system-ui">']
    p.append(f'<rect x="{pad_l}" y="{bar_y}" width="{plot_w}" height="10" '
             f'rx="3" fill="var(--box,#e9e9e9)"/>')
    vx = x(pos)
    p.append(f'<rect x="{vx - 1.5:.1f}" y="{bar_y - 12}" width="3" '
             f'height="34" fill="{INK}"/>')
    p.append(f'<text x="{vx:.1f}" y="{bar_y - 17}" fill="{INK}" '
             f'text-anchor="middle">{_e(variant["ref"])}/'
             f'{_e(variant["alt"])}</text>')
    y = bar_y + 26
    for o in oligos:
        colour = (P_COLOR if o["kind"] == "probe" else
                  F_COLOR if o["strand"] == "+" else R_COLOR)
        a, b = x(o["start"]), x(o["end"] + 1)
        p.append(f'<rect x="{a:.1f}" y="{y}" width="{max(b - a, 2):.1f}" '
                 f'height="9" rx="2.5" fill="{colour}" opacity="0.9"/>')
        tip = b if o["strand"] == "+" else a
        d = 5 if o["strand"] == "+" else -5
        if o["kind"] != "probe":
            p.append(f'<path d="M{tip:.1f},{y} l{d},4.5 l{-d},4.5 z" '
                     f'fill="{colour}"/>')
        side = "end" if o["strand"] == "-" and a > plot_w * 0.5 else "start"
        tx = (a - 4) if side == "end" else (b + 6)
        p.append(f'<text x="{tx:.1f}" y="{y + 8}" fill="{MUTED}" '
                 f'text-anchor="{side}">{_e(o["name"])}</text>')
        y += 18
    p.append(f'<text x="{pad_l}" y="{height - 8}" fill="{MUTED}">'
             f'{hi - lo} bp shown</text>')
    p.append("</svg>")
    return "".join(p)


def genotype_gel(lanes: dict, width: int = 560) -> str:
    """The three genotypes as gel lanes."""
    return gel_lanes([(name, sizes) for name, sizes in lanes.items()], width)


def mutate_map(design: dict, edit: dict, width: int = 760) -> str:
    """The edit and the two primers, drawn on the sequence around them."""
    oligos = design["oligos"]
    pos = edit["start"]
    size = max(edit["end"] - edit["start"], len(edit["new"]), 1)
    spans = []
    for o in oligos:
        n = o["length"]
        if o["strand"] == "+":
            a = pos - len(o["tail"]) if o["tail"] else pos
            spans.append((o, a, a + n))
        else:
            b = edit["end"] + len(o["tail"]) if o["tail"] else edit["end"]
            spans.append((o, b - n, b))
    lo = min(min(a for _, a, _ in spans), pos) - 15
    hi = max(max(b for _, _, b in spans), pos + size) + 15
    span = max(hi - lo, 1)
    pad = 16
    plot_w = width - pad * 2
    bar_y = 46
    height = bar_y + 30 + len(oligos) * 18 + 24

    def x(p):
        return pad + plot_w * (p - lo) / span

    p = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" '
         f'aria-label="the edit and its primers" '
         f'style="font:11px ui-sans-serif,system-ui">']
    p.append(f'<rect x="{pad}" y="{bar_y}" width="{plot_w}" height="10" '
             f'rx="3" fill="var(--box,#e9e9e9)"/>')
    a, b = x(pos), x(pos + size)
    colour = {"substitution": INK, "insertion": F_COLOR,
              "deletion": R_COLOR}.get(edit["kind"], INK)
    p.append(f'<rect x="{a:.1f}" y="{bar_y - 5}" '
             f'width="{max(b - a, 3):.1f}" height="20" rx="3" '
             f'fill="{colour}"/>')
    p.append(f'<text x="{(a + b) / 2:.1f}" y="{bar_y - 12}" fill="{INK}" '
             f'text-anchor="middle">{_e(edit["label"])}</text>')
    y = bar_y + 28
    for o, s0, s1 in spans:
        col = F_COLOR if o["strand"] == "+" else R_COLOR
        xa, xb = x(s0), x(s1)
        p.append(f'<rect x="{xa:.1f}" y="{y}" width="{max(xb - xa, 2):.1f}" '
                 f'height="9" rx="2.5" fill="{col}" opacity="0.85"/>')
        if o["tail"]:
            tl = len(o["tail"])
            ta, tb = (xa, x(s0 + tl)) if o["strand"] == "+" else \
                     (x(s1 - tl), xb)
            p.append(f'<rect x="{ta:.1f}" y="{y}" '
                     f'width="{max(tb - ta, 2):.1f}" height="9" rx="2.5" '
                     f'fill="{col}" opacity="0.45"/>')
        tip = xb if o["strand"] == "+" else xa
        d = 5 if o["strand"] == "+" else -5
        p.append(f'<path d="M{tip:.1f},{y} l{d},4.5 l{-d},4.5 z" '
                 f'fill="{col}"/>')
        side = "end" if o["strand"] == "-" else "start"
        tx = (xa - 5) if side == "end" else (xb + 6)
        p.append(f'<text x="{tx:.1f}" y="{y + 8}" fill="{MUTED}" '
                 f'text-anchor="{side}">{_e(o["name"])}</text>')
        y += 18
    p.append(f'<text x="{pad}" y="{height - 7}" fill="{MUTED}">'
             f'{hi - lo} bp shown; the pale part of a primer is the tail '
             f'that does not match the template</text>')
    p.append("</svg>")
    return "".join(p)


def variability_plot(ent: list, marks: list, width: int = 780,
                     height: int = 190) -> str:
    """How much the group varies along the marker, with the primers on it.

    marks: [{'start','end','label','strand'}] in alignment columns.
    """
    n = max(len(ent), 1)
    pad_l, pad_r, pad_t = 34, 14, 14
    plot_w = width - pad_l - pad_r
    plot_h = height - pad_t - 54
    top = max(max(ent) if ent else 0.0, 0.25)

    def x(i):
        return pad_l + plot_w * i / n

    def y(v):
        return pad_t + plot_h * (1 - v / top)

    # a running mean, because single columns are too noisy to read
    win = max(3, n // 160)
    smooth = []
    run = 0.0
    for i, v in enumerate(ent):
        run += v
        if i >= win:
            run -= ent[i - win]
        smooth.append(run / min(i + 1, win))
    pts = " ".join(f"{x(i):.1f},{y(v):.1f}" for i, v in enumerate(smooth))
    p = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" '
         f'aria-label="variability along the marker" '
         f'style="font:11px ui-sans-serif,system-ui">']
    p.append(f'<polyline points="{pts}" fill="none" stroke="{F_COLOR}" '
             f'stroke-width="1.6"/>')
    p.append(f'<line x1="{pad_l}" y1="{y(0):.1f}" x2="{width - pad_r}" '
             f'y2="{y(0):.1f}" stroke="{MUTED}" stroke-width="1" '
             f'opacity="0.4"/>')
    p.append(f'<text x="4" y="{pad_t + 8}" fill="{MUTED}">varies</text>')
    p.append(f'<text x="4" y="{y(0):.1f}" fill="{MUTED}">same</text>')
    yy = pad_t + plot_h + 14
    for m in marks[:8]:
        a, b = x(m["start"]), x(m["end"] + 1)
        col = F_COLOR if m.get("strand", "+") == "+" else R_COLOR
        p.append(f'<rect x="{a:.1f}" y="{yy}" width="{max(b - a, 3):.1f}" '
                 f'height="8" rx="2" fill="{col}"/>')
        p.append(f'<text x="{(a + b) / 2:.1f}" y="{yy + 22}" fill="{MUTED}" '
                 f'text-anchor="middle">{_e(m["label"])}</text>')
    p.append(f'<text x="{pad_l}" y="{height - 4}" fill="{MUTED}">'
             f'{n} alignment columns</text>')
    p.append("</svg>")
    return "".join(p)


def coverage_bars(rows: list, width: int = 720) -> str:
    """One bar per published pair: how much of the group it amplifies."""
    rows = rows[:10]
    bar_h, gap = 20, 10
    pad_l, pad_r, pad_t = 150, 56, 10
    plot_w = width - pad_l - pad_r
    height = pad_t + len(rows) * (bar_h + gap) + 14
    p = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" '
         f'aria-label="coverage of each published pair" '
         f'style="font:11px ui-sans-serif,system-ui">']
    y = pad_t
    for r in rows:
        pct = r["strict"]["pct"]
        w = plot_w * pct / 100.0
        fits = r["fit"]["ok"]
        col = F_COLOR if fits else R_COLOR
        p.append(f'<text x="{pad_l - 8}" y="{y + 14}" fill="{INK}" '
                 f'text-anchor="end">{_e(r["pair"]["name"])}</text>')
        p.append(f'<rect x="{pad_l}" y="{y}" width="{plot_w}" '
                 f'height="{bar_h}" rx="3" fill="var(--box,#ececec)"/>')
        p.append(f'<rect x="{pad_l}" y="{y}" width="{max(w, 2):.1f}" '
                 f'height="{bar_h}" rx="3" fill="{col}"/>')
        label = f'{pct:.0f}%' + ("" if fits else "  too long")
        p.append(f'<text x="{pad_l + plot_w + 6}" y="{y + 14}" '
                 f'fill="{MUTED}">{_e(label)}</text>')
        y += bar_h + gap
    p.append("</svg>")
    return "".join(p)
