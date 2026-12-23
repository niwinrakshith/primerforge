"""From a design to something you can order and run.

Three jobs, all of them the ones that otherwise get done by hand on the
morning the oligos are needed:

  * gather every oligo a run produced, wherever in the result it sits,
    and give each the scale, purification and modifications it needs;
  * write the order in the layout the supplier's upload form expects;
  * work out resuspension volumes, the master mix for however many
    reactions, and the cycling the design itself implies.

What is deliberately not done: no price is quoted, because they change
and differ by account, and nothing is ordered.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

# --------------------------------------------------------------------------
# Synthesis scale and purification
# --------------------------------------------------------------------------
# Scales oligo suppliers actually sell, with what a tube of each yields
# once resuspended. Yield falls with length and with modifications, so
# these are the low end of a supplier's quoted range -- the volumes below
# are then safe rather than optimistic.
SCALES = {
    "25nm": {"label": "25 nmol", "yield_nmol": 8.0, "max_len": 60},
    "100nm": {"label": "100 nmol", "yield_nmol": 25.0, "max_len": 80},
    "250nm": {"label": "250 nmol", "yield_nmol": 60.0, "max_len": 100},
    "1um": {"label": "1 umol", "yield_nmol": 200.0, "max_len": 100},
}
PURIFICATIONS = {
    "STD": "desalted",
    "PAGE": "PAGE",
    "HPLC": "HPLC",
    "DUAL": "dual HPLC",
}

# Reporter and quencher pairs that a machine can actually read side by
# side: each dye needs a channel of its own.
DYES = [
    {"reporter": "FAM", "quencher": "BHQ1", "channel": "FAM / green",
     "ex": 495, "em": 520},
    {"reporter": "HEX", "quencher": "BHQ1", "channel": "HEX / VIC / yellow",
     "ex": 535, "em": 556},
    {"reporter": "Cy5", "quencher": "BHQ2", "channel": "Cy5 / red",
     "ex": 648, "em": 668},
    {"reporter": "ROX", "quencher": "BHQ2", "channel": "ROX / orange",
     "ex": 575, "em": 602},
]


@dataclass
class Oligo:
    """One tube, as it will be ordered."""
    name: str
    seq: str                     # bases only, 5'->3'
    role: str = "primer"         # primer | probe | outer | common | ...
    note: str = ""
    five_prime: str = ""         # a dye or other 5' modification
    three_prime: str = ""        # a quencher, or a block
    scale: str = ""
    purification: str = ""
    channel: str = ""
    tm: float = 0.0              # of the oligo itself, where known

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def is_probe(self) -> bool:
        return bool(self.five_prime or self.three_prime)

    @property
    def degenerate(self) -> bool:
        return bool(set(self.seq) - set("ACGT"))

    @property
    def ordered_sequence(self) -> str:
        """The sequence with its modifications written in, IDT style."""
        s = self.seq
        if self.five_prime:
            s = f"/5{self.five_prime}/" + s
        if self.three_prime:
            s = s + f"/3{self.three_prime}/"
        return s

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in
             ("name", "seq", "role", "note", "five_prime", "three_prime",
              "scale", "purification", "channel", "tm")}
        d["length"] = self.length
        d["degenerate"] = self.degenerate
        d["ordered_sequence"] = self.ordered_sequence
        d["scale_label"] = SCALES.get(self.scale, {}).get("label",
                                                          self.scale)
        d["purification_label"] = PURIFICATIONS.get(self.purification,
                                                    self.purification)
        return d


def pick_scale(o: Oligo, reactions: int = 100) -> str:
    """The smallest scale that comfortably covers the work.

    A plain primer at 0.4 uM in 20 ul is 8 pmol a reaction, so even the
    smallest tube runs thousands of them; length and modification decide
    the scale far more than reaction count does.
    """
    need_nmol = reactions * 8e-3 * 3        # 3x headroom for dilutions
    for key in ("25nm", "100nm", "250nm", "1um"):
        spec = SCALES[key]
        if o.length > spec["max_len"]:
            continue
        if spec["yield_nmol"] >= need_nmol:
            return key
    return "250nm"


def pick_purification(o: Oligo) -> str:
    """Desalted is right for most primers and wrong for every probe.

    An unpurified probe carries truncated chains that have the reporter
    but no quencher, and those raise the background of every well.
    """
    if o.five_prime and o.three_prime:
        return "HPLC"
    if o.five_prime or o.three_prime:
        return "HPLC"
    if o.length > 60:
        return "PAGE"
    if o.length > 45:
        return "HPLC"
    return "STD"


def _tm_of(seq: str) -> float:
    """Tm of an oligo whose design did not record one: a catalogued
    barcode primer, say. A degenerate position is read as its first
    base, which is what a supplier's own calculator does too."""
    from .cloning import tm as _tm
    from .degenerate import IUPAC
    plain = "".join(sorted(IUPAC.get(b, b))[0] if b not in "ACGT" else b
                    for b in seq.upper().replace("I", "G"))
    try:
        return round(_tm(plain), 1)
    except Exception:                                         # noqa: BLE001
        return 0.0


def dress(oligos: list, reactions: int = 100) -> list:
    """Give every oligo its scale, purification and any caveat."""
    for o in oligos:
        if not o.tm and o.seq:
            o.tm = _tm_of(o.seq)
        o.scale = o.scale or pick_scale(o, reactions)
        o.purification = o.purification or pick_purification(o)
        if o.degenerate and "mixed base" not in o.note:
            letters = sorted(set(o.seq) - set("ACGT"))
            o.note = ((o.note + "; ") if o.note else "") + (
                "mixed bases " + "".join(letters)
                + " - order as a machine mix; ask for a hand mix only if "
                  "the ratio between them has to be even"
                if set(letters) - {"I"} else
                "inosine: one base that pairs with all four, not a mixture")
    return oligos


def label_probes(oligos: list) -> list:
    """Hand out reporters so two probes in one tube can be told apart."""
    probes = [o for o in oligos if o.role == "probe"]
    if not probes:
        return oligos
    for i, o in enumerate(probes):
        dye = DYES[i % len(DYES)]
        o.five_prime = o.five_prime or dye["reporter"]
        o.three_prime = o.three_prime or dye["quencher"]
        o.channel = o.channel or dye["channel"]
        if len(probes) > 1 and not o.note:
            o.note = f"read in the {dye['channel']} channel"
    return oligos


# --------------------------------------------------------------------------
# Finding the oligos, whatever mode produced them
# --------------------------------------------------------------------------
BASES = re.compile(r"[^ACGTRYKMSWBDHVNI]")


def _clean(seq: str) -> str:
    return BASES.sub("", (seq or "").upper())


def _mk(name: str, seq: str, role: str = "primer", note: str = "",
        tm: float = 0.0) -> Oligo:
    return Oligo(name=name or "oligo", seq=_clean(seq), role=role, note=note,
                 tm=round(float(tm or 0), 1))


ROLE_OF = {"allele-specific": "primer", "outer": "primer",
           "common": "primer", "flanking": "primer", "mutagenic": "primer",
           "probe": "probe"}


def _from_oligo_dicts(items, prefix: str = "") -> list:
    out = []
    for o in items or []:
        seq = o.get("seq") or o.get("sequence")
        if not seq:
            continue
        role = ROLE_OF.get(o.get("kind") or o.get("role") or "", "primer")
        name = o.get("name") or f"{prefix}oligo"
        note = "; ".join(o.get("warnings") or [])
        out.append(_mk(name, seq, role, note,
                       o.get("tm_match") or o.get("tm") or 0))
    return out


def collect(out: dict) -> list:
    """Every oligo a run produced, ready to order.

    Each mode stores its primers in its own shape; this is the one place
    that knows all of them.
    """
    kind = out.get("kind") or ""
    got: list = []

    if kind == "snp":
        fmt = out.get("recommended")
        a = (out.get("assays") or {}).get(fmt) or {}
        got = _from_oligo_dicts(a.get("oligos"))
    elif kind == "mutate":
        for r in out.get("results") or []:
            m = r.get("recommended")
            d = (r.get("by_method") or {}).get(m) or {}
            got += _from_oligo_dicts(d.get("oligos"))
    elif kind == "barcode":
        best = out.get("best") or (out.get("published") or [None])[0]
        if best:
            p = best["pair"]
            got = [_mk(p["fname"], p["forward"], "primer", p["name"]),
                   _mk(p["rname"], p["reverse"], "primer", p["name"])]
        for i, d in enumerate(out.get("designed") or [], 1):
            got.append(_mk(f"designed-{i}-F", d["forward"]["seq"], "primer",
                           "designed for this group"))
            got.append(_mk(f"designed-{i}-R", d["reverse"]["seq"], "primer",
                           "designed for this group"))
    elif kind == "walk":
        w = out.get("walk") or {}
        for side in ("forward", "reverse"):
            for p in w.get(side) or []:
                if "standard" in (p.get("source") or ""):
                    continue      # a universal primer the lab already has
                got.append(_mk(p["name"], p["seq"], "primer",
                               "sequencing primer", p.get("tm")))
    else:
        for r in out.get("results") or []:
            s = r.get("set") or {}
            stem = _stem(out)
            for role, key in (("F", "forward"), ("R", "reverse")):
                o = s.get(key)
                if o and o.get("seq"):
                    got.append(_mk(f"{stem}-{role}", o["seq"], "primer",
                                   "", o.get("tm")))
            pr = s.get("probe")
            if pr and pr.get("seq"):
                got.append(_mk(f"{stem}-P", pr["seq"], "probe", "",
                               pr.get("tm")))
            break                      # the recommended set only
        for key in ("flanking", "orientation", "detect", "feature"):
            for r in out.get(key) or []:
                s = r.get("set") or {}
                for role, k2 in (("F", "forward"), ("R", "reverse")):
                    o = s.get(k2)
                    if o and o.get("seq"):
                        got.append(_mk(f"{key}-{role}", o["seq"], "primer",
                                       key, o.get("tm")))
                pr = s.get("probe")
                if pr and pr.get("seq"):
                    got.append(_mk(f"{key}-P", pr["seq"], "probe", key,
                                   pr.get("tm")))
        got += _from_oligo_dicts(out.get("oligos"))

    seen, unique = set(), []
    for o in got:
        if not o.seq or o.seq in seen:
            continue
        seen.add(o.seq)
        unique.append(o)
    return unique


def _stem(out: dict) -> str:
    who = (out.get("organism") or out.get("group") or "primer").split()
    gene = out.get("template") or out.get("gene") or ""
    bits = [w[:4] for w in who[:2]] + ([gene.split()[0]] if gene else [])
    return re.sub(r"[^A-Za-z0-9-]", "", "-".join(bits))[:24] or "primer"


def for_order(out: dict, reactions: int = 100) -> list:
    """The oligos of a run, dressed for the order form."""
    got = label_probes(collect(out))
    return dress(got, reactions)


# --------------------------------------------------------------------------
# The order itself
# --------------------------------------------------------------------------
SUPPLIERS = {
    "idt": "IDT (bulk input)",
    "sigma": "Sigma-Aldrich / Merck",
    "eurofins": "Eurofins Genomics",
    "plain": "plain table",
}


def sheet(oligos: list, supplier: str = "idt") -> tuple:
    """(header row, rows) in the layout that supplier's form expects."""
    supplier = supplier if supplier in SUPPLIERS else "idt"
    if supplier == "idt":
        head = ["Name", "Sequence", "Scale", "Purification"]
        rows = [[o.name, o.ordered_sequence, o.scale,
                 PURIFICATIONS.get(o.purification, o.purification).upper()
                 if o.purification != "STD" else "STD"] for o in oligos]
    elif supplier == "sigma":
        head = ["Oligo Name", "Sequence (5'-3')", "Scale", "Purification",
                "5' Modification", "3' Modification"]
        rows = [[o.name, o.seq, SCALES.get(o.scale, {}).get("label",
                                                            o.scale),
                 PURIFICATIONS.get(o.purification, o.purification),
                 o.five_prime, o.three_prime] for o in oligos]
    elif supplier == "eurofins":
        head = ["Name", "Sequence", "Purification", "Scale", "Modifications"]
        rows = [[o.name, o.seq,
                 PURIFICATIONS.get(o.purification, o.purification),
                 SCALES.get(o.scale, {}).get("label", o.scale),
                 " / ".join(x for x in (o.five_prime and f"5' {o.five_prime}",
                                        o.three_prime
                                        and f"3' {o.three_prime}") if x)]
                for o in oligos]
    else:
        head = ["Name", "Sequence", "Length", "Role", "Scale",
                "Purification", "5' mod", "3' mod", "Note"]
        rows = [[o.name, o.seq, o.length, o.role,
                 SCALES.get(o.scale, {}).get("label", o.scale),
                 PURIFICATIONS.get(o.purification, o.purification),
                 o.five_prime, o.three_prime, o.note] for o in oligos]
    return head, rows


def write_sheet(oligos: list, path: Path, supplier: str = "idt") -> Path:
    head, rows = sheet(oligos, supplier)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        w.writerows(rows)
    return Path(path)


# --------------------------------------------------------------------------
# Resuspension and dilution
# --------------------------------------------------------------------------
STOCK_UM = 100.0            # what a tube is resuspended to
WORKING_UM = 10.0           # what goes into the mix


def resuspend(o: Oligo, stock_um: float = STOCK_UM) -> dict:
    """How much buffer makes the stock, from the yield the tube states.

    One nanomole in ten microlitres is 100 uM, so the volume in
    microlitres is simply the yield in nanomoles times ten. Suppliers
    print the real yield on the tube; the figure here is the low end of
    the scale's range, so using it leaves the stock no weaker than
    intended.
    """
    nmol = SCALES.get(o.scale, {}).get("yield_nmol", 10.0)
    uL = nmol * 1000.0 / stock_um
    return {"assume_nmol": nmol, "stock_uM": stock_um,
            "buffer_uL": round(uL), "from_scale": o.scale,
            "note": "use the nmol printed on your tube rather than this "
                    "figure: divide it by the stock you want"}


def dilution(stock_um: float = STOCK_UM, working_um: float = WORKING_UM,
             volume_uL: float = 100.0) -> dict:
    """A working dilution: how much stock, how much water."""
    part = volume_uL * working_um / stock_um
    return {"stock_uL": round(part, 1), "water_uL": round(volume_uL - part, 1),
            "total_uL": volume_uL, "working_uM": working_um}


# --------------------------------------------------------------------------
# The reaction
# --------------------------------------------------------------------------
EXCESS = 0.10               # extra mix, because pipetting loses some

RECIPES = {
    "qpcr": {
        "label": "probe qPCR",
        "volume": 20.0,
        "primer_uM": 0.4, "probe_uM": 0.2,
        "parts": [("2x qPCR master mix (probe)", 10.0),
                  ("template DNA", 2.0)],
        "template": "1-5 ul of DNA, or 2 ul of a 1:10 dilution if it is "
                    "crude lysate",
    },
    "sybr": {
        "label": "SYBR qPCR",
        "volume": 20.0,
        "primer_uM": 0.3, "probe_uM": 0.0,
        "parts": [("2x SYBR master mix", 10.0), ("template DNA", 2.0)],
        "template": "1-5 ul of DNA",
    },
    "conventional": {
        "label": "conventional PCR",
        "volume": 25.0,
        "primer_uM": 0.4, "probe_uM": 0.0,
        "parts": [("2x PCR master mix (Taq)", 12.5),
                  ("template DNA", 2.0)],
        "template": "10-100 ng of genomic DNA, or one colony",
    },
    "highfidelity": {
        "label": "high-fidelity PCR",
        "volume": 25.0,
        "primer_uM": 0.5, "probe_uM": 0.0,
        "parts": [("2x Q5 or Phusion master mix", 12.5),
                  ("template DNA", 1.0)],
        "template": "1-10 ng of plasmid, or 50 ng of genomic DNA",
    },
}


def mix(oligos: list, reactions: int = 10, recipe: str = "qpcr",
        excess: float = EXCESS) -> dict:
    """The master mix table for however many reactions.

    Everything but the template goes in the mix; the template is added
    to each tube, which is what keeps a no-template control meaningful.
    """
    spec = RECIPES.get(recipe) or RECIPES["qpcr"]
    n = max(1, int(reactions))
    factor = n * (1 + excess)
    rows, per_rx_used = [], 0.0
    for label, vol in spec["parts"]:
        if "template" in label.lower():
            continue
        rows.append({"component": label, "per_reaction_uL": vol,
                     "mix_uL": round(vol * factor, 1)})
        per_rx_used += vol
    for o in oligos:
        want = spec["probe_uM"] if o.role == "probe" else spec["primer_uM"]
        if not want:
            continue
        vol = spec["volume"] * want / WORKING_UM
        rows.append({
            "component": f"{o.name} ({want} uM final)",
            "per_reaction_uL": round(vol, 2),
            "mix_uL": round(vol * factor, 1)})
        per_rx_used += vol
    template = next((v for lbl, v in spec["parts"]
                     if "template" in lbl.lower()), 0.0)
    water = spec["volume"] - per_rx_used - template
    if water > 0.001:
        rows.append({"component": "nuclease-free water",
                     "per_reaction_uL": round(water, 2),
                     "mix_uL": round(water * factor, 1)})
    return {
        "recipe": recipe, "label": spec["label"], "reactions": n,
        "excess_pct": round(excess * 100),
        "volume_uL": spec["volume"],
        "mix_per_reaction_uL": round(spec["volume"] - template, 1),
        "template_uL": template, "template_note": spec["template"],
        "working_uM": WORKING_UM, "rows": rows,
        "total_mix_uL": round(sum(r["mix_uL"] for r in rows), 1),
    }


def anneal_temp(oligos: list, enzyme: str = "taq") -> dict:
    """The annealing temperature the primers themselves imply.

    Taq-style enzymes anneal a few degrees below the lower primer Tm;
    NEB ask for Tm + 3 with Q5, because their Tm is calculated
    differently. Probes are left out: they are not extended.
    """
    tms = [o.tm for o in oligos if o.role != "probe" and o.tm]
    if not tms:
        return {"ok": False, "note": "no primer Tm was recorded, so set "
                                     "the annealing temperature yourself"}
    low = min(tms)
    if enzyme in ("q5", "phusion", "highfidelity"):
        ta = round(low + 3)
        why = ("NEB's rule for Q5: the lower primer Tm plus 3, on their "
               "own Tm calculator")
    else:
        ta = round(low - 5)
        why = "five degrees below the lower primer Tm"
    return {"ok": True, "ta": ta, "lowest_tm": round(low, 1),
            "spread": round(max(tms) - low, 1), "why": why,
            "gradient": [ta - 4, ta, ta + 4]}


def extension_seconds(amplicon_bp: int, enzyme: str = "taq") -> int:
    """How long the polymerase needs for a product this long."""
    kb = max(amplicon_bp, 100) / 1000.0
    if enzyme in ("q5", "phusion", "highfidelity"):
        return max(20, int(round(kb * 30 / 5) * 5))
    return max(30, int(round(kb * 60 / 5) * 5))


def cycling(recipe: str, ta: int | None, amplicon_bp: int = 500,
            cycles: int | None = None) -> list:
    """The programme to type into the machine."""
    enzyme = "q5" if recipe == "highfidelity" else "taq"
    ext = extension_seconds(amplicon_bp, enzyme)
    t = ta or 60
    if recipe in ("qpcr", "sybr"):
        steps = [("initial denaturation / enzyme activation", "95 C", "2 min",
                  "10 min if the master mix uses a chemically hot-start "
                  "Taq; the tube's own instructions win"),
                 ("denature", "95 C", "15 s", f"{cycles or 40} cycles"),
                 ("anneal and extend", f"{min(max(t, 58), 62)} C", "60 s",
                  "one step: the product is short enough that the "
                  "polymerase keeps up during annealing")]
        if recipe == "sybr":
            steps.append(("melt curve", "65 to 95 C", "0.5 C steps",
                          "one peak means one product; a second peak or a "
                          "low broad one is primer dimer"))
        return [{"step": a, "temp": b, "time": c, "note": d}
                for a, b, c, d in steps]
    if recipe == "highfidelity":
        return [{"step": s, "temp": tp, "time": tm_, "note": nt} for
                s, tp, tm_, nt in [
                    ("initial denaturation", "98 C", "30 s", ""),
                    ("denature", "98 C", "10 s", f"{cycles or 30} cycles"),
                    ("anneal", f"{t} C", "20 s", "Q5 anneals above the "
                     "primer Tm, which is not a misprint"),
                    ("extend", "72 C", f"{ext} s",
                     f"about 30 s per kb for {amplicon_bp} bp"),
                    ("final extension", "72 C", "2 min", "")]]
    return [{"step": s, "temp": tp, "time": tm_, "note": nt} for
            s, tp, tm_, nt in [
                ("initial denaturation", "95 C", "2 min", ""),
                ("denature", "95 C", "30 s", f"{cycles or 35} cycles"),
                ("anneal", f"{t} C", "30 s",
                 "run a gradient the first time"),
                ("extend", "72 C", f"{ext} s",
                 f"about 1 min per kb for {amplicon_bp} bp"),
                ("final extension", "72 C", "5 min",
                 "fills in the ends, which matters for TA cloning")]]


# --------------------------------------------------------------------------
# Controls and what to do when it fails
# --------------------------------------------------------------------------
CONTROLS = {
    "qpcr": [
        ("no-template control", "water in place of DNA, in every run",
         "any signal means contamination: new aliquots, and set the "
         "reactions up away from where you handle product"),
        ("positive control", "DNA known to carry the target",
         "no signal means the reaction failed, not that the sample is "
         "negative"),
        ("extraction control", "an extraction blank carried through",
         "catches contamination introduced before the PCR"),
        ("internal control", "a host or spiked target in every tube",
         "tells a true negative from an inhibited one"),
    ],
    "conventional": [
        ("no-template control", "water in place of DNA", "a band here "
         "means contamination"),
        ("positive control", "DNA known to carry the target",
         "proves the reaction worked"),
        ("size marker", "a ladder in the first lane",
         "the band has to be the predicted size, not merely present"),
    ],
    "mutate": [
        ("uncut template", "the parent plasmid, no PCR",
         "shows how much background the DpnI digest has to remove"),
        ("no-primer control", "the PCR without primers",
         "colonies here are surviving template, not product"),
        ("sequence across the edit", "both strands",
         "the only proof the change is there and nothing else moved"),
    ],
    "snp": [
        ("known homozygote of each allele", "one sample of each",
         "the two bands or channels have to behave as predicted"),
        ("known heterozygote", "if you have one",
         "the hardest case: both alleles must show"),
        ("no-template control", "water", "catches contamination"),
    ],
    "barcode": [
        ("no-template control", "water, through to sequencing",
         "reagent contamination is read as real taxa otherwise"),
        ("mock community", "a defined mix, if you have one",
         "shows what the whole pipeline does to known proportions"),
        ("extraction blank", "carried through the whole protocol",
         "kit reagents carry their own bacteria"),
    ],
    "walk": [
        ("a known primer on a known template", "T7 or M13 on a control",
         "separates a bad primer from a bad reaction"),
    ],
}

TROUBLE = {
    "qpcr": [
        ("no amplification", "Check the positive control first. If that "
         "worked, the template is the problem: inhibited, degraded or "
         "simply negative. Dilute the DNA 1:10 and run it again - a "
         "signal that appears on dilution means inhibition."),
        ("late or noisy curves", "Lower the annealing temperature by 2 C, "
         "or raise the primers to 0.5 uM. Check the probe has not been "
         "through many freeze-thaws."),
        ("signal in the no-template control", "Stop and replace the "
         "reagent aliquots. Set reactions up in a separate area and open "
         "product tubes nowhere near it."),
        ("a curve with no plateau", "Usually too much template or the "
         "wrong baseline setting; dilute and repeat."),
    ],
    "conventional": [
        ("no band", "Run a gradient around the predicted annealing "
         "temperature; it is the single most effective change. Then check "
         "the template with a different primer pair."),
        ("extra bands", "Raise the annealing temperature, shorten the "
         "extension, or lower the primers to 0.2 uM. A ladder of bands "
         "usually means mispriming on repeated sequence."),
        ("a smear", "Too much template, too many cycles, or degraded DNA."),
        ("primer dimer at the bottom", "Lower the primer concentration "
         "and set up on ice."),
    ],
    "mutate": [
        ("no colonies", "The PCR product is the first thing to check on a "
         "gel: no product, no clones. If the product is there, the "
         "ligation or the competent cells are at fault."),
        ("many colonies, none mutated", "DpnI did not finish. Give it a "
         "full hour at 37 C, and use fresh enzyme."),
        ("the right change plus others", "The polymerase is the usual "
         "culprit: use a high-fidelity one and keep the cycles to 25."),
    ],
    "snp": [
        ("both alleles amplify", "Raise the annealing temperature: "
         "allele-specific PCR lives or dies by it. Use the highest "
         "temperature that still gives the right band."),
        ("neither allele amplifies", "Lower it instead, and check the "
         "outer primers alone give the control band."),
        ("the control band is missing", "Nothing worked; treat it as an "
         "ordinary failed PCR before blaming the allele primers."),
    ],
    "barcode": [
        ("few reads for some samples", "Pool by concentration after "
         "quantifying each library, not by volume."),
        ("one taxon dominates", "Expected with amplicon data; it is "
         "compositional, so treat the numbers as proportions."),
        ("reads will not merge", "The amplicon is longer than the two "
         "reads can cover. Trim less, or sequence a shorter region."),
    ],
    "walk": [
        ("short or messy reads", "A primer in repeated sequence will do "
         "this. Move it 50 bases and try again."),
        ("the read stops dead", "Usually a homopolymer or a hairpin; "
         "sequence that stretch from the other strand."),
    ],
}


# --------------------------------------------------------------------------
# The whole thing, for one run
# --------------------------------------------------------------------------
def recipe_for(out: dict) -> str:
    """Which reaction this design is actually for."""
    kind = out.get("kind") or ""
    if kind == "mutate":
        return "highfidelity"
    if kind == "clone":
        return "highfidelity"
    if kind in ("snp", "barcode", "walk"):
        if kind == "snp" and out.get("recommended") == "qpcr":
            return "qpcr"
        return "conventional"
    mode = (out.get("mode") or "").lower()
    if "sybr" in mode:
        return "sybr"
    if "qpcr" in mode or "probe" in mode:
        return "qpcr"
    return "conventional"


def amplicon_of(out: dict) -> int:
    """The longest product this design is meant to give."""
    kind = out.get("kind") or ""
    try:
        if kind == "snp":
            a = (out.get("assays") or {}).get(out.get("recommended")) or {}
            sizes = [v for v in (a.get("sizes") or {}).values()
                     if isinstance(v, int)]
            return max(sizes) if sizes else 500
        if kind == "mutate":
            return (out.get("plasmid") or {}).get("length") or 5000
        if kind == "barcode":
            best = out.get("best") or {}
            return (best.get("strict") or {}).get("size_max") or 500
        if kind == "walk":
            return 800
        r = (out.get("results") or [{}])[0]
        return (r.get("set") or {}).get("pair", {}).get("amplicon_len") or 500
    except Exception:                                         # noqa: BLE001
        return 500


def protocol(out: dict, reactions: int = 10, recipe: str | None = None,
             supplier: str = "idt") -> dict:
    """Everything needed to order the oligos and run the reaction."""
    kind = out.get("kind") or "design"
    recipe = recipe or recipe_for(out)
    oligos = for_order(out, reactions)
    amp = amplicon_of(out)
    enzyme = "q5" if recipe == "highfidelity" else "taq"
    ta = anneal_temp(oligos, enzyme)
    head, rows = sheet(oligos, supplier)
    got = {
        "kind": kind,
        "recipe": recipe,
        "supplier": supplier,
        "supplier_label": SUPPLIERS.get(supplier, supplier),
        "oligos": [o.as_dict() for o in oligos],
        "order_header": head,
        "order_rows": rows,
        "resuspension": [{"name": o.name, **resuspend(o)} for o in oligos],
        "dilution": dilution(),
        "mix": (mix(oligos, reactions, recipe)
                if oligos and kind != "walk" else None),
        "anneal": ta,
        "amplicon_bp": amp,
        "cycling": (cycling(recipe, ta.get("ta"), amp)
                    if kind != "walk" else []),
        "controls": CONTROLS.get(kind) or CONTROLS.get(
            "qpcr" if recipe in ("qpcr", "sybr") else "conventional"),
        "trouble": TROUBLE.get(kind) or TROUBLE.get(
            "qpcr" if recipe in ("qpcr", "sybr") else "conventional"),
        "steps": [],
    }
    got["steps"] = _steps(out, got)
    if kind == "snp" and out.get("recommended") == "simple":
        got["tubes"] = _snp_tubes(out, oligos)
        got["mix_note"] = (
            "This assay runs one tube per allele, so the two "
            "allele-specific primers never share a mix: make the mix "
            "without them, split it, and add one allele primer to each "
            "half. The table above pools everything, which is right only "
            "for the one-tube format.")
    return got


def _snp_tubes(out: dict, oligos: list) -> list:
    """Which oligo goes in which tube, for the two-tube format."""
    a = (out.get("assays") or {}).get("simple") or {}
    by = {o.name: o for o in oligos}
    rows = []
    for tube in a.get("tubes") or []:
        rows.append({"allele": tube.get("allele"),
                     "primers": [n for n in tube.get("primers") or []
                                 if n in by],
                     "product_bp": tube.get("size")})
    return rows


def _steps(out: dict, got: dict) -> list:
    """The run itself, in order, in the words of the mode it belongs to."""
    kind = got["kind"]
    if kind == "mutate":
        r = (out.get("results") or [{}])[0]
        d = (r.get("by_method") or {}).get(r.get("recommended")) or {}
        if d.get("protocol"):
            return list(d["protocol"])
    if kind == "walk":
        return [
            "Each primer goes in its own sequencing reaction, so there is "
            "no master mix here.",
            "Send the template and the primers to your sequencing provider "
            "as separate tubes, at the concentration they ask for - "
            "usually 5 uM primer and 100 ng/ul plasmid.",
            "Order the primers listed above; any marked as standard are "
            "already in most labs' freezers and are not in the list.",
            "Assemble the reads against the reference and check the "
            "overlaps rather than the coverage figure: a gap shows up as "
            "two contigs.",
        ]
    if not got.get("mix"):
        return ["Nothing was designed, so there is nothing to order."]
    base = [
        "Resuspend each oligo to 100 uM in TE, vortex, and leave it 20 "
        "minutes before using it; dilute a working stock to 10 uM.",
        f"Make the master mix for {got['mix']['reactions']} reactions "
        f"({got['mix']['excess_pct']}% extra) as above, keeping everything "
        "on ice.",
        f"Dispense {got['mix']['mix_per_reaction_uL']} ul per tube, then "
        f"add {got['mix']['template_uL']} ul of template: "
        f"{got['mix']['template_note']}.",
        "Run the programme above.",
    ]
    if got["recipe"] in ("qpcr", "sybr"):
        base.append("Read the curves before the Ct values: a curve with no "
                    "exponential phase is not a result, whatever number "
                    "the machine prints.")
    else:
        base.append("Run 5 ul on a gel beside a ladder and check the band "
                    "is the predicted size.")
    if got["anneal"].get("ok"):
        base.insert(3, f"The first time, run a gradient across "
                       f"{got['anneal']['gradient'][0]}-"
                       f"{got['anneal']['gradient'][-1]} C and keep the "
                       "temperature that gives one clean product.")
    return base
