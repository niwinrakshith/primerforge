"""Questions to ask when a prompt leaves something open.

The rule: ask only when the answer changes the result in a way the person
would care about, and never ask something a cheap lookup can settle. A
question that could have been answered by one API call is a worse experience
than a guess.

So each question is built *after* the cheap lookups — the AMR catalogue is a
local file once downloaded, and a taxonomy lookup is one call — which means
the options can carry real numbers ("3 assays for 97% of 267 alleles")
rather than abstractions.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class Option:
    label: str
    value: str
    detail: str = ""


@dataclass
class Question:
    key: str
    question: str
    options: list = field(default_factory=list)
    why: str = ""
    allow_other: bool = True
    default: str | None = None


# --------------------------------------------------------------------------
def _amr_counts(genes: list, cache: Path) -> dict:
    """Allele counts and natural groups per family, so the questions can
    quote real numbers."""
    from . import targets
    out = {}
    try:
        cat = targets.amr_catalogue(cache)
        fams = targets._parse_amr(cat)
    except Exception:                                       # noqa: BLE001
        return out
    for g in genes:
        key, close = targets.find_amr_family(g, fams)
        groups = targets.allele_groups(key, fams[key]) if key else []
        out[g] = {"family": key, "n": len(fams.get(key, [])) if key else 0,
                  "suggestions": close, "groups": groups}
    return out


def _group_question(gene: str, info: dict):
    """Which natural groups of a family the assays should cover."""
    from . import targets
    groups, n = info["groups"], info["n"]
    fam = info["family"].replace("bla", "", 1).replace("_fam", "")

    def describe(sel):
        covered = sum(len(g["members"]) for g in sel)
        names = ", ".join(g["label"].replace(" group", "") for g in sel)
        return names, covered

    main = targets.select_groups(groups, n, "main")
    top2 = targets.select_groups(groups, n, "top2")
    allg = groups
    opts = []
    names, c = describe(main)
    opts.append(Option(f"Main groups: {names}", "main",
                       f"{len(main)} group(s), {c} of {n} alleles"))
    if [g["label"] for g in top2] != [g["label"] for g in main]:
        names, c = describe(top2)
        opts.append(Option(f"Two largest: {names}", "top2",
                           f"{c} of {n} alleles"))
    if len(allg) > len(main):
        small = len(allg) - len(main)
        opts.append(Option(f"Every group, including {small} small one(s)",
                           "all", f"all {n} alleles; small groups may each "
                           "need their own assay"))
    return Question(
        key=f"groups:{gene}",
        question=f"{fam} splits into {len(groups)} sequence groups. "
                 "Which should the assays cover?",
        why="Each group differs enough that it may need its own primers. "
            "One assay covers several groups where it can; otherwise each "
            "group gets its own, and its channel then also tells you the "
            "group.",
        options=opts, default="main")


def questions_for(p, cache: Path, probe_data: bool = True) -> list:
    """Build the list of questions this prompt needs answered."""
    qs: list = []

    # ---- nothing recognised at all ----------------------------------------
    vague = (not p.genes and not p.sequence
             and (not p.target or len(p.target) < 4
                  or p.target.lower() in ("primer", "primers", "design",
                                          "assay", "pcr", "help")))
    if vague:
        qs.append(Question(
            key="kind",
            question="What are you designing primers for?",
            why="Nothing in the request named a target.",
            options=[
                Option("An organism", "species",
                       "detect a species or strain, e.g. Campylobacter jejuni"),
                Option("A resistance gene", "amr",
                       "a gene family such as blaNDM or CTX-M"),
                Option("A virus or phage", "virus"),
                Option("A sequence I'll paste", "sequence"),
            ]))
        return qs

    # ---- organism or resistance gene? -------------------------------------
    if p.target and p.genes and p.kind is None:
        from .prompt import looks_like_amr
        if any(looks_like_amr(g) for g in p.genes):
            qs.append(Question(
                key="kind",
                question=f"Is {p.genes[0]} a resistance gene, or a gene in "
                         f"the {p.target} chromosome?",
                why="Resistance genes are usually mobile, so the assay is "
                    "judged by how many alleles it detects rather than by "
                    "which organism carries it.",
                options=[
                    Option("A resistance gene family", "amr",
                           "checked against every allele and every other "
                           "resistance gene"),
                    Option(f"A gene in the {p.target} genome", "species",
                           "pulled from the annotation, checked against "
                           "relatives"),
                ],
                default="amr"))

    # ---- assay type -------------------------------------------------------
    if any("assay type not stated" in u for u in p.uncertain):
        qs.append(Question(
            key="mode",
            question="Which assay?",
            why="This sets the amplicon size and whether a probe is designed.",
            options=[
                Option("qPCR with probe", "qpcr",
                       "70-150 bp, hydrolysis probe, one dye per target"),
                Option("qPCR with SYBR Green (no probe)", "sybr",
                       "cheaper; specificity from a melt curve"),
                Option("Conventional PCR", "conventional",
                       "100-800 bp, read on a gel, no probe"),
            ],
            default="qpcr"))

    # ---- genus without a species ------------------------------------------
    if (p.target and p.kind != "amr"
            and any("only a genus" in u for u in p.uncertain)):
        opts = []
        if probe_data:
            try:
                from . import fetch
                for s in fetch.child_species(p.target, limit=3):
                    opts.append(Option(s["organism_name"], s["organism_name"]))
            except Exception:                               # noqa: BLE001
                pass
        opts.append(Option(f"The whole {p.target} group", p.target,
                           "weaker specificity: relatives inside the group "
                           "cannot be excluded"))
        qs.append(Question(
            key="target",
            question=f"Which species of {p.target}?",
            why="A genus-level target cannot be tested against its own "
                "members, so the specificity check is much weaker.",
            options=opts))

    # ---- diverse resistance families --------------------------------------
    if probe_data and p.kind == "amr" and p.genes:
        counts = _amr_counts(p.genes, cache)
        unknown = [g for g, c in counts.items() if not c["family"]]
        for g in unknown:
            sug = counts[g]["suggestions"]
            if sug:
                qs.append(Question(
                    key=f"family:{g}",
                    question=f"{g!r} is not a family name in the NCBI "
                             "catalogue. Which did you mean?",
                    options=[Option(s, s) for s in sug[:4]],
                    why="The catalogue groups alleles under one family name."))
        for g, c in counts.items():
            if c["family"] and len(c["groups"]) > 1:
                qs.append(_group_question(g, c))

    # ---- several genes: panel or separate? --------------------------------
    if len(p.genes) > 1 and not p.panels:
        qs.append(Question(
            key="panel",
            question=f"Run these {len(p.genes)} targets as one panel?",
            why="A panel is checked as one reaction: every oligo against "
                "every other, then grouped into tubes.",
            options=[
                Option("Yes, one panel", "yes",
                       "cross-dimer check and tube grouping"),
                Option("No, separate assays", "no",
                       "each designed independently"),
            ],
            default="yes"))

    # ---- phage or virus without a host ------------------------------------
    if p.kind == "virus" and not p.host:
        opts = []
        if probe_data and p.target:
            try:
                from . import fetch
                for h in fetch.virus_hosts(p.target):
                    big = h.lower().startswith("homo sapiens")
                    opts.append(Option(
                        h, h, "genome too large to download; noted in the "
                              "report instead" if big else
                        "recorded host of this virus in NCBI"))
            except Exception:                               # noqa: BLE001
                pass
        opts.append(Option("No host check", "", "related viruses only"))
        qs.append(Question(
            key="host",
            question="Which host should the assay avoid amplifying?",
            why="A phage assay that also amplifies its bacterial host is "
                "useless, and the host genome is the one background that "
                "matters most.",
            options=opts, default=opts[0].value,
            allow_other=True))

    return qs


def apply_answers(p, answers: dict):
    """Fold the answers back into the parsed request."""
    a = {k: v for k, v in (answers or {}).items() if v not in (None, "")}
    if "kind" in a:
        p.kind = a["kind"]
    if "mode" in a:
        p.mode = a["mode"]
    if "target" in a:
        p.target = a["target"]
    if "host" in a:
        p.host = a["host"]
    for k, v in a.items():
        if k.startswith("family:"):
            old = k.split(":", 1)[1]
            p.genes = [v if g == old else g for g in p.genes]
            for pl in p.panels:
                pl["genes"] = [v if g == old else g for g in pl["genes"]]
    if a.get("panel") == "no":
        p.panels = []
    elif a.get("panel") == "yes" and len(p.genes) > 1 and not p.panels:
        p.panels = [{"name": "panel", "genes": list(p.genes)}]
    p.uncertain = []
    return p


def coverage_from_answers(answers: dict) -> tuple:
    """(cover_family, cover_target_pct) from the coverage answer."""
    v = (answers or {}).get("coverage")
    if v in (None, ""):
        return True, 95.0
    try:
        pct = float(v)
    except ValueError:
        return True, 95.0
    if pct <= 0:
        return False, 95.0
    return True, pct


def groups_from_answers(answers: dict) -> dict:
    """{gene: 'main' | 'top2' | 'all'} from the group questions."""
    out = {}
    for k, v in (answers or {}).items():
        if k.startswith("groups:") and v:
            out[k.split(":", 1)[1]] = v
    return out
