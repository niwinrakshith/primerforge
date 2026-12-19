"""S4: primer and probe design. Thin, auditable wrapper over Primer3."""
from __future__ import annotations

import primer3

from .rules import Rules


def _global_args(r: Rules, mode: str) -> dict:
    lo, opt, hi = r.primer_len
    tlo, topt, thi = r.primer_tm
    glo, gopt, ghi = r.primer_gc
    a = {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 1 if mode == "qpcr" else 0,
        "PRIMER_MIN_SIZE": lo, "PRIMER_OPT_SIZE": opt, "PRIMER_MAX_SIZE": hi,
        "PRIMER_MIN_TM": tlo, "PRIMER_OPT_TM": topt, "PRIMER_MAX_TM": thi,
        "PRIMER_MIN_GC": glo, "PRIMER_OPT_GC_PERCENT": gopt, "PRIMER_MAX_GC": ghi,
        "PRIMER_PAIR_MAX_DIFF_TM": r.max_pair_tm_diff,
        "PRIMER_MAX_POLY_X": r.max_poly_x,
        "PRIMER_GC_CLAMP": r.gc_clamp,
        "PRIMER_MAX_END_GC": r.max_end_gc,
        "PRIMER_MAX_SELF_ANY_TH": r.max_self_any_th,
        "PRIMER_MAX_SELF_END_TH": r.max_self_end_th,
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": r.max_self_any_th,
        "PRIMER_PAIR_MAX_COMPL_END_TH": r.max_self_end_th,
        "PRIMER_MAX_HAIRPIN_TH": r.max_hairpin_th,
        "PRIMER_PRODUCT_SIZE_RANGE": [list(r.amplicon)],
        "PRIMER_SALT_MONOVALENT": 50.0,
        "PRIMER_SALT_DIVALENT": 3.0,
        "PRIMER_DNTP_CONC": 0.8,
        "PRIMER_DNA_CONC": 250.0,
        "PRIMER_NUM_RETURN": 20,
    }
    if mode == "qpcr":
        ilo, iopt, ihi = r.probe_len
        jlo, jopt, jhi = r.probe_tm
        klo, kopt, khi = r.probe_gc
        a.update({
            "PRIMER_INTERNAL_MIN_SIZE": ilo,
            "PRIMER_INTERNAL_OPT_SIZE": iopt,
            "PRIMER_INTERNAL_MAX_SIZE": ihi,
            "PRIMER_INTERNAL_MIN_TM": jlo,
            "PRIMER_INTERNAL_OPT_TM": jopt,
            "PRIMER_INTERNAL_MAX_TM": jhi,
            "PRIMER_INTERNAL_MIN_GC": klo,
            "PRIMER_INTERNAL_OPT_GC_PERCENT": kopt,
            "PRIMER_INTERNAL_MAX_GC": khi,
            "PRIMER_INTERNAL_MAX_POLY_X": r.max_poly_x,
            "PRIMER_INTERNAL_MAX_HAIRPIN_TH": r.max_hairpin_th,
            # Primer3 keeps SEPARATE thermodynamic settings for the internal
            # oligo and defaults them to 50 nM / different salts. Left alone
            # the probe Tm is computed several degrees low and every candidate
            # is rejected as "low tm". Match them to the primer conditions.
            "PRIMER_INTERNAL_DNA_CONC": 250.0,
            "PRIMER_INTERNAL_SALT_MONOVALENT": 50.0,
            "PRIMER_INTERNAL_SALT_DIVALENT": 3.0,
            "PRIMER_INTERNAL_DNTP_CONC": 0.8,
        })
    return a


def _probe_checks(probe: str, probe_tm: float, p_tm_max: float, r: Rules) -> list[str]:
    """Rules Primer3 does not enforce. Returned as human-readable failures."""
    bad = []
    if r.probe_no_5p_g and probe[:1].upper() == "G":
        bad.append("probe starts with G (quenches reporter dye)")
    if r.probe_require_more_c_than_g:
        c, g = probe.upper().count("C"), probe.upper().count("G")
        if c <= g:
            bad.append(f"probe has C={c} <= G={g}; prefer the C-rich strand")
    gap = probe_tm - p_tm_max
    if gap < r.probe_min_tm_above_primers:
        bad.append(f"probe Tm only {gap:.1f} C above primers "
                   f"(need >= {r.probe_min_tm_above_primers})")
    return bad


MAX_REGIONS = 200        # Primer3's own limit on excluded intervals


def tandem_repeat(seq: str) -> str | None:
    """A di- or trinucleotide repeated 4+ times (CATCATCATCAT), or None.
    Such primers can anneal shifted by one repeat unit."""
    import re as _re
    m = _re.search(r"([ACGT]{2,3})\1{3,}", seq.upper())
    if m and len(set(m.group(1))) > 1:
        return f"({m.group(1)})x{len(m.group(0)) // len(m.group(1))}"
    return None


def _runs(positions: list, merge_gap: int = 0) -> list:
    """[3,4,5,9] -> [[3,3],[9,1]]: Primer3's start,length form.

    Runs separated by fewer than merge_gap clean positions are joined. With
    merge_gap set to the shortest oligo length this loses nothing: no oligo
    fits in a gap shorter than itself, so the merged region forbids exactly
    the same placements.
    """
    out = []
    for p in sorted(set(positions)):
        if out and p - (out[-1][0] + out[-1][1]) < max(1, merge_gap):
            out[-1][1] = p - out[-1][0] + 1
        else:
            out.append([p, 1])
    return out


def design(template: str, rules: Rules, mode: str,
           max_sets: int = 10, target_region: tuple | None = None,
           variable_positions: list | None = None,
           extra_seq_args: dict | None = None,
           extra_global_args: dict | None = None) -> dict:
    """Design primer (and probe) sets on one template.

    Returns {'sets': [...], 'explain': {...}}. Sets failing a post-check carry
    'warnings'; sets failing a hard probe gate are dropped and counted.
    """
    mode = "qpcr" if mode.lower().startswith("q") else "conventional"
    template = template.upper().replace("U", "T")
    from .rules import adapt_to_template, template_gc
    rules, adjustments = adapt_to_template(rules, template)
    seq_args = {"SEQUENCE_ID": "target", "SEQUENCE_TEMPLATE": template}
    if target_region:
        s, l = target_region
        seq_args["SEQUENCE_TARGET"] = [s, l]
    if variable_positions:
        # no primer and no probe may sit on a column that varies between
        # alleles; the amplicon itself may span them
        shortest = min(rules.primer_len[0], rules.probe_len[0])
        runs = _runs([p for p in variable_positions if 0 <= p < len(template)],
                     merge_gap=shortest)
        if len(runs) > MAX_REGIONS:
            # too variable to describe to Primer3: let the caller relax
            return {"mode": mode, "sets": [], "n_considered": 0,
                    "n_dropped": 0, "drop_reasons": ["too many variable regions"],
                    "template_gc": 0.0, "masked_positions": len(variable_positions),
                    "adjustments": [], "rules_used": rules.as_dict(),
                    "explain": {"left": "", "right": "", "internal": "",
                                "pair": "too many variable regions"}}
        if runs:
            seq_args["SEQUENCE_EXCLUDED_REGION"] = runs
            seq_args["SEQUENCE_INTERNAL_EXCLUDED_REGION"] = runs

    if extra_seq_args:
        # e.g. SEQUENCE_PRIMER_PAIR_OK_REGION_LIST: where each primer may sit
        seq_args.update(extra_seq_args)
    gargs = _global_args(rules, mode)
    if extra_global_args:
        gargs.update(extra_global_args)
    if max_sets * 2 > gargs.get("PRIMER_NUM_RETURN", 0):
        # callers that rank many candidates themselves ask for more
        gargs["PRIMER_NUM_RETURN"] = max_sets * 2
    res = primer3.bindings.design_primers(seq_args, gargs)

    n = int(res.get("PRIMER_PAIR_NUM_RETURNED", 0))
    sets, dropped = [], []
    for i in range(min(n, max_sets * 2)):
        f_seq = res[f"PRIMER_LEFT_{i}_SEQUENCE"]
        r_seq = res[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        f_pos, f_len = res[f"PRIMER_LEFT_{i}"]
        r_pos, r_len = res[f"PRIMER_RIGHT_{i}"]
        f_tm = res[f"PRIMER_LEFT_{i}_TM"]
        r_tm = res[f"PRIMER_RIGHT_{i}_TM"]
        amp_len = int(res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"])
        amp_start = f_pos
        item = {
            "index": i,
            "forward": {
                "seq": f_seq, "tm": round(f_tm, 1), "len": f_len,
                "gc": round(res[f"PRIMER_LEFT_{i}_GC_PERCENT"], 1),
                "start": f_pos,
                "hairpin_tm": round(res.get(f"PRIMER_LEFT_{i}_HAIRPIN_TH", 0.0), 1),
                "self_dimer_tm": round(res.get(f"PRIMER_LEFT_{i}_SELF_ANY_TH", 0.0), 1),
            },
            "reverse": {
                "seq": r_seq, "tm": round(r_tm, 1), "len": r_len,
                "gc": round(res[f"PRIMER_RIGHT_{i}_GC_PERCENT"], 1),
                "start": r_pos,
                "hairpin_tm": round(res.get(f"PRIMER_RIGHT_{i}_HAIRPIN_TH", 0.0), 1),
                "self_dimer_tm": round(res.get(f"PRIMER_RIGHT_{i}_SELF_ANY_TH", 0.0), 1),
            },
            "pair": {
                "amplicon_len": amp_len,
                "amplicon_start": amp_start,
                "amplicon_seq": template[amp_start:amp_start + amp_len],
                "tm_diff": round(abs(f_tm - r_tm), 1),
                "hetero_dimer_tm": round(res.get(f"PRIMER_PAIR_{i}_COMPL_ANY_TH", 0.0), 1),
                "penalty": round(res[f"PRIMER_PAIR_{i}_PENALTY"], 3),
            },
            "probe": None,
            "warnings": [],
        }
        if mode == "qpcr":
            key = f"PRIMER_INTERNAL_{i}_SEQUENCE"
            if key not in res:
                dropped.append("no probe found for this pair")
                continue
            p_seq = res[key]
            p_tm = res[f"PRIMER_INTERNAL_{i}_TM"]
            p_pos, p_len = res[f"PRIMER_INTERNAL_{i}"]
            item["probe"] = {
                "seq": p_seq, "tm": round(p_tm, 1), "len": p_len,
                "gc": round(res[f"PRIMER_INTERNAL_{i}_GC_PERCENT"], 1),
                "start": p_pos,
                "hairpin_tm": round(res.get(f"PRIMER_INTERNAL_{i}_HAIRPIN_TH", 0.0), 1),
            }
            fails = _probe_checks(p_seq, p_tm, max(f_tm, r_tm), rules)
            hard = [f for f in fails if "Tm only" in f]
            if hard:
                dropped.extend(hard)
                continue
            item["warnings"].extend(fails)
            # if the probe is G-rich, the reverse complement is usually valid
            if any("C-rich" in w for w in fails):
                from .fetch import revcomp
                item["probe"]["alt_strand_seq"] = revcomp(p_seq)
        for role in ("forward", "reverse", "probe"):
            o = item.get(role)
            if o:
                rep = tandem_repeat(o["seq"])
                if rep:
                    item["warnings"].append(
                        f"{role} contains a repeat ({rep}): can bind out of register")
        sets.append(item)
        if len(sets) >= max_sets:
            break

    return {
        "mode": mode,
        "template_gc": round(template_gc(template), 1),
        "masked_positions": len(variable_positions or []),
        "adjustments": adjustments,
        "rules_used": rules.as_dict(),
        "sets": sets,
        "n_considered": n,
        "n_dropped": len(dropped),
        "drop_reasons": sorted(set(dropped)),
        "explain": {
            "left": res.get("PRIMER_LEFT_EXPLAIN", ""),
            "right": res.get("PRIMER_RIGHT_EXPLAIN", ""),
            "internal": res.get("PRIMER_INTERNAL_EXPLAIN", ""),
            "pair": res.get("PRIMER_PAIR_EXPLAIN", ""),
        },
    }
