"""All design thresholds live here. Change a number here, re-run, nothing else."""
from dataclasses import dataclass, field, asdict


@dataclass
class Rules:
    # ---- primers (both modes) ----
    primer_len: tuple = (18, 22, 27)        # min, opt, max
    primer_tm: tuple = (58.0, 60.0, 62.0)
    primer_gc: tuple = (40.0, 50.0, 60.0)
    max_pair_tm_diff: float = 2.0
    max_poly_x: int = 4                      # longest mononucleotide run
    gc_clamp: int = 1                        # G/C required at 3' end
    max_end_gc: int = 3                      # max G+C in last 5 nt (avoid 3' stability)
    max_self_any_th: float = 45.0            # dimer Tm, degrees C
    max_self_end_th: float = 35.0
    max_hairpin_th: float = 24.0

    # ---- amplicon ----
    amplicon: tuple = (70, 150)              # qpcr default; conv overrides

    # ---- probe (qpcr only) ----
    probe_len: tuple = (18, 22, 27)
    probe_tm: tuple = (66.0, 68.0, 70.0)
    probe_gc: tuple = (30.0, 50.0, 70.0)
    probe_min_tm_above_primers: float = 5.0  # hard gate, checked after design
    probe_no_5p_g: bool = True
    probe_require_more_c_than_g: bool = True

    # ---- in-silico PCR ----
    ispcr_min_identity: float = 85.0         # % identity to call a primer bound
    ispcr_min_coverage: float = 0.80         # fraction of primer length aligned
    ispcr_probe_min_coverage: float = 0.90   # probes: no 3'-end rule, so stricter
    # strict (inclusivity) binding, judged by duplex Tm with mismatches
    ispcr_primer_max_tm_drop: float = 5.0    # primer may lose this much Tm
    ispcr_probe_min_tm_over_primers: float = 3.0   # probe must stay this far above primers
    # columns conserved in fewer than this fraction of alleles are kept free
    # of oligos; relaxed step by step only if nothing can be designed
    mask_thresholds: tuple = (0.95, 0.90, 0.80)
    ispcr_3p_window: int = 5                 # last N nt of 3' end must match exactly
    ispcr_max_amplicon: int = 3000           # pairing distance limit
    nontarget_warn_identity: float = 80.0    # flag non-target hits above this

    # ---- scoring weights ----
    w_inclusivity: float = 50.0
    w_exclusivity: float = 40.0
    w_thermo: float = 10.0

    def as_dict(self):
        return asdict(self)


QPCR = Rules()
CONVENTIONAL = Rules(amplicon=(100, 800))
# SYBR Green / intercalating dye: qPCR-sized products, no probe; a melt
# curve rather than a probe gives specificity, so short products are kept
SYBR = Rules(amplicon=(70, 200))


def for_mode(mode: str) -> Rules:
    m = mode.lower().replace("-", "").replace("_", "")
    if m in ("qpcr", "probe", "qpcrprobe", "taqman"):
        return QPCR
    if m in ("conv", "conventional", "pcr", "endpoint"):
        return CONVENTIONAL
    if m in ("sybr", "sybrgreen", "evagreen", "intercalating", "dye"):
        return SYBR
    raise ValueError(f"unknown mode: {mode!r} (use 'qpcr' or 'conventional')")


# --------------------------------------------------------------------------
# Adaptive rules.  A fixed GC window only works for ~50% GC organisms.
# Campylobacter (30% GC) and Streptomyces (72% GC) both fail it. These
# thresholds follow the template so the tool works for any organism.
# --------------------------------------------------------------------------
def _clamp(v, lo, hi):
    return max(lo, min(hi, v))


def template_gc(seq: str) -> float:
    s = seq.upper()
    n = sum(s.count(b) for b in "ACGT")
    return 100.0 * (s.count("G") + s.count("C")) / n if n else 50.0


def adapt_to_template(r: Rules, seq: str) -> tuple[Rules, list[str]]:
    """Return (adjusted rules, list of human-readable adjustments made)."""
    gc = template_gc(seq)
    notes = []
    new = Rules(**r.as_dict())

    if gc < 42.0 or gc > 58.0:
        lo = _clamp(gc - 12.0, 20.0, 45.0)
        hi = _clamp(gc + 15.0, 45.0, 80.0)
        new.primer_gc = (round(lo, 1), round(_clamp(gc, lo, hi), 1), round(hi, 1))
        new.probe_gc = (round(_clamp(gc - 15.0, 15.0, 40.0), 1),
                        round(_clamp(gc, 20.0, 80.0), 1),
                        round(_clamp(gc + 20.0, 50.0, 85.0), 1))
        notes.append(
            f"template is {gc:.1f}% GC, so the GC window was widened to "
            f"{new.primer_gc[0]:.0f}-{new.primer_gc[2]:.0f}% "
            f"(default 40-60% would reject almost every candidate)")

    # Oligo length must grow in AT-rich sequence to reach the target Tm,
    # and may shrink in GC-rich sequence.
    if gc < 40.0:
        new.primer_len = (18, 23, 30)
        new.probe_len = (20, 27, 34)
        notes.append("AT-rich template: oligos allowed up to 30 nt "
                     "(probe 34 nt) so they can reach the target Tm")
    elif gc > 65.0:
        new.primer_len = (17, 20, 25)
        new.probe_len = (15, 20, 27)
        notes.append("GC-rich template: oligos shortened to avoid overshooting Tm")

    # Homopolymer runs are unavoidable in skewed genomes.
    if gc < 35.0 or gc > 70.0:
        new.max_poly_x = 5
        notes.append("poly-X limit relaxed from 4 to 5 "
                     "(unavoidable at this base composition)")

    return new, notes
