"""Z3 SMT formal verification of partition pruning, QC bounds, and buggy-predicate refutation."""

from __future__ import annotations

from dataclasses import dataclass

import z3


@dataclass(frozen=True)
class SmtVerificationReport:
    partition_pruning_sound: bool
    qc_gate_implies_synthesis_safe: bool
    integer_gc_bps_bounded: bool
    buggy_pruner_refuted: bool
    buggy_pruner_counterexample: dict[str, int]


def verify_all_smt_invariants() -> SmtVerificationReport:
    """
    Uses Z3 to formally prove three properties of the biological ledger (UNSAT of negation)
    and construct an explicit counterexample refuting an off-by-one row-group pruning bug.
    """
    # Theorem 1: Row-group partition pruning soundness
    # If min_v <= x <= max_v and q_lo <= q_hi and (max_v < q_lo or min_v > q_hi),
    # then x cannot lie inside [q_lo, q_hi].
    s1 = z3.Solver()
    min_v, max_v, x, q_lo, q_hi = z3.Ints("min_v max_v x q_lo q_hi")
    s1.add(min_v <= x, x <= max_v, q_lo <= q_hi)
    pruned = z3.Or(max_v < q_lo, min_v > q_hi)
    matches = z3.And(q_lo <= x, x <= q_hi)
    s1.add(pruned, matches)  # Negation of soundness
    th1_sound = s1.check() == z3.unsat

    # Theorem 2: QC gate implies synthesis-window safety
    # If record passes strict QC (3500 <= gc_bps <= 6500 and len_nt >= 20)
    # and downstream synthesis requires (3000 <= gc_bps <= 7000 and len_nt >= 18),
    # then no passing record can violate synthesis constraints.
    s2 = z3.Solver()
    gc_bps, len_nt = z3.Ints("gc_bps len_nt")
    qc_pass = z3.And(gc_bps >= 3500, gc_bps <= 6500, len_nt >= 20)
    synth_safe = z3.And(gc_bps >= 3000, gc_bps <= 7000, len_nt >= 18)
    s2.add(qc_pass, z3.Not(synth_safe))
    th2_sound = s2.check() == z3.unsat

    # Theorem 3: Integer GC basis points formula 0 <= floor(gc * 10000 / len) <= 10000
    s3 = z3.Solver()
    gc_cnt, seq_len = z3.Ints("gc_cnt seq_len")
    s3.add(seq_len >= 1, gc_cnt >= 0, gc_cnt <= seq_len)
    bps = (gc_cnt * 10000) / seq_len
    s3.add(z3.Or(bps < 0, bps > 10000))
    th3_sound = s3.check() == z3.unsat

    # Refutation: Buggy pruner using non-strict <= / >= instead of < / >
    # drops boundary matches when max_v == q_lo or min_v == q_hi.
    s4 = z3.Solver()
    b_min, b_max, bx, b_lo, b_hi = z3.Ints("b_min b_max bx b_lo b_hi")
    s4.add(b_min >= 0, b_max <= 10000, b_min <= bx, bx <= b_max, b_lo <= b_hi)
    buggy_prune = z3.Or(b_max <= b_lo, b_min >= b_hi)
    b_match = z3.And(b_lo <= bx, bx <= b_hi)
    s4.add(buggy_prune, b_match)
    refuted = s4.check() == z3.sat
    cex: dict[str, int] = {}
    if refuted:
        model = s4.model()
        cex = {
            "min_v": int(model.eval(b_min).as_long()),
            "max_v": int(model.eval(b_max).as_long()),
            "x": int(model.eval(bx).as_long()),
            "q_lo": int(model.eval(b_lo).as_long()),
            "q_hi": int(model.eval(b_hi).as_long()),
        }

    return SmtVerificationReport(
        partition_pruning_sound=th1_sound,
        qc_gate_implies_synthesis_safe=th2_sound,
        integer_gc_bps_bounded=th3_sound,
        buggy_pruner_refuted=refuted,
        buggy_pruner_counterexample=cex,
    )
