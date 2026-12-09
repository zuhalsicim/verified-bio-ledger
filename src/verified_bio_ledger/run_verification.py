"""Reproducible verification runner for verified-bio-ledger."""

from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path

from verified_bio_ledger.grpc_service import run_local_grpc_roundtrip
from verified_bio_ledger.smt_verifier import verify_all_smt_invariants

SAMPLE_FASTA = """\
>mrna_low_gc_accepted_1
AAUUGCGCAAUUGCGCAAUUGCGAAUUAUU
>mrna_low_gc_accepted_2
AAUUGCGCAAUUGCGCAAUUGCGAAUUAUA
>mrna_mid_1
AUGCGUACGUAUGCGUACGUAUGCGUACGU
>mrna_mid_2
AUGGCCUAAUGGCCUAAUGGCCUAAUGGCC
>mrna_high_gc_accepted_1
GCGCGCGCAAUUGCGCGCAAUUGCGCGCAA
>mrna_high_gc_accepted_2
GCGCGCGCAAUUGCGCGCAAUUGCGCGCCA
>mrna_too_low_gc
AAUUAUAAUUAUAAUUAUAAUUAUAAUUAU
>mrna_too_high_gc
GCGCGCGCGCGCGCGCGCGCGCGCGCGCGC
>invalid_short
ACGT
>invalid_char
ACGTACGTXXXXACGTACGTACGT
"""


def run_all(out_dir: Path = Path("results")) -> dict[str, object]:
    out_dir.mkdir(parents=True, exist_ok=True)
    smt = verify_all_smt_invariants()
    grpc_res = run_local_grpc_roundtrip(SAMPLE_FASTA, work_dir=out_dir)

    summary = {
        "smt_verification": asdict(smt),
        "grpc_biopython_parquet": grpc_res,
    }
    (out_dir / "verification_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(run_all(), indent=2))
