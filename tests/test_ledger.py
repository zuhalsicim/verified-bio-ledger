"""End-to-end tests for Z3 SMT proofs, Biopython FASTA QC, Parquet/DuckDB, and gRPC + OTel."""

from __future__ import annotations

from pathlib import Path

from verified_bio_ledger.bio_pipeline import parse_fasta_and_qc, write_and_query_parquet
from verified_bio_ledger.grpc_service import run_local_grpc_roundtrip
from verified_bio_ledger.run_verification import SAMPLE_FASTA
from verified_bio_ledger.smt_verifier import verify_all_smt_invariants


def test_z3_smt_proves_all_invariants_and_refutes_buggy_pruner() -> None:
    report = verify_all_smt_invariants()
    assert report.partition_pruning_sound is True
    assert report.qc_gate_implies_synthesis_safe is True
    assert report.integer_gc_bps_bounded is True
    assert report.buggy_pruner_refuted is True
    cex = report.buggy_pruner_counterexample
    assert cex["min_v"] <= cex["x"] <= cex["max_v"]
    assert cex["q_lo"] <= cex["x"] <= cex["q_hi"]


def test_biopython_parquet_pruning_matches_duckdb(tmp_path: Path) -> None:
    recs = parse_fasta_and_qc(SAMPLE_FASTA, min_gc_bps=3000, max_gc_bps=7000, min_length_nt=20)
    accepted = [r for r in recs if r.passed_qc]
    rejected = [r for r in recs if not r.passed_qc]
    assert len(accepted) == 6
    assert len(rejected) == 4

    qres = write_and_query_parquet(
        accepted,
        parquet_path=tmp_path / "bio.parquet",
        gc_lo_bps=4800,
        gc_hi_bps=5600,
        row_group_size=2,
    )
    assert len(qres.matched_records) == qres.duckdb_count
    assert qres.row_groups_pruned >= 1
    assert qres.duckdb_count == 2


def test_grpc_roundtrip_emits_otel_spans_and_prometheus_metrics(tmp_path: Path) -> None:
    res = run_local_grpc_roundtrip(SAMPLE_FASTA, work_dir=tmp_path)
    assert res["accepted_count"] == 6
    assert res["rejected_count"] == 4
    assert res["matched_count"] == 2
    assert res["row_groups_pruned"] >= 1
    assert "BioLedger.IngestFasta" in res["otel_spans"]
    assert "BioLedger.QueryRange" in res["otel_spans"]
    assert res["prometheus_accepted_total"] == 6.0
