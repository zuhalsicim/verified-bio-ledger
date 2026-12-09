# verified-bio-ledger

[![CI](https://github.com/zuhalsicim/verified-bio-ledger/actions/workflows/ci.yml/badge.svg)](https://github.com/zuhalsicim/verified-bio-ledger/actions/workflows/ci.yml)

End-to-end formally checked ingestion and range querying for biological sequence records, pairing bounded model checking in Rust (`Kani`) and SMT proofs (`Z3`) with a typed `gRPC` / `Protobuf` service, `Biopython` FASTA quality control, `PyArrow` / `Parquet` partition pruning, `DuckDB` SQL cross-checks, `OpenTelemetry` tracing, and `Prometheus` metrics.

---

## Architecture & Verification Layers

1. **Zero-Unsafe Rust Core & `Kani` Formal Proofs (`rust-core/src/lib.rs`):**
   - `#![forbid(unsafe_code)]` biological sequence GC basis-points computation (`gc_fraction_bps`), overflow-free sliding-window Phred filter (`phred_window_pass`), columnar range filter (`filter_assay_ranges`), and row-group pruning predicate (`can_prune_row_group`).
   - Four **`Kani` bounded model-checking proofs** verified in GitHub Actions CI:
     - `prove_gc_bps_bounded_and_panic_free`
     - `prove_phred_window_sound_and_overflow_free`
     - `prove_range_filter_sound_and_complete`
     - `prove_row_group_pruning_never_drops_match`
2. **`Z3` SMT Solver Invariant Proofs (`src/verified_bio_ledger/smt_verifier.py`):**
   - Proves row-group partition pruning soundness, QC-to-synthesis safety implication, and exact integer GC bounds (`0..=10_000`) via UNSAT checks.
   - Refutes an off-by-one pruner using non-strict `<=`/`>=` by producing a concrete Z3 counterexample (`min_v=0, max_v=0, x=0, q_lo=0, q_hi=1`).
3. **Typed `gRPC` / `Protobuf` Service with `OpenTelemetry` & `Prometheus` (`proto/bio_ledger.proto`, `src/verified_bio_ledger/grpc_service.py`):**
   - Compiles `BioLedgerService` (`IngestFasta`, `QueryRange`), parses FASTA batches through `Biopython` (`Bio.SeqIO`), persists sorted records to multi-row-group `PyArrow` / `Parquet`, cross-checks range counts in `DuckDB`, and emits `OpenTelemetry` spans plus `Prometheus` counters and latency histograms.

---

## Verified Output (`results/verification_summary.json`)

- **Z3 SMT Proofs:** `3 / 3` invariants proved sound (`UNSAT` of negation); off-by-one pruner refuted with an explicit counterexample.
- **gRPC + Biopython + Parquet + DuckDB Round-Trip:** `6` valid sequences accepted, `4` invalid/out-of-range sequences rejected, `2` sequences matched inside `[4800, 5600]` GC bps (identical to `DuckDB` SQL), with `2` of `3` Parquet row groups pruned.
- **Observability:** `BioLedger.IngestFasta` and `BioLedger.QueryRange` OpenTelemetry spans recorded; `bio_ledger_records_ingested_total{status="accepted"} == 6.0`.

---

## Reproducing Locally

### Rust Tests & `Kani` Formal Proofs
```bash
cd rust-core
cargo test --verbose
cargo clippy --all-targets -- -D warnings
cargo kani
```

### Protobuf Codegen, Z3, Biopython, DuckDB & gRPC Tests
```bash
pip install -e ".[dev]"
python -m grpc_tools.protoc -I proto \
  --python_out=src/verified_bio_ledger/generated \
  --grpc_python_out=src/verified_bio_ledger/generated \
  proto/bio_ledger.proto
ruff check src tests
pytest -v
python -m verified_bio_ledger.run_verification
```

### License
Apache-2.0.
