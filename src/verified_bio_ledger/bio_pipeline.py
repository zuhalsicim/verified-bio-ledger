"""Biopython FASTA QC, PyArrow/Parquet partitioned storage, and DuckDB analytical queries."""

from __future__ import annotations

import io
from dataclasses import dataclass
from pathlib import Path

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
from Bio import SeqIO

VALID_IUPAC = set("ACGTUN")


@dataclass(frozen=True)
class QcRecord:
    record_id: str
    sequence: str
    gc_bps: int
    length_nt: int
    min_phred: int
    passed_qc: bool


@dataclass(frozen=True)
class ParquetQueryResult:
    matched_records: list[QcRecord]
    row_groups_total: int
    row_groups_pruned: int
    duckdb_count: int


def compute_gc_bps(seq: str) -> int | None:
    if not seq:
        return None
    upper = seq.upper()
    if any(ch not in VALID_IUPAC for ch in upper):
        return None
    gc = sum(1 for ch in upper if ch in ("G", "C"))
    return (gc * 10_000) // len(upper)


def parse_fasta_and_qc(
    fasta_text: str,
    min_gc_bps: int = 3500,
    max_gc_bps: int = 6500,
    min_length_nt: int = 20,
    default_phred: int = 35,
) -> list[QcRecord]:
    records: list[QcRecord] = []
    handle = io.StringIO(fasta_text)
    for rec in SeqIO.parse(handle, "fasta"):
        seq_str = str(rec.seq).strip().upper()
        gc_bps = compute_gc_bps(seq_str)
        length = len(seq_str)
        passed = (
            gc_bps is not None
            and min_gc_bps <= gc_bps <= max_gc_bps
            and length >= min_length_nt
        )
        records.append(
            QcRecord(
                record_id=str(rec.id),
                sequence=seq_str,
                gc_bps=gc_bps if gc_bps is not None else 0,
                length_nt=length,
                min_phred=default_phred,
                passed_qc=passed,
            )
        )
    return records


def can_prune_row_group(min_v: int, max_v: int, q_lo: int, q_hi: int) -> bool:
    if min_v > max_v or q_lo > q_hi:
        return False
    return max_v < q_lo or min_v > q_hi


def write_and_query_parquet(
    records: list[QcRecord],
    parquet_path: Path,
    gc_lo_bps: int,
    gc_hi_bps: int,
    row_group_size: int = 4,
) -> ParquetQueryResult:
    parquet_path.parent.mkdir(parents=True, exist_ok=True)
    sorted_recs = sorted(records, key=lambda r: r.gc_bps)
    table = pa.Table.from_pylist(
        [
            {
                "record_id": r.record_id,
                "sequence": r.sequence,
                "gc_bps": r.gc_bps,
                "length_nt": r.length_nt,
                "min_phred": r.min_phred,
                "passed_qc": r.passed_qc,
            }
            for r in sorted_recs
        ]
    )
    pq.write_table(table, parquet_path, row_group_size=row_group_size, write_statistics=True)

    pf = pq.ParquetFile(parquet_path)
    gc_col_idx = pf.schema_arrow.get_field_index("gc_bps")
    pruned = 0
    matched: list[QcRecord] = []
    for rg_idx in range(pf.num_row_groups):
        stats = pf.metadata.row_group(rg_idx).column(gc_col_idx).statistics
        if stats is not None and can_prune_row_group(
            int(stats.min), int(stats.max), gc_lo_bps, gc_hi_bps
        ):
            pruned += 1
            continue
        rg_table = pf.read_row_group(rg_idx)
        for row in rg_table.to_pylist():
            if gc_lo_bps <= int(row["gc_bps"]) <= gc_hi_bps:
                matched.append(
                    QcRecord(
                        record_id=str(row["record_id"]),
                        sequence=str(row["sequence"]),
                        gc_bps=int(row["gc_bps"]),
                        length_nt=int(row["length_nt"]),
                        min_phred=int(row["min_phred"]),
                        passed_qc=bool(row["passed_qc"]),
                    )
                )

    con = duckdb.connect()
    try:
        duck_count = int(
            con.execute(
                "SELECT COUNT(*) FROM read_parquet(?) WHERE gc_bps BETWEEN ? AND ?",
                [str(parquet_path), gc_lo_bps, gc_hi_bps],
            ).fetchone()[0]
        )
    finally:
        con.close()

    return ParquetQueryResult(
        matched_records=matched,
        row_groups_total=pf.num_row_groups,
        row_groups_pruned=pruned,
        duckdb_count=duck_count,
    )
