"""gRPC + Protobuf biological ledger service with OpenTelemetry tracing and Prometheus metrics."""

from __future__ import annotations

import time
from concurrent import futures
from pathlib import Path

import grpc
from opentelemetry import trace
from opentelemetry.sdk.trace import TracerProvider
from opentelemetry.sdk.trace.export import SimpleSpanProcessor
from opentelemetry.sdk.trace.export.in_memory_span_exporter import InMemorySpanExporter
from prometheus_client import CollectorRegistry, Counter, Histogram

from verified_bio_ledger.bio_pipeline import QcRecord, parse_fasta_and_qc, write_and_query_parquet
from verified_bio_ledger.generated import bio_ledger_pb2, bio_ledger_pb2_grpc


def _to_proto(rec: QcRecord) -> bio_ledger_pb2.SequenceRecord:
    return bio_ledger_pb2.SequenceRecord(
        record_id=rec.record_id,
        sequence=rec.sequence,
        gc_bps=rec.gc_bps,
        length_nt=rec.length_nt,
        min_phred=rec.min_phred,
        passed_qc=rec.passed_qc,
    )


class BioLedgerServicer(bio_ledger_pb2_grpc.BioLedgerServiceServicer):
    def __init__(
        self,
        storage_path: Path,
        tracer: trace.Tracer,
        registry: CollectorRegistry | None = None,
    ) -> None:
        self._storage_path = storage_path
        self._tracer = tracer
        self._records: list[QcRecord] = []
        self.registry = registry or CollectorRegistry()
        self.ingested_counter = Counter(
            "bio_ledger_records_ingested_total",
            "Total biological sequences ingested via gRPC",
            ["status"],
            registry=self.registry,
        )
        self.query_latency = Histogram(
            "bio_ledger_query_latency_seconds",
            "Latency of gRPC range queries over Parquet",
            registry=self.registry,
        )

    def IngestFasta(
        self,
        request: bio_ledger_pb2.IngestFastaRequest,
        context: grpc.ServicerContext,
    ) -> bio_ledger_pb2.IngestFastaResponse:
        del context
        with self._tracer.start_as_current_span("BioLedger.IngestFasta") as span:
            parsed = parse_fasta_and_qc(
                request.fasta_payload,
                min_gc_bps=request.min_gc_bps or 3500,
                max_gc_bps=request.max_gc_bps or 6500,
                min_length_nt=request.min_length_nt or 20,
            )
            accepted = [r for r in parsed if r.passed_qc]
            rejected = [r for r in parsed if not r.passed_qc]
            self._records.extend(accepted)
            self.ingested_counter.labels(status="accepted").inc(len(accepted))
            self.ingested_counter.labels(status="rejected").inc(len(rejected))
            span.set_attribute("bio.accepted_count", len(accepted))
            span.set_attribute("bio.rejected_count", len(rejected))
            return bio_ledger_pb2.IngestFastaResponse(
                accepted_count=len(accepted),
                rejected_count=len(rejected),
                records=[_to_proto(r) for r in accepted],
            )

    def QueryRange(
        self,
        request: bio_ledger_pb2.QueryRangeRequest,
        context: grpc.ServicerContext,
    ) -> bio_ledger_pb2.QueryRangeResponse:
        del context
        t0 = time.perf_counter()
        with self._tracer.start_as_current_span("BioLedger.QueryRange") as span:
            res = write_and_query_parquet(
                self._records,
                parquet_path=self._storage_path,
                gc_lo_bps=request.gc_lo_bps,
                gc_hi_bps=request.gc_hi_bps,
                row_group_size=2,
            )
            self.query_latency.observe(time.perf_counter() - t0)
            span.set_attribute("bio.matched_count", len(res.matched_records))
            span.set_attribute("bio.row_groups_pruned", res.row_groups_pruned)
            return bio_ledger_pb2.QueryRangeResponse(
                matched_count=len(res.matched_records),
                row_groups_pruned=res.row_groups_pruned,
                records=[_to_proto(r) for r in res.matched_records],
            )


def run_local_grpc_roundtrip(fasta_payload: str, work_dir: Path) -> dict[str, object]:
    """Starts an ephemeral loopback gRPC server, exercises both RPCs, and collects OTel + Prom."""
    exporter = InMemorySpanExporter()
    provider = TracerProvider()
    provider.add_span_processor(SimpleSpanProcessor(exporter))
    tracer = provider.get_tracer("verified-bio-ledger")

    servicer = BioLedgerServicer(work_dir / "ledger.parquet", tracer=tracer)
    server = grpc.server(futures.ThreadPoolExecutor(max_workers=2))
    bio_ledger_pb2_grpc.add_BioLedgerServiceServicer_to_server(servicer, server)
    port = server.add_insecure_port("127.0.0.1:0")
    server.start()
    try:
        with grpc.insecure_channel(f"127.0.0.1:{port}") as channel:
            stub = bio_ledger_pb2_grpc.BioLedgerServiceStub(channel)
            ingest_resp = stub.IngestFasta(
                bio_ledger_pb2.IngestFastaRequest(
                    fasta_payload=fasta_payload,
                    min_gc_bps=3000,
                    max_gc_bps=7000,
                    min_length_nt=20,
                )
            )
            query_resp = stub.QueryRange(
                bio_ledger_pb2.QueryRangeRequest(gc_lo_bps=4800, gc_hi_bps=5600)
            )
    finally:
        server.stop(grace=0).wait()

    spans = [s.name for s in exporter.get_finished_spans()]
    accepted_metric = servicer.registry.get_sample_value(
        "bio_ledger_records_ingested_total", {"status": "accepted"}
    )
    return {
        "accepted_count": int(ingest_resp.accepted_count),
        "rejected_count": int(ingest_resp.rejected_count),
        "matched_count": int(query_resp.matched_count),
        "row_groups_pruned": int(query_resp.row_groups_pruned),
        "otel_spans": spans,
        "prometheus_accepted_total": float(accepted_metric or 0.0),
    }
