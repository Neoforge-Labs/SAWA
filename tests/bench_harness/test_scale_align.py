"""The align benchmark must measure alignment, not alignment failure.

Regression guard for a benchmark that built its reference and its queries
from independent seeds. The two shared no homology, so minimap2 rejected
every query at the seeding stage and never ran chaining or base-level
extension — the recorded throughput was the speed of the rejection path,
roughly thirty times the real figure. It stayed invisible because the
aligner returns one entry per input with failures as all-gap strings, so
counting the returned dict always reported full success.
"""

from __future__ import annotations

import pytest

from benchmarks.scale_align import (
    MIN_ALIGNMENT_SUCCESS_RATE,
    AlignBenchmarkIntegrityError,
    count_aligned,
    load_reference_sequence,
    run_align_benchmark,
    synthetic_records,
)
from hivdrwatch.align.align_mappy import align_sequences_mappy
from hivdrwatch.align.reference import HXB2_POL_LENGTH


class TestSyntheticQueriesAreHomologous:
    """The generated queries must actually be alignable to the reference."""

    def test_queries_align_to_the_benchmark_reference(self, tmp_path) -> None:
        reference_seq = load_reference_sequence()
        reference_fasta = tmp_path / "ref.fasta"
        reference_fasta.write_text(f">HXB2_pol\n{reference_seq}\n")

        records = synthetic_records(32, seed=42, reference=reference_seq)
        aligned = align_sequences_mappy(records, reference_fasta)

        assert count_aligned(aligned) == 32

    def test_queries_differ_from_the_reference(self) -> None:
        """Aligning the reference to itself would measure nothing useful."""
        reference_seq = load_reference_sequence()
        records = synthetic_records(8, seed=42, reference=reference_seq)

        assert all(seq != reference_seq for _, seq in records)

    def test_generation_is_deterministic_given_a_seed(self) -> None:
        reference_seq = load_reference_sequence()

        first = synthetic_records(8, seed=7, reference=reference_seq)
        second = synthetic_records(8, seed=7, reference=reference_seq)

        assert first == second


class TestCountAligned:
    """An all-gap row is a failure, however the aligner reports it."""

    def test_all_gap_rows_are_not_counted(self) -> None:
        aligned = {
            "OK": "ACGT" + "-" * (HXB2_POL_LENGTH - 4),
            "FAILED": "-" * HXB2_POL_LENGTH,
        }

        assert count_aligned(aligned) == 1


class TestBenchmarkRefusesToReportFailure:
    """A collapsed success rate must abort, not become a throughput number."""

    def test_measurements_record_successful_alignments(self) -> None:
        measurements = run_align_benchmark(sizes=(32,), seed=42)

        assert measurements[0].extras["n_aligned"] == 32.0

    def test_unalignable_queries_raise(self, monkeypatch) -> None:
        import benchmarks.scale_align as mod

        def _unalignable(n: int, seed: int, reference: str) -> list[tuple[str, str]]:
            return [(f"BENCH{i:07d}", "A" * len(reference)) for i in range(n)]

        monkeypatch.setattr(mod, "synthetic_records", _unalignable)

        with pytest.raises(AlignBenchmarkIntegrityError):
            run_align_benchmark(sizes=(32,), seed=42)

    def test_threshold_is_strict(self) -> None:
        assert MIN_ALIGNMENT_SUCCESS_RATE >= 0.95
