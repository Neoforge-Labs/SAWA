"""Scalability benchmark for the alignment stage.

Aligns synthetic HIV-1 *pol* queries to the real HXB2 pol reference via
`mappy`, recording wall time and peak RSS at doubling input sizes.
Deterministic given a seed.

Queries are derived from the reference by substitution at
`DEFAULT_DIVERGENCE`, so they carry genuine homology and minimap2 does
the work this benchmark claims to time.

An earlier version drew the reference and the queries from independent
seeds. They shared no minimizers, so minimap2 rejected every query at
the seeding stage and never reached chaining or base-level extension;
the recorded throughput was the speed of the rejection path, roughly
thirty times the real figure. It stayed hidden because the aligner
returns one row per input with failures written as all-gap strings, so
counting the returned rows always reported complete success.
`count_aligned` counts rows that actually carry sequence, and a run
below `MIN_ALIGNMENT_SUCCESS_RATE` raises instead of reporting a number.

Scope: substitutions only. This does not model indels or the partial
*pol* coverage common in archive sequences, both of which would add
soft-clipping and gap-extension work to a real run.

CLI:
    python -m benchmarks.scale_align \\
        --sizes 100 200 500 1000 2000 \\
        --out benchmarks/results/scale_align.json \\
        --seed 42
"""

from __future__ import annotations

import argparse
import logging
import random
import tempfile
from pathlib import Path

from hivdrwatch.align.align import DEFAULT_ALIGNER, align_sequences
from hivdrwatch.align.reference import HXB2_POL_LENGTH

from .common import (
    BenchmarkMeasurement,
    BenchmarkResult,
    HostInfo,
    measure_block,
    parse_sizes,
    today_iso,
    write_benchmark_result,
)

logger = logging.getLogger(__name__)

# The committed HXB2 pol reference — the same coordinate system the
# production curate stage aligns against.
DEFAULT_REFERENCE = Path("data/reference/hxb2_pol.fasta")

# Per-base substitution probability applied to the reference to build a
# query. Around the intra-subtype divergence seen across East African
# pol, and inside what the `asm10` preset tolerates.
DEFAULT_DIVERGENCE = 0.05

# Below this share of successful alignments the run is measuring
# rejection, not alignment, and must not produce a throughput figure.
MIN_ALIGNMENT_SUCCESS_RATE = 0.95

_BASES = ("A", "C", "G", "T")


class AlignBenchmarkIntegrityError(Exception):
    """Raised when the benchmark is not measuring alignment work."""


def load_reference_sequence(path: Path = DEFAULT_REFERENCE) -> str:
    """Read the ungapped uppercase reference sequence from a FASTA."""
    if not path.exists():
        raise FileNotFoundError(
            f"HXB2 pol reference not found at {path}. The align benchmark aligns "
            f"against the committed reference; pass --reference to override."
        )
    buffer = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if not line.startswith(">")
    ]
    return "".join(buffer).replace("-", "").upper()


def synthetic_records(n: int, seed: int, reference: str) -> list[tuple[str, str]]:
    """Build `n` homologous (accession, sequence) queries from `reference`."""
    rng = random.Random(seed)
    records: list[tuple[str, str]] = []
    for i in range(n):
        bases = list(reference)
        for position, base in enumerate(bases):
            if rng.random() < DEFAULT_DIVERGENCE:
                bases[position] = rng.choice([b for b in _BASES if b != base])
        records.append((f"BENCH{i:07d}", "".join(bases)))
    return records


def count_aligned(aligned: dict[str, str]) -> int:
    """Count rows carrying sequence; an all-gap row is a failed alignment."""
    return sum(1 for seq in aligned.values() if seq.strip("-"))


def run_align_benchmark(
    sizes: tuple[int, ...],
    seed: int,
    aligner: str = DEFAULT_ALIGNER,
    reference_path: Path = DEFAULT_REFERENCE,
) -> list[BenchmarkMeasurement]:
    reference_seq = load_reference_sequence(reference_path)
    if len(reference_seq) != HXB2_POL_LENGTH:
        logger.warning(
            "reference is %d nt, expected %d — coordinates may not match production",
            len(reference_seq),
            HXB2_POL_LENGTH,
        )

    measurements: list[BenchmarkMeasurement] = []
    with tempfile.TemporaryDirectory(prefix="hivdrwatch-align-bench-") as tmp:
        work = Path(tmp)
        ref = work / "ref.fasta"
        ref.write_text(f">HXB2_pol_benchmark\n{reference_seq}\n", encoding="utf-8")

        for n in sizes:
            records = synthetic_records(n, seed=seed + n, reference=reference_seq)
            with measure_block(n_sequences=n) as m:
                aligned = align_sequences(
                    records,
                    reference_fasta=ref,
                    work_dir=work,
                    aligner=aligner,
                )
                n_aligned = count_aligned(aligned)
                m["extras"] = {
                    "n_aligned": float(n_aligned),
                    "n_queries": float(n),
                    "divergence": DEFAULT_DIVERGENCE,
                }

            success_rate = n_aligned / n if n else 0.0
            if success_rate < MIN_ALIGNMENT_SUCCESS_RATE:
                raise AlignBenchmarkIntegrityError(
                    f"only {n_aligned}/{n} queries aligned ({success_rate:.1%}); "
                    f"below {MIN_ALIGNMENT_SUCCESS_RATE:.0%}. The benchmark would be "
                    f"timing the rejection path, not alignment."
                )

            measurements.append(BenchmarkMeasurement(**m))
            logger.info(
                "align n=%d aligned=%d wall=%.2fs throughput=%.1f/s peak=%.1fMB",
                n,
                n_aligned,
                m["wall_seconds"],
                m["throughput_per_sec"],
                m["peak_mb"],
            )
    return measurements


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="benchmarks.scale_align")
    ap.add_argument("--sizes", nargs="+", default=["100", "200", "500", "1000", "2000"])
    ap.add_argument("--out", type=Path, default=Path("benchmarks/results/scale_align.json"))
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--aligner", default=DEFAULT_ALIGNER)
    ap.add_argument("--reference", type=Path, default=DEFAULT_REFERENCE)
    args = ap.parse_args(argv)

    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s [%(levelname)s] %(name)s: %(message)s"
    )

    sizes = parse_sizes(args.sizes)
    measurements = run_align_benchmark(
        sizes, seed=args.seed, aligner=args.aligner, reference_path=args.reference
    )

    result = BenchmarkResult(
        stage="align",
        seed=args.seed,
        generated_at=today_iso(),
        host=HostInfo.collect(),
        measurements=tuple(measurements),
        notes=(
            f"aligner={args.aligner}; queries derived from {args.reference.name} "
            f"by substitution at {DEFAULT_DIVERGENCE:.0%}; substitutions only, "
            f"no indels or partial coverage"
        ),
    )
    write_benchmark_result(result, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
