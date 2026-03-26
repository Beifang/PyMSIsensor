"""Public library API wrappers."""

from __future__ import annotations

from .models import MSIResult, ReadFilters
from .scan import scan_reference as _scan_reference
from .stats import score_pair as _score_pair


def scan_reference(
    fasta_path: str,
    *,
    min_homopolymer: int = 5,
    context_len: int = 5,
    max_homopolymer: int = 50,
    max_microsat_unit_len: int = 5,
    min_repeat_times: int = 5,
    homopolymer_only: bool = False,
):
    """Public wrapper for reference scanning."""

    return _scan_reference(
        fasta_path,
        min_homopolymer=min_homopolymer,
        context_len=context_len,
        max_homopolymer=max_homopolymer,
        max_microsat_unit_len=max_microsat_unit_len,
        min_repeat_times=min_repeat_times,
        homopolymer_only=homopolymer_only,
    )


def score_pair(
    loci_path: str,
    normal_bam: str,
    tumor_bam: str,
    *,
    bed_path: str | None = None,
    fdr: float = 0.05,
    coverage_threshold: int = 20,
    normalize_coverage: bool = False,
    region: str | None = None,
    threads: int = 1,
    filters: ReadFilters | None = None,
    minimum_sites: int = 15,
) -> MSIResult:
    """Public wrapper for paired MSI scoring."""

    return _score_pair(
        loci_path,
        normal_bam,
        tumor_bam,
        bed_path=bed_path,
        fdr=fdr,
        coverage_threshold=coverage_threshold,
        normalize_coverage=normalize_coverage,
        region=region,
        threads=threads,
        filters=filters,
        minimum_sites=minimum_sites,
    )
