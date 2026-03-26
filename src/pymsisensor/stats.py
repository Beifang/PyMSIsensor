"""Statistical scoring for paired MSI analysis."""

from __future__ import annotations

import math
from dataclasses import replace

import pysam

from .models import GermlineCall, Histogram, Locus, MSIResult, ReadFilters, SiteDistributionRecord, SomaticCall
from .reads import collect_histogram, iter_selected_loci, load_bed_intervals, load_loci, parse_region, sample_name_from_path

_GAMMA_EPSILON = 1.0e-12
_GAMMA_ITERS = 200
_FPMIN = 1.0e-300


def _regularized_gamma_p(a: float, x: float) -> float:
    if x <= 0:
        return 0.0
    if x > a + 1:
        return 1.0 - _regularized_gamma_q(a, x)
    term = 1.0 / a
    total = term
    ap = a
    for _ in range(_GAMMA_ITERS):
        ap += 1.0
        term *= x / ap
        total += term
        if abs(term) < abs(total) * _GAMMA_EPSILON:
            break
    return total * math.exp(-x + a * math.log(x) - math.lgamma(a))


def _regularized_gamma_q(a: float, x: float) -> float:
    if x <= 0:
        return 1.0
    b = x + 1.0 - a
    c = 1.0 / _FPMIN
    d = 1.0 / max(b, _FPMIN)
    h = d
    for iteration in range(1, _GAMMA_ITERS + 1):
        an = -iteration * (iteration - a)
        b += 2.0
        d = an * d + b
        if abs(d) < _FPMIN:
            d = _FPMIN
        c = b + an / c
        if abs(c) < _FPMIN:
            c = _FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < _GAMMA_EPSILON:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def chi_square_p_value(normal_histogram: Histogram, tumor_histogram: Histogram) -> float:
    """Compute a chi-squared p-value for two repeat-count distributions."""

    categories = sorted(set(normal_histogram.counts) | set(tumor_histogram.counts))
    if len(categories) < 2:
        return 1.0
    normal_total = normal_histogram.coverage
    tumor_total = tumor_histogram.coverage
    grand_total = normal_total + tumor_total
    if normal_total == 0 or tumor_total == 0 or grand_total == 0:
        return 1.0
    chi_square = 0.0
    for category in categories:
        normal_observed = normal_histogram.counts.get(category, 0)
        tumor_observed = tumor_histogram.counts.get(category, 0)
        column_total = normal_observed + tumor_observed
        if column_total == 0:
            continue
        normal_expected = normal_total * column_total / grand_total
        tumor_expected = tumor_total * column_total / grand_total
        if normal_expected > 0:
            chi_square += (normal_observed - normal_expected) ** 2 / normal_expected
        if tumor_expected > 0:
            chi_square += (tumor_observed - tumor_expected) ** 2 / tumor_expected
    degrees_of_freedom = len(categories) - 1
    if degrees_of_freedom <= 0:
        return 1.0
    return max(0.0, min(1.0, _regularized_gamma_q(degrees_of_freedom / 2.0, chi_square / 2.0)))


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    """Return monotonic BH-adjusted q-values."""

    if not p_values:
        return []
    count = len(p_values)
    ranked = sorted(enumerate(p_values), key=lambda item: item[1])
    adjusted = [1.0] * count
    running = 1.0
    for reverse_rank, (index, p_value) in enumerate(reversed(ranked), start=1):
        rank = count - reverse_rank + 1
        candidate = min(1.0, p_value * count / rank)
        running = min(running, candidate)
        adjusted[index] = running
    return adjusted


def classify_site(
    locus: Locus,
    normal_histogram: Histogram,
    tumor_histogram: Histogram,
    *,
    p_value: float,
    q_value: float,
    fdr: float,
) -> str:
    """Assign a high-level classification to one interrogated locus."""

    del p_value
    normal_mode = normal_histogram.dominant_repeat
    tumor_mode = tumor_histogram.dominant_repeat
    if q_value <= fdr and normal_mode != tumor_mode:
        return "somatic"
    if normal_mode is not None and normal_mode == tumor_mode and normal_mode != locus.repeat_times:
        return "germline"
    return "stable"


def _normalize_pair(normal_histogram: Histogram, tumor_histogram: Histogram) -> tuple[Histogram, Histogram]:
    target_coverage = min(normal_histogram.coverage, tumor_histogram.coverage)
    return normal_histogram.rescaled(target_coverage), tumor_histogram.rescaled(target_coverage)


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
    """Score paired tumor/normal BAMs across scanned microsatellite loci."""

    del threads
    filters = filters or ReadFilters()
    loci = load_loci(loci_path)
    bed_intervals = load_bed_intervals(bed_path)
    parsed_region = parse_region(region)

    provisional_records: list[SiteDistributionRecord] = []
    p_values: list[float] = []

    with pysam.AlignmentFile(normal_bam, "rb") as normal_alignment, pysam.AlignmentFile(tumor_bam, "rb") as tumor_alignment:
        for locus in iter_selected_loci(loci, region=parsed_region, bed_intervals=bed_intervals):
            normal_histogram = collect_histogram(normal_alignment, locus, filters=filters)
            tumor_histogram = collect_histogram(tumor_alignment, locus, filters=filters)
            if normalize_coverage:
                normal_histogram, tumor_histogram = _normalize_pair(normal_histogram, tumor_histogram)
            if normal_histogram.coverage < coverage_threshold or tumor_histogram.coverage < coverage_threshold:
                continue
            p_value = chi_square_p_value(normal_histogram, tumor_histogram)
            provisional_records.append(
                SiteDistributionRecord(
                    locus=locus,
                    normal_histogram=normal_histogram,
                    tumor_histogram=tumor_histogram,
                    p_value=p_value,
                    q_value=1.0,
                    classification="stable",
                )
            )
            p_values.append(p_value)

    q_values = benjamini_hochberg(p_values)
    site_records: list[SiteDistributionRecord] = []
    somatic_calls: list[SomaticCall] = []
    germline_calls: list[GermlineCall] = []

    for record, q_value in zip(provisional_records, q_values, strict=True):
        classification = classify_site(
            record.locus,
            record.normal_histogram,
            record.tumor_histogram,
            p_value=record.p_value,
            q_value=q_value,
            fdr=fdr,
        )
        finalized = replace(record, q_value=q_value, classification=classification)
        site_records.append(finalized)
        if classification == "somatic":
            somatic_calls.append(
                SomaticCall(
                    locus=record.locus,
                    normal_mode=record.normal_histogram.dominant_repeat,
                    tumor_mode=record.tumor_histogram.dominant_repeat,
                    p_value=record.p_value,
                    q_value=q_value,
                )
            )
        elif classification == "germline":
            germline_calls.append(
                GermlineCall(
                    locus=record.locus,
                    normal_mode=record.normal_histogram.dominant_repeat,
                    tumor_mode=record.tumor_histogram.dominant_repeat,
                    p_value=record.p_value,
                    q_value=q_value,
                )
            )

    total_sites = len(site_records)
    somatic_sites = len(somatic_calls)
    germline_sites = len(germline_calls)
    score = (100.0 * somatic_sites / total_sites) if total_sites else 0.0
    return MSIResult(
        normal_sample=sample_name_from_path(normal_bam),
        tumor_sample=sample_name_from_path(tumor_bam),
        total_sites=total_sites,
        somatic_sites=somatic_sites,
        germline_sites=germline_sites,
        score=score,
        site_records=site_records,
        somatic_calls=somatic_calls,
        germline_calls=germline_calls,
        minimum_sites_met=total_sites >= minimum_sites,
        parameters={
            "fdr": fdr,
            "coverage_threshold": coverage_threshold,
            "normalize_coverage": normalize_coverage,
            "region": region,
            "bed_path": bed_path,
            "minimum_sites": minimum_sites,
            "filters": {
                "min_mapq": filters.min_mapq,
                "min_anchor": filters.min_anchor,
                "require_proper_pair": filters.require_proper_pair,
                "skip_duplicates": filters.skip_duplicates,
                "skip_secondary": filters.skip_secondary,
                "skip_supplementary": filters.skip_supplementary,
                "skip_qcfail": filters.skip_qcfail,
                "skip_clipped": filters.skip_clipped,
            },
        },
    )
