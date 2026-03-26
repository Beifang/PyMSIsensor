"""Read-level extraction utilities backed by pysam."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Iterator
from pathlib import Path

import pysam

from .models import Histogram, Locus, ReadFilters

_MATCH_OPS = {0, 7, 8}
_CONSUME_REFERENCE = {0, 2, 3, 7, 8}
_CLIP_OPS = {4, 5}


def load_loci(path: str) -> list[Locus]:
    """Load loci from a tab-delimited scan output."""

    loci: list[Locus] = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            row = line.split("\t")
            if row == list(Locus.header()):
                continue
            loci.append(Locus.from_row(row))
    return loci


def sample_name_from_path(path: str) -> str:
    """Derive a readable sample name from a filesystem path."""

    return Path(path).stem


def load_bed_intervals(path: str | None) -> dict[str, list[tuple[int, int]]]:
    """Load optional BED intervals keyed by chromosome."""

    intervals: dict[str, list[tuple[int, int]]] = {}
    if path is None:
        return intervals
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            row = line.rstrip("\n").split("\t")
            chromosome = row[0]
            start = int(row[1])
            end = int(row[2])
            intervals.setdefault(chromosome, []).append((start, end))
    for chromosome in intervals:
        intervals[chromosome].sort()
    return intervals


def parse_region(region: str | None) -> tuple[str, int | None, int | None] | None:
    """Parse ``chr[:start[-|..]end]`` style region strings."""

    if not region:
        return None
    if ":" not in region:
        return region, None, None
    chromosome, coordinates = region.split(":", 1)
    separator = ".." if ".." in coordinates else "-"
    if separator in coordinates:
        start_text, end_text = coordinates.split(separator, 1)
        start = int(start_text) - 1
        end = int(end_text)
        return chromosome, start, end
    start = int(coordinates) - 1
    return chromosome, start, None


def locus_in_region(locus: Locus, region: tuple[str, int | None, int | None] | None) -> bool:
    """Return ``True`` if a locus overlaps an optional region filter."""

    if region is None:
        return True
    chromosome, start, end = region
    if locus.chromosome != chromosome:
        return False
    if start is not None and locus.end <= start:
        return False
    if end is not None and locus.start >= end:
        return False
    return True


def locus_in_bed(locus: Locus, intervals: dict[str, list[tuple[int, int]]]) -> bool:
    """Return ``True`` if ``locus`` overlaps the provided BED intervals."""

    if not intervals:
        return True
    for start, end in intervals.get(locus.chromosome, []):
        if locus.start < end and locus.end > start:
            return True
    return False


def iter_selected_loci(
    loci: Iterable[Locus],
    *,
    region: tuple[str, int | None, int | None] | None,
    bed_intervals: dict[str, list[tuple[int, int]]],
) -> Iterator[Locus]:
    """Yield loci that survive the region and BED filters."""

    for locus in loci:
        if not locus_in_region(locus, region):
            continue
        if not locus_in_bed(locus, bed_intervals):
            continue
        yield locus


def _is_clipped(read: pysam.AlignedSegment) -> bool:
    cigartuples = read.cigartuples or []
    if not cigartuples:
        return False
    return cigartuples[0][0] in _CLIP_OPS or cigartuples[-1][0] in _CLIP_OPS


def _passes_filters(read: pysam.AlignedSegment, locus: Locus, filters: ReadFilters) -> bool:
    if read.is_unmapped:
        return False
    if read.mapping_quality < filters.min_mapq:
        return False
    if filters.require_proper_pair and read.is_paired and not read.is_proper_pair:
        return False
    if filters.skip_duplicates and read.is_duplicate:
        return False
    if filters.skip_secondary and read.is_secondary:
        return False
    if filters.skip_supplementary and read.is_supplementary:
        return False
    if filters.skip_qcfail and read.is_qcfail:
        return False
    if filters.skip_clipped and _is_clipped(read):
        return False
    reference_end = read.reference_end
    if reference_end is None:
        return False
    if read.reference_start > locus.start - filters.min_anchor:
        return False
    if reference_end < locus.end + filters.min_anchor:
        return False
    return True


def extract_repeat_count(read: pysam.AlignedSegment, locus: Locus, filters: ReadFilters) -> int | None:
    """Estimate the observed repeat count for ``locus`` from one aligned read."""

    if not _passes_filters(read, locus, filters):
        return None
    ref_pos = read.reference_start
    observed_bases = 0
    for op_code, length in read.cigartuples or []:
        if op_code in _MATCH_OPS:
            overlap_start = max(ref_pos, locus.start)
            overlap_end = min(ref_pos + length, locus.end)
            if overlap_end > overlap_start:
                observed_bases += overlap_end - overlap_start
            ref_pos += length
            continue
        if op_code == 1:
            if locus.start <= ref_pos < locus.end:
                observed_bases += length
            continue
        if op_code in _CONSUME_REFERENCE:
            ref_pos += length
    if observed_bases <= 0:
        return None
    motif_length = len(locus.repeat_unit_bases)
    repeat_count = int(round(observed_bases / motif_length))
    if repeat_count < 1:
        return None
    return repeat_count


def collect_histogram(
    alignment: pysam.AlignmentFile,
    locus: Locus,
    *,
    filters: ReadFilters,
) -> Histogram:
    """Collect a repeat-count histogram for ``locus`` from ``alignment``."""

    counter: Counter[int] = Counter()
    for read in alignment.fetch(locus.chromosome, locus.start, locus.end):
        repeat_count = extract_repeat_count(read, locus, filters)
        if repeat_count is None:
            continue
        counter[repeat_count] += 1
    return Histogram(dict(counter))
