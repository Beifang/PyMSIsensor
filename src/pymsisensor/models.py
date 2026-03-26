"""Core data models used across pymsisensor."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any


@dataclass(frozen=True)
class Locus:
    """A microsatellite locus emitted by the scan step."""

    chromosome: str
    location: int
    left_flank: str
    repeat_unit_binary: str
    repeat_unit_bases: str
    repeat_times: int
    right_flank: str
    start: int
    end: int

    @classmethod
    def header(cls) -> tuple[str, ...]:
        return (
            "chromosome",
            "location",
            "left_flank",
            "repeat_unit_binary",
            "repeat_unit_bases",
            "repeat_times",
            "right_flank",
        )

    @property
    def repeat_length_bp(self) -> int:
        return len(self.repeat_unit_bases) * self.repeat_times

    def to_row(self) -> tuple[str, ...]:
        return (
            self.chromosome,
            str(self.location),
            self.left_flank,
            self.repeat_unit_binary,
            self.repeat_unit_bases,
            str(self.repeat_times),
            self.right_flank,
        )

    @classmethod
    def from_row(cls, row: list[str]) -> "Locus":
        location = int(row[1])
        repeat_unit_bases = row[4]
        repeat_times = int(row[5])
        start = location - 1
        end = start + len(repeat_unit_bases) * repeat_times
        return cls(
            chromosome=row[0],
            location=location,
            left_flank=row[2],
            repeat_unit_binary=row[3],
            repeat_unit_bases=repeat_unit_bases,
            repeat_times=repeat_times,
            right_flank=row[6],
            start=start,
            end=end,
        )


@dataclass(frozen=True)
class Histogram:
    """Observed repeat-count distribution for a locus in one sample."""

    counts: dict[int, int] = field(default_factory=dict)

    @property
    def coverage(self) -> int:
        return sum(self.counts.values())

    @property
    def dominant_repeat(self) -> int | None:
        if not self.counts:
            return None
        max_count = max(self.counts.values())
        return min(repeat for repeat, count in self.counts.items() if count == max_count)

    def distribution_string(self) -> str:
        if not self.counts:
            return "."
        return ",".join(f"{repeat}:{count}" for repeat, count in sorted(self.counts.items()))

    def rescaled(self, target_coverage: int) -> "Histogram":
        if self.coverage <= target_coverage or self.coverage == 0:
            return self
        exact = [(repeat, count * target_coverage / self.coverage) for repeat, count in sorted(self.counts.items())]
        base_counts = {repeat: int(value) for repeat, value in exact}
        assigned = sum(base_counts.values())
        remainders = sorted(
            ((value - int(value), repeat) for repeat, value in exact),
            reverse=True,
        )
        for _, repeat in remainders[: target_coverage - assigned]:
            base_counts[repeat] += 1
        filtered = {repeat: count for repeat, count in base_counts.items() if count > 0}
        return Histogram(filtered)

    def to_jsonable(self) -> dict[str, int]:
        return {str(repeat): count for repeat, count in sorted(self.counts.items())}


@dataclass(frozen=True)
class ReadFilters:
    """Filter settings applied while collecting read-level evidence."""

    min_mapq: int = 0
    min_anchor: int = 2
    require_proper_pair: bool = False
    skip_duplicates: bool = True
    skip_secondary: bool = True
    skip_supplementary: bool = True
    skip_qcfail: bool = True
    skip_clipped: bool = True


@dataclass(frozen=True)
class SiteDistributionRecord:
    """Per-locus paired distribution and significance summary."""

    locus: Locus
    normal_histogram: Histogram
    tumor_histogram: Histogram
    p_value: float
    q_value: float
    classification: str


@dataclass(frozen=True)
class SomaticCall:
    """A locus classified as somatically unstable."""

    locus: Locus
    normal_mode: int | None
    tumor_mode: int | None
    p_value: float
    q_value: float


@dataclass(frozen=True)
class GermlineCall:
    """A locus with a shared non-reference repeat count in both samples."""

    locus: Locus
    normal_mode: int | None
    tumor_mode: int | None
    p_value: float
    q_value: float


@dataclass(frozen=True)
class MSIResult:
    """Aggregate result returned by the paired MSI scoring workflow."""

    normal_sample: str
    tumor_sample: str
    total_sites: int
    somatic_sites: int
    germline_sites: int
    score: float
    site_records: list[SiteDistributionRecord]
    somatic_calls: list[SomaticCall]
    germline_calls: list[GermlineCall]
    minimum_sites_met: bool
    parameters: dict[str, Any]
