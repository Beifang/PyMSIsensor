"""Compatibility package interface for the Python MSIsensor implementation."""

from .api import scan_reference, score_pair
from .models import GermlineCall, Histogram, Locus, MSIResult, ReadFilters, SiteDistributionRecord, SomaticCall

__all__ = [
    "GermlineCall",
    "Histogram",
    "Locus",
    "MSIResult",
    "ReadFilters",
    "SiteDistributionRecord",
    "SomaticCall",
    "scan_reference",
    "score_pair",
]
