from __future__ import annotations

from msisensor.models import Histogram, Locus
from msisensor.stats import benjamini_hochberg, chi_square_p_value, classify_site


def test_benjamini_hochberg_is_monotonic() -> None:
    q_values = benjamini_hochberg([0.001, 0.02, 0.03, 0.2])
    assert q_values[0] <= q_values[1] <= q_values[2] <= q_values[3]
    assert abs(q_values[0] - 0.004) < 1e-12


def test_chi_square_detects_distribution_shift() -> None:
    normal = Histogram({5: 20})
    tumor = Histogram({5: 2, 6: 18})
    assert chi_square_p_value(normal, tumor) < 1e-5


def test_classify_site_marks_germline_when_both_shift_together() -> None:
    locus = Locus(
        chromosome="chr1",
        location=10,
        left_flank="AA",
        repeat_unit_binary="00",
        repeat_unit_bases="A",
        repeat_times=5,
        right_flank="TT",
        start=9,
        end=14,
    )

    classification = classify_site(
        locus,
        Histogram({6: 12}),
        Histogram({6: 10}),
        p_value=0.8,
        q_value=0.8,
        fdr=0.05,
    )

    assert classification == "germline"
