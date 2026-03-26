from __future__ import annotations

import msisensor
import pymsisensor


def test_top_level_packages_export_same_public_api() -> None:
    assert msisensor.scan_reference is pymsisensor.scan_reference
    assert msisensor.score_pair is pymsisensor.score_pair
    assert msisensor.Locus is pymsisensor.Locus
