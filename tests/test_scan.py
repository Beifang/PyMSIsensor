from __future__ import annotations

from pathlib import Path

from msisensor.reporting import write_scan_output
from msisensor.scan import encode_bases, scan_reference


def test_scan_reference_detects_homopolymers_and_microsatellites(tmp_path: Path) -> None:
    fasta_path = tmp_path / "reference.fa"
    fasta_path.write_text(">chr1\nTTAAAAAGGCACACACATTT\n", encoding="utf-8")

    loci = list(
        scan_reference(
            str(fasta_path),
            min_homopolymer=5,
            context_len=2,
            max_homopolymer=10,
            max_microsat_unit_len=5,
            min_repeat_times=3,
        )
    )

    assert [locus.repeat_unit_bases for locus in loci] == ["A", "CA"]
    assert [locus.repeat_times for locus in loci] == [5, 4]
    assert loci[0].left_flank == "TT"
    assert loci[0].right_flank == "GG"
    assert loci[1].repeat_unit_binary == encode_bases("CA")


def test_scan_reference_respects_homopolymer_only(tmp_path: Path) -> None:
    fasta_path = tmp_path / "reference.fa"
    fasta_path.write_text(">chr1\nTTAAAAAGGCACACACATTT\n", encoding="utf-8")

    loci = list(
        scan_reference(
            str(fasta_path),
            min_homopolymer=5,
            context_len=2,
            max_homopolymer=10,
            max_microsat_unit_len=5,
            min_repeat_times=3,
            homopolymer_only=True,
        )
    )

    assert len(loci) == 1
    assert loci[0].repeat_unit_bases == "A"


def test_write_scan_output_has_expected_header(tmp_path: Path) -> None:
    fasta_path = tmp_path / "reference.fa"
    fasta_path.write_text(">chr1\nTTAAAAAGG\n", encoding="utf-8")
    output_path = tmp_path / "loci.tsv"

    loci = list(
        scan_reference(
            str(fasta_path),
            min_homopolymer=5,
            context_len=2,
            max_homopolymer=10,
            max_microsat_unit_len=5,
            min_repeat_times=3,
        )
    )
    write_scan_output(loci, str(output_path))

    lines = output_path.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "\t".join(("chromosome", "location", "left_flank", "repeat_unit_binary", "repeat_unit_bases", "repeat_times", "right_flank"))
    assert lines[1].startswith("chr1\t3\tTT\t")
