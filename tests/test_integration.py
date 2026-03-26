from __future__ import annotations

from pathlib import Path

import pysam

from msisensor.cli import main
from msisensor.models import Locus
from msisensor.reporting import write_scan_output
from msisensor.stats import score_pair


def _write_reference(tmp_path: Path) -> Path:
    fasta_path = tmp_path / "reference.fa"
    fasta_path.write_text(">chr1\nGGGAAAAATTTCCCGGG\n", encoding="utf-8")
    return fasta_path


def _make_segment(name: str, sequence: str, cigar: tuple[tuple[int, int], ...]) -> pysam.AlignedSegment:
    segment = pysam.AlignedSegment()
    segment.query_name = name
    segment.query_sequence = sequence
    segment.flag = 0
    segment.reference_id = 0
    segment.reference_start = 0
    segment.mapping_quality = 60
    segment.cigartuples = list(cigar)
    segment.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
    return segment


def _write_bam(path: Path, reference_length: int, reads: list[pysam.AlignedSegment]) -> None:
    header = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": reference_length}]}
    with pysam.AlignmentFile(path, "wb", header=header) as handle:
        for read in reads:
            handle.write(read)
    pysam.index(str(path))


def _write_pair(tmp_path: Path) -> tuple[Path, Path, Path]:
    reference = _write_reference(tmp_path)
    locus = Locus(
        chromosome="chr1",
        location=4,
        left_flank="GGG",
        repeat_unit_binary="00",
        repeat_unit_bases="A",
        repeat_times=5,
        right_flank="TTT",
        start=3,
        end=8,
    )
    loci_path = tmp_path / "loci.tsv"
    write_scan_output([locus], str(loci_path))

    normal_reads = [_make_segment(f"normal_{index}", "GGGAAAAATTT", ((0, 11),)) for index in range(20)]
    tumor_reads = [_make_segment(f"tumor_ref_{index}", "GGGAAAAATTT", ((0, 11),)) for index in range(2)]
    tumor_reads.extend(_make_segment(f"tumor_ins_{index}", "GGGAAAAAATTT", ((0, 7), (1, 1), (0, 4))) for index in range(18))

    normal_bam = tmp_path / "normal.bam"
    tumor_bam = tmp_path / "tumor.bam"
    _write_bam(normal_bam, reference_length=len(reference.read_text(encoding="utf-8").splitlines()[1]), reads=normal_reads)
    _write_bam(tumor_bam, reference_length=len(reference.read_text(encoding="utf-8").splitlines()[1]), reads=tumor_reads)
    return loci_path, normal_bam, tumor_bam


def test_score_pair_detects_unstable_locus(tmp_path: Path) -> None:
    loci_path, normal_bam, tumor_bam = _write_pair(tmp_path)

    result = score_pair(
        str(loci_path),
        str(normal_bam),
        str(tumor_bam),
        coverage_threshold=5,
        minimum_sites=1,
    )

    assert result.total_sites == 1
    assert result.somatic_sites == 1
    assert result.score == 100.0
    assert result.site_records[0].classification == "somatic"


def test_cli_writes_expected_output_files(tmp_path: Path) -> None:
    loci_path, normal_bam, tumor_bam = _write_pair(tmp_path)
    output_prefix = tmp_path / "run" / "sample"

    exit_code = main(
        [
            "msi",
            "-d",
            str(loci_path),
            "-n",
            str(normal_bam),
            "-t",
            str(tumor_bam),
            "-o",
            str(output_prefix),
            "-c",
            "5",
            "-l",
            "1",
        ]
    )

    assert exit_code == 0
    score_lines = output_prefix.read_text(encoding="utf-8").splitlines()
    assert score_lines[0].startswith("normal_sample\t")
    assert score_lines[1].endswith("\t1")
    assert (tmp_path / "run" / "sample_dis_tab").exists()
    assert (tmp_path / "run" / "sample_germline").exists()
    assert (tmp_path / "run" / "sample_somatic").exists()
    assert (tmp_path / "run" / "sample_summary.json").exists()
