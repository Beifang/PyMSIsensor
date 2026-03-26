"""Command-line interface for the Python MSIsensor implementation."""

from __future__ import annotations

import argparse

from .api import scan_reference, score_pair
from .models import ReadFilters
from .reporting import write_msi_outputs, write_scan_output


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="msisensor", description="Python-first paired MSI scoring.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    scan_parser = subparsers.add_parser("scan", help="Scan a reference FASTA for microsatellite loci.")
    scan_parser.add_argument("-d", "--reference", required=True, help="Reference FASTA path.")
    scan_parser.add_argument("-o", "--output", required=True, help="Output loci file.")
    scan_parser.add_argument("-l", "--min-homopolymer", type=int, default=5, help="Minimum homopolymer repeat count.")
    scan_parser.add_argument("-c", "--context-len", type=int, default=5, help="Flanking context length to emit.")
    scan_parser.add_argument("-m", "--max-homopolymer", type=int, default=50, help="Maximum homopolymer repeat count.")
    scan_parser.add_argument("-s", "--min-repeat-times", type=int, default=5, help="Minimum repeat count for non-homopolymers.")
    scan_parser.add_argument("-r", "--max-microsat-unit-len", type=int, default=5, help="Maximum motif length.")
    scan_parser.add_argument("-p", "--homopolymer-only", action="store_true", help="Restrict scanning to homopolymers.")
    scan_parser.set_defaults(handler=_run_scan)

    msi_parser = subparsers.add_parser("msi", help="Score paired tumor/normal BAMs against loci.")
    msi_parser.add_argument("-d", "--loci", required=True, help="Microsatellite loci file from the scan step.")
    msi_parser.add_argument("-n", "--normal", required=True, help="Normal sample BAM.")
    msi_parser.add_argument("-t", "--tumor", required=True, help="Tumor sample BAM.")
    msi_parser.add_argument("-o", "--output", required=True, help="Output prefix.")
    msi_parser.add_argument("-e", "--bed", help="Optional BED file restricting loci.")
    msi_parser.add_argument("-f", "--fdr", type=float, default=0.05, help="FDR threshold for unstable loci.")
    msi_parser.add_argument("-c", "--coverage-threshold", type=int, default=20, help="Minimum coverage in both samples.")
    msi_parser.add_argument("-z", "--normalize-coverage", action="store_true", help="Downscale paired histograms to matched coverage.")
    msi_parser.add_argument("-r", "--region", help="Optional region filter in chr[:start-end] format.")
    msi_parser.add_argument("-l", "--minimum-sites", type=int, default=15, help="Minimum interrogated loci required for a confident score.")
    msi_parser.add_argument("-p", "--proper-pairs", action="store_true", help="Require proper pairing when reads are paired.")
    msi_parser.add_argument("-m", "--min-mapq", type=int, default=0, help="Minimum mapping quality.")
    msi_parser.add_argument("-q", "--min-anchor", type=int, default=2, help="Minimum aligned reference bases flanking the locus.")
    msi_parser.add_argument("-s", "--include-duplicates", action="store_true", help="Include duplicate-marked reads.")
    msi_parser.add_argument("-w", "--include-secondary", action="store_true", help="Include secondary alignments.")
    msi_parser.add_argument("-u", "--include-supplementary", action="store_true", help="Include supplementary alignments.")
    msi_parser.add_argument("-b", "--threads", type=int, default=1, help="Reserved for future parallel locus batching.")
    msi_parser.add_argument("-x", "--include-clipped", action="store_true", help="Include soft/hard clipped reads.")
    msi_parser.add_argument("-y", "--include-qcfail", action="store_true", help="Include vendor QC-failed reads.")
    msi_parser.set_defaults(handler=_run_msi)
    return parser


def _run_scan(args: argparse.Namespace) -> int:
    loci = list(
        scan_reference(
            args.reference,
            min_homopolymer=args.min_homopolymer,
            context_len=args.context_len,
            max_homopolymer=args.max_homopolymer,
            max_microsat_unit_len=args.max_microsat_unit_len,
            min_repeat_times=args.min_repeat_times,
            homopolymer_only=args.homopolymer_only,
        )
    )
    write_scan_output(loci, args.output)
    return 0


def _run_msi(args: argparse.Namespace) -> int:
    filters = ReadFilters(
        min_mapq=args.min_mapq,
        min_anchor=args.min_anchor,
        require_proper_pair=args.proper_pairs,
        skip_duplicates=not args.include_duplicates,
        skip_secondary=not args.include_secondary,
        skip_supplementary=not args.include_supplementary,
        skip_qcfail=not args.include_qcfail,
        skip_clipped=not args.include_clipped,
    )
    result = score_pair(
        args.loci,
        args.normal,
        args.tumor,
        bed_path=args.bed,
        fdr=args.fdr,
        coverage_threshold=args.coverage_threshold,
        normalize_coverage=args.normalize_coverage,
        region=args.region,
        threads=args.threads,
        filters=filters,
        minimum_sites=args.minimum_sites,
    )
    write_msi_outputs(result, args.output, emit_json=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.handler(args)
