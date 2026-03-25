from __future__ import annotations

import argparse

from .params import Param
from .refseq_scan import scan_reference
from .msi import msi_paired, msi_tumor_only


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="msisensor", add_help=True)
    sub = parser.add_subparsers(dest="command", required=True)

    scan = sub.add_parser("scan", help="scan homopolymers and microsatellites")
    scan.add_argument("-d", required=True, help="reference genome FASTA (*.fasta)")
    scan.add_argument("-o", required=True, help="output homopolymer and microsatellites file")
    scan.add_argument("-l", type=int, default=5, help="minimal homopolymer size, default=5")
    scan.add_argument("-c", type=int, default=5, help="context length, default=5")
    scan.add_argument("-m", type=int, default=50, help="maximal homopolymer size, default=50")
    scan.add_argument("-s", type=int, default=5, help="maximal microsatellite repeat unit length, default=5")
    scan.add_argument("-r", type=int, default=3, help="minimal repeat times of microsatellite, default=3")
    scan.add_argument("-p", type=int, default=0, help="output homopolymer only: 0 no, 1 yes, default=0")
    scan.set_defaults(func=_cmd_scan)

    msi = sub.add_parser("msi", help="MSI scoring")
    msi.add_argument("-d", required=True, help="homopolymer and microsatellites file")
    msi.add_argument("-n", default="", help="normal bam file (paired mode)")
    msi.add_argument("-t", required=True, help="tumor bam file")
    msi.add_argument("-o", required=True, help="output distribution prefix")
    msi.add_argument("-e", default="", help="bed file (optional)")
    msi.add_argument("-f", type=float, default=0.05, help="FDR threshold for somatic sites, default=0.05")
    msi.add_argument("-c", type=int, default=20, help="coverage threshold, WXS:20; WGS:15; default=20")
    msi.add_argument("-z", type=int, default=0, help="coverage normalization: 0 no; 1 yes; default=0")
    msi.add_argument("-r", default="", help="choose one region, format: 1:10000000-20000000")
    msi.add_argument("-l", type=int, default=5, help="minimal homopolymer size for read genotyping, default=5")
    msi.add_argument("-p", type=int, default=10, help="minimal homopolymer size for distribution analysis, default=10")
    msi.add_argument("-m", type=int, default=50, help="maximal homopolymer size for distribution analysis, default=50")
    msi.add_argument("-q", type=int, default=3, help="minimal microsatellite size, default=3")
    msi.add_argument("-s", type=int, default=5, help="minimal microsatellite size for distribution analysis, default=5")
    msi.add_argument("-w", type=int, default=40, help="maximal microsatellite size for distribution analysis, default=40")
    msi.add_argument("-u", type=int, default=500, help="span size around window (unused in C++ v0.6), default=500")
    msi.add_argument("-b", type=int, default=1, help="threads number for parallel computing, default=1")
    msi.add_argument("-x", type=int, default=0, help="output homopolymer only: 0 no; 1 yes, default=0")
    msi.add_argument("-y", type=int, default=0, help="output microsatellite only: 0 no; 1 yes, default=0")
    msi.set_defaults(func=_cmd_msi)

    return parser


def _cmd_scan(args: argparse.Namespace) -> None:
    param = Param()
    param.MininalHomoSize = args.l
    param.ContextLength = args.c
    param.MaxHomoSize = args.m
    param.MaxMicrosate = args.s
    param.Repeats = args.r
    param.HomoOnly = args.p

    scan_reference(args.d, args.o, param)


def _cmd_msi(args: argparse.Namespace) -> None:
    param = Param()
    param.fdrThreshold = args.f
    param.covCutoff = args.c
    param.Normalization = args.z

    param.MininalHomoSize = args.l
    param.MininalHomoForDis = args.p
    param.MaxHomoSize = args.m

    param.MinMicrosate = args.q
    param.MinMicrosateForDis = args.s
    param.MaxMicrosateForDis = args.w

    # args.u is `DisSpan` in C++; unused in the current code.
    param.numberThreads = args.b

    param.HomoOnly = args.x
    param.MicrosateOnly = args.y

    bed = args.e or None
    region = args.r or None

    if args.n:
        msi_paired(
            sites_list_tsv=args.d,
            normal_bam=args.n,
            tumor_bam=args.t,
            output_prefix=args.o,
            bed_file=bed,
            region=region,
            param=param,
        )
    else:
        msi_tumor_only(
            sites_list_tsv=args.d,
            tumor_bam=args.t,
            output_prefix=args.o,
            bed_file=bed,
            region=region,
            param=param,
        )


def main(argv: list[str] | None = None) -> None:
    parser = _build_parser()
    args = parser.parse_args(argv)
    args.func(args)

