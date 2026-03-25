from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable

from .chi import x2_between_two, chisqr  # noqa: F401  (chisqr kept for parity)
from .params import Param
from . import chi


HOMO_ALPHABET = {"A": 0, "C": 1, "G": 2, "T": 3, "N": 4}
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def reverse_complement(seq: str) -> str:
    # Mirrors `Window::ReverseComplement()` but for ASCII bases.
    return "".join(COMPLEMENT.get(b, "N") for b in reversed(seq.upper()))


def _do_one_read(one_read: str, site: "HomoSite", param: Param) -> int:
    # Ported from `Window::DoOneRead()`.
    start_pos = 0
    count = 0
    fbases = site.fbases
    bases = site.bases
    ebases = site.ebases
    # Fast path: missing required anchors
    if fbases not in one_read:
        return 0

    while True:
        start_pos = one_read.find(fbases, start_pos)
        if start_pos == -1:
            break
        count = 0
        tstart0 = start_pos + len(fbases)
        tstart = tstart0
        while True:
            t = one_read.find(bases, tstart)
            if t == -1:
                break
            if t == tstart0:
                count += 1
                tstart += len(bases)
                tstart0 = tstart
                continue
            break

        # if get one
        is_homo = site.type_len == 1
        if (is_homo and count >= param.MininalHomoSize) or ((not is_homo) and count >= param.MinMicrosate):
            tstart = tstart0
            t = one_read.find(ebases, tstart0)
            if t != -1 and t == tstart0:
                return count

        start_pos += 1

    return 0


@dataclass
class HomoSite:
    type_len: int
    length: int  # repeat_times from reference
    front_kmer: int
    end_kmer: int

    chr: str
    location: int

    # readable anchors / repeat unit bases
    bases: str
    fbases: str
    ebases: str

    lowcut: int
    highcut: int

    # distributions: [bamIndex][repeatCountIndex] where repeatCountIndex = tCount-1
    normal_dis: list[list[int]] | None = None
    tumor_dis: list[list[int]] | None = None

    # genotype/somatic computed values
    dif: float = 0.0
    p_value: float = 0.0
    comentropy: float = 0.0

    somatic: bool = False
    with_genotype: bool = False
    genotype: tuple[int, int] = (-2, -2)

    def init_dis(self, total_bam_pairs: int, total_bam_tumors: int, param: Param, paired: bool) -> None:
        # Matches `HomoSite::InitialDis()` / `InitialTumorDis()`.
        if paired:
            self.normal_dis = [[0 for _ in range(param.s_dispots)] for _ in range(total_bam_pairs)]
            self.tumor_dis = [[0 for _ in range(param.s_dispots)] for _ in range(total_bam_pairs)]
        else:
            self.tumor_dis = [[0 for _ in range(param.s_dispots)] for _ in range(total_bam_tumors)]
            self.normal_dis = None

    def clear_dis(self) -> None:
        self.normal_dis = None
        self.tumor_dis = None

    @staticmethod
    def _distance_between_two(first_original: list[int], second_original: list[int], param: Param) -> float:
        # Ported from `HomoSite::DistanceBetweenTwo()`.
        small = 1e-10
        dispots = param.s_dispots

        sum_first = float(sum(first_original))
        sum_second = float(sum(second_original))

        if sum_first == 0.0 or sum_second == 0.0:
            return 0.0

        first_norm = [0.0] * (dispots + 2)
        second_norm = [0.0] * (dispots + 2)
        for i in range(dispots):
            if first_original[i] >= 1:
                first_norm[i] = first_original[i] / sum_first
            if second_original[i] >= 1:
                second_norm[i] = second_original[i] / sum_second

        first_norm[dispots] = 0.0
        second_norm[dispots] = 0.0

        minv = [0.0] * (dispots + 2)
        maxv = [0.0] * (dispots + 2)
        for i in range(dispots + 1):
            if first_norm[i] <= second_norm[i]:
                minv[i] = first_norm[i]
                maxv[i] = second_norm[i]
            else:
                minv[i] = second_norm[i]
                maxv[i] = first_norm[i]
            if minv[i] < small:
                minv[i] = 0.0
            if maxv[i] < small:
                maxv[i] = 0.0

        area_min = 0.0
        area_max = 0.0
        for i in range(dispots):
            area_min += (minv[i] + minv[i + 1])
            area_max += (maxv[i] + maxv[i + 1])

        if area_max <= 0.0:
            return 0.0
        return (area_max - area_min) / area_max

    @staticmethod
    def _comentropy(tumor_dis: list[int], param: Param) -> float:
        # Ported from `HomoSite::Comentropy()`.
        dispots = param.s_dispots
        # Note: C++ mutates small tumorDis[i] < 3 => 0. We'll match behavior.
        counts = [int(v) for v in tumor_dis[:dispots]]
        counts = [0 if v < 3 else v for v in counts]

        total = float(sum(counts))
        if total == 0.0:
            return 0.0

        n_nonzero = 0.0
        entropy = 0.0
        for v in counts:
            if v != 0:
                n_nonzero += 1.0
                p = float(v) / total
                entropy -= p * math.log(p)
        if n_nonzero != 0.0:
            entropy /= n_nonzero
        return float(entropy)

    def compute_genotype(self, normal_read_count: list[int], param: Param) -> None:
        # Ported from `HomoSite::ComputeGenotype()`.
        offset = 1
        coverage_cutoff = param.covCutoff
        dispots = param.s_dispots

        coverage_sum = 0
        first = 0
        for i in range(dispots):
            coverage_sum += normal_read_count[i]
            if normal_read_count[i] > normal_read_count[first]:
                first = i

        if coverage_sum < coverage_cutoff:
            self.genotype = (-1, -1)
            self.with_genotype = False
            return

        if first == 0:
            second = 1
        else:
            second = 0

        for i in range(dispots):
            if i == first:
                continue
            if normal_read_count[i] > normal_read_count[second]:
                second = i

        first_ratio = float(normal_read_count[first]) / float(coverage_sum)
        second_ratio = float(normal_read_count[second]) / float(coverage_sum)

        if first_ratio > 0.7:
            self.genotype = (first + offset, first + offset)
            self.with_genotype = True
        elif first_ratio > 0.3 and second_ratio < first_ratio * 0.66:
            self.genotype = (first + offset, first + offset)
            self.with_genotype = True
        elif first_ratio > 0.3 and second_ratio >= first_ratio * 0.66:
            self.genotype = (first + offset, second + offset)
            self.with_genotype = True
        else:
            self.with_genotype = False

    def dis_genotyping(self, bam_index: int, param: Param, sample: "Sample", paired: bool) -> None:
        # Matches `HomoSite::DisGenotyping()` for paired tumor-normal.
        assert paired
        assert self.normal_dis is not None and self.tumor_dis is not None
        dispots = param.s_dispots

        sample.number_of_total_sites += 1

        normal_cov = 0
        tumor_cov = 0
        for j in range(len(self.normal_dis)):
            for k in range(dispots):
                normal_cov += self.normal_dis[j][k]
                tumor_cov += self.tumor_dis[j][k]

        normal_with_suf_cov = normal_cov >= param.covCutoff
        with_suf_cov = False

        if normal_with_suf_cov and (tumor_cov >= param.covCutoff):
            with_suf_cov = True
            self.dif = self._distance_between_two(self.normal_dis[0], self.tumor_dis[0], param)
            self.p_value = x2_between_two(self.normal_dis[0], self.tumor_dis[0], param)
        else:
            self.dif = -1.0
            self.p_value = 1.0

        self.compute_genotype(self.normal_dis[0], param)

        if with_suf_cov:
            sample.number_of_data_points += 1

        report_germline = self.with_genotype
        report_somatic = with_suf_cov

        if report_somatic:
            # Candidate; final somatic decision happens in FDR step.
            sample.total_somatic_sites.append(
                SomaticSite(
                    chr=self.chr,
                    location=self.location,
                    length=self.length,
                    fbases=self.fbases,
                    bases=self.bases,
                    ebases=self.ebases,
                    diff=self.dif,
                    p_value=self.p_value,
                )
            )

        if report_germline:
            sample.output_germline.write(
                f"{self.chr}\t{self.location}\t{self.fbases}\t{self.length}\t{self.bases}\t{self.ebases}\t{self.genotype[0]}|{self.genotype[1]}\n"
            )

    def dis_tumor_somatic(self, sample: "Sample", param: Param, tumor_bam_index: int = 0) -> None:
        # Matches `HomoSite::DisTumorSomatic()` for tumor-only.
        sample.number_of_total_sites += 1
        assert self.tumor_dis is not None

        tumor_cov = sum(sum(bam) for bam in self.tumor_dis)

        if tumor_cov >= param.covCutoff:
            with_suf_cov = True
            self.comentropy = self._comentropy(self.tumor_dis[0], param)
        else:
            with_suf_cov = False
            self.comentropy = 0.0

        report_somatic = with_suf_cov and (self.comentropy >= param.comentropyThreshold)
        if report_somatic:
            sample.number_of_msi_data_points += 1
            sample.output_somatic.write(
                f"{self.chr}\t{self.location}\t{self.fbases}\t{self.length}\t{self.bases}\t{self.ebases}\t{self.comentropy:.6f}\n"
            )

        if with_suf_cov:
            sample.number_of_data_points += 1


@dataclass
class SomaticSite:
    chr: str
    location: int
    length: int
    bases: str
    fbases: str
    ebases: str
    diff: float
    p_value: float
    FDR: float = 1.0
    rank: int = 1
    somatic: bool = False

    def __lt__(self, rhs: "SomaticSite") -> bool:
        return self.p_value < rhs.p_value


class Sample:
    def __init__(self, output_prefix: str) -> None:
        self.output_prefix = output_prefix

        self.output = None
        self.output_somatic = None
        self.output_germline = None
        self.output_distribution = None

        self.number_of_total_sites = 0
        self.number_of_data_points = 0
        self.number_of_msi_data_points = 0

        self.total_somatic_sites: list[SomaticSite] = []

    def init_output_paired(self) -> None:
        self.output = open(self.output_prefix, "w", encoding="utf-8")
        self.output_somatic = open(f"{self.output_prefix}_somatic", "w", encoding="utf-8")
        self.output_germline = open(f"{self.output_prefix}_germline", "w", encoding="utf-8")
        self.output_distribution = open(f"{self.output_prefix}_dis", "w", encoding="utf-8")

    def init_output_tumor_only(self) -> None:
        self.output = open(self.output_prefix, "w", encoding="utf-8")
        self.output_somatic = open(f"{self.output_prefix}_somatic", "w", encoding="utf-8")
        self.output_distribution = open(f"{self.output_prefix}_dis", "w", encoding="utf-8")

    def pour_out_msi_score(self) -> None:
        assert self.output is not None
        self.output.write("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n")
        if self.number_of_data_points != 0:
            percent = (self.number_of_msi_data_points / float(self.number_of_data_points)) * 100.0
            self.output.write(
                f"{self.number_of_data_points}\t{self.number_of_msi_data_points}\t{percent:.2f}\n"
            )
        else:
            self.output.write(f"{self.number_of_data_points}\t{self.number_of_msi_data_points}\t0.00\n")

    def close(self) -> None:
        for f in [self.output, self.output_somatic, self.output_germline, self.output_distribution]:
            if f is not None:
                f.close()

    def calculate_fdr(self, param: Param) -> None:
        # Matches `Sample::calculateFDR()`.
        self.total_somatic_sites.sort()
        rank = 1
        for site in self.total_somatic_sites:
            site.FDR = site.p_value * self.number_of_data_points / rank
            if site.FDR > param.fdrThreshold:
                rank += 1
                continue
            site.rank = rank
            site.somatic = True
            self.number_of_msi_data_points += 1
            rank += 1

    def pour_out_somatic_fdr(self) -> None:
        # Matches `Sample::pourOutSomaticFDR()`.
        assert self.output_somatic is not None
        for site in self.total_somatic_sites:
            if not site.somatic:
                continue
            self.output_somatic.write(
                f"{site.chr}\t{site.location}\t{site.fbases}\t{site.length}\t{site.bases}\t{site.ebases}\t{site.diff:.6f}\t{site.p_value:.6e}\t{site.FDR:.6e}\t{site.rank}\n"
            )


def _load_sites(
    sites_list_tsv: str,
    param: Param,
    region: str | None,
    bed_file: str | None,
) -> list[HomoSite]:
    # Parse optional -r region and optional bed.
    one_region = None
    if region:
        # format: chr:start-end or just chr
        chr_part, sep, coord_part = region.partition(":")
        start = -1
        end = -1
        if sep:
            coord_part = coord_part.replace(",", "")
            if "-" in coord_part:
                start_str, end_str = coord_part.split("-", 1)
                start = int(start_str)
                end = int(end_str) if end_str else -1
            else:
                start = int(coord_part)
        one_region = (chr_part, start, end)

    beds_by_chr: dict[str, list[tuple[int, int]]] = {}
    if bed_file:
        with open(bed_file, "r", encoding="utf-8") as fin:
            for line in fin:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split()
                if len(parts) < 3:
                    continue
                chr_name = parts[0]
                start = int(parts[1])
                end = int(parts[2])
                beds_by_chr.setdefault(chr_name, []).append((start, end))

    def in_region(site_chr: str, loc: int, site_len: int, repeats: int) -> bool:
        if one_region is None:
            return True
        chr_name, start, end = one_region
        if site_chr != chr_name:
            return False
        # Ported from `polyscan.cpp` condition.
        if loc < start:
            return False
        if end != -1 and (loc + site_len * repeats) > end:
            return False
        if end == -1:
            # C++ would filter out everything since (loc + ...) > -1 always true.
            return False
        return True

    sites: list[HomoSite] = []
    with open(sites_list_tsv, "r", encoding="utf-8") as fin:
        header = fin.readline()
        for line in fin:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 10:
                continue
            chr_name = parts[0]
            loc = int(parts[1])
            tsite_length = int(parts[2])
            site_binary = int(parts[3])
            repeats = int(parts[4])
            front_f = int(parts[5])
            tail_f = int(parts[6])
            bases = parts[7]
            fbases = parts[8]
            ebases = parts[9]

            # Filtering matches `polyscan.cpp::LoadHomosAndMicrosates()`.
            if tsite_length > 1 and param.HomoOnly == 1:
                continue
            if tsite_length == 1 and param.MicrosateOnly == 1:
                continue
            if tsite_length == 1 and (repeats < param.MininalHomoForDis or repeats > param.MaxHomoSize):
                continue
            if tsite_length > 1 and (repeats < param.MinMicrosateForDis or repeats > param.MaxMicrosateForDis):
                continue

            site_len = tsite_length & 255
            if one_region is not None and not in_region(chr_name, loc, site_len, repeats):
                continue

            # bed filtering (approximation of cpp logic).
            if beds_by_chr:
                if chr_name not in beds_by_chr:
                    continue
                # find first bed region that may contain loc
                ok = False
                for bstart, bend in beds_by_chr[chr_name]:
                    if (loc + site_len * repeats) < bstart:
                        continue
                    if loc > bend:
                        continue
                    # overlap by start/end condition in cpp
                    if (loc + site_len * repeats) < bstart:
                        continue
                    if loc <= bend:
                        ok = True
                        break
                if not ok:
                    continue

            lowcut = (loc - Param.MAX_READ_LENGTH) if (loc - Param.MAX_READ_LENGTH) > 0 else 0
            highcut = loc + Param.MAX_READ_LENGTH

            sites.append(
                HomoSite(
                    type_len=site_len,
                    length=repeats,
                    front_kmer=front_f,
                    end_kmer=tail_f,
                    chr=chr_name,
                    location=loc,
                    bases=bases,
                    fbases=fbases,
                    ebases=ebases,
                    lowcut=lowcut,
                    highcut=highcut,
                )
            )
    return sites


@dataclass
class Window:
    chr: str
    start: int
    end: int
    site_start_idx: int
    site_end_idx: int


def _split_windows(sites: list[HomoSite], param: Param) -> list[Window]:
    if not sites:
        return []

    windows: list[Window] = []
    first = sites[0]
    current_start = first.location
    current_chr = first.chr
    site_start_idx = 0

    for i in range(1, len(sites)):
        s = sites[i]
        if s.chr == current_chr and (s.location - current_start) < param.windowSize:
            continue
        prev = sites[i - 1]
        win_start = current_start - Param.MAX_SPAN_SIZE
        if win_start < 0:
            win_start = 0
        win_end = prev.location + Param.MAX_SPAN_SIZE
        windows.append(
            Window(
                chr=current_chr,
                start=win_start,
                end=win_end,
                site_start_idx=site_start_idx,
                site_end_idx=i - 1,
            )
        )
        # new window
        current_start = s.location
        current_chr = s.chr
        site_start_idx = i

    last = sites[-1]
    win_start = current_start - Param.MAX_SPAN_SIZE
    if win_start < 0:
        win_start = 0
    win_end = last.location + Param.MAX_SPAN_SIZE
    windows.append(
        Window(
            chr=current_chr,
            start=win_start,
            end=win_end,
            site_start_idx=site_start_idx,
            site_end_idx=len(sites) - 1,
        )
    )
    return windows


def _fetch_reads(pysam_alignment_file, contig: str, start: int, end: int) -> list[tuple[str, int | None, bool]]:
    # Returns tuples: (seq, ref_start, is_mapped)
    reads = []
    for aln in pysam_alignment_file.fetch(contig, start, end):
        seq = aln.query_sequence or ""
        if not seq:
            continue
        if aln.is_unmapped:
            reads.append((seq, None, False))
        else:
            reads.append((seq, int(aln.reference_start), True))
    return reads


def msi_paired(
    sites_list_tsv: str,
    normal_bam: str,
    tumor_bam: str,
    output_prefix: str,
    bed_file: str | None,
    region: str | None,
    param: Param,
) -> None:
    import pysam  # local import to allow scan-only usage without pysam installed

    sites = _load_sites(sites_list_tsv, param=param, region=region, bed_file=bed_file)
    windows = _split_windows(sites, param)

    sample = Sample(output_prefix)
    sample.init_output_paired()

    # one bam pair in this port (matches how msisensor loads)
    bam_pairs = [(normal_bam, tumor_bam)]

    for win in windows:
        # init distributions for sites in this window
        for idx in range(win.site_start_idx, win.site_end_idx + 1):
            sites[idx].init_dis(total_bam_pairs=len(bam_pairs), total_bam_tumors=1, param=param, paired=True)

        # fetch reads once per bam per window
        reads_normal = _fetch_reads(pysam.AlignmentFile(normal_bam, "rb"), win.chr, win.start, win.end)
        reads_tumor = _fetch_reads(pysam.AlignmentFile(tumor_bam, "rb"), win.chr, win.start, win.end)

        for idx in range(win.site_start_idx, win.site_end_idx + 1):
            site = sites[idx]
            assert site.normal_dis is not None and site.tumor_dis is not None

            # scan normal
            for seq, ref_start, is_mapped in reads_normal:
                if is_mapped:
                    assert ref_start is not None
                    if ref_start < site.lowcut or ref_start > site.highcut:
                        continue
                t_count = _do_one_read(seq, site, param)
                if 0 < t_count < param.s_dispots:
                    site.normal_dis[0][t_count - 1] += 1
                else:
                    if is_mapped:
                        continue
                    rc = reverse_complement(seq)
                    t_count = _do_one_read(rc, site, param)
                    if 0 < t_count < param.s_dispots:
                        site.normal_dis[0][t_count - 1] += 1

            # scan tumor
            for seq, ref_start, is_mapped in reads_tumor:
                if is_mapped:
                    assert ref_start is not None
                    if ref_start < site.lowcut or ref_start > site.highcut:
                        continue
                t_count = _do_one_read(seq, site, param)
                if 0 < t_count < param.s_dispots:
                    site.tumor_dis[0][t_count - 1] += 1
                else:
                    if is_mapped:
                        continue
                    rc = reverse_complement(seq)
                    t_count = _do_one_read(rc, site, param)
                    if 0 < t_count < param.s_dispots:
                        site.tumor_dis[0][t_count - 1] += 1

        # genotype + distribution output
        for idx in range(win.site_start_idx, win.site_end_idx + 1):
            site = sites[idx]
            site.dis_genotyping(bam_index=0, param=param, sample=sample, paired=True)

        for idx in range(win.site_start_idx, win.site_end_idx + 1):
            site = sites[idx]
            # distribution output matches `HomoSite::PouroutDis()`.
            assert site.normal_dis is not None and site.tumor_dis is not None
            sample.output_distribution.write(
                f"{site.chr} {site.location} {site.fbases} {site.length}[{site.bases}] {site.ebases}\n"
            )
            sample.output_distribution.write("N: ")
            for k in range(param.s_dispots):
                sample.output_distribution.write(f"{site.normal_dis[0][k]} ")
            sample.output_distribution.write("\nT: ")
            for k in range(param.s_dispots):
                sample.output_distribution.write(f"{site.tumor_dis[0][k]} ")
            sample.output_distribution.write("\n")

            site.clear_dis()

    sample.calculate_fdr(param)
    sample.pour_out_somatic_fdr()
    sample.pour_out_msi_score()
    sample.close()


def msi_tumor_only(
    sites_list_tsv: str,
    tumor_bam: str,
    output_prefix: str,
    bed_file: str | None,
    region: str | None,
    param: Param,
) -> None:
    import pysam

    sites = _load_sites(sites_list_tsv, param=param, region=region, bed_file=bed_file)
    windows = _split_windows(sites, param)

    sample = Sample(output_prefix)
    sample.init_output_tumor_only()

    tumor_bams = [tumor_bam]

    # open once
    with pysam.AlignmentFile(tumor_bam, "rb") as af:
        for win in windows:
            for idx in range(win.site_start_idx, win.site_end_idx + 1):
                sites[idx].init_dis(total_bam_pairs=0, total_bam_tumors=len(tumor_bams), param=param, paired=False)

            reads_tumor = _fetch_reads(af, win.chr, win.start, win.end)

            for idx in range(win.site_start_idx, win.site_end_idx + 1):
                site = sites[idx]
                assert site.tumor_dis is not None

                for seq, ref_start, is_mapped in reads_tumor:
                    if is_mapped:
                        assert ref_start is not None
                        if ref_start < site.lowcut or ref_start > site.highcut:
                            continue
                    t_count = _do_one_read(seq, site, param)
                    if 0 < t_count < param.s_dispots:
                        site.tumor_dis[0][t_count - 1] += 1
                    else:
                        if is_mapped:
                            continue
                        rc = reverse_complement(seq)
                        t_count = _do_one_read(rc, site, param)
                        if 0 < t_count < param.s_dispots:
                            site.tumor_dis[0][t_count - 1] += 1

            for idx in range(win.site_start_idx, win.site_end_idx + 1):
                sites[idx].dis_tumor_somatic(sample, param)

            for idx in range(win.site_start_idx, win.site_end_idx + 1):
                site = sites[idx]
                assert site.tumor_dis is not None
                sample.output_distribution.write(
                    f"{site.chr} {site.location} {site.fbases} {site.length}[{site.bases}] {site.ebases}\n"
                )
                sample.output_distribution.write("T: ")
                for k in range(param.s_dispots):
                    sample.output_distribution.write(f"{site.tumor_dis[0][k]} ")
                sample.output_distribution.write("\n")
                site.clear_dis()

    sample.pour_out_msi_score()
    sample.close()

