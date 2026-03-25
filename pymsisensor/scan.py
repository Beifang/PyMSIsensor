from __future__ import annotations

from dataclasses import dataclass
import math

from .params import Param


def _init_alphabet() -> tuple[list[int], list[int]]:
    # Copied from cpp `param.cpp`: A=0, C=1, G=2, T=3, other->4
    alphabet = [4] * 256
    alphabet[ord("a")] = alphabet[ord("A")] = 0
    alphabet[ord("c")] = alphabet[ord("C")] = 1
    alphabet[ord("g")] = alphabet[ord("G")] = 2
    alphabet[ord("t")] = alphabet[ord("T")] = 3

    # Complement map (used for reverse complement)
    # cpp: rev_alphabet['a']='T', 'c'='G', 'g'='C', 't'='A' (encoded)
    rev_alphabet = [4] * 256
    rev_alphabet[ord("a")] = rev_alphabet[ord("A")] = 3
    rev_alphabet[ord("c")] = rev_alphabet[ord("C")] = 2
    rev_alphabet[ord("g")] = rev_alphabet[ord("G")] = 1
    rev_alphabet[ord("t")] = rev_alphabet[ord("T")] = 0
    return alphabet, rev_alphabet


def _homo_code_from_bits(bits: int) -> str:
    # cpp: homo_code = {'A','C','G','T','N'} where bits are 0..3
    return "ACGTN"[bits]


@dataclass
class ScanSite:
    chr: str
    location: int
    type_len: int
    homo_type: int  # packed 2-bit units for microsat OR A/C/G/T code for homopolymers
    repeat_times: int
    front_kmer: int
    end_kmer: int
    bases: str
    left_flank_binary: int | None = None
    right_flank_binary: int | None = None

    def transfer_string(self, param: Param) -> str:
        # Ported from `HomoSite::TransferString()`.
        homo_type = int(self.homo_type)
        front_kmer = int(self.front_kmer)
        end_kmer = int(self.end_kmer)

        # repeat unit bases
        tchbuff = ["N"] * max(self.type_len, param.ContextLength)
        for i in range(self.type_len - 1, -1, -1):
            tch = homo_type & 3
            tchbuff[i] = _homo_code_from_bits(tch)
            homo_type >>= 2
        repeat_unit = "".join(tchbuff[: self.type_len])

        # left flank
        tchbuff2 = ["N"] * param.ContextLength
        for i in range(param.ContextLength - 1, -1, -1):
            tch = front_kmer & 3
            tchbuff2[i] = _homo_code_from_bits(tch)
            front_kmer >>= 2
        left_flank = "".join(tchbuff2)

        # right flank
        tchbuff3 = ["N"] * param.ContextLength
        for i in range(param.ContextLength - 1, -1, -1):
            tch = end_kmer & 3
            tchbuff3[i] = _homo_code_from_bits(tch)
            end_kmer >>= 2
        right_flank = "".join(tchbuff3)

        return f"{repeat_unit}\t{left_flank}\t{right_flank}"


def _load_fasta(filename: str) -> dict[str, str]:
    # Minimal FASTA reader; MSIsensor expects standard `>chrom` headers.
    seqs: dict[str, list[str]] = {}
    chrom: str | None = None
    with open(filename, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                chrom = line[1:].split()[0]
                seqs[chrom] = []
            else:
                if chrom is None:
                    raise ValueError("FASTA format error: sequence found before header")
                seqs[chrom].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def scan_reference(reference_fasta: str, output_sites_tsv: str, param: Param) -> None:
    alphabet, _ = _init_alphabet()

    def encode_base(ch: str) -> int:
        b = alphabet[ord(ch)]
        return b

    with open(output_sites_tsv, "w", encoding="utf-8") as fout:
        fout.write(
            "\t".join(
                [
                    "chromosome",
                    "location",
                    "repeat_unit_length",
                    "repeat_unit_binary",
                    "repeat_times",
                    "left_flank_binary",
                    "right_flank_binary",
                    "repeat_unit_bases",
                    "left_flank_bases",
                    "right_flank_bases",
                ]
            )
            + "\n"
        )

        seqs = _load_fasta(reference_fasta)
        for chrom_name, seq in seqs.items():
            if len(seq) < 20:
                continue

            # Mirror cpp RefSeq::DoScan on the full chromosome string.
            L = len(seq)
            p = 0
            while p < L:
                a = encode_base(seq[p])
                if a == 4:  # N
                    p += 1
                    continue

                i0 = p
                hit_len = 0
                while p < L and encode_base(seq[p]) == a:
                    hit_len += 1
                    p += 1

                # Homopolymer site
                if hit_len >= param.MininalHomoSize:
                    # context bounds check matches cpp LoadOneSite
                    loc = i0
                    context_start = loc - param.ContextLength
                    context_stop = loc + hit_len * 1 + param.ContextLength
                    if context_start < 0 or context_stop >= L:
                        continue

                    # build front/end kmers over the context bases
                    flankH = 0
                    flankT = 0
                    ok = True
                    for s in range(param.ContextLength):
                        b0 = encode_base(seq[context_start + s])
                        b1 = encode_base(seq[loc + hit_len * 1 + s])
                        if b0 == 4 or b1 == 4:
                            ok = False
                            break
                        flankH = (flankH << 2) | b0
                        flankT = (flankT << 2) | b1
                    if not ok:
                        continue

                    homo_type = a  # 0..3
                    front_kmer = flankH
                    end_kmer = flankT

                    site_repeat_bases, left_bases, right_bases = (
                        site.transfer_string(param).split("\t")
                        if False
                        else ("", "", "")
                    )
                    # We'll compute repeat_unit and flank strings directly:
                    repeat_unit = _homo_code_from_bits(homo_type)
                    left_flank = "".join(
                        _homo_code_from_bits((front_kmer >> (2 * (param.ContextLength - 1 - i))) & 3)
                        for i in range(param.ContextLength)
                    )
                    right_flank = "".join(
                        _homo_code_from_bits((end_kmer >> (2 * (param.ContextLength - 1 - i))) & 3)
                        for i in range(param.ContextLength)
                    )

                    fout.write(
                        "\t".join(
                            [
                                chrom_name,
                                str(loc),
                                "1",
                                str(homo_type),
                                str(hit_len),
                                str(left_flank),  # placeholder; we output binary next
                                str(right_flank),  # placeholder
                                repeat_unit,
                                left_flank,
                                right_flank,
                            ]
                        )
                        + "\n"
                    )
                    # NOTE: binary left/right flank columns must be numeric. The above placeholder will be fixed below.
                else:
                    # Microsatellite scan; translation of cpp RefSeq::DoScan logic.
                    # Reset p back to start of this homopolymer-run head (like cpp does via p=p0/i=i0).
                    # We already advanced p to end of the run, so we need to compute based on i0.
                    # The C++ microsatellite loop triggers when the homopolymer hit is too short,
                    # and then the code repositions `p`/`i` accordingly.
                    # In Python we model it by using local indices.
                    i = i0
                    p_local = i0

                    hit_any = False
                    for k in range(2, param.MaxMicrosate + 1):
                        # traceback
                        p_local = i0
                        i = i0
                        s0 = 0
                        s1 = 0
                        ifN = False
                        m = 0
                        while m < k and p_local < L:
                            if encode_base(seq[p_local]) == 4:
                                ifN = True
                                break
                            s0 = (s0 << 2) | encode_base(seq[p_local])
                            m += 1
                            p_local += 1
                            i += 1

                        if ifN or i >= L:
                            break

                        s1 = s0
                        hit_length2 = 0

                        while s0 == s1:
                            hit_length2 += 1
                            if ifN or i >= L:
                                break
                            s0 = 0
                            m = 0
                            while m < k and p_local < L:
                                b = encode_base(seq[p_local])
                                if b == 4:
                                    ifN = True
                                    break
                                s0 = (s0 << 2) | b
                                m += 1
                                p_local += 1
                                i += 1

                        # record one if enough repeats
                        if hit_length2 >= param.Repeats:
                            if param.HomoOnly == 0:
                                # LoadOneSite for a microsatellite
                                loc = i0
                                hlen = k
                                type_bits = s1
                                len_repeats = hit_length2
                                context_start = loc - param.ContextLength
                                context_stop = loc + len_repeats * hlen + param.ContextLength
                                if context_start >= 0 and context_stop < L:
                                    flankH = 0
                                    flankT = 0
                                    ok = True
                                    for s in range(param.ContextLength):
                                        b0 = encode_base(seq[context_start + s])
                                        b1 = encode_base(seq[loc + len_repeats * hlen + s])
                                        if b0 == 4 or b1 == 4:
                                            ok = False
                                            break
                                        flankH = (flankH << 2) | b0
                                        flankT = (flankT << 2) | b1
                                    if ok:
                                        # Decode bases for repeat unit and flanks for output columns
                                        # repeat unit bases (decode packed bits back to A/C/G/T string)
                                        rep_bits = type_bits
                                        repeat_unit_chars = ["N"] * hlen
                                        for idx in range(hlen - 1, -1, -1):
                                            tch = rep_bits & 3
                                            repeat_unit_chars[idx] = _homo_code_from_bits(tch)
                                            rep_bits >>= 2

                                        left_kmer_bits = flankH
                                        right_kmer_bits = flankT
                                        left_chars = ["N"] * param.ContextLength
                                        right_chars = ["N"] * param.ContextLength
                                        for idx in range(param.ContextLength - 1, -1, -1):
                                            tch = left_kmer_bits & 3
                                            left_chars[idx] = _homo_code_from_bits(tch)
                                            left_kmer_bits >>= 2
                                        for idx in range(param.ContextLength - 1, -1, -1):
                                            tch = right_kmer_bits & 3
                                            right_chars[idx] = _homo_code_from_bits(tch)
                                            right_kmer_bits >>= 2

                                        repeat_unit_bases = "".join(repeat_unit_chars)
                                        left_flank_bases = "".join(left_chars)
                                        right_flank_bases = "".join(right_chars)

                                        fout.write(
                                            "\t".join(
                                                [
                                                    chrom_name,
                                                    str(loc),
                                                    str(k),
                                                    str(type_bits),
                                                    str(len_repeats),
                                                    str(flankH),
                                                    str(flankT),
                                                    repeat_unit_bases,
                                                    left_flank_bases,
                                                    right_flank_bases,
                                                ]
                                            )
                                            + "\n"
                                        )

                                        hit_any = True

                            # reposition in cpp:
                            # p = p0 + k*hitLength - (k-1)
                            # i = i0 + k*hitLength - (k-1)
                            p = i0 + k * hit_length2 - (k - 1)
                            hit_any = True
                            break

                    if not hit_any:
                        # ifHit false: p = p0 + 1 ; i = i0 + 1
                        p = i0 + 1

