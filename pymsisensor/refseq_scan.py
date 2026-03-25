from __future__ import annotations

from dataclasses import dataclass

from .params import Param


def _init_alphabet() -> list[int]:
    # cpp param.cpp `alphabet`: unknown => 4; A=0,C=1,G=2,T=3
    alphabet = [4] * 256
    alphabet[ord("a")] = alphabet[ord("A")] = 0
    alphabet[ord("c")] = alphabet[ord("C")] = 1
    alphabet[ord("g")] = alphabet[ord("G")] = 2
    alphabet[ord("t")] = alphabet[ord("T")] = 3
    return alphabet


def _decode_bits_to_bases(bits: int, units: int) -> str:
    # Matches `HomoSite::TransferString()` extraction order.
    code = "ACGTN"
    chars = ["N"] * units
    x = int(bits)
    for i in range(units - 1, -1, -1):
        chars[i] = code[x & 3]
        x >>= 2
    return "".join(chars)


def _load_fasta(filename: str) -> dict[str, str]:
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
                    raise ValueError("FASTA format error: sequence before header")
                seqs[chrom].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


@dataclass
class ScanResult:
    chr: str
    location: int
    repeat_unit_length: int
    repeat_unit_binary: int
    repeat_times: int
    left_flank_binary: int
    right_flank_binary: int

    repeat_unit_bases: str
    left_flank_bases: str
    right_flank_bases: str


def _load_one_site(
    seq: str,
    chr_name: str,
    loc: int,
    hlen: int,
    type_bits: int,
    repeat_times: int,
    param: Param,
    alphabet: list[int],
) -> ScanResult | None:
    # Ported from `RefSeq::LoadOneSite()`.
    L = len(seq)
    context_start = loc - param.ContextLength
    context_stop = loc + repeat_times * hlen + param.ContextLength
    if context_start < 0 or context_stop >= L:
        return None

    flankH = 0
    flankT = 0
    for s in range(param.ContextLength):
        b0 = alphabet[ord(seq[context_start + s])]
        b1 = alphabet[ord(seq[loc + repeat_times * hlen + s])]
        if b0 == 4 or b1 == 4:
            return None
        flankH = (flankH << 2) | b0
        flankT = (flankT << 2) | b1

    repeat_unit_bases = _decode_bits_to_bases(type_bits, hlen)
    left_flank_bases = _decode_bits_to_bases(flankH, param.ContextLength)
    right_flank_bases = _decode_bits_to_bases(flankT, param.ContextLength)

    return ScanResult(
        chr=chr_name,
        location=loc,
        repeat_unit_length=hlen,
        repeat_unit_binary=type_bits,
        repeat_times=repeat_times,
        left_flank_binary=flankH,
        right_flank_binary=flankT,
        repeat_unit_bases=repeat_unit_bases,
        left_flank_bases=left_flank_bases,
        right_flank_bases=right_flank_bases,
    )


def scan_reference(reference_fasta: str, output_sites_tsv: str, param: Param) -> None:
    alphabet = _init_alphabet()
    seqs = _load_fasta(reference_fasta)

    with open(output_sites_tsv, "w", encoding="utf-8") as fout:
        # Ported from `RefSeq::PouroutHeader()`.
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

        for chr_name, seq in seqs.items():
            if len(seq) < 20:
                continue

            L = len(seq)
            pos = 0
            while pos < L:
                temp_char = alphabet[ord(seq[pos])]
                if temp_char == 4:
                    pos += 1
                    continue

                # record loc for this homopolymer run start
                p0 = pos
                i0 = pos
                hit_len = 0
                while pos < L and alphabet[ord(seq[pos])] == temp_char:
                    hit_len += 1
                    pos += 1

                if hit_len >= param.MininalHomoSize:
                    loc = i0
                    one = _load_one_site(
                        seq=seq,
                        chr_name=chr_name,
                        loc=loc,
                        hlen=1,
                        type_bits=temp_char,
                        repeat_times=hit_len,
                        param=param,
                        alphabet=alphabet,
                    )
                    if one is not None:
                        fout.write(
                            "\t".join(
                                [
                                    one.chr,
                                    str(one.location),
                                    str(one.repeat_unit_length),
                                    str(one.repeat_unit_binary),
                                    str(one.repeat_times),
                                    str(one.left_flank_binary),
                                    str(one.right_flank_binary),
                                    one.repeat_unit_bases,
                                    one.left_flank_bases,
                                    one.right_flank_bases,
                                ]
                            )
                            + "\n"
                        )
                else:
                    # microsatellite scan when homopolymer is too short
                    ifHit = False
                    k_used = 0
                    hit_length_used = 0

                    for k in range(2, param.MaxMicrosate + 1):
                        p = p0
                        i = i0
                        s0 = 0
                        s1 = 0
                        ifN = False

                        # trace first repeat unit
                        m = 0
                        while m < k and i < L:
                            b = alphabet[ord(seq[p])]
                            if b == 4:
                                ifN = True
                                break
                            s0 = (s0 << 2) | b
                            m += 1
                            p += 1
                            i += 1

                        if ifN or i >= L:
                            break

                        s1 = s0
                        hit_length = 0

                        while s0 == s1:
                            hit_length += 1
                            if ifN or i >= L:
                                break

                            # prepare next unit
                            m = 0
                            s0 = 0
                            while m < k and i < L:
                                b = alphabet[ord(seq[p])]
                                if b == 4:
                                    ifN = True
                                    break
                                s0 = (s0 << 2) | b
                                m += 1
                                p += 1
                                i += 1

                        if hit_length >= param.Repeats:
                            if param.HomoOnly == 0:
                                one = _load_one_site(
                                    seq=seq,
                                    chr_name=chr_name,
                                    loc=i0,
                                    hlen=k,
                                    type_bits=s1,
                                    repeat_times=hit_length,
                                    param=param,
                                    alphabet=alphabet,
                                )
                                if one is not None:
                                    fout.write(
                                        "\t".join(
                                            [
                                                one.chr,
                                                str(one.location),
                                                str(one.repeat_unit_length),
                                                str(one.repeat_unit_binary),
                                                str(one.repeat_times),
                                                str(one.left_flank_binary),
                                                str(one.right_flank_binary),
                                                one.repeat_unit_bases,
                                                one.left_flank_bases,
                                                one.right_flank_bases,
                                            ]
                                        )
                                        + "\n"
                                    )

                            ifHit = True
                            k_used = k
                            hit_length_used = hit_length
                            break

                    if ifHit:
                        # Ported positioning from `RefSeq::DoScan`.
                        pos = p0 + k_used * hit_length_used - (k_used - 1)
                    else:
                        pos = p0 + 1

