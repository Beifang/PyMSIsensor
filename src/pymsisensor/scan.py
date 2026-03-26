"""Reference FASTA scanning to derive microsatellite loci."""

from __future__ import annotations

from collections.abc import Iterable, Iterator

from .models import Locus

_BINARY_ENCODING = {
    "A": "00",
    "C": "01",
    "G": "10",
    "T": "11",
}


def encode_bases(sequence: str) -> str:
    """Encode a nucleotide string as a simple two-bit representation."""

    return "".join(_BINARY_ENCODING.get(base, "00") for base in sequence.upper())


def _iter_fasta(path: str) -> Iterator[tuple[str, str]]:
    name: str | None = None
    chunks: list[str] = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
                continue
            chunks.append(line)
    if name is not None:
        yield name, "".join(chunks).upper()


def _repeat_count(sequence: str, start: int, motif: str) -> int:
    count = 0
    motif_length = len(motif)
    while sequence[start + count * motif_length : start + (count + 1) * motif_length] == motif:
        count += 1
    return count


def _find_best_repeat(
    sequence: str,
    start: int,
    *,
    min_homopolymer: int,
    max_homopolymer: int,
    max_microsat_unit_len: int,
    min_repeat_times: int,
    homopolymer_only: bool,
) -> tuple[str, int] | None:
    best: tuple[int, int, str, int] | None = None
    max_unit = 1 if homopolymer_only else max_microsat_unit_len
    for unit_length in range(1, max_unit + 1):
        motif = sequence[start : start + unit_length]
        if len(motif) != unit_length or "N" in motif:
            continue
        count = _repeat_count(sequence, start, motif)
        minimum_count = min_homopolymer if unit_length == 1 else min_repeat_times
        if count < minimum_count:
            continue
        if unit_length == 1 and count > max_homopolymer:
            continue
        span = unit_length * count
        candidate = (span, -unit_length, motif, count)
        if best is None or candidate > best:
            best = candidate
    if best is None:
        return None
    return best[2], best[3]


def scan_reference(
    fasta_path: str,
    *,
    min_homopolymer: int = 5,
    context_len: int = 5,
    max_homopolymer: int = 50,
    max_microsat_unit_len: int = 5,
    min_repeat_times: int = 5,
    homopolymer_only: bool = False,
) -> Iterable[Locus]:
    """Yield microsatellite loci found in ``fasta_path``."""

    for chromosome, sequence in _iter_fasta(fasta_path):
        index = 0
        while index < len(sequence):
            repeat = _find_best_repeat(
                sequence,
                index,
                min_homopolymer=min_homopolymer,
                max_homopolymer=max_homopolymer,
                max_microsat_unit_len=max_microsat_unit_len,
                min_repeat_times=min_repeat_times,
                homopolymer_only=homopolymer_only,
            )
            if repeat is None:
                index += 1
                continue
            motif, repeat_times = repeat
            repeat_end = index + len(motif) * repeat_times
            left_flank = sequence[max(0, index - context_len) : index]
            right_flank = sequence[repeat_end : repeat_end + context_len]
            yield Locus(
                chromosome=chromosome,
                location=index + 1,
                left_flank=left_flank,
                repeat_unit_binary=encode_bases(motif),
                repeat_unit_bases=motif,
                repeat_times=repeat_times,
                right_flank=right_flank,
                start=index,
                end=repeat_end,
            )
            index = repeat_end
