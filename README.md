# msisensor

`msisensor` is a Python-first reimplementation of the paired tumor/normal
MSIsensor workflow. It provides a first-class `msisensor` package and CLI, with
backward-compatible `pymsisensor` imports for older callers.

- `msisensor scan` to derive microsatellite loci from a reference FASTA
- `msisensor msi` to score paired BAMs using per-locus repeat distributions

The implementation favors clear Python code and an upstream-inspired CLI over
full bit-for-bit parity with the archived C++ tool.

## Author

Beifang Niu

Sr Bioinformatics Research Scientist

March 26, 2026
