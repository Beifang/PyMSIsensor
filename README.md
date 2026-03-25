# pymsisensor

Python reimplementation of `msisensor` (ding-lab/msisensor).

## Installation

```bash
pip install -e .
```

## Usage

### Scan reference

```bash
msisensor scan -d reference.fa -o microsatellites.list
```

### MSI scoring (paired tumor/normal)

```bash
msisensor msi -d microsatellites.list -n normal.bam -t tumor.bam -o output.prefix -e example.bed
```

Output files (similar to the C++ tool):

- `output.prefix`
- `output.prefix_dis` (distribution)
- `output.prefix_somatic`
- `output.prefix_germline`

### MSI scoring (tumor-only)

```bash
msisensor msi -d microsatellites.list -t tumor.bam -o output.prefix
```


