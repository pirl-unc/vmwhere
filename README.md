[![Preprint](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.04.08.717017-D9A441)](https://doi.org/10.64898/2026.04.08.717017)
[![Zenodo](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.21999505-2A7F7F)](https://doi.org/10.5281/zenodo.21999504)
[![PyPI](https://img.shields.io/pypi/v/vmwhere?color=C8642A)](https://pypi.org/project/vmwhere/)
[![Tests](https://github.com/pirl-unc/vmwhere/actions/workflows/ci.yml/badge.svg)](https://github.com/pirl-unc/vmwhere/actions/workflows/ci.yml)

<div align="center">
  <img src="https://raw.githubusercontent.com/pirl-unc/vmwhere/main/vmwhere_logo_sky.png" alt="logo" width="400"/>
</div>

# variant motif where? variant motif here!

vmwhere (VariantMotifwhere) is a tool for analyzing tandem repeat (microsatellite) regions from long-read sequencing data (PacBio and ONT). It provides three core capabilities:

1. **Discovery** — identify microsatellite coordinates in a reference genome
2. **Genotyping** — call allele length, repeath length, and motif-level sequence decomposition at each locus
3. **Visualization** — generate sequence-resolved allele frequency plots

---
## Citation

If you use vmwhere, please cite our pre-print:

> Peterson SK, Massie AM, Rubinsteyn A, Wang JR, Davis IJ. Long-read analysis of tetrameric microsatellites with vmwhere supports GGAA repeat length–dependent chromatin state association in Ewing sarcoma. *bioRxiv* (2026). https://doi.org/10.64898/2026.04.08.717017

## Installation

VMwhere is available as a Python package:

```bash
pip install vmwhere
```

---
## Requirements

- **Python** >= 3.12.4

- **R** (>= 4.0) — required only for the `visualize` subcommand.
  Install required R packages:

  ```bash
  Rscript -e "install.packages(readLines('requirements-r.txt'), repos='https://cloud.r-project.org')"
  ```

---

## Usage

### 1. Find microsatellites

Scan a reference FASTA for tandem repeat regions matching a given motif.

```bash
vmwhere find \
  --motif GGAA \
  --perfect_repeats 2 \
  --max_gap 50 \
  --buffer_size 50 \
  --fasta data/reference.fasta \
  --output_dir output/
```

This outputs a BED file (`microsatellite_coordinates.bed`) with columns: `chr`, `start`, `end`, `region_id`, `motif`.

#### Parameters
| Flag | Description |
|------|-------------|
| `--motif` / `-m` | Repeat motif sequence to search for (e.g., `GGAA`) |
| `--fasta` / `-f` | Path to the reference genome FASTA |
| `--output_dir` / `-o` | Output directory |
| `--perfect_repeats` / `-r` | Minimum number of consecutive repeats to report a microsatellite loci (default: 2) |
| `--max_gap` / `-g` | Maximum base pairs between adjacent microsatellites before they are treated as distinct loci (default: 50) |
| `--buffer_size` / `-b` | Base pairs to extend beyond the outermost repeat on each side (default: 50) |

See [`examples/run_vmwhere_find.sh`](examples/run_vmwhere_find.sh) for a runnable example.

#### Choosing parameters

**`--perfect_repeats`** — the minimum number of consecutive repeats a locus must contain somewhere. The number of minimum consecutive repeats will change the number of microsatellites identified. As an example, for GGAA repeat loci on T2T-CHM13v2 (`--max_gap 100`), 4, 3 and 2 repeats give 13,687, 25,126 and 283,997 loci respectively.

**`--max_gap`** — repeat runs closer than this are reported as one locus. Larger values join interrupted repeats into a single locus but lengthen the interval that every read must span. For GGAA on T2T-CHM13v2 with at least 4 perfect repeats:

| `--max_gap` (bp) | Loci | Interval length, median (bp) | 95th percentile (bp) | Longest (bp) |
|---|---|---|---|---|
| 0 | 17,695 | 120 | 156 | 308 |
| 25 | 15,402 | 120 | 168 | 492 |
| 50 | 14,513 | 124 | 185 | 1,640 |
| 100 | 13,687 | 124 | 219 | 1,640 |
| 200 | 13,138 | 124 | 259 | 2,033 |

**`--buffer_size`** — flanking sequence added on each side. 50 bp is recommended. In simulated data (140 loci, 30X), a 25 bp buffer gave the same call as 50 bp at 97-98% of loci, while 100 and 200 bp gave the same call at 89-92% and lowered exact allele-length accuracy from 94-97% to 88-90%, because longer intervals include more flanking sequence that can be mistaken for part of the repeat.

### 2. Genotype microsatellites

Extract reads overlapping each locus, decompose sequences into motif and non-motif segments, cluster reads by Levenshtein distance, and call alleles.

```bash
vmwhere genotype \
  --sample_id example_sample \
  --bed_file data/T2T_regions.bed \
  --bam_file data/A673_sampled_reads.sorted.bam \
  --fasta data/GCF_009914755.1_T2T-CHM13v2.0_chr6_chr10.fasta \
  --cluster_distance 0 \
  --minor_threshold 0.20 \
  --major_threshold 0.80 \
  --output_dir output/ \
  --num_processes 2
```

See [`examples/run_vmwhere_genotype.sh`](examples/run_vmwhere_genotype.sh) for a runnable example.

#### Input data

| Input | Requirement |
|-------|-------------|
| Reads | Whole-genome long reads, Oxford Nanopore or PacBio HiFi, aligned to the reference (for example `minimap2 -ax map-ont` or `-ax map-hifi`), coordinate-sorted and indexed |
| Reference | The FASTA the reads were aligned to |
| Regions | Headerless 5-column BED: `chr`, `start`, `end`, `region_id`, `motif`. Any BED in this format can be genotyped, not only the output of `vmwhere find` |

vmwhere has been tested on simulated Oxford Nanopore and PacBio HiFi reads and on real Oxford Nanopore data aligned to T2T-CHM13v2. The BED file uses UCSC-style chromosome names (`chr1`); the BAM and FASTA may use the same names or the T2T-CHM13v2 RefSeq accessions (`NC_060925.1`).

#### Which reads are used to determine genotype

- A read is used at a microsatellite only if its primary alignment spans the whole BED interval, including the buffer. Secondary and supplementary alignments are ignored.
- vmwhere does not filter on mapping quality. In regions that cannot be mapped uniquely (for example the short arms of the acrocentric chromosomes), filter the BAM or the results.
- A microsatellite is skipped if fewer than 3 primary alignments overlap it.
- A sequence observed in a single read at a microsatellite is discarded as likely error.
- At most two alleles are reported per microsatellite.

#### Parameters

**Required:**

| Flag | Description |
|------|-------------|
| `--sample_id` | Sample identifier (used in output filename) |
| `--bam_file` | Path to sorted, indexed BAM file (PacBio or ONT data) |
| `--fasta` | Path to the reference genome FASTA |
| `--bed_file` | Headerless BED file with columns: `chr`, `start`, `end`, `region_id`, `motif` |
| `--output_dir` | Output directory (file will be named `<sample_id>_vmwhere_results.tsv`) |

**Optional:**

| Flag | Description | Default |
|------|-------------|---------|
| `--cluster_distance` | Maximum Levenshtein distance for grouping reads into a cluster | 0 |
| `--minor_threshold` | Minimum read support fraction to call a minor allele | 0.20 |
| `--major_threshold` | Minimum read support fraction to call a homozygous genotype | 0.80 |
| `--num_processes` | Number of parallel processes | 24 |

The defaults for `--cluster_distance`, `--minor_threshold` and `--major_threshold` (0, 0.20, 0.80) suit a diploid sample. A larger clustering distance merges reads that differ by a few bases into one allele and can merge true alleles that differ by one repeat.


#### Output TSV columns

The output follows VCF-style conventions but is written as a TSV for simpler parsing.

| Column | Description |
|--------|-------------|
| `CHROM` | Chromosome |
| `POS` | Start coordinate of the microsatellite |
| `ID` | Locus identifier from the input BED file |
| `REF` | Reference allele sequence |
| `ALT` | Alternate allele sequence(s); `.` if none |
| `END` | End coordinate of the microsatellite |
| `MOTIF` | Primary repeat motif |
| `GT` | Genotype (e.g., `0/0` = homozygous reference, `0/1` = heterozygous) |
| `AL` | Allele length  (in base pairs) |
| `CN` | Total repeats (motif units) of the primary motif (consecutive and interrupted occurrences contained within the allele length sequence) |
| `CNM` | Number of maximum consecutive repeats (motif units) of the primary motif (e.g., `6GGAA_1GGAT_2GGAA` = 6) |
| `MD` | Motif density — fraction of base pairs that match the primary motif |
| `DS_READ` | Decomposed sequence of the allele |
| `DS_REF` | Decomposed sequence of the reference |
| `RS` | Read support for the allele |


#### Reading the output

One row of the example output ([`examples/output/example_sample_vmwhere_results.tsv`](examples/output/example_sample_vmwhere_results.tsv)):

| Column | Value | Meaning |
|--------|-------|---------|
| `ID` | `chr10_region_100` | Microsatellite identifier from the BED file |
| `GT` | `1/2` | Two alleles, both different from the reference |
| `AL` | `60,68` | Allele lengths in base pairs |
| `CN` | `15,17` | Number of GGAAs in each allele (regardless of sequence interruptions) |
| `CNM` | `15,17` | Number of maximum consecutive repeats of GGAA in each allele |
| `MD` | `1.0,1.0` | Fraction of each allele comprised of GGAAs |
| `DS_READ` | `15GGAA,17GGAA` | Decomposed alleles: 15 and 17 consecutive GGAA repeats |
| `DS_REF` | `8GGAA_1TGAA_7GGAA` | Decomposed reference: 8 GGAA, one TGAA, 7 GGAA |
| `RS` | `15,11` | Reads supporting each allele |

In the decomposed notation each segment is a count followed by a sequence, and segments are joined by `_`. The reference here has 15 GGAA repeat motifs but a maximum consecutive repeat number of 8, because a single TGAA interrupts it; both alleles in the sample lack the interruption, so the maximum consecutive repeat number is larger.

#### Notes on runtime and memory usage

Measured at 13,687 GGAA microsatellites on T2T-CHM13v2 (Intel Xeon, Python 3.12).

| Step | Data | Processes | Wall time | Peak memory |
|------|------|-----------|-----------|-------------|
| `find` | T2T-CHM13v2, one motif | 1 | 3 min | 28 GB |
| `genotype` | Oxford Nanopore, 45X, read N50 62 kb | 24 | 28 min | 102 GB |
| `genotype` | Oxford Nanopore, 43X, read N50 19 kb | 24 | 10 min | 92 GB |
| `genotype` | Oxford Nanopore, 30X | 24 | 5 min | 52 GB |



### 3. Visualize alleles at a microsatellite

Generate a PDF showing sequence-resolved allele structures and their frequencies at a given locus.

```bash
vmwhere visualize \
  --genotype_tsv output/example_sample_vmwhere_results.tsv \
  --microsatellite_id chr6_region_41 \
  --min_allele_count 0 \
  --output_pdf output/chr6_region_41_visualization.pdf
```

See [`examples/run_vmwhere_visualize.sh`](examples/run_vmwhere_visualize.sh) for a runnable example.


