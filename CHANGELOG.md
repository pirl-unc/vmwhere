# Changelog

All notable changes to vmwhere are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.3.0] - 2026-12-03

Both genotyping changes below can alter results relative to 0.2.1: read support (`RS`),
which microsatellites are reported, and which alleles are called.

### Changed

- `vmwhere genotype` now reports at most two alleles per microsatellite. When more than two
  alleles pass `--minor_threshold`, the two with the most read support are kept (ties go to
  the allele listed first). Microsatellites with one or two alleles are unchanged.

### Fixed

- `vmwhere genotype` now uses only primary alignments. Previously, supplementary alignments
  were genotyped, and secondary and supplementary alignments counted toward the minimum of
  3 reads required to genotype a microsatellite.

### Documentation

- README: added supported sequencing platforms and input requirements, a description of
  which reads are used, guidance for choosing `find` and `genotype` parameters, a worked
  example of an output row, and runtime and memory usage on representative samples.
- README: added the preprint citation and bioRxiv/Zenodo DOI badges.

## [0.2.1] - 2026-04-07

### Fixed

- README logo now uses an absolute URL so it renders on PyPI.

## [0.2.0] - 2026-04-07

### Changed

- Dependency versions for pysam, biopython and python-Levenshtein are now lower bounds
  (`>=`) rather than exact pins, so pip can use pre-built wheels.

### Fixed

- `vmwhere find` now writes its BED columns in the order `vmwhere genotype` expects
  (`chr`, `start`, `end`, `region_id`, `motif`); `region_id` and `motif` were swapped.
- Corrected the package-data entry for `visualize_region.R`, the script used by
  `vmwhere visualize` (it pointed to a filename that does not exist).

### Documentation

- README rewritten for public release, with corrected parameter names and complete
  parameter descriptions.

## [0.1.0] - 2026-02-06

First tagged release.

### Added

- `vmwhere find`: discover microsatellites for a motif in a reference FASTA.
- `vmwhere genotype`: sequence-resolved genotyping of microsatellites from long-read BAM files.
- `vmwhere visualize`: allele structure and frequency plots for a microsatellite.
- Automatic versioning from git tags (setuptools-scm) and GitHub Actions workflows for
  tests and PyPI release.

[0.3.0]: https://github.com/pirl-unc/vmwhere/compare/v0.2.1...v0.3.0
[0.2.1]: https://github.com/pirl-unc/vmwhere/compare/v0.2.0...v0.2.1
[0.2.0]: https://github.com/pirl-unc/vmwhere/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/pirl-unc/vmwhere/releases/tag/v0.1.0
