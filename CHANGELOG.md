# umccr/sash: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.6.5] - 2026-11-30

### Fixed

- Clarify hypermutated status and any relevant filtering to curators ([sash#70](https://github.com/umccr/sash/pull/70), [bolt#39](https://github.com/umccr/bolt/pull/39), [gpgr#105](https://github.com/umccr/gpgr/pull/105))
- Safely close `cyvcf2.Writer` handles rather than depending on GC ([bolt#38](https://github.com/umccr/bolt/pull/38))
- Do not run 'MNVTAG filtering' if the tag is absent in the provided VCF ([sash#69](https://github.com/umccr/sash/pull/69))

### Dependencies

| Tool | Old    | New    |
| ---- | ------ | ------ |
| bolt | 0.2.18 | 0.2.19 |
| gpgr | 2.2.12 | 2.2.13 |

## [0.6.4] - 2026-03-31

### Fixed

- Revert hypermutated flag condition in cancer report (reverts >500k sage variant threshold, [gpgr#101](https://github.com/umccr/gpgr/pull/101), [bolt#28](https://github.com/umccr/bolt/pull/28)) ([#44](https://github.com/umccr/sash/issues/44))
- Include MANE Plus Clinical transcript ENST00000579755 for CDKN2A alongside MANE Select ENST00000304494, fixing missing gene entries in the Gene Somatic CNV Calls Table when only the NM_058195.4-specific exon has a copy number loss (`umccr_reference_data = '2--1'`) ([#45](https://github.com/umccr/sash/issues/45))

### Dependencies

| Tool | Old    | New    |
| ---- | ------ | ------ |
| bolt | 0.2.17 | 0.2.18 |

## [0.6.3] - 2025-12-23

### Added

- Comprehensive documentation including architecture decision records (ADR), detailed workflow descriptions, and output specifications
- Pipeline overview diagram and quality control metrics documentation

### Changed

- Enhanced usage documentation with clearer instructions
- Improved output.md with detailed descriptions of all pipeline outputs
- Updated README with better project structure documentation

## [0.6.2] - 2025-10-1

### Changed

- Dragen HRD file facultatif

### Dependencies

| Tool | Old    | New    |
| ---- | ------ | ------ |
| bolt | 0.2.15 | 0.2.17 |
| gpgr | 2.2.0  | 2.2.1  |

## [0.6.1] - 2025-09-16

### Added

- Support for oncoanalyser v2.2.0 data structure
- PAVE MNV filtering to remove variants with MNVTAG annotations (see [discussion](https://github.com/umccr/sash/issues/19))

### Changed

- **Reference data updates:**
  - Updated to hmf_pipeline_resources.38_v2.2.0--3
- **Process update:**
  - eSVee parameter updates
  - PAVE parameter updates for v1.8 compatibility
- Updated prepare_input paths for oncoanalyser v2.2.0 structure

### Removed

- Unused reference data files (gridss_region_blocklist, lilac, orange, sigs_signatures, disease_ontology)

### Dependencies

| Tool   | Old    | New    |
| ------ | ------ | ------ |
| eSVee  | 1.0.3  | 1.1.2  |
| LINX   | 2.0.2  | 2.1    |
| PAVE   | 1.7.1  | 1.8    |
| PURPLE | 4.1    | 4.2    |
| bolt   | 0.2.14 | 0.2.15 |
| gpgr   | 2.1.3  | 2.2.0  |

## [0.6.0] - 2025-06-04

### Added

- Software versions are now in `pipeline_info/software_versions.yml`

### Changed

- **SV caller:** GRIPSS → eSVee
  - SV counts (unmelted & melted)
  - CNV counts
  - TMB-SV counts
  - CopyNumberSegment counts
  - SV in Circos plots
  - Breakpoints & Breakends tables
  - Copy-number variants tables
  - Genome-wide somatic CNV segment tracks
  - SV Map visualisation
- Cancer-report Structural Variants summary plot:
  - SR (Split Read) → SF (Split Fragments)
  - PR (Paired-Read) → DF (Discordant Fragments)
- Linx v1.25 → v2.0 (affects all Linx reports/files)
- Purple v4.0.1 → v4.1.0
  - MSI calculation relay on SAGE-specific tags #7
  - (reverted) Circos have link sizes dependent on the size of SV #6
- Filter PoN SV in cancer report tables #8

### Removed

- Kataegis module
- CHORD HRD metrics
- MSI load and status from purple

### Deprecated

- Metric aliases `SR`, `PR`
- GRIDSS/GRIPSS modules

### Fixed

- Nextflow `Stub` run

### Security

- _none_

### Dependencies

| Tool   | Old   | New           |
| ------ | ----- | ------------- |
| Linx   | 1.25  | 2.0           |
| Purple | 4.0.1 | 4.1.0         |
| Bolt   | —     | umccr/bolt#6  |
| GPGR   | —     | umccr/gpgr#88 |
