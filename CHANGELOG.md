# nf-core/fastqrepair: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.2.1dev - [unreleased]

### `Changed`

- [PR #75](https://github.com/nf-core/fastqrepair/pull/75) - The tiny FASTQ files used by the pipeline tests moved from the repository to the `fastqrepair` branch of [nf-core/test-datasets](https://github.com/nf-core/test-datasets/tree/fastqrepair)

## v[1.2.0](https://github.com/nf-core/fastqrepair/releases/tag/1.2.0) - Kigali SkyBlue [04/01/2027]

nf-core/tools v4.2.2 update

### `Added`

- [#33](https://github.com/nf-core/fastqrepair/issues/33) - A "FASTQ repair summary" table in the MultiQC report (also in `QC/repair_summary/`): reads in, reads out, reads dropped, headers fixed and unpaired reads removed of each repaired sample
- [#34](https://github.com/nf-core/fastqrepair/issues/34) - `--fastqc_before` runs FastQC also on the recovered, not yet repaired, reads, to compare them with the repaired ones
- [#38](https://github.com/nf-core/fastqrepair/issues/38) - The input reads are checked with [fq lint](https://github.com/stjude-rust-labs/fq) first, and the samples that pass are not repaired: their reads are copied (and compressed, if needed) to `repaired/` with the same names as repaired reads, and they still get FastQC and MultiQC reports. A sample is only skipped if its lint log looks clean; if lint fails or cannot run, it is repaired as before. The result of each sample is shown in a MultiQC table and written to `QC/fq_lint/fq_lint_status_mqc.tsv`. Use `--skip_fq_lint` to repair all the samples. Based on the work of [@fhausmann](https://github.com/fhausmann) in [PR #21](https://github.com/nf-core/fastqrepair/pull/21)
- [#36](https://github.com/nf-core/fastqrepair/issues/36) - `repaired_samplesheet.csv` is written to the output folder: a samplesheet of the reads in `repaired/` (single- and paired-end), to be used as `--input` of a downstream pipeline

### `Changed`

- [PR #55](https://github.com/nf-core/fastqrepair/pull/55) - Template update for nf-core/tools v4.1.0
- [PR #60](https://github.com/nf-core/fastqrepair/pull/60) - Template update for nf-core/tools v4.2.1. `nf-schema` bumped to `2.7.3`; the new `manifest.diagram` field points to the workflow diagram
- [PR #62](https://github.com/nf-core/fastqrepair/pull/62) - Template update for nf-core/tools v4.2.2
- Updated the `bbmap/repair` module
- Regenerated the light logos with Pillow 13.1.0, as required by the `files_unchanged` lint test
- [PR #72](https://github.com/nf-core/fastqrepair/pull/72) - The workflow diagram shows the samples that skip the repair after `fq lint` and the FastQC before the repair
- Replaced `fix_linting.yml` with `fix-linting.yml`, a call to the shared `nf-core/actions` reusable workflow, and moved `seqeralabs/action-tower-launch` to `v2.4.0` (automated patch PRs [#56](https://github.com/nf-core/fastqrepair/pull/56) and [#57](https://github.com/nf-core/fastqrepair/pull/57))

### `Fixed`

- [#68](https://github.com/nf-core/fastqrepair/pull/68) - The `wipertools` modules were updated to 1.1.6: `fastqscatter` split the reads by lines or bytes, so reads at chunk boundaries were cut and then discarded ([mazzalab/fastqwiper#36](https://github.com/mazzalab/fastqwiper/pull/36))
- [#37](https://github.com/nf-core/fastqrepair/issues/37) - Removed a leftover debug print of each file name published by `BBMAP_REPAIR`. Contributed by [@tranphuongminh2346](https://github.com/tranphuongminh2346) in [PR #66](https://github.com/nf-core/fastqrepair/pull/66)
- A `sample` name used on more than one row of the samplesheet is now rejected: such rows were not merged, and reads could be lost without a warning
- The citation of `FastqWiper` was updated to version 1.1.6
- The repaired paired-end reads could be swapped between `_1` and `_2`, as the mates were paired up in task completion order
- The `_singleton.fastq.gz` file could be overwritten by the log of `repair.sh`
- The pipeline failed with `--num_splits 1`
- `--qin` was not passed to `repair.sh` and its log was empty, fixed by the `bbmap/repair` module update
- [#46](https://github.com/nf-core/fastqrepair/issues/46) - The mate (R1/R2) of a paired-end file is now taken from its position in the input instead of being guessed from `_1_`/`_2_` substrings of the file name, which could publish a mate under the wrong name. Contributed by [@sapunyangkut](https://github.com/sapunyangkut) in [PR #51](https://github.com/nf-core/fastqrepair/pull/51)

## v[1.1.1](https://github.com/nf-core/fastqrepair/releases/tag/1.1.1) - Reggina Amaranth [27/08/2026]

First release since v1.0.0. Includes the never-released v1.1.0 changes plus a nf-core/tools v4.0.3 template update (supersedes the pending v3.4.1, v3.5.1 and v4.0.2 template merges).

### `Changed`

- [PR #22](https://github.com/nf-core/fastqrepair/pull/22) - Template update for nf-core/tools v3.3.2
- [#17](https://github.com/nf-core/fastqrepair/issues/17) - Improved `nextflow_schema.json` setting a minimum of 1 split to `num_splits` and removing a regex
- Template update for nf-core/tools v4.0.3. Minimum Nextflow version raised to `25.10.4`; `nf-schema` bumped to `2.5.1`; `MultiQC` bumped to `1.34`
- `FASTQREPAIR` now takes `multiqc_config`, `multiqc_logo`, `multiqc_methods_description` and `outdir` as explicit workflow inputs, and collates software versions through the `versions` channel topic

### `Fixed`

- `FASTQC.out.versions` no longer exists after the template's `FASTQC` module switched to publishing its version through the `versions` topic channel instead of a plain `emit: versions` output; the stale reference in `workflows/fastqrepair.nf` crashed every run with a `MissingPropertyException`
- `tests/main.nf.test` expected the pre-4.0 collated-versions filename (`nf-core_fastqrepair_versions.yml`); updated to the template's new name (`nf_core_fastqrepair_software_mqc_versions.yml`)
- `tests/.nftignore` patterns assumed the nf-core default `multiqc/`/`fastqc/` output layout; this pipeline publishes under `QC/multiqc/`/`QC/fastqc/`, so the patterns never matched and non-deterministic files (FastQC's zip, MultiQC's HTML report and SVG plots) were being hashed into `default.nf.test`'s snapshot, making it fail on every rerun

### `Removed`

- `--hook_url` parameter and the Slack/Microsoft Teams notification assets (`assets/slackreport.json`, `assets/adaptivecard.json`), dropped by the template
- `gitpod` profile and `.gitpod.yml`; the `arm` profile is replaced by `arm64` plus `emulate_amd64`

## v[1.0.0](https://github.com/nf-core/fastqrepair/releases/tag/1.0.0) - Catanzaro YellowRed [04/02/2025]

Initial release of nf-core/fastqrepair, created with the [nf-core](https://nf-co.re/) template.

### `Fixed`

- [PR #2](https://github.com/nf-core/fastqrepair/pull/2) - First release

### `Dependencies`

| Dependency   | Old version | New version |
| ------------ | ----------- | ----------- |
| `BBmap`      |             | 39.13       |
| `FastQC`     |             | 0.12.1      |
| `gzrt`       |             | 0.9.1       |
| `Wipertools` |             | 1.1.5       |
| `MultiQC`    |             | 1.26        |

> **NB:** Dependency has been **updated** if both old and new version information is present.
>
> **NB:** Dependency has been **added** if just the new version information is present.
>
> **NB:** Dependency has been **removed** if new version information isn't present.

### Credits

Special thanks to the following for their contributions to the release:

- [Sateesh Peri](https://github.com/sateeshperi)
- [Louis Le Nézet](https://github.com/LouisLeNezet) - reviewer
- [Anabella Trigila](https://github.com/atrigila) - reviewer
- [James A. Fellows Yates](https://github.com/jfy133) - reviewer
- [Charles Plessy](https://github.com/charles-plessy) - reviewer
