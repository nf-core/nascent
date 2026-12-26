# nf-core/nascent: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## dev

### Fixes

- [#255](https://github.com/nf-core/nascent/pull/255) - HISAT2 alignment no longer fails intermittently under Singularity and Apptainer with `mkfifo(/tmp/<n>.unp) failed`. hisat2 pipes gzipped reads through a fifo named after its PID in `/tmp`; containers have their own PID namespace but shared the host `/tmp`, so concurrent tasks could pick the same name. `HISAT2_ALIGN` now runs with `--contain`, which gives it a private `/tmp`
- [#257](https://github.com/nf-core/nascent/pull/257) - HISAT2_ALIGN is patched to hisat2 2.2.3, which fixed `--temp-directory`, and now writes its fifos to a fresh temporary directory per task. This replaces the `--contain` workaround from #255 and also covers conda and other container engines. Alignments on the test data are unchanged

### Performance

- groHMM's Docker and Singularity images use a groHMM build with the Blood dgamma cache. Its training uses about 5.5x less CPU, with byte-identical tuning tables and transcript calls on all 63 GM_0h tuning fits. Conda still installs stock groHMM ([#249](https://github.com/nf-core/nascent/issues/249)).
- groHMM parameter tuning requests 2 CPUs instead of 12, and transcript calling 4. Baum–Welch is single-threaded, and on GM_0h more CPUs did not shorten tuning; transcript calling took 19.9 min at 4 CPUs and 18.7 min at 12.

## v3.0.0 - 2026-12-16

### Breaking changes

- Requires Nextflow `>=25.10.4` (2.3.0 required `>=24.04.2`).
- Alignments are published as CRAM files by default: `<aligner>/<sample>.sorted.cram` and `<sample>.sorted.cram.crai` replace `<sample>.sorted.bam` and `<sample>.sorted.bam.bai`. Reading them needs the genome FASTA of the run. Use the new `--bam` to publish BAM files as before ([#201](https://github.com/nf-core/nascent/pull/201)).
- With `--with_umi`, the published alignments are the deduplicated ones (`<aligner>/<sample>.umi_dedup.sorted.cram`, or `.bam` with `--bam`). The alignments from before the deduplication are no longer published ([#89](https://github.com/nf-core/nascent/issues/89)).
- The BAM files merged per group for PINTS (`samtools/<group>.bam`) are no longer published. The `samtools/` directory is gone ([#89](https://github.com/nf-core/nascent/issues/89), [#198](https://github.com/nf-core/nascent/issues/198)).
- `--hook_url` and the Slack/Microsoft Teams completion notifications are removed ([#235](https://github.com/nf-core/nascent/pull/235)).
- The bedtools bedGraph coverage files are no longer produced; use the deepTools bigWig files ([#196](https://github.com/nf-core/nascent/pull/196)).
- MultiQC data files changed: `multiqc_featurecounts.txt` is split into `multiqc_featurecounts_featurecounts_genes.txt` and `multiqc_featurecounts_featurecounts_predicted.txt`, and new fastp, BBMap, HISAT2, STAR and Bowtie 2 tables are written ([#236](https://github.com/nf-core/nascent/pull/236)).
- `pipeline_info/nf_core_nascent_software_mqc_versions.yml` now lists every tool per process, and null parameters are left out of the parameters JSON ([#236](https://github.com/nf-core/nascent/pull/236), [#237](https://github.com/nf-core/nascent/pull/237)).
- The completion email is sent through Nextflow's `mail` settings and is skipped for runs launched from Seqera Platform unless `force_completion_email` is set ([#237](https://github.com/nf-core/nascent/pull/237)).
- Samples sequenced across multiple runs are concatenated before FastQC, so FastQC reports one file per sample instead of one per run ([#236](https://github.com/nf-core/nascent/pull/236)).

### Highlights

- Alignments are published as CRAM files, with `--bam` to get BAM files instead ([#201](https://github.com/nf-core/nascent/pull/201)).
- Pipeline utilities now come from the [nf-core-utils](https://github.com/nf-core/nf-core-utils) plugin.
- Samples sequenced across multiple runs are concatenated before trimming ([#143](https://github.com/nf-core/nascent/issues/143), [#159](https://github.com/nf-core/nascent/issues/159)).
- PINTS skips unplaced and decoy contigs by default (`--pints_skip_contigs`, [#215](https://github.com/nf-core/nascent/issues/215)).
- More complete software versions and MultiQC report (fastp, BBMap, HISAT2, STAR, Bowtie 2, UMI-tools, split featureCounts sections).

### Parameters

| Old parameter | New parameter              |
| ------------- | -------------------------- |
|               | `--pints_skip_contigs`     |
|               | `--force_completion_email` |
|               | `--bam`                    |
| `--hook_url`  |                            |

### Changed

- [#196](https://github.com/nf-core/nascent/pull/196) - Strand-specific coverage is only written as deepTools bigWig files. The bedtools bedGraph files disagreed with the deepTools tracks ([#123](https://github.com/nf-core/nascent/issues/123)) and are no longer produced
- [#235](https://github.com/nf-core/nascent/pull/235) - Update pipeline template to [nf-core/tools 4.2.2](https://github.com/nf-core/tools/releases/tag/4.2.2). This bumps FastQC 0.12.1 to 0.13.0, MultiQC 1.34 to 1.35, nf-schema 2.5.1 to 2.7.3 and nft-utils 0.0.3 to 1.2.1
- [#237](https://github.com/nf-core/nascent/pull/237) - Replace the vendored `utils_nextflow_pipeline`, `utils_nfcore_pipeline` and `utils_nfschema_plugin` subworkflows with the [nf-core-utils](https://github.com/nf-core/nf-core-utils) 0.7.0 plugin. The completion email is now sent with Nextflow's [mail settings](https://www.nextflow.io/docs/latest/notifications.html#mail-configuration) and is skipped for runs launched from Seqera Platform unless `force_completion_email` is set

### Removed

- [#235](https://github.com/nf-core/nascent/pull/235) - Remove the unused `--hook_url` parameter and its Slack and Teams report templates, which the nf-core template no longer ships
- Unused `assets/adapters.fa` and `assets/tuningparamstotest.csv`

### Added

- [#221](https://github.com/nf-core/nascent/pull/221) - Add the MiniBWA aligner (`--aligner minibwa`, `--minibwa_index`)
- [#196](https://github.com/nf-core/nascent/pull/196) - Add PINTS visualizer, which writes bigWig files of the RNA ends that PINTS calls peaks on to `coverage_graphs/*_pl.bw` and `coverage_graphs/*_mn.bw`
- [#196](https://github.com/nf-core/nascent/pull/196) - Add a step that is meant to swap the strands of the coverage bigWig files for PROseq and PROcap. It does not change the tracks yet, see [#115](https://github.com/nf-core/nascent/issues/115)
- [#215](https://github.com/nf-core/nascent/issues/215) - Add `--pints_skip_contigs` to control which contigs PINTS is not run on
- [#237](https://github.com/nf-core/nascent/pull/237) - Add `force_completion_email` to send the completion email for runs launched from Seqera Platform
- [#68](https://github.com/nf-core/nascent/issues/68) - Add a metro map of the pipeline to the README and set `manifest.diagram` to it. The map is drawn with [nf-metro](https://github.com/seqeralabs/nf-metro) from `docs/images/nascent_metro_map.mmd` and supersedes the draft in [#96](https://github.com/nf-core/nascent/pull/96). The pipeline summary now also lists the FastQ merging, PINTS visualizer and transcript filtering steps
- [#201](https://github.com/nf-core/nascent/pull/201) - Publish the alignments as CRAM files, following the [nf-core recommendation on file formats](https://nf-co.re/docs/specifications/pipelines/recommendations/file_formats), and add `--bam` to publish BAM files instead. The pipeline still works on BAM files internally

### Fixed

- [#250](https://github.com/nf-core/nascent/pull/250) - PINTS calls each contig only in its own shard. `--chromosome-start-with` matches a prefix, so the `chr1` shard also called `chr10` to `chr19`, and even contigs left out by `--pints_skip_contigs` such as `chr1_*_random`. PINTS results change for every contig whose name starts another contig's name (`chr1`, `chr2`, or any chromosome with `_random` or `_alt` scaffolds in the reference), because their statistics are no longer pooled with those contigs
- [#248](https://github.com/nf-core/nascent/pull/248) - Run `BED2SAF` in a GNU Awk 5.1.0 container, matching its conda environment (the Ubuntu container had mawk, so conda and containers reported different versions)
- [#246](https://github.com/nf-core/nascent/pull/246) - Fix the `conda` profile for groHMM (explicit lock file; the bioinformaticsorphanage channel returned HTTP 404 through conda's libmamba solver) and PINTS (numpy and its Python dependencies pinned to the container versions; newer numpy raised `ValueError` in `np.cross`, and other versions called different peaks)
- [#235](https://github.com/nf-core/nascent/pull/235) - Restore the defaults for `--with_umi`, `--umitools_dedup_stats`, `--skip_trimming`, `--skip_alignment`, `--assay_type`, `--use_homer_uniqmap`, `--skip_grohmm`, `--grohmm_min_uts`, `--grohmm_max_uts`, `--grohmm_min_ltprobb`, `--grohmm_max_ltprobb`, `--filter_bed`, `--intersect_bed` and `--human_pangenomics_base` in `nextflow.config`, which the 4.0.2 template update dropped
- [#235](https://github.com/nf-core/nascent/pull/235) - Pass only the BAM file to PINTS visualizer. The extra index made every run that reaches the coverage graphs fail on Nextflow 26.04 and later with `Input tuple does not match tuple declaration` (Nextflow 25.10 only warns).
- [#235](https://github.com/nf-core/nascent/pull/235) - Pass only the plus strand bigWig to `FLIP_STRAND`, which is all it ever staged. With `--assay_type PROseq` or `PROcap` the three-element tuple made runs fail on Nextflow 26.04 and later with `Input tuple does not match tuple declaration`. The module still does not swap the strands.
- [#143](https://github.com/nf-core/nascent/issues/143), [#159](https://github.com/nf-core/nascent/issues/159) - Concatenate the FastQ files of samples that were sequenced across multiple runs before trimming and alignment. Previously all but one run were silently dropped by fastp, single-end runs were aligned as a read pair with `--skip_trimming`, and runs sharing a file name failed with an input file name collision.
- [#215](https://github.com/nf-core/nascent/issues/215) - PINTS no longer runs on (and fails for) unplaced, unlocalized, alternate and decoy contigs. The list of skipped contigs was compared as exact names, so `_random` and `chrUn_` never matched anything, and GenBank-style names such as `GL000226.1` and `KI270442.1` were not covered at all.
- [#215](https://github.com/nf-core/nascent/issues/215) - Read the contigs to run PINTS on from the chromosome sizes file instead of parsing the genome FASTA a second time
- [#95](https://github.com/nf-core/nascent/issues/95) - Warn when a transcript identification BED file is empty and therefore left out of the quantification
- [#102](https://github.com/nf-core/nascent/issues/102) - Concatenate the per-contig PINTS BED files in a stable order, so the input of `bedtools sort` is the same on every run
- [#188](https://github.com/nf-core/nascent/issues/188) - Add author and license information to the groHMM scripts in `bin/` and remove the unused `fasta2gtf.py` and `filter_gtf_for_genes_in_genome.py`
- [#223](https://github.com/nf-core/nascent/pull/223) - Restore the pipeline parameter defaults, the `hisat2`, `uniqmap` and CHM13 iGenomes entries, the `test`/`test_full` profiles and the usage documentation that were overwritten when the nf-core/tools 4.0.2 template was applied
- Fix `--bowtie2_index` and `--dragmap` failing with `Path value cannot be null` when pointing to a `.tar.gz` archive
- Fix groHMM failing with `Missing process or function set` on Nextflow 26
- Fail with a clear message when `--aligner hisat2` is used without a HISAT2 index
- Use `--publish_dir_mode` for the DRAGMAP logs
- Output documentation and README pipeline summary now describe the files and steps of the current workflow
- Report the versions of all tools in `pipeline_info/nf_core_nascent_software_mqc_versions.yml` and the MultiQC report. STAR was missing for `--aligner star`, the samtools steps for `--aligner bwa`, and all but one of the HOMER steps and `BED2SAF` for every run
- Show fastp, HISAT2, UMI-tools and BBMap pileup results in the MultiQC report, and stop MultiQC from ignoring the Bowtie 2 and STAR logs
- Show the featureCounts results for genes and for predicted transcripts as two MultiQC sections. They used to overwrite each other because both are named after the same BAM files
- Publish the PINTS visualizer bigWig files, which never left the work directory
- Publish the sorted alignments of `--aligner star` (`star/<sample>.sorted.cram`), which never left the work directory. The STAR BAM files are now named `<sample>.sorted.bam` like those of the other aligners instead of `<sample>_genome.bam`, which also renames the sample columns of the featureCounts tables for STAR runs
- Publish the deduplicated alignments with `--with_umi`. Only their index was published, to `samtools/`, while the published BAM files were the ones from before the deduplication
- Register the `test_grocap` and `test_copro` profiles again and restore the DOI and contributors in the pipeline manifest, all lost in the 4.0.2 template update
- Print the banner and citation footer once instead of twice for `--help` and at the start of a run
- Remove the "Access to undefined parameter" warnings for `save_unaligned` and `extra_star_align_args` in STAR runs. Neither was ever a pipeline parameter; use `ext.args` of `STAR_ALIGN` in a custom config to change the STAR arguments
- Pin the same PINTS version (1.1.13) in the conda environment of PINTS visualizer as in its container
- Usage documentation no longer claims that spaces in sample names are converted to underscores. They are rejected by the samplesheet validation
- [#251](https://github.com/nf-core/nascent/pull/251) - Fix HOMER calling no transcripts with `--use_homer_uniqmap`. `findPeaks` only reads `<contig>.p.uniqmap` and `<contig>.n.uniqmap` at the top of the uniqmap directory, and silently ignores anything else, while the unzipped uniqmaps (including the ones HOMER distributes) are one directory deeper. The pipeline now flattens the uniqmap, removes assembly prefixes such as `GRCh38_` from the file names, and fails if no file is named after a contig of the genome. The unzipped archive is no longer published to `unzip/`

## v2.3.0 - 2025-05-06

### Added

- [5bcfe4f](https://github.com/nf-core/nascent/commit/5bcfe4ff1729b89e9e5741c473d32168b836a57f) - Update pipeline template to [nf-core/tools 2.13](https://github.com/nf-core/tools/releases/tag/2.13)
- [a3bc907](https://github.com/nf-core/nascent/commit/a3bc907e9afd9dd2a9572798fa16fbc781c3dcb0) - Update pipeline template to [nf-core/tools 2.13.1](https://github.com/nf-core/tools/releases/tag/2.13.1)
- [#140](https://github.com/nf-core/nascent/pull/140) - Add HISAT2 aligner
- [#142](https://github.com/nf-core/nascent/pull/142) - Add STAR aligner
- [#149](https://github.com/nf-core/nascent/pull/149) - Add Software citations to MultiQC
- [#175](https://github.com/nf-core/nascent/pull/175) - Add HOMER uniqmap support
- [a3bc907](https://github.com/nf-core/nascent/commit/a3bc907e9afd9dd2a9572798fa16fbc781c3dcb0) - Update pipeline template to [nf-core/tools 2.13.1](https://github.com/nf-core/tools/releases/tag/2.13.1)
- [14fdbb8](https://github.com/nf-core/nascent/commit/14fdbb83fe944fc4d8d77e804f0332510d82fea4) - Update pipeline template to [nf-core/tools 3.0.0](https://github.com/nf-core/tools/releases/tag/3.0.0)
- [b4ac8c5](https://github.com/nf-core/nascent/commit/b4ac8c5) - Update pipeline template to [nf-core/tools 3.0.1](https://github.com/nf-core/tools/releases/tag/3.0.1)
- [a9ae47a](https://github.com/nf-core/nascent/commit/a9ae47a) - Update pipeline template to [nf-core/tools 3.0.1](https://github.com/nf-core/tools/releases/tag/3.0.2)
- [bfcd97c](https://github.com/nf-core/nascent/commit/bfcd97c) - Update pipeline template to [nf-core/tools 3.1.0](https://github.com/nf-core/tools/releases/tag/3.1.0)
- [7a4e356](https://github.com/nf-core/nascent/commit/7a4e356) - Update pipeline template to [nf-core/tools 3.1.1](https://github.com/nf-core/tools/releases/tag/3.1.1)
- [7a4e356](https://github.com/nf-core/nascent/commit/debe6a9) - Update pipeline template to [nf-core/tools 3.1.2](https://github.com/nf-core/tools/releases/tag/3.1.2)
- [7a4e356](https://github.com/nf-core/nascent/commit/f60a3cb) - Update pipeline template to [nf-core/tools 3.2.0](https://github.com/nf-core/tools/releases/tag/3.2.0)
- [852b5f0](https://github.com/nf-core/nascent/commit/852b5f0) - Update pipeline template to [nf-core/tools 3.2.1](https://github.com/nf-core/tools/releases/tag/3.2.1)

### Fixed

- [#171](https://github.com/nf-core/nascent/pull/171) - Clean up MultiQC report
- [#170](https://github.com/nf-core/nascent/pull/170) - Remove "Access to undefined parameter forwardStranded" warnings
- [#173](https://github.com/nf-core/nascent/pull/173) - Fix config selectors
- [#173](https://github.com/nf-core/nascent/pull/173) - Remove STAR transcriptome run

### Changed

- [#137](https://github.com/nf-core/nascent/pull/137) - Use singularity containers for PINTS
- [#142](https://github.com/nf-core/nascent/pull/142) - Updated CHM13 references
- [#171](https://github.com/nf-core/nascent/pull/171) - Use assertAll in tests
- [#165](https://github.com/nf-core/nascent/pull/165) - groHMM overhaul. Removed R mclapply calls and replaced with Nextflow scatter gather for parameter tuning. This creates a job for each parameter set.
- [#174](https://github.com/nf-core/nascent/pull/174) - PINTS Scatter gather pattern by chromosome
- [#178](https://github.com/nf-core/nascent/pull/178) - Remove groHMM parameter tuning publishing and remove `each` inputs from parameter tuning module

### Removed

- [[#165](https://github.com/nf-core/nascent/pull/165)] - Removed support for groHMM tuning files.

## v2.2.0 - 2024-03-05

### Added

- [9712163](https://github.com/nf-core/nascent/commit/97121638eb77e175b912ff45a669426e532c5d7f) - Update pipeline template to [nf-core/tools 2.10](https://github.com/nf-core/tools/releases/tag/2.10)
- [15b8ff3](https://github.com/nf-core/nascent/commit/15b8ff31cd43ec2e330ce7958bd6d7d65529b4d3) - Update pipeline template to [nf-core/tools 2.11](https://github.com/nf-core/tools/releases/tag/2.11)
- [ec24cfb](https://github.com/nf-core/nascent/commit/ec24cfb2646904bcc78379a071b50b53a855b9a9) - Update pipeline template to [nf-core/tools 2.11.1](https://github.com/nf-core/tools/releases/tag/2.11.1)
- [1494fff](https://github.com/nf-core/nascent/commit/1494fff2ecd8b498e19d7d0fa3f7ee0f71088ab4) - Update pipeline template to [nf-core/tools 2.12](https://github.com/nf-core/tools/releases/tag/2.12)
- [[#130](https://github.com/nf-core/nascent/pull/130)] - AWS Mega Tests
- [[#132](https://github.com/nf-core/nascent/pull/132)] - Add Bowtie 2 as an aligner option

### Changed

- [[#117](https://github.com/nf-core/nascent/pull/117)] - Use fromSamplesheet

## v2.1.1 - 2023-02-17

### Fixed

- [[#109](https://github.com/nf-core/nascent/pull/109)] - Using AWS igenomes or passing a pre-made index fails because of an update to the module expects them to have a metamap. Generation was still working.

## v2.1.0 - 2023-02-15

### Added

- [[#94](https://github.com/nf-core/nascent/pull/94)] - Add a second BEDTools intersect step to allow filtering and overlapping in the same workflow.
- [[#101](https://github.com/nf-core/nascent/pull/101)] - Initialized nf-test

### Changed

- [[#103](https://github.com/nf-core/nascent/pull/103)] - Updated Modules

### Fixed

- [[841ae62](https://github.com/nf-core/nascent/commit/841ae62)] - Updated PINTS version from 1.1.6 to 1.1.8 ([Fixes an issue where PINTS fails if one of the predictions was empty](https://github.com/hyulab/PINTS/issues/12))
- [[#97](https://github.com/nf-core/nascent/pull/97)] - Add HOMER channels to fix error about "Missing workflow output parameter: homer_peaks" when homer is skipped
- Add missing DOIs (@apeltzer)

## v2.0.0 - 2022-10-24

### Added

- DSL2 conversion
- [[#28](https://github.com/nf-core/nascent/issues/28)] - Add DRAGMAP alignment
- [[#64](https://github.com/nf-core/nascent/pull/64)] - Add CHM13 igenomes config
- [[#39](https://github.com/nf-core/nascent/issues/39)] - Add PINTS for TSS identification
- [[#71](https://github.com/nf-core/nascent/issues/71)] - Add FASTP for adapter trimming
- [[#77](https://github.com/nf-core/nascent/issues/77)] - Add dedup subworkflow

### Fixed

- [[#33](https://github.com/nf-core/nascent/issues/33)] - groHMM works on full runs. Added the keep standard chromosomes function to standardize bam files.

### Dependencies

- Updated Nextflow version to `v21.10.6`

## v1.0.1 - 2020-03-03

Update to the container to meet the latest template requirements, and dependencies for new features in an upcoming PR (R and Picard tools).

## v1.0 - 2019-04-16

Initial release of nf-core/nascent, created with the [nf-core](http://nf-co.re/) template.
