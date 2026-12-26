# nf-core/nascent: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Preprocessing](#preprocessing)
  - [FastQC](#fastqc) - Raw read QC
  - [fastp](#fastp) - Adapter and quality trimming
- [Alignment](#alignment)
  - [bwa](#bwa) - Mapping low-divergent sequences against a large reference genome
  - [bwa-mem2](#bwa-mem2) - The next version of bwa-mem
  - [MiniBWA](#minibwa) - Successor of bwa-mem for short-read alignment
  - [DRAGMAP](#dragmap) - Open-source software implementation of the DRAGEN mapper
  - [Bowtie 2](#bowtie-2) - A fast and sensitive gapped read aligner
  - [HISAT2](#hisat2) - A fast and sensitive gapped read aligner
  - [STAR](#star) - Spliced read aligner
- [Alignment post-processing](#alignment-post-processing)
  - [SAMtools](#samtools) - Sort and index alignments
  - [UMI-tools dedup](#umi-tools-dedup) - UMI-based deduplication
- [Quality control](#quality-control)
  - [RSeQC](#rseqc) - Various RNA-seq QC metrics
  - [Preseq](#preseq) - Estimation of library complexity
  - [BBMap](#bbmap) - Analyzes the sequencing coverage
- [Coverage Graphs](#coverage-graphs)
  - [deepTools bamcoverage](#deeptools-bamcoverage) - Create bigWig coverage files
  - [PINTS visualizer](#pints-visualizer) - Create bigWig files of the RNA ends PINTS calls peaks on
- [Transcript Identification](#transcript-identification)
  - [GroHMM](#grohmm) - Predicts transcripts from aligned GROSeq data in the form of bed files.
  - [HOMER](#homer) - Transcript identification from GROSeq data
  - [PINTS](#pints) - Identifies transcriptional regulatory elements (TREs) identified from nascent-transcript sequencing.
  - [BEDTools intersect](#bedtools-intersect) - Merging and filtering of predicted TREs
- [Quantification](#quantification)
  - [featureCounts](#featurecounts) - Read counting over genes and predicted transcripts
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

## Preprocessing

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/fastqc`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

:::note
The FastQC plots displayed in the MultiQC report shows _untrimmed_ reads. They may contain adapter sequence and potentially regions with low quality.
:::

### fastp

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/fastp`
  - `*.fastp.html`: Trimming report in html format.
  - `*.fastp.json`: Trimming report in json format.
  - `*.fastp.log`: Trimming log file.

</details>

[fastp](https://github.com/OpenGene/fastp) is a tool designed to provide fast, all-in-one preprocessing for FastQ files. It has been developed in C++ with multithreading support to achieve higher performance. fastp is used in this pipeline for standard adapter trimming and quality filtering.

![MultiQC - fastp filtered reads plot](images/mqc_fastp_plot.png)

## Alignment

### bwa

<details markdown="1">
<summary>Output files</summary>

- `bwa/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments to the reference genome (`<SAMPLE>.sorted.bam` with `--bam`).
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.sorted.bam.bai` with `--bam`).

</details>

[BWA](https://github.com/lh3/bwa) is a software package for mapping low-divergent sequences against a large reference genome. The aligned reads are then coordinate-sorted with [samtools](https://www.htslib.org/doc/samtools.html).

### bwa-mem2

<details markdown="1">
<summary>Output files</summary>

- `bwamem2/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments to the reference genome (`<SAMPLE>.sorted.bam` with `--bam`).
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.sorted.bam.bai` with `--bam`).

</details>

[BWA-mem2](https://github.com/bwa-mem2/bwa-mem2) is a software package for mapping low-divergent sequences against a large reference genome. The aligned reads are then coordinate-sorted with [samtools](https://www.htslib.org/doc/samtools.html).

### MiniBWA

<details markdown="1">
<summary>Output files</summary>

- `minibwa/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments to the reference genome (`<SAMPLE>.sorted.bam` with `--bam`).
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.sorted.bam.bai` with `--bam`).
- `minibwa/log/`
  - `*.minibwa.log`: Log of the stderr from the aligner.

</details>

[MiniBWA](https://github.com/lh3/minibwa) is a successor of BWA-MEM for short-read alignment. The aligned reads are coordinate-sorted with [samtools](https://www.htslib.org/doc/samtools.html).

### DRAGMAP

<details markdown="1">
<summary>Output files</summary>

- `dragmap/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments to the reference genome (`<SAMPLE>.sorted.bam` with `--bam`).
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.sorted.bam.bai` with `--bam`).
- `dragmap/log/`
  - `*.dragmap.log`: Log of the stderr from the aligner

</details>

[DragMap](https://github.com/Illumina/dragmap) is an open-source software implementation of the DRAGEN mapper, which the Illumina team created so that we would have an open-source way to produce the same results as their proprietary DRAGEN hardware. The aligned reads are then coordinate-sorted with [samtools](https://www.htslib.org/doc/samtools.html).

### Bowtie 2

<details markdown="1">
<summary>Output files</summary>

- `bowtie2/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments to the reference genome (`<SAMPLE>.sorted.bam` with `--bam`).
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.sorted.bam.bai` with `--bam`).
- `bowtie2/log/`
  - `*.bowtie2.log`: Log of the stderr from the aligner

</details>

[Bowtie 2](https://github.com/BenLangmead/bowtie2) is an ultrafast and memory-efficient tool for aligning sequencing reads to long reference sequences. It is particularly good at aligning reads of about 50 up to 100s or 1,000s of characters, and particularly good at aligning to relatively long (e.g. mammalian) genomes. Bowtie 2 indexes the genome with an FM Index to keep its memory footprint small: for the human genome, its memory footprint is typically around 3.2 GB. Bowtie 2 supports gapped, local, and paired-end alignment modes.

The aligned reads are then coordinate-sorted with [samtools](https://www.htslib.org/doc/samtools.html).

### HISAT2

<details markdown="1">
<summary>Output files</summary>

- `hisat2/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments to the reference genome (`<SAMPLE>.sorted.bam` with `--bam`).
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.sorted.bam.bai` with `--bam`).
- `hisat2/log/`
  - `*.hisat2.summary.log`: HISAT2 alignment report containing the mapping results summary.

</details>

[HISAT2](http://daehwankimlab.github.io/hisat2/) is a fast and sensitive alignment program for mapping next-generation sequencing reads (both DNA and RNA) to a population of human genomes as well as to a single reference genome. It introduced a new indexing scheme called a Hierarchical Graph FM index (HGFM) which when combined with several alignment strategies, enable rapid and accurate alignment of sequencing reads. The HISAT2 route through the pipeline is a good option if you have memory limitations on your compute.

You can choose to align your data with HISAT2 by providing the `--aligner hisat2` parameter. The pipeline does not build a HISAT2 index, so `--hisat2_index` has to be provided unless the selected `--genome` defines one.

### STAR

<details markdown="1">
<summary>Output files</summary>

- `star/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments to the reference genome (`<SAMPLE>.sorted.bam` with `--bam`).
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.sorted.bam.bai` with `--bam`).
- `star/log/`
  - `*.Log.final.out`: STAR alignment report containing the mapping results summary.
  - `*.Log.out` and `*.Log.progress.out`: STAR log files containing detailed information about the run.
  - `*.SJ.out.tab`: File containing filtered splice junctions detected after mapping the reads.
- `star/samtools_stats/`
  - SAMtools `<SAMPLE>_genome.flagstat`, `<SAMPLE>_genome.idxstats` and `<SAMPLE>_genome.stats` files generated from the alignment files.
- `star/star/`
  - STAR index generated by the pipeline when `--star_index` is not provided.

</details>

[STAR](https://github.com/alexdobin/STAR) is a read aligner designed for splice aware mapping typical of RNA sequencing data. You can choose to align your data with STAR by providing the `--aligner star` parameter. The aligned reads are then coordinate-sorted with [samtools](https://www.htslib.org/doc/samtools.html).

## Alignment post-processing

### SAMtools

<details markdown="1">
<summary>Output files</summary>

- `<ALIGNER>/`
  - `<SAMPLE>.sorted.cram`: Coordinate sorted CRAM file containing read alignments.
  - `<SAMPLE>.sorted.cram.crai`: CRAI index file for the coordinate sorted CRAM file.
  - `<SAMPLE>.sorted.bam` and `<SAMPLE>.sorted.bam.bai`: The same alignments as a BAM file with its BAI index. Published instead of the CRAM files if `--bam` is specified.
- `<ALIGNER>/samtools_stats/`
  - SAMtools `<SAMPLE>.sorted.bam.flagstat`, `<SAMPLE>.sorted.bam.idxstats` and `<SAMPLE>.sorted.bam.stats` files generated from the alignment files. With `--aligner star` they are named `<SAMPLE>_genome.flagstat`, `<SAMPLE>_genome.idxstats` and `<SAMPLE>_genome.stats`.

</details>

The original BAM files generated by the selected alignment algorithm are further processed with [SAMtools](http://samtools.sourceforge.net/) to sort them by coordinate, for indexing, as well as to generate read mapping statistics.

The sorted alignments are published as [CRAM](https://www.htslib.org/workflow/cram.html) files, following the [nf-core recommendation on file formats](https://nf-co.re/docs/specifications/pipelines/recommendations/file_formats). CRAM files are smaller than BAM files because they only store the differences to the reference genome. That is also why they can only be read together with the genome FASTA file that was used for the run, for example `samtools view --reference genome.fa <SAMPLE>.sorted.cram`. Use `--bam` to publish BAM files instead, see the [usage documentation](https://nf-co.re/nascent/usage#alignment-file-format).

All steps of the pipeline read the BAM files, so the results are the same with and without `--bam`. Alignments that are only an intermediate step are not published: the alignments before deduplication with `--with_umi`, and the alignments merged per group that [PINTS](#pints) is run on.

![MultiQC - SAMtools alignment scores plot](images/mqc_samtools_mapped.png)

![MultiQC - SAMtools mapped reads per contig plot](images/mqc_samtools_idxstats.png)

### UMI-tools dedup

<details markdown="1">
<summary>Output files</summary>

- `<ALIGNER>/`
  - `<SAMPLE>.umi_dedup.sorted.cram`: Coordinate sorted CRAM file containing the deduplicated read alignments (`<SAMPLE>.umi_dedup.sorted.bam` with `--bam`).
  - `<SAMPLE>.umi_dedup.sorted.cram.crai`: CRAI index file for the CRAM file (`<SAMPLE>.umi_dedup.sorted.bam.bai` with `--bam`).
- `<ALIGNER>/umitools/`
  - `*_edit_distance.tsv`: Reports the (binned) average edit distance between the UMIs at each position.
  - `*_per_umi.tsv`: UMI-level summary statistics.
  - `*_per_umi_per_position.tsv`: Tabulates the counts for unique combinations of UMI and position.
- `<ALIGNER>/umitools/genomic_dedup_log/`
  - `*.log`: Log of the UMI-tools `dedup` command.
- `<ALIGNER>/samtools_stats/`
  - SAMtools `<SAMPLE>.umi_dedup.sorted.bam.flagstat`, `<SAMPLE>.umi_dedup.sorted.bam.idxstats` and `<SAMPLE>.umi_dedup.sorted.bam.stats` files generated from the deduplicated alignment files.

The `*.tsv` files are only generated if `--umitools_dedup_stats` is specified. Their content is explained in more detail in the [UMI-tools documentation](https://umi-tools.readthedocs.io/en/latest/reference/dedup.html#dedup-specific-options).

</details>

If `--with_umi` is specified, the reads are deduplicated based on both mapping and UMI barcode information using the UMI-tools `dedup` command. The UMIs have to be in the read names already, for example by passing the fastp UMI options through `ext.args`. The deduplicated alignments are used for all downstream steps, and they are published instead of the `<SAMPLE>.sorted.*` alignments from before the deduplication.

## Quality control

### RSeQC

<details markdown="1">
<summary>Output files</summary>

- `quality_control/rseqc/infer_experiment/`
  - `*.infer_experiment.txt`: File containing fraction of reads mapping to given strandedness configurations.
- `quality_control/rseqc/read_distribution/`
  - `*.read_distribution.txt`: File containing fraction of reads mapping to genome feature e.g. CDS exon, 5’UTR exon, 3’ UTR exon, Intron, Intergenic etc.
- `quality_control/rseqc/read_duplication/pdf/`
  - `*.DupRate_plot.pdf`: PDF file containing read duplication plot.
- `quality_control/rseqc/read_duplication/rscript/`
  - `*.DupRate_plot.r`: R script used to generate plot.
- `quality_control/rseqc/read_duplication/xls/`
  - `*.pos.DupRate.xls`: Read duplication rate determined from mapping position of read. First column is "occurrence" or duplication times, second column is number of uniquely mapped reads.
  - `*.seq.DupRate.xls`: Read duplication rate determined from sequence of read. First column is "occurrence" or duplication times, second column is number of uniquely mapped reads.

</details>

[RSeQC](http://rseqc.sourceforge.net/) is a package of scripts designed to evaluate the quality of RNA-seq data. This pipeline runs `infer_experiment.py`, `read_distribution.py` and `read_duplication.py`.

The majority of RSeQC scripts generate output files which can be plotted and summarised in the MultiQC report.

### Preseq

<details markdown="1">
<summary>Output files</summary>

- `quality_control/preseq/`
  - `*.lc_extrap.txt`: Preseq expected future yield file.
  - `*.c_curve.txt`: Preseq cumulative coverage curve file.
- `quality_control/preseq/log/`
  - `*.command.log`: Standard error output from command.

</details>

The [Preseq](http://smithlabresearch.org/software/preseq/) package is aimed at predicting and estimating the complexity of a genomic sequencing library, equivalent to predicting and estimating the number of redundant reads from a given sequencing depth and how many will be expected from additional sequencing using an initial sequencing experiment. The estimates can then be used to examine the utility of further sequencing, optimize the sequencing depth, or to screen multiple libraries to avoid low complexity samples. A shallow curve indicates that the library has reached complexity saturation and further sequencing would likely not add further unique reads. The dashed line shows a perfectly complex library where total reads = unique reads. Note that these are predictive numbers only, not absolute. The MultiQC plot can sometimes give extreme sequencing depth on the X axis - click and drag from the left side of the plot to zoom in on more realistic numbers.

![MultiQC - Preseq library complexity plot](images/mqc_preseq_plot.png)

### BBMap

<details markdown="1">
<summary>Output files</summary>

- `quality_control/bbsplit/`
  - `*.coverage.hist.txt`: Histogram of read coverage over each chromosome
  - `*.coverage.stats.txt`: Coverage stats broken down by chromosome including %GC, pos/neg read coverage, total coverage, etc.

</details>

[BBMap](https://github.com/BioInfoTools/BBMap/blob/master/sh/pileup.sh) includes a tool called `pileup`, which analyzes the sequencing coverage for each sample.

## Coverage Graphs

### deepTools bamcoverage

<details markdown="1">
<summary>Output files</summary>

- `coverage_graphs/`
  - `*.minus.bigWig`: Sample coverage file (negative strand only) in bigWig format
  - `*.plus.bigWig`: Sample coverage file (positive strand only) in bigWig format

</details>

For PROseq data, the pipeline uses deepTools bamcoverage to generate strand-specific coverage files. The strand handling is configured to:

- Report the 5' end of RNA (--MAP5=TRUE)
- Report on the opposite strand for PROseq (--OPP=TRUE)
- Use the 5' end of R1 reads (--RNA5=R1_5prime)

This ensures correct strand-specificity for PROseq data where the RNA strand is opposite to the sequenced read strand.

### PINTS visualizer

<details markdown="1">
<summary>Output files</summary>

- `coverage_graphs/`
  - `*_pl.bw`: Number of RNA ends per base on the plus strand in bigWig format
  - `*_mn.bw`: Number of RNA ends per base on the minus strand in bigWig format, as negative values

</details>

[`pints_visualizer`](https://pints.yulab.org/) writes the single-base signal that PINTS calls peaks on: for every position, the number of reads whose RNA end falls on it. Which end of the read is counted depends on `--assay_type`. Only reads with a mapping quality of at least 30 on contigs whose name starts with `chr` are counted (the `pints_visualizer` defaults). Unlike the deepTools tracks above, these files are not smoothed or binned, which makes them the better choice for looking at transcription start sites.

## Transcript Identification

### HOMER

<details markdown="1">
<summary>Output files</summary>

- `transcript_identification/homer/`
  - `*.bed`: HOMER Nascent RNA (GroSeq) transcripts after pos2bed
  - `*.peaks.txt`: HOMER Nascent RNA (GroSeq) transcripts
  - `*.bedGraph.gz`: UCSC bedGraph
  - `*_tagdir`: homer tagdir
- `reference/`
  - `<uniqmap name>/`: the HOMER uniqmap as passed to HOMER, with up to one `<contig>.p.uniqmap` and `<contig>.n.uniqmap` file per contig. It is named after the `--homer_uniqmap` directory, or the zip without `.zip` (only for GROseq with `--use_homer_uniqmap` and `--save_reference`)

</details>

[HOMER](http://homer.ucsd.edu) HOMER (Hypergeometric Optimization of Motif EnRichment) is a suite of tools for Motif Discovery and next-gen sequencing analysis. It is a collection of command line programs for UNIX-style operating systems written in Perl and C++. HOMER was primarily written as a de novo motif discovery algorithm and is well suited for finding 8-20 bp motifs in large scale genomics data. HOMER contains many useful tools for analyzing ChIP-Seq, GRO-Seq, RNA-Seq, DNase-Seq, Hi-C and numerous other types of functional genomics sequencing data sets.

For now the pipeline only supports the HOMER groseq workflow, feel free to open an issue or PR if you'd like to see others. For more information about how to use HOMER, see the [GRO-Seq Analysis Tutorial](http://homer.ucsd.edu/homer/ngs/groseq/groseq.html).

Per the [HOMER GRO-Seq Analysis Tutorial](http://homer.ucsd.edu/homer/ngs/groseq/groseq.html):

> In the case of technical replicates (i.e. runs from the same sequencing library), it is advisable to always "pool" the data. If they are biological replicates, it is often a good idea to keep them separate for and take advantage of their variability to refine your analysis. For some types of analysis, such as transcript identification, it is a good idea to create a single META-experiment that contains all of the GRO-Seq reads for a given cell type. This will provide increased power for identifying transcripts de novo.

The pipeline will pool the reads if they are in the same group. See [#153](https://github.com/nf-core/nascent/issues/153) for the status of supporting other methods.

### PINTS

<details markdown="1">
<summary>Output files</summary>

- `transcript_identification/pints/`
  - `*_bidirectional_peaks.bed`: Bidirectional TREs (divergent + convergent) **optional**
  - `*_divergent_peaks.bed`: Divergent TREs **optional**
  - `*_unidirectional_peaks.bed`: Unidirectional TREs, maybe lncRNAs transcribed from enhancers (e-lncRNAs)

</details>

[PINTS](https://pints.yulab.org/) (Peak Identifier for Nascent Transcript Starts) is a tool used to identify narrower regions for potential regulatory elements (mainly promoters and enhancers, often referred to as a peak caller). PINTS was inspired by [MACS2](https://github.com/macs3-project/MACS) with modifications specifically implemented for identifying eRNA TSSs from genome-wide TSS-assays.

For more information about how PINTS works, see the paper [A comparison of experimental assays and analytical methods for genome-wide identification of active enhancers](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9288987/).

PINTS is run on the alignments of all samples of a group, merged with `samtools merge`. The merged BAM file is an intermediate file and is not published (before version 3.0.0 it was written to `samtools/<GROUP>.bam`). It can be recreated by running `samtools merge` on the published alignments of the samples of the group.

PINTS is run once per contig of the reference genome and the results are concatenated afterwards. PINTS fails on contigs without any signal, which is typical for unplaced, unlocalized, alternate and decoy contigs, so contigs matching the regular expression in `--pints_skip_contigs` are skipped. The default skips `chrY`, `chrM`, `chrEBV`, `chrUn_*`, `*_random`, `*_alt`, `*_fix`, `*_decoy` and GenBank-style scaffold names such as `GL000226.1` or `KI270442.1`. If your reference names its scaffolds differently, set your own expression (it replaces the default), for example `--pints_skip_contigs '^(GL|KI|JH)|^MT$'`.

### GroHMM

<details markdown="1">
<summary>Output files</summary>

- `transcript_identification/grohmm/`
  - `*.eval.txt`: Evaluation of HMM Annotations
  - `*.final.transcripts.bed`: Predicted transcripts
  - `*.tdFinal.txt`: Final quality metrics
  - `*.tdFinal_mqc.csv`: Data used for the TD plot
  - `*.tdplot_mqc.png`: TD plot included in MultiQC
  - `*.transcripts.txt`: Predicted transcripts in txt form
  - `*.tuning.csv`: The tuning csv that was used

</details>

[GroHMM](https://www.bioconductor.org/packages/release/bioc/html/groHMM.html) is a computational tool for identifying unannotated and cell type-specific transcription units from GRO-seq data. The pipeline will predict, and then repair transcripts based on known errors to generate a final set of transcripts (in the form of a bed file) for further analysis.
Tuning is performed for every combination of the hold-out parameters LtProbB and UTS within the ranges given by `--grohmm_min_ltprobb`/`--grohmm_max_ltprobb` and `--grohmm_min_uts`/`--grohmm_max_uts`. These refer to the log-transformed transition probability of switching from transcribed state to non-transcribed state and variance of the emission probability for reads in the non-transcribed state, respectively. The resulting tuning file, a comma-separated values file, lists the sum of errors and error rate per called transcript, and the combination with the lowest error rate is used for the subsequent transcript identification step. See the [usage documentation](usage.md#grohmm) for how to restrict the tuning to a single combination. groHMM only runs for `--assay_type GROseq` and can be skipped with `--skip_grohmm`.
The transcript calling step will use the two-state hidden Markov model (HMM) which GroHMM employs in order to identify boundaries of transcription across the genome in a de-novo manner. The output is a .bed file of transcripts used in downstream analysis.

For more information about how to use GROHMM, see the [tutorial](https://www.bioconductor.org/packages/release/bioc/vignettes/groHMM/inst/doc/groHMM.pdf) or [documentation](https://www.bioconductor.org/packages/release/bioc/manuals/groHMM/man/groHMM.pdf).

### BEDTools intersect

<details markdown="1">
<summary>Output files</summary>

- `transcript_identification/merged/`
  - `*_merged.bed`: PINTS unidirectional TREs of all chromosomes, sorted and merged.
- `transcript_identification/filtered/`
  - `*_filtered.bed`: Predicted transcripts that do not overlap the regions in `--filter_bed`.
- `transcript_identification/intersect/`
  - `*_intersect.bed`: Predicted transcripts that overlap the regions in `--intersect_bed`.

</details>

The pipeline optionally takes a `filter_bed`, which can then be used to filter the predicted transcripts before counting is performed, for example promoter regions to drop. It also optionally takes an `intersect_bed` with regions the predicted transcripts have to overlap, for example histone modifications such as **H3K4me1** and **H3K27ac**, which are often associated with enhancers.

From the [PINTS documentation](https://pints.yulab.org/tre_calling):

> We assume distal bidirectional transcripts are mainly from enhancer RNA transcription. To extract candidate enhancers from the pool of all TREs, we need a bed file that defines proximal TREs (promoters), then we can use bedtools to extract distal TREs as follows:

> `bedtools intersect -a SampleA_1_bidirectional_peaks.bed -b promoters.bed -v > SampleA_1_bidirectional_peaks.distalTREs.bed`

They've also created some bed files that might be useful for analysis.

> We have prepared promoter reference bed files (500 bp regions flanking protein-coding transcripts) for human and mouse genomes:

- [promoter for hg38](https://pints.yulab.org/ref/examples/promoters_1kb_tss_centered.bed.gz): based on GENCODE annotation (v24)
- [promoter for hg19](https://pints.yulab.org/ref/examples/hg19_promoters_1kb_tss_centered.bed.gz): based on GENCODE annotation (v19)
- [promoter for mm10](https://pints.yulab.org/ref/examples/mm10_promoters_1kb_tss_centered.bed.gz): based on GENCODE annotation (m23)

## Quantification

### featureCounts

<details markdown="1">
<summary>Output files</summary>

- `quantification/gene/`
  - `*.featureCounts.txt`: featureCounts gene-level quantification results for each group of samples.
  - `*.featureCounts.txt.summary`: featureCounts summary file containing overall statistics about the counts.
- `quantification/nascent/`
  - `*.featureCounts.txt`: featureCounts quantification results of the predicted nascent transcripts for each group of samples.
  - `*.featureCounts.txt.summary`: featureCounts summary file of the nascent transcripts containing overall statistics about the counts.

</details>

[featureCounts](http://bioinf.wehi.edu.au/featureCounts/) from the [Subread](http://subread.sourceforge.net/) package is a quantification tool used to summarise the mapped read distribution over genomic features such as genes, exons, promotors, gene bodies, genomic bins and chromosomal locations. We can also use featureCounts to count overlaps with different classes of genomic features. This provides an additional QC to check which features are most abundant in the sample, and to highlight potential problems such as rRNA contamination.

<!-- TODO Add example plot -->

## Workflow reporting and genomes

### Reference genome files

<details markdown="1">
<summary>Output files</summary>

- `reference/`
  - `*.fa`, `*.gtf`, `*.gff`, `*.bed`, `.tsv`: If the `--save_reference` parameter is provided then all of the genome reference files will be placed in this directory.
  - `bwa/`: Directory containing bwa indices.
  - `bwa-mem2/`: Directory containing bwa-mem2 indices.
  - `dragmap/`: Directory containing DRAGMAP indices.
  - `bowtie2/`: Directory containing bowtie2 indices.

</details>

A number of genome-specific files are generated by the pipeline because they are required for the downstream processing of the results. If the `--save_reference` parameter is provided then these will be saved in the `reference/` directory. It is recommended to use the `--save_reference` parameter if you are using the pipeline to build new indices so that you can save them somewhere locally. The index building step can be quite a time-consuming process and it permits their reuse for future runs of the pipeline to save disk space.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
