/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BED2SAF                                                  } from '../modules/local/bed2saf'

include { PREPARE_GENOME                                           } from '../subworkflows/local/prepare_genome'
include { ALIGN_BWAMEM2                                            } from '../subworkflows/local/align_bwamem2/main'
include { ALIGN_MINIBWA                                            } from '../subworkflows/local/align_minibwa/main'
include { ALIGN_DRAGMAP                                            } from '../subworkflows/local/align_dragmap/main'
include { QUALITY_CONTROL                                          } from '../subworkflows/local/quality_control.nf'
include { COVERAGE_GRAPHS                                          } from '../subworkflows/local/coverage_graphs'
include { TRANSCRIPT_INDENTIFICATION                               } from '../subworkflows/local/transcript_identification'

include { CAT_FASTQ                                                } from '../modules/nf-core/cat/fastq/main'
include { FASTP                                                    } from '../modules/nf-core/fastp/main'
include { UNTAR as UNTAR_HISAT2_INDEX                              } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_STAR_INDEX                                } from '../modules/nf-core/untar/main'
include { STAR_GENOMEGENERATE                                      } from '../modules/nf-core/star/genomegenerate/main'
include { SUBREAD_FEATURECOUNTS as SUBREAD_FEATURECOUNTS_GENE      } from '../modules/nf-core/subread/featurecounts/main'
include { SUBREAD_FEATURECOUNTS as SUBREAD_FEATURECOUNTS_PREDICTED } from '../modules/nf-core/subread/featurecounts/main'
include { SAMTOOLS_CONVERT                                         } from '../modules/nf-core/samtools/convert/main'


include { FASTQC                                                   } from '../modules/nf-core/fastqc/main'
include { MULTIQC                                                  } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap                                         } from 'plugin/nf-schema'
include { collectVersions                                          } from 'plugin/nf-core-utils'
include { paramsSummaryMultiqc                                     } from 'plugin/nf-core-utils'
include { methodsDescriptionText                                   } from '../subworkflows/local/utils_nfcore_nascent_pipeline'

//
// SUBWORKFLOW: Consisting entirely of nf-core/modules
//
include { FASTQ_ALIGN_BWA                                          } from '../subworkflows/nf-core/fastq_align_bwa/main'
include { FASTQ_ALIGN_BOWTIE2                                      } from '../subworkflows/nf-core/fastq_align_bowtie2/main'
include { FASTQ_ALIGN_HISAT2                                       } from '../subworkflows/nf-core/fastq_align_hisat2/main'
include { FASTQ_ALIGN_STAR                                         } from '../subworkflows/nf-core/fastq_align_star/main'
include { BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS                        } from '../subworkflows/nf-core/bam_dedup_stats_samtools_umitools/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NASCENT {
    take:
    ch_samplesheet   // channel: samplesheet read in from --input
    ch_fasta
    ch_gtf
    ch_gff
    ch_gene_bed
    ch_bwa_index
    ch_bwamem2_index
    ch_minibwa_index
    ch_dragmap
    ch_bowtie2_index
    ch_hisat2_index
    ch_star_index
    ch_uniqmap

    main:

    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()
    //
    // SUBWORKFLOW: Uncompress and prepare reference genome files
    //

    // HACK Rework this because of nf-validation
    def prepareToolIndices = []
    if (!params.skip_alignment) {
        prepareToolIndices << params.aligner
    }
    PREPARE_GENOME(
        prepareToolIndices,
        ch_fasta,
        ch_gtf,
        ch_gff,
        ch_gene_bed,
        ch_bwa_index,
        ch_bwamem2_index,
        ch_minibwa_index,
        ch_dragmap,
        ch_bowtie2_index,
        ch_hisat2_index,
        // Only HOMER reads the uniqmap, and it only runs for GROseq
        params.assay_type == "GROseq" ? ch_uniqmap : []
    )
    ch_versions = ch_versions.mix(PREPARE_GENOME.out.versions)
    ch_fasta = PREPARE_GENOME.out.fasta.map { fasta -> [[id: fasta.baseName], fasta] }

    //
    // MODULE: Concatenate FastQ files from the same sample if required
    //
    // A sample sequenced once has one FastQ (single-end) or two (paired-end).
    // Anything more means the sample was sequenced across multiple runs/lanes.
    ch_samplesheet
        .branch { meta, fastqs ->
            single: fastqs.size() == (meta.single_end ? 1 : 2)
            multiple: true
        }
        .set { ch_fastq }

    CAT_FASTQ(ch_fastq.multiple)
    ch_cat_fastq = CAT_FASTQ.out.reads.mix(ch_fastq.single)
    ch_versions = ch_versions.mix(CAT_FASTQ.out.versions.first())

    //
    // MODULE: Run FastQC
    //
    FASTQC(
        ch_cat_fastq
    )

    ch_reads = Channel.empty()
    if (!params.skip_trimming) {
        FASTP(ch_cat_fastq, [], false, false, false)
        ch_reads = FASTP.out.reads
        ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.collect { it[1] })
        ch_versions = ch_versions.mix(FASTP.out.versions.first())
    }
    else {
        ch_reads = ch_cat_fastq
    }

    //
    // SUBWORKFLOW: Alignment with BWA
    //
    ch_genome_bam = Channel.empty()
    ch_genome_bai = Channel.empty()
    ch_samtools_stats = Channel.empty()
    ch_samtools_flagstat = Channel.empty()
    ch_samtools_idxstats = Channel.empty()
    ch_bowtie2_multiqc = Channel.empty()
    if (!params.skip_alignment && params.aligner == 'bwa') {
        FASTQ_ALIGN_BWA(
            ch_reads,
            PREPARE_GENOME.out.bwa_index,
            false,
            ch_fasta
        )
        ch_genome_bam = FASTQ_ALIGN_BWA.out.bam
        ch_genome_bai = FASTQ_ALIGN_BWA.out.bai
        ch_samtools_stats = FASTQ_ALIGN_BWA.out.stats
        ch_samtools_flagstat = FASTQ_ALIGN_BWA.out.flagstat
        ch_samtools_idxstats = FASTQ_ALIGN_BWA.out.idxstats

        ch_versions = ch_versions.mix(FASTQ_ALIGN_BWA.out.versions)
    }
    else if (!params.skip_alignment && params.aligner == 'bwamem2') {
        ALIGN_BWAMEM2(
            ch_reads,
            PREPARE_GENOME.out.bwa_index,
            false,
            ch_fasta
        )
        ch_genome_bam = ALIGN_BWAMEM2.out.bam
        ch_genome_bai = ALIGN_BWAMEM2.out.bai
        ch_samtools_stats = ALIGN_BWAMEM2.out.stats
        ch_samtools_flagstat = ALIGN_BWAMEM2.out.flagstat
        ch_samtools_idxstats = ALIGN_BWAMEM2.out.idxstats

        ch_versions = ch_versions.mix(ALIGN_BWAMEM2.out.versions)
    }
    else if (!params.skip_alignment && params.aligner == 'minibwa') {
        ALIGN_MINIBWA(
            ch_reads,
            PREPARE_GENOME.out.minibwa_index,
            false,
            ch_fasta
        )
        ch_genome_bam = ALIGN_MINIBWA.out.bam
        ch_genome_bai = ALIGN_MINIBWA.out.bai
        ch_samtools_stats = ALIGN_MINIBWA.out.stats
        ch_samtools_flagstat = ALIGN_MINIBWA.out.flagstat
        ch_samtools_idxstats = ALIGN_MINIBWA.out.idxstats

        ch_versions = ch_versions.mix(ALIGN_MINIBWA.out.versions)
    }
    else if (!params.skip_alignment && params.aligner == 'dragmap') {
        ALIGN_DRAGMAP(
            ch_reads,
            PREPARE_GENOME.out.dragmap,
            false,
            ch_fasta
        )
        ch_genome_bam = ALIGN_DRAGMAP.out.bam
        ch_genome_bai = ALIGN_DRAGMAP.out.bai
        ch_samtools_stats = ALIGN_DRAGMAP.out.stats
        ch_samtools_flagstat = ALIGN_DRAGMAP.out.flagstat
        ch_samtools_idxstats = ALIGN_DRAGMAP.out.idxstats

        ch_versions = ch_versions.mix(ALIGN_DRAGMAP.out.versions)
    }
    else if (!params.skip_alignment && params.aligner == 'bowtie2') {
        FASTQ_ALIGN_BOWTIE2(
            ch_reads,
            PREPARE_GENOME.out.bowtie2_index,
            false,
            false,
            ch_fasta
        )
        ch_genome_bam = FASTQ_ALIGN_BOWTIE2.out.bam
        ch_genome_bai = FASTQ_ALIGN_BOWTIE2.out.bai
        ch_samtools_stats = FASTQ_ALIGN_BOWTIE2.out.stats
        ch_samtools_flagstat = FASTQ_ALIGN_BOWTIE2.out.flagstat
        ch_samtools_idxstats = FASTQ_ALIGN_BOWTIE2.out.idxstats

        ch_bowtie2_multiqc = FASTQ_ALIGN_BOWTIE2.out.log_out
        ch_versions = ch_versions.mix(FASTQ_ALIGN_BOWTIE2.out.versions)
    }
    else if (!params.skip_alignment && params.aligner == 'hisat2') {
        if (!ch_hisat2_index) {
            error("--aligner hisat2 requires a pre-built index: provide --hisat2_index or a --genome that defines one. The pipeline does not build HISAT2 indices.")
        }
        if (ch_hisat2_index.endsWith('.tar.gz')) {
            ch_hisat2_index = UNTAR_HISAT2_INDEX([[:], ch_hisat2_index]).untar
            ch_versions = ch_versions.mix(UNTAR_HISAT2_INDEX.out.versions)
        }
        else {
            // TODO Give the meta from basename or genome?
            ch_hisat2_index = [[meta: "Genome"], file(ch_hisat2_index)]
        }

        FASTQ_ALIGN_HISAT2(
            ch_reads,
            ch_hisat2_index,
            [[:], []],
            ch_fasta
        )
        ch_genome_bam = FASTQ_ALIGN_HISAT2.out.bam
        ch_genome_bai = FASTQ_ALIGN_HISAT2.out.bai
        ch_samtools_stats = FASTQ_ALIGN_HISAT2.out.stats
        ch_samtools_flagstat = FASTQ_ALIGN_HISAT2.out.flagstat
        ch_samtools_idxstats = FASTQ_ALIGN_HISAT2.out.idxstats

        ch_multiqc_files = ch_multiqc_files.mix(FASTQ_ALIGN_HISAT2.out.summary.collect { it[1] })
        ch_versions = ch_versions.mix(FASTQ_ALIGN_HISAT2.out.versions)
    }
    else if (!params.skip_alignment && params.aligner == 'star') {
        if (!ch_star_index) {
            ch_star_index = STAR_GENOMEGENERATE(
                ch_fasta,
                PREPARE_GENOME.out.gtf.map { [[:], it] }
            ).index
            ch_versions = ch_versions.mix(STAR_GENOMEGENERATE.out.versions)
        }
        else if (ch_star_index.endsWith('.tar.gz')) {
            ch_star_index = UNTAR_STAR_INDEX([[:], ch_star_index]).untar
            ch_versions = ch_versions.mix(UNTAR_STAR_INDEX.out.versions)
        }
        else {
            // TODO Give the meta from basename or genome?
            ch_star_index = [[meta: "Genome"], file(ch_star_index)]
        }

        FASTQ_ALIGN_STAR(
            ch_reads,
            ch_star_index,
            PREPARE_GENOME.out.gtf.map { [[:], it] },
            false,
            '',
            '',
            ch_fasta,
            Channel.of([[:], []])
        )
        ch_genome_bam = FASTQ_ALIGN_STAR.out.bam
        ch_genome_bai = FASTQ_ALIGN_STAR.out.bai
        ch_star_log = FASTQ_ALIGN_STAR.out.log_final
        ch_multiqc_files = ch_multiqc_files.mix(FASTQ_ALIGN_STAR.out.stats.collect { it[1] })
        ch_multiqc_files = ch_multiqc_files.mix(FASTQ_ALIGN_STAR.out.flagstat.collect { it[1] })
        ch_multiqc_files = ch_multiqc_files.mix(FASTQ_ALIGN_STAR.out.idxstats.collect { it[1] })
        ch_multiqc_files = ch_multiqc_files.mix(ch_star_log.collect { it[1] })
        ch_versions = ch_versions.mix(FASTQ_ALIGN_STAR.out.versions)
    }

    if (params.with_umi) {
        BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS(
            ch_genome_bam.join(ch_genome_bai, by: [0]),
            params.umitools_dedup_stats
        )
        ch_genome_bam = BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS.out.bam
        ch_genome_bai = BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS.out.bai
        ch_samtools_stats = BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS.out.stats
        ch_samtools_flagstat = BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS.out.flagstat
        ch_samtools_idxstats = BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS.out.idxstats

        ch_multiqc_files = ch_multiqc_files.mix(BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS.out.deduplog.collect { it[1] })
        ch_versions = ch_versions.mix(BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS.out.versions)
    }

    ch_genome_bam_bai = ch_genome_bam.join(ch_genome_bai, by: [0], remainder: true)

    //
    // MODULE: Convert the final alignments to CRAM for publishing
    //
    // Every downstream step keeps reading the BAM files, which are only published with --bam
    if (!params.bam) {
        SAMTOOLS_CONVERT(
            ch_genome_bam_bai,
            ch_fasta.combine(PREPARE_GENOME.out.fai).first()
        )
    }

    QUALITY_CONTROL(
        ch_genome_bam_bai,
        PREPARE_GENOME.out.gene_bed
    )
    ch_versions = ch_versions.mix(QUALITY_CONTROL.out.versions)

    COVERAGE_GRAPHS(
        ch_genome_bam_bai,
        PREPARE_GENOME.out.chrom_sizes,
        PREPARE_GENOME.out.fasta,
        PREPARE_GENOME.out.fai
    )
    ch_versions = ch_versions.mix(COVERAGE_GRAPHS.out.versions)

    //
    // SUBWORKFLOW: Transcript indetification
    //
    ch_genome_bam
        .map { meta, bam ->
            def fmeta = meta.findAll { it.key != 'read_group' }
            // Split and take the first element
            fmeta.id = fmeta.id.split('_')[0]
            [fmeta, bam]
        }
        .groupTuple(by: [0])
        .map { it -> [it[0], it[1].flatten()] }
        .set { ch_group_bam }
    // Group the index files with bams
    ch_genome_bai
        .map { meta, bai ->
            def fmeta = meta.findAll { it.key != 'read_group' }
            // Split and take the first element
            fmeta.id = fmeta.id.split('_')[0]
            [fmeta, bai]
        }
        .groupTuple(by: [0])
        .map { it -> [it[0], it[1].flatten()] }
        .set { ch_group_bai }

    ch_group_bam_bai = ch_group_bam.join(ch_group_bai, by: [0])

    ch_gxf = ch_gff ? ch_gff : PREPARE_GENOME.out.gtf

    TRANSCRIPT_INDENTIFICATION(
        ch_group_bam_bai,
        ch_gxf,
        PREPARE_GENOME.out.fasta,
        PREPARE_GENOME.out.chrom_sizes,
        PREPARE_GENOME.out.uniqmap
    )
    ch_grohmm_multiqc = TRANSCRIPT_INDENTIFICATION.out.grohmm_td_plot.collect()
    ch_homer_multiqc = TRANSCRIPT_INDENTIFICATION.out.homer_peaks
    ch_homer_multiqc = ch_homer_multiqc.mix(TRANSCRIPT_INDENTIFICATION.out.homer_tagdir)
    ch_versions = ch_versions.mix(TRANSCRIPT_INDENTIFICATION.out.versions)

    BED2SAF(
        TRANSCRIPT_INDENTIFICATION.out.transcript_beds
    )
    ch_versions = ch_versions.mix(BED2SAF.out.versions.first())

    SUBREAD_FEATURECOUNTS_PREDICTED(
        ch_group_bam.combine(
            BED2SAF.out.saf.map { it[1] }
        )
    )
    ch_versions = ch_versions.mix(SUBREAD_FEATURECOUNTS_PREDICTED.out.versions.first())

    SUBREAD_FEATURECOUNTS_GENE(
        ch_group_bam.combine(PREPARE_GENOME.out.gtf)
    )
    ch_versions = ch_versions.mix(SUBREAD_FEATURECOUNTS_GENE.out.versions.first())

    //
    // Collate and save software versions
    //
    // collectVersions() merges the versions.yml files and the [process, tool, version] tuples
    // of the `versions` topic by process, and appends the workflow and Nextflow versions
    channel.topic('versions')
        .mix(ch_versions)
        // Read versions.yml through Nextflow's Path API so remote work directories remain supported
        .map { entry -> entry instanceof Path ? entry.text : entry }
        .unique()
        .toList()
        .map { versions -> collectVersions(versions, workflow.nextflow.version) }
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_' + 'nascent_software_' + 'mqc_' + 'versions.yml',
            sort: true,
            newLine: true
        )
        .set { ch_collated_versions }


    //
    // MODULE: MultiQC
    //

    summary_params = paramsSummaryMap(
        workflow,
        parameters_schema: "nextflow_schema.json"
    )
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml')
    )
    ch_multiqc_custom_methods_description = params.multiqc_methods_description
        ? file(params.multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description = Channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description)
    )

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_bowtie2_multiqc.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_samtools_stats.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_samtools_flagstat.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_samtools_idxstats.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.preseq_ccurve.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.preseq_lcextrap.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.readdistribution_txt.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.readduplication_seq_xls.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.readduplication_pos_xls.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.inferexperiment_txt.collect { it[1] }.ifEmpty([]))
    // MultiQC only reads the coverage histogram of BBMap pileup, not its per-contig stats
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.pileup_hist.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_grohmm_multiqc.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_homer_multiqc.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(SUBREAD_FEATURECOUNTS_PREDICTED.out.summary.collect { it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(SUBREAD_FEATURECOUNTS_GENE.out.summary.collect { it[1] }.ifEmpty([]))

    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'nascent'],
                files,
                [
                    file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                    params.multiqc_config ? file(params.multiqc_config, checkIfExists: true) : [],
                ].flatten(),
                params.multiqc_logo ? file(params.multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions // channel: [ path(versions.yml) ]
}
