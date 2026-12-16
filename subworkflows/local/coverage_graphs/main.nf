/*
 * Create bigWig and bedGraph files
 */

include { DEEPTOOLS_BAMCOVERAGE as DEEPTOOLS_BAMCOVERAGE_PLUS  } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { DEEPTOOLS_BAMCOVERAGE as DEEPTOOLS_BAMCOVERAGE_MINUS } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { FLIP_STRAND                                          } from '../../../modules/local/flip_strand'
include { PINTS_VISUALIZER                                     } from '../../../modules/local/pints/visualizer'

workflow COVERAGE_GRAPHS {
    take:
    bam_bai
    sizes
    fasta
    fai

    main:

    bam = bam_bai.map { [it[0], it[1]] }

    ch_versions = Channel.empty()

    DEEPTOOLS_BAMCOVERAGE_PLUS(
        bam_bai,
        fasta,
        fai,
    )
    ch_versions = ch_versions.mix(DEEPTOOLS_BAMCOVERAGE_PLUS.out.versions.first())

    DEEPTOOLS_BAMCOVERAGE_MINUS(
        bam_bai,
        fasta,
        fai,
    )
    ch_versions = ch_versions.mix(DEEPTOOLS_BAMCOVERAGE_MINUS.out.versions.first())

    ch_plus_minus = DEEPTOOLS_BAMCOVERAGE_PLUS.out.bigwig.join(DEEPTOOLS_BAMCOVERAGE_MINUS.out.bigwig)

    if (params.assay_type in ["PROseq", "PROcap"]) {
        // FIXME FLIP_STRAND declares a single bigWig, so only the plus strand has ever been staged.
        // Pass it explicitly: Nextflow >=26.04 rejects the [meta, plus, minus] tuple outright.
        FLIP_STRAND(
            ch_plus_minus.map { meta, plus, _minus -> [meta, plus] }
        )
        ch_versions = ch_versions.mix(FLIP_STRAND.out.versions.first())
        ch_plus_minus = FLIP_STRAND.out.flipped_bigwig
    }

    PINTS_VISUALIZER(
        bam,
        params.assay_type,
    )
    ch_versions = ch_versions.mix(PINTS_VISUALIZER.out.versions.first())
    ch_pints_plus_minus = PINTS_VISUALIZER.out.plus_bw.join(PINTS_VISUALIZER.out.minus_bw)

    emit:
    plus_minus       = ch_plus_minus
    pints_plus_minus = ch_pints_plus_minus
    versions         = ch_versions
}
