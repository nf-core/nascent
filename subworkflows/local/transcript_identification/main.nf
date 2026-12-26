/*
 * Calls Transcripts and Transcript Start Sites and various cleaning steps
 */

include { GROHMM                                          } from '../grohmm'
include { HOMER_GROSEQ                                    } from '../../nf-core/homer_groseq'
include { PINTS_CALLER                                    } from '../../../modules/nf-core/pints/caller/main'
include { SAMTOOLS_MERGE                                  } from '../../../modules/nf-core/samtools/merge/main'
include { CAT_CAT                                         } from '../../../modules/nf-core/cat/cat/main'
include { BEDTOOLS_MERGE                                  } from '../../../modules/nf-core/bedtools/merge/main'
include { BEDTOOLS_SORT                                   } from '../../../modules/nf-core/bedtools/sort/main'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT_FILTER } from '../../../modules/nf-core/bedtools/intersect/main'
include { BEDTOOLS_INTERSECT                              } from '../../../modules/nf-core/bedtools/intersect/main'

//
// Contigs to scatter PINTS over, read from a chromosome sizes file (<contig>\t<length>).
// Contigs whose name contains a match for the `skip_pattern` regular expression are left out.
// A null or empty pattern keeps every contig.
//
def pintsContigs(chrom_sizes, skip_pattern) {
    def contigs = chrom_sizes.readLines().findAll { line -> line.trim() }.collect { line -> line.tokenize('\t')[0] }
    return skip_pattern ? contigs.findAll { contig -> !(contig =~ skip_pattern).find() } : contigs
}

//
// The PINTS scatter as [contig, others] pairs. `pints_caller --chromosome-start-with` matches a prefix,
// so the shard for `chr1` would also call `chr10` or `chr1_KI270706v1_random`. `others` lists every such
// contig, skipped ones included, for `pints_caller --filters` to leave out of the shard.
//
def pintsShards(chrom_sizes, skip_pattern) {
    def all_contigs = pintsContigs(chrom_sizes, null)
    return pintsContigs(chrom_sizes, skip_pattern).collect { contig ->
        [contig, all_contigs.findAll { other -> other != contig && other.startsWith(contig) }]
    }
}

//
// Is there at least one transcript in the BED file?
// Warns about empty BED files, since they are left out of the downstream quantification.
//
def hasTranscripts(meta, bed) {
    if (bed.size() > 0) {
        return true
    }
    log.warn("No transcripts were identified for '${meta.id}' in '${bed.name}'. It will not be used to quantify predicted transcripts.")
    return false
}

workflow TRANSCRIPT_INDENTIFICATION {
    take:
    group_bam_bai
    gxf
    fasta
    chrom_sizes
    uniqmap

    main:

    ch_versions = Channel.empty()
    ch_identification_bed = Channel.empty()

    grohmm_td_plot = Channel.empty()
    if (!params.skip_grohmm && params.assay_type == "GROseq") {
        GROHMM(group_bam_bai, gxf)
        ch_identification_bed = ch_identification_bed.mix(GROHMM.out.bed)
        grohmm_td_plot = GROHMM.out.td_plot
        ch_versions = ch_versions.mix(GROHMM.out.versions)
    }


    homer_peaks = Channel.empty()
    homer_tagdir = Channel.empty()
    if (params.assay_type == "GROseq") {
        group_bam = group_bam_bai.map { meta, bam, _bai -> [meta, bam] }
        HOMER_GROSEQ(group_bam, fasta, uniqmap)
        ch_identification_bed = ch_identification_bed.mix(HOMER_GROSEQ.out.bed)
        homer_peaks = HOMER_GROSEQ.out.peaks
        homer_tagdir = HOMER_GROSEQ.out.tagdir
        ch_versions = ch_versions.mix(HOMER_GROSEQ.out.versions)
    }

    // Scatter the chromosomes
    // Contig names come from the chromosome sizes file instead of the FASTA,
    // so a large (and possibly remote) genome doesn't have to be parsed again.
    ch_chr = chrom_sizes.flatMap { sizes -> pintsShards(sizes, params.pints_skip_contigs) }

    // NOTE https://github.com/hyulab/PINTS/issues/15
    // We want to run PINTS once per biological/technical sample.
    // Let Nextflow handle the parallelization Per the docs
    // Per the docs:
    // {SID} will be replaced with the number of samples that peaks are called from,
    // if you only provide PINTS with one sample, then {SID} will be replaced with 1,
    // if you try to use PINTS with three replicates (--bam-file A.bam B.bam C.bam),
    // then {SID} for peaks identified from A.bam will be replaced with 1.
    SAMTOOLS_MERGE(
        group_bam_bai.map { meta, bams, _bais -> [meta, bams] },
        [[], []],
        [[], []]
    )
    ch_versions = ch_versions.mix(SAMTOOLS_MERGE.out.versions.first())

    PINTS_CALLER(
        SAMTOOLS_MERGE.out.bam.combine(ch_chr),
        params.assay_type
    )
    ch_versions = ch_versions.mix(PINTS_CALLER.out.versions.first())

    // Gather the chromosomes
    // TODO Tests don't seem to hit this because there's no bidirectional_TREs
    // Need to collect all of the beds for each chromosome/sample and concatenate them
    // Nextflow makes this super easy
    // The per-contig tasks finish in an arbitrary order, so sort the BED files by name
    // to concatenate them in the same order on every run.
    ch_bidirectional_tres = PINTS_CALLER.out.unidirectional_TREs.groupTuple(by: [0]).map { meta, beds ->
        [meta, beds.flatten().sort { bed -> bed.name }]
    }

    // HACK Not sure if this is as good as reporting all of them, but it should
    // reduce the overall noise.
    CAT_CAT(ch_bidirectional_tres)
    ch_versions = ch_versions.mix(CAT_CAT.out.versions.first())
    BEDTOOLS_SORT(CAT_CAT.out.file_out, [])
    ch_versions = ch_versions.mix(BEDTOOLS_SORT.out.versions.first())
    BEDTOOLS_MERGE(BEDTOOLS_SORT.out.sorted)
    ch_identification_bed = ch_identification_bed.mix(BEDTOOLS_MERGE.out.bed)
    ch_versions = ch_versions.mix(BEDTOOLS_MERGE.out.versions.first())

    if (params.filter_bed) {
        ch_filter_bed = Channel.of(params.filter_bed)
        BEDTOOLS_INTERSECT_FILTER(ch_identification_bed.combine(ch_filter_bed.first()), chrom_sizes.map { [[:], it] })
        ch_identification_bed = BEDTOOLS_INTERSECT_FILTER.out.intersect
        ch_versions = ch_versions.mix(BEDTOOLS_INTERSECT_FILTER.out.versions.first())
    }
    if (params.intersect_bed) {
        ch_intersect_bed = Channel.of(params.intersect_bed)
        BEDTOOLS_INTERSECT(ch_identification_bed.combine(ch_intersect_bed.first()), chrom_sizes.map { [[:], it] })
        ch_identification_bed = BEDTOOLS_INTERSECT.out.intersect
        ch_versions = ch_versions.mix(BEDTOOLS_INTERSECT.out.versions.first())
    }

    ch_identification_bed
        .filter { meta, bed -> hasTranscripts(meta, bed) }
        .set { ch_identification_bed_clean }

    emit:
    grohmm_td_plot
    homer_peaks
    homer_tagdir
    transcript_beds = ch_identification_bed_clean
    versions        = ch_versions
}
