process GROHMM_TRANSCRIPTCALLING {
    tag "${meta.id}"
    label 'process_high'
    label 'process_long'

    // Explicit lock: conda-libmamba-solver builds 404 URLs for the bioinformaticsorphanage channel
    conda "${moduleDir}/conda-lock.txt"
    // groHMM 1.39.0 with the Blood dgamma cache (#249), layered on community.wave.seqera.io/library/grohmm:833aa94cad4202ac.
    // Built with Wave from https://github.com/edmundmiller/groHMM/blob/392bebfe463c7ab57b42d101822a2b7923869c75/container/Dockerfile
    // (digest sha256:85dbbd8da15437ceef95bebd306c16658a94f8d4a186fe04ad7f8065c984d4d2). Singularity converts it from docker://.
    // Conda installs stock groHMM: identical results, without the speedup.
    container 'quay.io/nf-core/grohmm-blood:59307a7f8df78ecd'

    input:
    tuple val(meta), path(bams), path(bais), path(tuning_file)
    path gxf

    output:
    tuple val(meta), path("*.transcripts.txt"), emit: transcripts
    tuple val(meta), path("*.eval.txt"), emit: eval
    tuple val(meta), path("*.transcripts.bed"), emit: transcripts_bed
    tuple val(meta), path("*.tdFinal.txt"), emit: td
    tuple val(meta), path("*.tdplot_mqc.png"), emit: td_plot
    tuple val(meta), path("*.tdFinal_mqc.csv"), emit: mqc_csv
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    grohmm_transcriptcalling.R \\
        --bam_file ${bams} \\
        --tuning_file ${tuning_file} \\
        --outprefix ${prefix} \\
        --gxf ${gxf} \\
        --outdir ./ \\
        --cores ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        bioconductor-grohmm: \$(Rscript -e "library(groHMM); cat(as.character(packageVersion('groHMM')))")
    END_VERSIONS
    """
}
