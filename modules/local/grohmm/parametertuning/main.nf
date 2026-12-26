process GROHMM_PARAMETERTUNING {
    tag "${meta.id}|${UTS}|${LtProbB}"
    label 'process_high'
    // TODO: Use array's? Or should this be set at the nf-core/configs level?
    // array 10

    // Explicit lock: conda-libmamba-solver builds 404 URLs for the bioinformaticsorphanage channel
    conda "${moduleDir}/conda-lock.txt"
    // groHMM 1.39.0 with the Blood dgamma cache (#249), layered on community.wave.seqera.io/library/grohmm:833aa94cad4202ac.
    // Built with Wave from https://github.com/edmundmiller/groHMM/blob/392bebfe463c7ab57b42d101822a2b7923869c75/container/Dockerfile
    // (digest sha256:85dbbd8da15437ceef95bebd306c16658a94f8d4a186fe04ad7f8065c984d4d2). Singularity converts it from docker://.
    // Conda installs stock groHMM: identical results, without the speedup.
    container 'quay.io/nf-core/grohmm-blood:59307a7f8df78ecd'

    input:
    tuple val(meta), path(bams), path(bais), val(UTS), val(LtProbB)
    path gxf

    output:
    tuple val(meta), path("*.tuning.csv"), emit: tuning
    tuple val(meta), path("*.tuning.consensus.bed"), emit: bed
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}_${UTS}_${LtProbB}"
    """
    grohmm_parametertuning.R \\
        --bam_file ${bams} \\
        --outprefix ${prefix} \\
        --gxf ${gxf} \\
        --uts ${UTS} \\
        --ltprobb ${LtProbB} \\
        --outdir ./ \\
        --cores ${task.cpus} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        bioconductor-grohmm: \$(Rscript -e "library(groHMM); cat(as.character(packageVersion('groHMM')))")
    END_VERSIONS
    """
}
