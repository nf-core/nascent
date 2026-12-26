nextflow.enable.dsl = 2

process BUILD {
    container 'rocker/r-ver:4.3.3'

    input:
    path 'groHMM.tar.gz'
    path tools

    output:
    path '*.so', arity: '2'

    script:
    '''
    bash build.sh
    '''
}

process PREPARE {
    input:
    path bam, name: 'reads*.bam'
    path gtf, name: 'genes.gtf'
    path prepare

    output:
    path 'shared.tuning.rds'

    script:
    """
    Rscript $prepare --bam_files $bam --gxf $gtf --cores 1 --outprefix shared
    """
}

process BASELINE {
    tag "$uts/$lt"

    input:
    tuple val(uts), val(lt)
    path bam, name: 'reads*.bam'
    path gtf, name: 'genes.gtf'
    path 'baseline.R'

    output:
    path 'baseline.tuning.csv'

    script:
    """
    echo '30b0a96090fde2db377f9392b09057dc253966f519986a9a3a396b3cf4181c8c  baseline.R' | sha256sum -c -
    Rscript baseline.R --bam_files $bam --gxf $gtf --cores 1 --uts $uts --ltprobb $lt --outprefix baseline
    """
}

process SHARED {
    tag "$uts/$lt"

    input:
    tuple val(uts), val(lt)
    path prepared
    path tune

    output:
    path 'shared.tuning.csv'

    script:
    """
    Rscript $tune --prepared $prepared --cores 1 --uts $uts --ltprobb $lt --outprefix shared
    """
}

process GAMMA {
    tag "$uts/$lt"
    publishDir "${params.outdir}/gamma/${uts}_${lt}", mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(uts), val(lt)
    path prepared
    path tune
    path libraries
    path tools

    output:
    path 'gamma.tuning.csv', emit: row
    path 'metrics.tsv'

    script:
    """
    bash pair.sh $tune --prepared $prepared --cores 1 --uts $uts --ltprobb $lt
    mv cached.tuning.csv gamma.tuning.csv
    """
}

process REFIT {
    tag "$arm"
    publishDir "${params.outdir}/gamma/refit", mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(arm), path(table)
    path bam, name: 'reads*.bam'
    path gtf, name: 'genes.gtf'
    path caller
    path libraries
    path tools

    output:
    path "${arm}.transcripts.txt", emit: raw
    path "${arm}.final.transcripts.bed", emit: bed
    path 'metrics.tsv', optional: true

    script:
    def args = "$caller --bam_files $bam --gxf $gtf --cores 1 --memory ${task.memory.toMega()} --tuning_file $table"
    if (arm == 'gamma') {
        """
        bash pair.sh $args
        mv cached.transcripts.txt gamma.transcripts.txt
        mv cached.final.transcripts.bed gamma.final.transcripts.bed
        """
    } else {
        """
        Rscript $args --outprefix $arm
        """
    }
}

process VERIFY {
    publishDir params.outdir, mode: 'copy'

    input:
    path products, arity: '9'
    val grid

    output:
    path 'verification.txt'
    stdout emit: report

    script:
    """
    python3 - > verification.txt <<'PY'
    import csv, filecmp, math
    from pathlib import Path

    with open('baseline.tuning.csv') as f:
        rows = list(csv.DictReader(f))
    if sorted([int(r['UTS']), int(r['LtProbB'])] for r in rows) != sorted($grid):
        raise SystemExit('Missing, unexpected or duplicate parameter pair')
    if not all(math.isfinite(float(r['errorRate'])) for r in rows):
        raise SystemExit('Non-finite error rate')
    print(len(rows), 'pairs; winner:', min(rows, key=lambda r: float(r['errorRate'])))
    for suffix in ['tuning.csv', 'transcripts.txt', 'final.transcripts.bed']:
        original = Path('baseline.' + suffix)
        if not original.stat().st_size:
            raise SystemExit('Empty output: ' + suffix)
        for arm in ['shared', 'gamma']:
            if not filecmp.cmp(original, arm + '.' + suffix, shallow=False):
                raise SystemExit('Mismatch: ' + arm + '.' + suffix)
        print('Byte-identical:', suffix)
    PY
    cat verification.txt
    """
}

workflow {
    bam = file(params.bam, checkIfExists: true)
    gtf = file(params.gtf, checkIfExists: true)
    caller = file("${projectDir}/../../bin/grohmm_transcriptcalling.R")
    tune = file("$projectDir/grohmm_parametertuning.R")
    tools = [file("$projectDir/pair.sh"), file("$projectDir/fit.R")]
    source = file('https://codeload.github.com/bioc/groHMM/tar.gz/114289a2a69cd7b44473cc0347ad1915b129d3c1')
    original = file('https://raw.githubusercontent.com/nf-core/nascent/db4338c6ae6f4efcdc4ef01ca02230276df3a844/bin/grohmm_parametertuning.R')
    grid = params.full_grid ? (5..45).step(5).collectMany { u -> (-100..-400).step(50).collect { l -> [u, l] } } : [[30, -150]]
    pairs = channel.fromList(grid)

    BUILD(source, ['build.sh', 'fixture.R', 'gamma.patch'].collect { file("$projectDir/$it") })
    PREPARE(bam, gtf, file("$projectDir/grohmm_prepare.R"))
    BASELINE(pairs, bam, gtf, original)
    SHARED(pairs, PREPARE.out, tune)
    GAMMA(pairs, PREPARE.out, tune, BUILD.out, tools)

    // Match production's first-minimum tie break: sort the CSV content, not the path.
    tables = BASELINE.out.mix(SHARED.out, GAMMA.out.row)
        .collectFile(sort: 'hash', keepHeader: true, skip: 1, newLine: false, storeDir: params.outdir) {
            row -> [row.name, row.text]
        }
    REFIT(tables.map { [it.simpleName, it] }, bam, gtf, caller, BUILD.out, tools)
    VERIFY(tables.mix(REFIT.out.raw, REFIT.out.bed).collect(), grid)
    VERIFY.out.report.view()
}
