// HOMER's `findPeaks -uniqmap <dir>` only opens `<dir>/<contig>.p.uniqmap` and `<dir>/<contig>.n.uniqmap`,
// and silently treats a missing file as "nothing is mappable", so no transcripts are called.
process PREPARE_UNIQMAP {
    tag "${uniqmap}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/gawk:5.3.0'
        : 'biocontainers/gawk:5.3.0'}"

    input:
    path uniqmap, stageAs: 'input/*'
    path chrom_sizes

    output:
    path "prepared/*", type: 'dir', emit: uniqmap
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    outdir="prepared/\$(basename ${uniqmap})"
    mkdir -p "\$outdir"

    find -L ${uniqmap} -type f \\( -name '*.p.uniqmap' -o -name '*.n.uniqmap' \\) ! -name '._*' | sort > found.txt

    # Write "<source> <tab> <HOMER file name>" for every uniqmap file. A name that already is a contig is kept,
    # otherwise leading "<prefix>_" parts are removed until it is one (GRCh38_chr21 -> chr21).
    awk '
        BEGIN { FS = OFS = "\\t" }
        NR == FNR { contig[\$1] = 1; next }
        {
            files++
            name = \$0
            sub(/.*\\//, "", name)
            suffix = substr(name, length(name) - 9)
            stem = substr(name, 1, length(name) - 10)
            chrom = stem
            while (!(chrom in contig) && index(chrom, "_")) chrom = substr(chrom, index(chrom, "_") + 1)
            if (chrom in contig) matched++
            else chrom = stem
            target = chrom suffix
            if (target in source) {
                print "ERROR: " source[target] " and " \$0 " would both be named " target > "/dev/stderr"
                failed = 1
                exit 1
            }
            source[target] = \$0
            print \$0, target
        }
        END {
            if (!failed && !matched) {
                print "ERROR: none of the " files + 0 " .p.uniqmap/.n.uniqmap files in the HOMER uniqmap is named after a contig of the genome, so HOMER would silently call no transcripts." > "/dev/stderr"
                exit 1
            }
        }
    ' ${chrom_sizes} found.txt > rename.tsv

    while IFS="\$(printf '\\t')" read -r source target; do
        cp -L "\$source" "\$outdir/\$target"
    done < rename.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk -W version 2>&1 | sed -n '1{s/,.*//;p}')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p "prepared/\$(basename ${uniqmap})"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk -W version 2>&1 | sed -n '1{s/,.*//;p}')
    END_VERSIONS
    """
}
