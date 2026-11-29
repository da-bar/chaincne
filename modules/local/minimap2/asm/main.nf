process MINIMAP2_ASM {
    tag "$meta.id"
    label 'process_high'

    // The image of nf-core minimap2/align (minimap2 2.30, samtools 1.23.1): built from conda on a Debian base, so it
    // has GNU gzip, whose -n keeps the gzipped PAF free of a time stamp
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/37671219cfd244eb9b33db9345d3543ffd83037419a1c57f4648aace493ec2c2/data' :
        'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce' }"

    input:
    // Target (reference) and query are staged in separate folders, so that a self-alignment (the same FASTA twice) does not collide
    tuple val(meta), path(target_fasta, stageAs: 'target/*'), path(query_fasta, stageAs: 'query/*')

    output:
    tuple val(meta), path("*.paf.gz"), emit: paf
    tuple val("${task.process}"), val('minimap2'), eval("minimap2 --version"), topic: versions, emit: versions_minimap2

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Assembly-to-assembly alignment of the query to the target. -c writes the base-level alignment as a CIGAR (cg:Z:)
    // and --eqx writes matches and mismatches as '=' and 'X', so that CONVERT_PAF2PSL can make PSL blocks with exact
    // counts. The preset (-x asm5, asm10 or asm20) and any other options come from ext.args; minimap2 applies -x
    // before the other options wherever it is given. minimap2 reads gzipped FASTA and indexes the target in memory.
    """
    set -euo pipefail

    minimap2 \\
        -c --eqx \\
        -t ${task.cpus} \\
        $args \\
        ${target_fasta} \\
        ${query_fasta} \\
        | gzip -n > ${prefix}.paf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '' | gzip -n > ${prefix}.paf.gz
    """
}
