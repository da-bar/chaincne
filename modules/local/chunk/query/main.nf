process CHUNK_QUERY {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a1/a125c778baf3865331101a104b60d249ee15fe1dca13bdafd888926cc5490a34/data' :
        'community.wave.seqera.io/library/gawk:5.3.1--e09efb5dfc4b8156' }"

    input:
    tuple val(meta), path(fasta)
    val n_chunks

    output:
    // <prefix>.chunk<NNNN>.fa, numbered from 0001 in the order of the sequences in the FASTA file
    tuple val(meta), path("*.chunk[0-9][0-9][0-9][0-9].fa"), emit: chunks
    tuple val("${task.process}"), val('gawk'), eval("awk -Wversion | sed '1!d; s/.*Awk //; s/,.*//'"), topic: versions, emit: versions_gawk

    when:
    task.ext.when == null || task.ext.when

    script:
    // The query is cut between sequences, never inside one, and each chunk is a run of consecutive sequences of
    // the FASTA file. lastal aligns each query sequence on its own and, with one thread, writes the alignments in
    // query order, so the MAF files of the chunks, joined in chunk order (CHUNK_MERGEMAF), are the MAF of the
    // whole query. A sequence goes to chunk int(start * n_chunks / total) + 1, where start is the summed length
    // of the sequences before it, and the chunk numbers are then made consecutive: the chunks have about equal
    // total length, and a sequence longer than total / n_chunks makes fewer chunks than n_chunks.
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (!(n_chunks instanceof Integer) || n_chunks < 1 || n_chunks > 9999) {
        error("CHUNK_QUERY: n_chunks must be an integer from 1 to 9999, got '${n_chunks}'")
    }
    """
    set -o pipefail

    # Sequence names (first word of the header line) and lengths, in file order
    gzip -cdf $fasta \\
        | awk '
            /^>/ { if (n) print name "\\t" len; name = substr(\$1, 2); len = 0; n++; next }
                 { gsub(/[ \\t\\r]/, ""); len += length(\$0) }
            END  { if (n) print name "\\t" len }
        ' > lengths.tsv

    # Chunk number of each sequence
    awk -v n_chunks=${n_chunks} -v pair='${meta.id}' '
        function fail(msg) { print "Pair " pair ": " msg > "/dev/stderr"; failed = 1; exit 1 }
        \$1 in seen { fail("sequence name " \$1 " appears more than once in the query FASTA") }
        { seen[\$1] = 1; names[NR] = \$1; lens[NR] = \$2; total += \$2 }
        END {
            if (failed) exit 1
            if (NR == 0 || total == 0) { print "Pair " pair ": the query FASTA has no sequence" > "/dev/stderr"; exit 1 }
            chunk = 0; last = 0; start = 0
            for (i = 1; i <= NR; i++) {
                raw = int(start * n_chunks / total) + 1
                if (raw != last) { chunk++; last = raw }
                print names[i] "\\t" chunk
                start += lens[i]
            }
        }
    ' lengths.tsv > chunks.tsv

    # Write the chunks. Each chunk is a run of consecutive sequences, so each output file is opened once.
    gzip -cdf $fasta \\
        | awk -v prefix='${prefix}' '
            NR == FNR { chunk[\$1] = \$2; next }
            /^>/ { f = sprintf("%s.chunk%04d.fa", prefix, chunk[substr(\$1, 2)]); if (f != out) { if (out != "") close(out); out = f } }
            out != "" { print > out }
        ' chunks.tsv -
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.chunk0001.fa
    """
}
