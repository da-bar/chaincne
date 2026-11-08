process CHUNK_MERGEMAF {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/05/05ff1dba1dcf86a28dd9d911ffcbc925175b370e77b5ea699ae421b8481556bc/data'
        : 'community.wave.seqera.io/library/last_gzip:40e65bc1d7d8624e'}"

    input:
    // The gzipped MAF files of one pair's query chunks (CHUNK_QUERY, then LAST_LASTAL per chunk), in chunk order:
    // their names end in .chunk<NNNN>.maf.gz
    tuple val(meta), path(mafs, stageAs: 'chunks/*')

    output:
    tuple val(meta), path("*.maf.gz"), emit: maf
    tuple val(meta), path("*.tsv")   , emit: multiqc
    tuple val("${task.process}"), val('last'), eval("lastal --version | sed 's/lastal //'"), emit: versions_last, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The joined MAF is what lastal writes for the whole query: the '#' header of the first chunk (database and
    // parameters; it must be the same in every chunk), the alignment blocks of every chunk in chunk order, and
    // one '# Query sequences=... normal letters=...' line with the sums over the chunks. The statistics table
    // is made from the joined MAF with the code of the nf-core LAST_LASTAL module, so it is the table that
    // LAST_LASTAL makes for the whole query.
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -o pipefail

    ls chunks/*.chunk[0-9][0-9][0-9][0-9].maf.gz | sort > chunk_list.txt

    awk -v pair='${meta.id}' '
        function fail(msg) { print "Pair " pair ": " msg > "/dev/stderr"; failed = 1; exit 1 }
        {
            file = \$0; cmd = "gzip -cd \\"" file "\\""; in_header = 1; nh = 0; trailers = 0
            while ((cmd | getline line) > 0) {
                if (line ~ /^# Query sequences=/) {
                    if (line !~ /^# Query sequences=[0-9]+ normal letters=[0-9]+\$/) fail("unexpected line in " file ": " line)
                    split(line, part, "=")
                    query_seqs += part[2] + 0; query_letters += part[3] + 0; trailers++
                    continue
                }
                if (in_header && line ~ /^#/) {
                    nh++
                    if (NR == 1) { header[nh] = line; print line }
                    else if (nh > n_header || line != header[nh]) fail("the header of " file " differs from that of the first chunk")
                    continue
                }
                if (in_header) {
                    in_header = 0
                    if (NR == 1) n_header = nh
                    else if (nh != n_header) fail("the header of " file " differs from that of the first chunk")
                }
                print line
            }
            close(cmd)
            if (NR == 1 && in_header) n_header = nh
            if (in_header && NR > 1 && nh != n_header) fail("the header of " file " differs from that of the first chunk")
            if (trailers != 1) fail(file " has " trailers " \\"# Query sequences\\" lines, expected 1")
        }
        END {
            if (failed) exit 1
            if (NR == 0) { print "Pair " pair ": no chunk MAF files" > "/dev/stderr"; exit 1 }
            printf "# Query sequences=%d normal letters=%d\\n", query_seqs, query_letters
        }
    ' chunk_list.txt | gzip --no-name > ${prefix}.maf.gz

    # LAST reports genome sizes and sequence number at the beginning and end of the MAF files it outputs.
    # (Copied from the nf-core LAST_LASTAL module.)
    function get_genome_stats() { awk '
        BEGIN {
            OFS = "\\t"
            in_params = 1
        }

        function extract(line, regex,   s) {
            if (match(line, regex)) {
                s = substr(line, RSTART, RLENGTH)
                sub(/^[^=]*=/, "", s)   # strip up to "="
                return s
            }
            return ""
        }

        # Stop parsing parameters at the start of result section
        /^# Reference sequences=/ {
            in_params = 0
            ref_seq     = extract(\$0, "^# Reference sequences=[0-9]+")
            ref_letters = extract(\$0,                "letters=[0-9]+")
        }

        # Parse parameter lines only before Reference sequences
        /^#/ {
            if (in_params && gsub(/=/, "&") >= 5) {
                if (match(\$0, /s=([0-9]+)/)) {
                    strand_mode = substr(\$0, RSTART+2, RLENGTH-2)
                }
            }
        }

        /^# Query sequences=/ {
            qry_seq     = extract(\$0, "^# Query sequences=[0-9]+")
            qry_letters = extract(\$0,            "letters=[0-9]+")
        }

        END {
        if (strand_mode == 1) {
            ref_seq     /= 2
            ref_letters /= 2
        }

            print "TargetSequences", "TargetLength", "QuerySequences", "QueryLength"    # Header for MultiQC
            print ref_seq+0,         ref_letters+0,  qry_seq+0,         qry_letters+0   # Data in TSV format
        }'
    }

    # The MAF files do not report number of matches directly, but we can compute it easily via conversion to PSL format and then extract them.
    # (Copied from the nf-core LAST_LASTAL module.)
    function calculate_psl_metrics() {
        awk 'BEGIN {
            OFS="\\t";
            FS="\\t";  # Set field separator as tab
            totalMatches = 0;
            totalAlignmentLength = 0;
            totalAlignedBases = 0;
        }
        {
            totalMatches         += \$1 +       \$3            ;  # Sum matches          and repMatches
            totalAlignmentLength += \$1 + \$2 + \$3 + \$6 + \$8;  # Sum matches, misMatches, repMatches, qBaseInsert, and tBaseInsert
            totalAlignedBases    += \$1 + \$2 + \$3            ;  # Sum matches, misMatches, repMatches
        }
        END {
            percentIdentity       = (totalAlignmentLength > 0) ? (totalMatches / totalAlignmentLength * 100) : 0;
            percentIdentityNoGaps = (totalAlignmentLength > 0) ? (totalMatches / totalAlignedBases    * 100) : 0;
            print "Sample",  "TotalAlignmentLength", "PercentIdentity", "PercentIdentityNoGaps";  # Header for MultiQC
            print "$meta.id", totalAlignmentLength,   percentIdentity,   percentIdentityNoGaps;   # Data in TSV format
        }'
    }

    # Two passes over the joined MAF rather than tee into process substitutions, which the shell does not wait for
    gzip -cd ${prefix}.maf.gz | get_genome_stats > ${prefix}.genomestats.txt
    gzip -cd ${prefix}.maf.gz | maf-convert psl | calculate_psl_metrics > ${prefix}.alignmentstats.txt

    # Combine the two stats file into one for MultiQC.
    paste ${prefix}.alignmentstats.txt ${prefix}.genomestats.txt > ${prefix}.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip --no-name > ${prefix}.maf.gz
    touch ${prefix}.tsv
    """
}
