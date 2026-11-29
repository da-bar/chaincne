# Convert PAF with a base-level CIGAR (minimap2 -c, tag cg:Z:) to PSL, one record per PAF line.
#
# With minimap2 --eqx the CIGAR has '=' (match) and 'X' (mismatch), so the match and mismatch counts are exact; an
# 'M' (match or mismatch) is counted as a match. 'I' is query sequence that is not in the target (a query insert),
# 'D' target sequence that is not in the query (a target insert). PAF query coordinates are those of the forward
# strand; on the - strand the CIGAR runs along the reverse complement of the query, so the PSL block starts are
# reverse-complement coordinates (starting at qSize - qEnd), as PSL requires. Needs gawk (split with separators).
function fail(msg) { print "ERROR: " msg > "/dev/stderr"; failed = 1; exit 1 }
function flush_block() {
    if (blen > 0) {
        n_blocks++
        sizes = sizes blen ","
        q_starts = q_starts bq ","
        t_starts = t_starts bt ","
        blen = 0
    }
}
BEGIN { FS = OFS = "\t" }
/^$/ { next }
{
    if (NF < 12) fail("line " NR " of the PAF file has " NF " columns, fewer than 12")
    q_name = $1; q_size = $2 + 0; q_start = $3 + 0; q_end = $4 + 0; strand = $5
    t_name = $6; t_size = $7 + 0; t_start = $8 + 0; t_end = $9 + 0
    if (strand != "+" && strand != "-") fail("line " NR " of the PAF file has strand '" strand "'")
    cigar = ""
    for (i = 13; i <= NF; i++) {
        if (substr($i, 1, 5) == "cg:Z:") { cigar = substr($i, 6); break }
    }
    if (cigar == "") fail("line " NR " of the PAF file (" q_name " on " t_name ") has no cg:Z: CIGAR; run minimap2 with -c")

    # lens[1..n-1] are the operation lengths, ops[1..n-1] the operations; lens[n] must be empty
    n = split(cigar, lens, /[MIDNSHP=X]/, ops)
    if (lens[n] != "") fail("line " NR ": the CIGAR does not end with an operation")

    t = t_start
    q = strand == "+" ? q_start : q_size - q_end
    matches = 0; mismatches = 0; q_ins_n = 0; q_ins_b = 0; t_ins_n = 0; t_ins_b = 0
    n_blocks = 0; sizes = ""; q_starts = ""; t_starts = ""; blen = 0
    for (i = 1; i < n; i++) {
        if (lens[i] !~ /^[0-9]+$/) fail("line " NR ": cannot read the CIGAR near operation " i)
        len = lens[i] + 0; op = ops[i]
        if (op == "=" || op == "X" || op == "M") {
            if (blen == 0) { bt = t; bq = q }
            blen += len; t += len; q += len
            if (op == "X") mismatches += len; else matches += len
        } else if (op == "I") {
            flush_block(); q += len; q_ins_n++; q_ins_b += len
        } else if (op == "D") {
            flush_block(); t += len; t_ins_n++; t_ins_b += len
        } else {
            fail("line " NR ": CIGAR operation '" op "' is not supported")
        }
    }
    flush_block()
    if (t != t_end || q != (strand == "+" ? q_end : q_size - q_start))
        fail("line " NR " (" q_name ":" q_start "-" q_end " on " t_name ":" t_start "-" t_end "): the CIGAR does not span the alignment")
    print matches, mismatches, 0, 0, q_ins_n, q_ins_b, t_ins_n, t_ins_b, strand, \
          q_name, q_size, q_start, q_end, t_name, t_size, t_start, t_end, n_blocks, sizes, q_starts, t_starts
}
END { if (failed) exit 1 }
