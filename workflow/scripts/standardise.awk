# Check a FinaleDB fragment file and write one uniform format:
#   chrom  start  end  mapq  strand      (0-based, "chr" names, chosen contigs)
#
# Accepts chrom,start,end,mapq,strand or the same with a name before mapq, with
# or without "chr". Stops on malformed or unsorted lines, on coordinates past
# the end of a chromosome (wrong genome build) and on truncated chromosomes.
#
#   awk -v contigs=chr21,chr22 -v sizes=chrom.sizes -v stats=out.tsv -f standardise.awk
function fail(message) {
    print "ERROR: line " NR ": " message > "/dev/stderr"
    failed = 1
    exit 1
}
BEGIN {
    FS = OFS = "\t"
    n = split(contigs, order, ",")
    for (i = 1; i <= n; i++) keep[order[i]] = 1
    while ((getline line < sizes) > 0) { split(line, f, "\t"); size[f[1]] = f[2] + 0 }
}
/^#/ { next }
{
    if (NF == 5)      { mapq = $4; strand = $5 }
    else if (NF == 6) { mapq = $5; strand = $6 }
    else fail("expected 5 or 6 columns, found " NF)
    total++
    chrom = ($1 ~ /^chr/) ? $1 : "chr" $1
    if (!(chrom in keep)) next
    if ($2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || mapq !~ /^[0-9]+$/ || strand !~ /^[+-]$/)
        fail("unexpected values: " $0)
    start = $2 + 0; end = $3 + 0
    if (start >= end) fail("start is not before end: " $0)
    if (end > size[chrom]) fail(chrom ":" end " is past the end of GRCh38 " chrom "; wrong genome build?")
    if (chrom != previous) {
        if (chrom in count) fail(chrom " appears in two separate blocks")
        previous = chrom; last_start = 0
    }
    if (start < last_start) fail("not sorted by start: " $0)
    last_start = start
    count[chrom]++
    if (end > last_end[chrom]) last_end[chrom] = end
    print chrom, start, end, mapq, strand
}
END {
    if (failed) exit 1
    print "contig", "fragments", "last_end" > stats
    for (i = 1; i <= n; i++) {
        c = order[i]
        if (last_end[c] < 0.95 * size[c]) {
            print "ERROR: " c " stops at " last_end[c] + 0 " of " size[c] "; truncated download?" > "/dev/stderr"
            exit 1
        }
        print c, count[c], last_end[c] > stats
    }
    print "all_lines_read", total, "NA" > stats
}
