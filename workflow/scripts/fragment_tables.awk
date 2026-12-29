# One pass over a standardised fragment file (chrom start end mapq strand):
#   lengths : length, all fragments, fragments with mapq >= min_mapq
#   bins    : chrom, start, end, and well-mapped fragments whose midpoint lies
#             in the bin: short, long, and all within the analysed lengths
#
#   awk -v min_mapq=30 -v bin=100000 -v sizes=chrom.sizes -v contigs=chr22
#       -v analysed=30,500 -v short=100,150 -v long=151,220
#       -v lengths_out=... -v bins_out=... -f fragment_tables.awk
BEGIN {
    FS = OFS = "\t"
    split(analysed, a, ","); split(short, s, ","); split(long, l, ",")
    a1 = a[1] + 0; a2 = a[2] + 0; s1 = s[1] + 0; s2 = s[2] + 0; l1 = l[1] + 0; l2 = l[2] + 0
}
{
    len = $3 - $2
    all[len]++
    if (len > longest) longest = len
    if ($4 < min_mapq) next
    used[len]++
    if (len < a1 || len > a2) next
    b = int(int(($2 + $3) / 2) / bin)
    n_any[$1, b]++
    if (len >= s1 && len <= s2) n_short[$1, b]++
    else if (len >= l1 && len <= l2) n_long[$1, b]++
}
END {
    print "length", "all", "used" > lengths_out
    for (i = 1; i <= (longest > a2 ? longest : a2); i++) print i, all[i] + 0, used[i] + 0 > lengths_out
    while ((getline line < sizes) > 0) { split(line, f, "\t"); size[f[1]] = f[2] + 0 }
    print "chrom", "start", "end", "short", "long", "all" > bins_out
    n = split(contigs, order, ",")
    for (i = 1; i <= n; i++) {
        c = order[i]
        for (b = 0; b * bin < size[c]; b++) {
            end = (b + 1) * bin; if (end > size[c]) end = size[c]
            printf "%s\t%d\t%d\t%d\t%d\t%d\n", c, b * bin, end, n_short[c, b], n_long[c, b], n_any[c, b] > bins_out
        }
    }
}
