# Report long-range links from primary mapped records:
#   pair       - read 1 of a pair whose mapped mate is on another sequence, more than MIN bp away,
#                or on the same strand (each pair reported once);
#   split_r1/2 - every supplementary part listed in the SA tag of a primary record.
# Positions are 1-based leftmost aligned positions (SAM POS). mapqB/cigarB for pairs come from MQ/MC tags.
# usage: samtools view -F 0x904 in.bam | gawk -v MIN=10000 -f links.awk -
BEGIN {
    OFS = "\t"
    if (MIN == "") MIN = 10000
    print "#type", "chrA", "posA", "strandA", "mapqA", "cigarA", "chrB", "posB", "strandB", "mapqB", "cigarB", "dup"
}
{
    flag = $2
    dup = and(flag, 1024) ? 1 : 0
    sA = and(flag, 16) ? "-" : "+"
    mq = "NA"; mc = "NA"; sa = ""
    for (i = 12; i <= NF; i++) {
        tag = substr($i, 1, 5)
        if (tag == "MQ:i:") mq = substr($i, 6)
        else if (tag == "MC:Z:") mc = substr($i, 6)
        else if (tag == "SA:Z:") sa = substr($i, 6)
    }
    if (and(flag, 1) && and(flag, 64) && !and(flag, 8)) {
        cB = ($7 == "=") ? $3 : $7
        sB = and(flag, 32) ? "-" : "+"
        d = $8 - $4
        if (d < 0) d = -d
        if (cB != $3 || d > MIN || sA == sB)
            print "pair", $3, $4, sA, $5, $6, cB, $8, sB, mq, mc, dup
    }
    if (sa != "") {
        t = and(flag, 128) ? "split_r2" : "split_r1"
        n = split(sa, parts, ";")
        for (j = 1; j <= n; j++) {
            if (parts[j] == "") continue
            split(parts[j], f, ",")
            print t, $3, $4, sA, $5, $6, f[1], f[2], f[3], f[5], f[4], dup
        }
    }
}
