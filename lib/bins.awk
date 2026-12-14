# Count primary mapped reads per fixed-size bin, by leftmost aligned position.
# Each mate is counted separately. Input must be coordinate-sorted SAM without header.
# usage: samtools view -F 0x904 in.bam | gawk -v BIN=1000 -f bins.awk ref.fa.fai -
BEGIN {
    OFS = "\t"
    if (BIN == "") BIN = 1000
    print "#chrom", "start", "end", "reads", "reads_q1", "reads_q20", "reads_q30", "reads_nodup", "reads_nodup_q20"
}
FNR == NR { len[$1] = $2; next }
{
    b = int(($4 - 1) / BIN)
    if ($3 != chr || b != bin) { flush(); chr = $3; bin = b }
    q = $5 + 0
    n++
    if (q >= 1) n1++
    if (q >= 20) n20++
    if (q >= 30) n30++
    if (!and($2, 1024)) { nd++; if (q >= 20) nd20++ }
}
END { flush() }
function flush(    s, e) {
    if (chr == "") return
    s = bin * BIN
    e = s + BIN
    if (e > len[chr]) e = len[chr]
    print chr, s, e, n + 0, n1 + 0, n20 + 0, n30 + 0, nd + 0, nd20 + 0
    n = 0; n1 = 0; n20 = 0; n30 = 0; nd = 0; nd20 = 0
}
