# Copy a FASTA, dropping the records named in DROP (one name per line; may be empty),
# and write the name and length of every input record to LENGTHS.
# usage: gzip -cdf in.fa.gz | gawk -v DROP=drop.txt -v LENGTHS=lengths.tsv -f prepare_ref.awk > out.fa
BEGIN {
    OFS = "\t"
    if (DROP != "") while ((getline line < DROP) > 0) if (line != "") drop[line] = 1
}
/^>/ {
    if (name != "") print name, len > LENGTHS
    name = substr($1, 2)
    len = 0
    keep = !(name in drop)
    if (keep) print
    next
}
{
    len += length($0)
    if (keep) print
}
END { if (name != "") print name, len > LENGTHS }
