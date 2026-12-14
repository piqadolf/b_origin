#!/usr/bin/env bash
# b_origin: raw placement data for B-chromosome paired-end reads on the male and female vole assemblies.
#
# usage: run.sh -m MALE.fa.gz -f FEMALE.fa.gz -l LIBRARIES.tsv -o OUTDIR [-t THREADS] [-M MERYL_GB]
#   LIBRARIES.tsv: lib_id <TAB> R1.fq.gz <TAB> R2.fq.gz   (no header; lines starting with # are ignored)
#   -t  threads (default 16); -M  memory for meryl in GB (default 64)
# Re-running the same command resumes: finished steps are skipped (marker files in OUTDIR/work).
# Everything to send back is written to OUTDIR/return; OUTDIR/work holds BAMs and stays local.
set -euo pipefail

VERSION="b_origin 1.1 (2026-12-14, minimap2 -x sr)"
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
THREADS=16
MERYL_GB=64
K=21
BIN=1000
LINK_MIN=10000
MIN_MAPQ_VCF=20
MIN_BQ_VCF=20

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }
usage() { sed -n '2,9p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 1; }

MALE="" FEMALE="" LIBS="" OUT=""
while getopts "m:f:l:o:t:M:h" opt; do
    case $opt in
        m) MALE=$OPTARG ;; f) FEMALE=$OPTARG ;; l) LIBS=$OPTARG ;; o) OUT=$OPTARG ;;
        t) THREADS=$OPTARG ;; M) MERYL_GB=$OPTARG ;; *) usage ;;
    esac
done
[[ -n $MALE && -n $FEMALE && -n $LIBS && -n $OUT ]] || usage
for f in "$MALE" "$FEMALE" "$LIBS"; do [[ -s $f ]] || die "missing input: $f"; done
for t in minimap2 samtools bcftools mosdepth meryl gawk gzip sha256sum; do
    command -v "$t" >/dev/null || die "tool not found in PATH: $t (activate the env from env.yaml)"
done

mkdir -p "$OUT"/{ref,work,return/ref}
OUT=$(cd "$OUT" && pwd)
REF=$OUT/ref
RET=$OUT/return

# ---------- library table ----------
declare -a LIB_IDS R1S R2S
while IFS=$'\t' read -r id r1 r2 rest; do
    [[ -z ${id// } || $id == \#* ]] && continue
    [[ -n ${r2:-} ]] || die "library line needs 3 tab-separated fields: $id"
    [[ $id =~ ^[A-Za-z0-9._-]+$ ]] || die "library id may contain only letters, digits, . _ -: $id"
    [[ -s $r1 && -s $r2 ]] || die "reads not found for $id: $r1 $r2"
    LIB_IDS+=("$id"); R1S+=("$(readlink -f "$r1")"); R2S+=("$(readlink -f "$r2")")
done < "$LIBS"
(( ${#LIB_IDS[@]} > 0 )) || die "no libraries in $LIBS"
dups=$(printf '%s\n' "${LIB_IDS[@]}" | sort | uniq -d)
[[ -z $dups ]] || die "duplicate library ids: $dups"

# ---------- references ----------
prepare_ref() {   # $1 = male|female, $2 = source FASTA (gz or plain), $3 = drop list (may be /dev/null)
    local name=$1 src=$2 drop=$3 fa=$REF/$1.fa
    if [[ ! -e $REF/$name.prepared.done ]]; then
        log "$name: copying reference and checking record names/lengths"
        gzip -cdf "$src" | gawk -v DROP="$drop" -v LENGTHS="$REF/$name.input_lengths.tsv" \
            -f "$HERE/lib/prepare_ref.awk" > "$fa.tmp"
        if ! cmp -s "$REF/$name.input_lengths.tsv" "$HERE/data/$name.expected_lengths.tsv"; then
            diff "$HERE/data/$name.expected_lengths.tsv" "$REF/$name.input_lengths.tsv" | head >&2 || true
            die "$name assembly does not match the expected record names/lengths ($src)"
        fi
        mv "$fa.tmp" "$fa"
        samtools faidx "$fa"
        touch "$REF/$name.prepared.done"
    fi
    if [[ ! -e $REF/$name.mmi.done ]]; then
        log "$name: minimap2 short-read index"
        minimap2 -x sr -t "$THREADS" -d "$REF/$name.sr.mmi" "$fa" > "$REF/$name.mmi.log" 2>&1
        touch "$REF/$name.mmi.done"
    fi
    if [[ ! -e $REF/$name.meryl.done ]]; then
        log "$name: meryl count k=$K"
        rm -rf "$REF/$name.k$K.meryl"
        meryl count k=$K threads="$THREADS" memory="$MERYL_GB" output "$REF/$name.k$K.meryl" "$fa" \
            > "$REF/$name.meryl.log" 2>&1
        touch "$REF/$name.meryl.done"
    fi
}
prepare_ref male "$MALE" /dev/null
prepare_ref female "$FEMALE" "$HERE/data/female.drop.txt"
if [[ ! -e $REF/asm.meryl.done ]]; then
    log "union of assembly k-mers"
    rm -rf "$REF/asm.k$K.meryl"
    meryl union threads="$THREADS" memory="$MERYL_GB" output "$REF/asm.k$K.meryl" \
        "$REF/male.k$K.meryl" "$REF/female.k$K.meryl" > "$REF/asm.meryl.log" 2>&1
    touch "$REF/asm.meryl.done"
fi
cp "$REF/male.fa.fai" "$RET/ref/male.fa.fai"
cp "$REF/female.fa.fai" "$RET/ref/female.fa.fai"

# ---------- per library ----------
map_lib() {   # $1 lib, $2 R1, $3 R2, $4 male|female
    local lib=$1 r1=$2 r2=$3 asm=$4 w=$OUT/work/$1 r=$RET/$1
    local bam=$w/$asm.bam
    [[ -e $w/$asm.map.done ]] && return 0
    log "$lib: minimap2 -ax sr -> $asm"
    rm -rf "$w/$asm.sorttmp"; mkdir -p "$w/$asm.sorttmp"
    minimap2 -ax sr --secondary=no -t "$THREADS" -R "@RG\tID:$lib\tSM:$lib" "$REF/$asm.sr.mmi" "$r1" "$r2" \
        2> "$w/$asm.minimap2.log" \
        | samtools fixmate -@ 4 -m -u - - \
        | samtools sort -@ 4 -m 2G -u -T "$w/$asm.sorttmp/s" - \
        | samtools markdup -@ 4 -f "$r/$asm.markdup_stats.txt" - "$bam"
    samtools index -@ "$THREADS" "$bam"
    rm -rf "$w/$asm.sorttmp"
    touch "$w/$asm.map.done"
}

tables_lib() {   # $1 lib, $2 male|female
    local lib=$1 asm=$2 w=$OUT/work/$1 r=$RET/$1
    local bam=$w/$asm.bam fai=$REF/$asm.fa.fai
    if [[ ! -e $w/$asm.stats.done ]]; then
        log "$lib/$asm: samtools stats"
        samtools stats -@ "$THREADS" "$bam" > "$r/$asm.samtools_stats.txt"
        touch "$w/$asm.stats.done"
    fi
    if [[ ! -e $w/$asm.bins.done ]]; then
        log "$lib/$asm: ${BIN}-bp bins"
        samtools view -@ 4 -F 0x904 "$bam" | gawk -v BIN=$BIN -f "$HERE/lib/bins.awk" "$fai" - > "$w/$asm.counts.tsv"
        for q in 0 20; do
            mosdepth -t 4 -n --by $BIN --thresholds 1 --mapq $q "$w/$asm.mosdepth_q$q" "$bam"
        done
        # join read counts with mosdepth depth/breadth (mosdepth excludes duplicates); keep bins with any data
        paste <(gzip -cd "$w/$asm.mosdepth_q0.regions.bed.gz") \
              <(gzip -cd "$w/$asm.mosdepth_q0.thresholds.bed.gz" | grep -v '^#') \
              <(gzip -cd "$w/$asm.mosdepth_q20.regions.bed.gz") \
              <(gzip -cd "$w/$asm.mosdepth_q20.thresholds.bed.gz" | grep -v '^#') \
        | gawk -v OFS='\t' -v COUNTS="$w/$asm.counts.tsv" '
            BEGIN {
                while ((getline l < COUNTS) > 0) {
                    if (l ~ /^#/) continue
                    split(l, c, "\t"); k = c[1] SUBSEP c[2]
                    cnt[k] = c[4] OFS c[5] OFS c[6] OFS c[7] OFS c[8] OFS c[9]
                }
                print "#chrom", "start", "end", "reads", "reads_q1", "reads_q20", "reads_q30", "reads_nodup", "reads_nodup_q20",
                      "depth_q0", "covered_bp_q0", "depth_q20", "covered_bp_q20"
            }
            {
                k = $1 SUBSEP $2
                if (!(k in cnt) && $9 == 0) next
                print $1, $2, $3, ((k in cnt) ? cnt[k] : "0\t0\t0\t0\t0\t0"), $4, $9, $13, $18
            }' | gzip > "$r/$asm.bins1kb.tsv.gz"
        rm -f "$w/$asm".mosdepth_q*
        touch "$w/$asm.bins.done"
    fi
    if [[ ! -e $w/$asm.links.done ]]; then
        log "$lib/$asm: long-range links"
        samtools view -@ 4 -F 0x904 "$bam" | gawk -v MIN=$LINK_MIN -f "$HERE/lib/links.awk" - | gzip > "$r/$asm.links.tsv.gz"
        touch "$w/$asm.links.done"
    fi
    if [[ ! -e $w/$asm.vcf.done ]]; then
        log "$lib/$asm: variants (bcftools, MAPQ>=$MIN_MAPQ_VCF, BQ>=$MIN_BQ_VCF)"
        local vd=$w/$asm.vcf_parts
        rm -rf "$vd"; mkdir -p "$vd"
        cut -f1 "$fai" | xargs -P "$THREADS" -I{} bash -c '
            bcftools mpileup -f "$1" -r "$2" -q '"$MIN_MAPQ_VCF"' -Q '"$MIN_BQ_VCF"' -d 10000 -a FORMAT/AD,FORMAT/DP -Ou "$3" 2>/dev/null \
            | bcftools call --ploidy 2 -m -v -Ob -o "$4/$2.bcf"' _ "$REF/$asm.fa" {} "$bam" "$vd"
        cut -f1 "$fai" | sed "s#^#$vd/#; s#\$#.bcf#" > "$vd/list.txt"
        bcftools concat -f "$vd/list.txt" -Oz -o "$r/$asm.vcf.gz" 2>/dev/null
        bcftools index -t "$r/$asm.vcf.gz"
        rm -rf "$vd"
        touch "$w/$asm.vcf.done"
    fi
}

kmers_lib() {   # $1 lib, $2 R1, $3 R2
    local lib=$1 r1=$2 r2=$3 w=$OUT/work/$1 r=$RET/$1
    [[ -e $w/kmers.done ]] && return 0
    log "$lib: meryl k=$K on reads"
    rm -rf "$w/reads.k$K.meryl" "$w/absent.k$K.meryl" "$r/B_in_assemblies.k$K.meryl"
    meryl count k=$K threads="$THREADS" memory="$MERYL_GB" output "$w/reads.k$K.meryl" "$r1" "$r2" > "$w/meryl.log" 2>&1
    meryl histogram "$w/reads.k$K.meryl" > "$r/B.k$K.histo" 2>> "$w/meryl.log"
    # value of each kept k-mer = its count in the reads (first input)
    meryl intersect threads="$THREADS" memory="$MERYL_GB" output "$r/B_in_assemblies.k$K.meryl" \
        "$w/reads.k$K.meryl" "$REF/asm.k$K.meryl" >> "$w/meryl.log" 2>&1
    meryl difference threads="$THREADS" memory="$MERYL_GB" output "$w/absent.k$K.meryl" \
        "$w/reads.k$K.meryl" "$REF/asm.k$K.meryl" >> "$w/meryl.log" 2>&1
    meryl histogram "$w/absent.k$K.meryl" > "$r/B_absent.k$K.histo" 2>> "$w/meryl.log"
    rm -rf "$w/absent.k$K.meryl"
    touch "$w/kmers.done"
}

unmapped_lib() {   # $1 lib
    local lib=$1 w=$OUT/work/$1 r=$RET/$1
    [[ -e $w/unmapped.done ]] && return 0
    log "$lib: reads unmapped on both assemblies"
    for asm in male female; do
        samtools view -@ 4 -f 4 -F 0x900 "$w/$asm.bam" \
            | gawk '{ print $1 "/" (and($2, 64) ? 1 : 2) }' | LC_ALL=C sort -u -S 4G > "$w/$asm.unmapped_ids"
    done
    LC_ALL=C comm -12 "$w/male.unmapped_ids" "$w/female.unmapped_ids" > "$w/both.unmapped_ids"
    {
        printf 'reads_unmapped_male\t%s\n' "$(wc -l < "$w/male.unmapped_ids")"
        printf 'reads_unmapped_female\t%s\n' "$(wc -l < "$w/female.unmapped_ids")"
        printf 'reads_unmapped_both\t%s\n' "$(wc -l < "$w/both.unmapped_ids")"
        printf 'pairs_unmapped_both\t%s\n' "$(sed 's#/[12]$##' "$w/both.unmapped_ids" | uniq -d | wc -l)"
    } > "$r/unmapped.tsv"
    rm -f "$w"/*.unmapped_ids
    touch "$w/unmapped.done"
}

for i in "${!LIB_IDS[@]}"; do
    lib=${LIB_IDS[$i]} r1=${R1S[$i]} r2=${R2S[$i]}
    mkdir -p "$OUT/work/$lib" "$RET/$lib"
    log "=== library $lib"
    for asm in male female; do
        map_lib "$lib" "$r1" "$r2" "$asm"
        tables_lib "$lib" "$asm"
    done
    kmers_lib "$lib" "$r1" "$r2"
    unmapped_lib "$lib"
done

# ---------- provenance ----------
{
    echo "$VERSION"
    echo "command: $0 -m $MALE -f $FEMALE -l $LIBS -o $OUT -t $THREADS -M $MERYL_GB"
    echo "k=$K bin=$BIN link_min=$LINK_MIN vcf_min_mapq=$MIN_MAPQ_VCF vcf_min_bq=$MIN_BQ_VCF"
    echo "finished: $(date '+%F %T')"
    for t in samtools bcftools mosdepth; do "$t" --version | head -1; done
    echo "minimap2 $(minimap2 --version)"
    echo "meryl $(meryl --version 2>&1 | head -1)"
    echo "gawk $(gawk --version | head -1)"
} > "$RET/versions.txt"
if [[ ! -e $OUT/work/sha256.done ]]; then
    log "sha256 of inputs"
    { sha256sum "$MALE" "$FEMALE"; for i in "${!LIB_IDS[@]}"; do sha256sum "${R1S[$i]}" "${R2S[$i]}"; done; } > "$RET/inputs.sha256"
    touch "$OUT/work/sha256.done"
fi
log "done. Send back: $RET"
