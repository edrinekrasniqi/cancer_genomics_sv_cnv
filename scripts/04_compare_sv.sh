#!/bin/bash
# Compare the somatic PASS SVs of Delly and Manta.
# Run on the login node from the repo root:  bash scripts/04_compare_sv.sh
#
# Every SV is reduced to its two breakpoints (chrom1:pos1 - chrom2:pos2, sorted so the
# same event always looks the same). Manta reports translocations and inversions as two
# BND records (one per breakend); these mate pairs are merged into one event.
# Two calls are the same event if both breakpoints lie within WIN bp of each other.

module load BCFtools/1.12-GCC-10.3.0 2>/dev/null || true
set -euo pipefail
source scripts/config.sh
OUT=$WORKDIR/comparison
mkdir -p "$OUT"
WIN=${WIN:-1000}

# Orientation of a breakend from its ALT (VCF 4.x): t[p[ = 3to5, t]p] = 3to3, ]p]t = 5to3, [p[t = 5to5
# Same-chromosome BND with 3to3 or 5to5 = inversion junction.

# 1) Delly: one line per SV -> caller id chr1 pos1 chr2 pos2 type
bcftools query -f '%ID\t%CHROM\t%POS\t%INFO/END\t%INFO/CHR2\t%INFO/POS2\t%INFO/SVTYPE\t%INFO/CT\n' \
    "$WORKDIR/delly/somatic.PASS.vcf.gz" |
awk -F'\t' -v OFS='\t' '{
    c1=$2; p1=$3
    if ($7=="BND") { c2=$5; p2=$6; t="TRA" } else { c2=$2; p2=$4; t=$7 }
    if (c1>c2 || (c1==c2 && p1>p2)) { tc=c1; c1=c2; c2=tc; tp=p1; p1=p2; p2=tp }
    print "delly", $1, c1, p1, c2, p2, t "_" $8
}' > "$OUT/delly_events.tsv"

# 2) Manta: parse BND mates from ALT, merge the two records of a pair
bcftools query -f '%ID\t%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%ALT\n' \
    "$WORKDIR/manta/somaticSV.PASS.vcf.gz" |
awk -F'\t' -v OFS='\t' '{
    c1=$2; p1=$3; alt=$6
    if ($5=="BND") {
        match(alt, /[\[\]][^\[\]]+[\[\]]/); s=substr(alt, RSTART+1, RLENGTH-2)
        n=split(s, a, ":"); p2=a[n]; c2=a[1]; for (i=2; i<n; i++) c2=c2 ":" a[i]
        if      (alt ~ /^\[/) o="5to5"; else if (alt ~ /^\]/) o="5to3"
        else if (alt ~ /\[$/) o="3to5"; else o="3to3"
        t = (c1!=c2) ? "TRA" : ((o=="3to3" || o=="5to5") ? "INV" : "BND")
        t = t "_" o
    } else { c2=c1; p2=$4; t=$5 }
    if (c1>c2 || (c1==c2 && p1>p2)) { tc=c1; c1=c2; c2=tc; tp=p1; p1=p2; p2=tp }
    key=c1 ":" p1 "-" c2 ":" p2
    if (!(key in seen)) { seen[key]=1; print "manta", $1, c1, p1, c2, p2, t }
}' > "$OUT/manta_events.tsv"

# 3) Match events and write one combined table
awk -F'\t' -v OFS='\t' -v W="$WIN" '
function abs(x) { return x < 0 ? -x : x }
function flag(c1, p1, c2, p2,   f) {
    f=""
    if (c1 ~ /_/ || c2 ~ /_/) f=f "alt/decoy_contig;"
    if (c1==c2 && p2-p1 < 100) f=f "small_<100bp;"
    return (f=="") ? "." : f
}
NR==FNR { n++; dc1[n]=$3; dp1[n]=$4; dc2[n]=$5; dp2[n]=$6; dt[n]=$7; did[n]=$2; next }
{
    hit=0
    for (i=1; i<=n; i++)
        if (dc1[i]==$3 && dc2[i]==$5 && abs(dp1[i]-$4)<=W && abs(dp2[i]-$6)<=W) { hit=i; break }
    if (hit) {
        used[hit]=1
        print "both", $3, $4, $5, $6, ($3==$5 ? $6-$4 : "."), dt[hit], $7, did[hit] "|" $2, flag($3,$4,$5,$6)
    } else {
        print "manta_only", $3, $4, $5, $6, ($3==$5 ? $6-$4 : "."), ".", $7, $2, flag($3,$4,$5,$6)
    }
}
END {
    for (i=1; i<=n; i++) if (!(i in used))
        print "delly_only", dc1[i], dp1[i], dc2[i], dp2[i], (dc1[i]==dc2[i] ? dp2[i]-dp1[i] : "."), dt[i], ".", did[i], flag(dc1[i],dp1[i],dc2[i],dp2[i])
}' "$OUT/delly_events.tsv" "$OUT/manta_events.tsv" |
sort -k1,1 -k2,2V -k3,3n |
awk 'BEGIN{OFS="\t"; print "found_by","chrom1","pos1","chrom2","pos2","size_bp","delly_type","manta_type","ids","flags"} {print}' \
    > "$OUT/sv_comparison.tsv"

# 4) Summary
{
echo "Delly PASS events: $(wc -l < "$OUT/delly_events.tsv")"
echo "Manta PASS events: $(wc -l < "$OUT/manta_events.tsv")  (BND mate pairs merged)"
echo "Matching window:   ${WIN} bp at both breakpoints"
echo
tail -n +2 "$OUT/sv_comparison.tsv" | cut -f1 | sort | uniq -c
echo
cat "$OUT/sv_comparison.tsv"
} | tee "$OUT/summary.txt"