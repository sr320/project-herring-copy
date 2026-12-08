# Normalise SV records from svim-asm, delly, manta, CNVpytor and SURVIVOR for
# benchmarking (modules/validation.nf, VCF_PREP). Run with -F'\t' -v OFS='\t'
# -v min=<smallest SV>. Headers pass through. For each record:
#
#   SVTYPE  DUP:TANDEM, DUP:INT, ... -> DUP; DEL, DUP and INS kept, others dropped
#   SVLEN   from INFO/SVLEN, else END - POS (DEL, DUP), else the length difference
#           of sequence-resolved REF and ALT; negative for DEL, positive otherwise
#   END     POS + length for DEL and DUP, POS for INS
#
# Records whose length cannot be found (manta's incomplete insertions) or is
# below `min` are dropped. Missing IDs become <type>_<n>. Sites-only VCFs
# (CNVpytor) get a sample column, SAMPLE, genotyped 0/1, so truvari scores them.

/^##/ { print; next }
/^#CHROM/ { if (NF == 8) { $0 = $0 "\tFORMAT\tSAMPLE"; sites_only = 1 }; print; next }

{
    n = split($8, kv, ";")
    svtype = ""; svlen = ""; end = ""; rest = ""
    for (i = 1; i <= n; i++) {
        split(kv[i], p, "=")
        if (p[1] == "SVTYPE") svtype = p[2]
        else if (p[1] == "SVLEN") { split(p[2], v, ","); svlen = v[1] }
        else if (p[1] == "END") end = p[2]
        else rest = rest (rest == "" ? "" : ";") kv[i]
    }
    sub(/:.*/, "", svtype)
    if (svtype != "DEL" && svtype != "DUP" && svtype != "INS") next

    len = (svlen == "") ? "" : (svlen < 0 ? -svlen : svlen) + 0
    symbolic = ($5 ~ /^</)
    if (len == "" && svtype != "INS" && end != "") len = end - $2
    if (len == "" && !symbolic) {
        d = length($5) - length($4)
        len = (d < 0) ? -d : d
    }
    if (len == "" || len < min) next

    if (svtype == "INS") end = $2
    else end = $2 + len
    signed = (svtype == "DEL") ? -len : len
    info = "SVTYPE=" svtype ";SVLEN=" signed ";END=" end (rest == "" ? "" : ";" rest)
    $8 = info
    if ($3 == "." || $3 == "") $3 = svtype "_" (++id)
    if (sites_only) $0 = $0 "\tGT\t0/1"
    print
}
