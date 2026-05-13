#!/usr/bin/env bash
#
# Test the opt-in lazy VCF parser used by bcftools view.

set -euo pipefail

BCFTOOLS=${BCFTOOLS:-./bcftools}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/bcftools-lazy-vcf.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

cat > "$tmp/gt.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	1	.	A	C	.	PASS	.	GT	0/0	0/1	1/1
1	2	.	A	C	.	PASS	.	GT	0|1	.|.	0|.
1	3	.	A	C,G	.	PASS	.	GT	1/2	0/2	./.
EOF

cat > "$tmp/gt_dp.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	1	.	A	C	.	PASS	.	GT:DP:AD:GQ	0/0:3:3,0:10	0/1:4:2,2:20	1/1:5:0,5:30
1	2	.	A	C	.	PASS	.	GT:DP:AD:GQ	0|1:8:4,4:.	.|.:.:.:12	0|.:9:9,0:13
EOF

cat > "$tmp/float_string.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AB,Number=1,Type=Float,Description="Allele balance">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	1	.	A	C	.	PASS	.	GT:AB:FT	0/0:0.1:PASS	0/1:0.5:LowQual	1/1:.:PASS
1	2	.	A	C,G	.	PASS	.	GT:AB:FT	0/1:0.2:PASS	1/2:0.7:q10	./.:.:PASS
EOF

cat > "$tmp/float_vector_string_fallback.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GL,Number=G,Type=Float,Description="Genotype likelihoods">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	1	.	A	C	.	PASS	.	GT:GL:FT	0/0:0,-1,-2:PASS	0/1:-1,-0.5,-2:LowQual	1/1:-2,-1,0:PASS
EOF

cat > "$tmp/fallback.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PSL,Number=P,Type=String,Description="Unsupported ploidy-local string">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	1	.	A	C	.	PASS	.	GT:PSL	0/0:a	0/1:b	1/1:c
EOF

cat > "$tmp/filter.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=VAF,Number=1,Type=Float,Description="Variant allele fraction">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	1	rs1	A	C	250	PASS	MQ=60	GT:VAF	0/1:0.6	0/0:0.1	1/1:0.9
1	2	rs2	A	G	100	PASS	MQ=40	GT:VAF	0/0:0.1	0/1:0.2	0/0:0.1
1	3	rs3	A	T	.	PASS	.	GT:VAF	./.:.	0/0:0	0/1:0.4
EOF

compare_view()
{
    local name=$1
    local input=$2
    shift 2

    "$BCFTOOLS" view --no-version -Ou "$@" "$input" > "$tmp/$name.base.bcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" view --no-version -Ou "$@" "$input" > "$tmp/$name.lazy.bcf" 2> "$tmp/$name.stats"
    cmp "$tmp/$name.base.bcf" "$tmp/$name.lazy.bcf"
}

compare_view gt "$tmp/gt.vcf"
grep -Eq 'hits_gt=[1-9]' "$tmp/gt.stats"

compare_view_vcf()
{
    local name=$1
    local input=$2
    shift 2

    "$BCFTOOLS" view --no-version -Ov "$@" "$input" > "$tmp/$name.base.vcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" view --no-version -Ov "$@" "$input" > "$tmp/$name.lazy.vcf" 2> "$tmp/$name.stats"
    cmp "$tmp/$name.base.vcf" "$tmp/$name.lazy.vcf"
}

compare_view_vcf raw_full "$tmp/gt_dp.vcf"
grep -Eq 'hits_raw=[1-9]' "$tmp/raw_full.stats"

compare_view_vcf raw_sites "$tmp/gt_dp.vcf" -G
grep -Eq 'hits_raw_sites=[1-9]' "$tmp/raw_sites.stats"

compare_view_vcf raw_filter_qual "$tmp/filter.vcf" -i 'QUAL>=200'
grep -Eq 'hits_filter=[1-9]' "$tmp/raw_filter_qual.stats"
grep -Eq 'filter_rejects=[1-9]' "$tmp/raw_filter_qual.stats"
grep -Eq 'hits_raw=[1-9]' "$tmp/raw_filter_qual.stats"

compare_view_vcf raw_filter_info "$tmp/filter.vcf" -i 'INFO/MQ>=50'
grep -Eq 'hits_filter=[1-9]' "$tmp/raw_filter_info.stats"
grep -Eq 'filter_rejects=[1-9]' "$tmp/raw_filter_info.stats"
grep -Eq 'hits_raw=[1-9]' "$tmp/raw_filter_info.stats"

compare_view_vcf raw_filter_format "$tmp/filter.vcf" -i 'FORMAT/VAF>0.5'
grep -Eq 'hits_filter=[1-9]' "$tmp/raw_filter_format.stats"
grep -Eq 'filter_rejects=[1-9]' "$tmp/raw_filter_format.stats"
grep -Eq 'hits_raw=[1-9]' "$tmp/raw_filter_format.stats"

compare_view bcf_filter_qual "$tmp/filter.vcf" -i 'QUAL>=200'
grep -Eq 'hits_filter=[1-9]' "$tmp/bcf_filter_qual.stats"
grep -Eq 'filter_rejects=[1-9]' "$tmp/bcf_filter_qual.stats"
grep -Eq 'filter_materialize=0' "$tmp/bcf_filter_qual.stats"

compare_view_vcf raw_filter_unsupported "$tmp/filter.vcf" -i 'ID="rs1"'
grep -q 'raw_declined=raw_filter_unsupported' "$tmp/raw_filter_unsupported.stats"

compare_view samples "$tmp/gt.vcf" -s S1,S3
grep -Eq 'hits_gt=[1-9]' "$tmp/samples.stats"

compare_view sites_only "$tmp/gt.vcf" -G
grep -Eq 'hits_sites=[1-9]' "$tmp/sites_only.stats"

compare_view sites_only_gt_filter "$tmp/gt.vcf" -G -g het
grep -Eq 'hits_gt=[1-9]' "$tmp/sites_only_gt_filter.stats"

compare_view gt_filter "$tmp/gt.vcf" -g het
grep -Eq 'hits_gt=[1-9]' "$tmp/gt_filter.stats"

compare_view numeric "$tmp/gt_dp.vcf"
grep -Eq 'hits_format=[1-9]' "$tmp/numeric.stats"
! grep -Eq 'fallbacks=[1-9]' "$tmp/numeric.stats"

compare_view float_string "$tmp/float_string.vcf"
grep -Eq 'hits_format=[1-9]' "$tmp/float_string.stats"
! grep -Eq 'fallbacks=[1-9]' "$tmp/float_string.stats"

compare_view float_vector_string_fallback "$tmp/float_vector_string_fallback.vcf"
grep -Eq 'fallbacks=[1-9]' "$tmp/float_vector_string_fallback.stats"
grep -q 'fmt_type=' "$tmp/float_vector_string_fallback.stats"

compare_view fallback "$tmp/fallback.vcf"
grep -Eq 'fallbacks=[1-9]' "$tmp/fallback.stats"
grep -q 'fmt_number=' "$tmp/fallback.stats"

BCFTOOLS_LAZY_VCF=off "$BCFTOOLS" view --no-version -Ou "$tmp/gt.vcf" > "$tmp/off.bcf"
"$BCFTOOLS" view --no-version -Ou "$tmp/gt.vcf" > "$tmp/default.bcf"
cmp "$tmp/default.bcf" "$tmp/off.bcf"

cat "$tmp/gt.vcf" | "$BCFTOOLS" view --no-version -Ou - > "$tmp/stdin.base.bcf"
cat "$tmp/gt.vcf" | BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
    "$BCFTOOLS" view --no-version -Ou - > "$tmp/stdin.lazy.bcf" 2> "$tmp/stdin.stats"
cmp "$tmp/stdin.base.bcf" "$tmp/stdin.lazy.bcf"
grep -q 'declined=stdin' "$tmp/stdin.stats"

compare_view targets_decline "$tmp/gt.vcf" -t 1:1-2
grep -q 'declined=targets' "$tmp/targets_decline.stats"
