#!/usr/bin/env bash
#
# Test the opt-in lazy VCF parser used by bcftools view.

set -euo pipefail

BCFTOOLS=${BCFTOOLS:-./bcftools}
BGZIP=${BGZIP:-../htslib-vcf-avx-sanity/bgzip}
TABIX=${TABIX:-../htslib-vcf-avx-sanity/tabix}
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
##FILTER=<ID=q10,Description="Quality below 10">
##FILTER=<ID=LowQual,Description="Low quality">
##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping quality">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=VAF,Number=1,Type=Float,Description="Variant allele fraction">
##FORMAT=<ID=AB,Number=1,Type=Float,Description="Allele balance">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	1	rs1	A	C	250	PASS	MQ=60;AF=0.6;AC=12	GT:VAF:AB:DP:AD:PL:FT	0/1:0.6:0.6:20:8,12:50,0,70:PASS	0/0:0.1:0.1:9:9,0:0,40,90:LowQual	1/1:0.9:0.9:22:0,22:80,20,0:PASS
1	2	rs2	A	G	100	q10	MQ=40;AF=0.2;AC=7	GT:VAF:AB:DP:AD:PL:FT	0/0:0.1:0.1:5:5,0:0,35,80:PASS	0/1:0.2:0.2:18:11,7:60,0,50:q10	0/0:0.1:0.1:4:4,0:0,42,95:PASS
1	3	rs3	A	T,G	.	LowQual	AF=0.4,0.02;AC=5,2	GT:VAF:AB:DP:AD:PL:FT	./.:.:.:.:.:.:PASS	0/0:0:0:12:12,0,0:0,55,99,99,99,99:PASS	0/1:0.4:0.4:14:9,5,0:70,0,60,99,99,99:q10
EOF

cat > "$tmp/filter_dot.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FILTER=<ID=q10,Description="Quality below 10">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
1	1	.	A	C	250	.	.	GT	0/1
1	2	.	A	G	50	q10	.	GT	0/0
EOF

cat > "$tmp/filter_canon.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping quality">
##FORMAT=<ID=AB,Number=1,Type=Float,Description="Allele balance">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
1	1	.	A	C	50.00	.	MQ=60.00	AB	0.5000
EOF

cat > "$tmp/filter_bad_unselected.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
1	1	.	A	C	50	PASS	.	DP	20	x
EOF

cat > "$tmp/type_filter.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
1	1	rs_snp	A	C	50	PASS	.	DP	20	21
1	2	rs_indel	A	AC	50	PASS	.	DP	22	23
1	3	rs_mnp	AC	GT	50	PASS	.	DP	24	25
EOF

cat > "$tmp/malformed_pos.vcf" <<'EOF'
##fileformat=VCFv4.3
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
1	x	.	A	C	50	PASS	.	GT	0/1
EOF

cat > "$tmp/targets.txt" <<'EOF'
1	2	3
EOF

cat > "$tmp/regions.txt" <<'EOF'
1	1	2
1	3	3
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

compare_view_vcf_semantic()
{
    local name=$1
    local input=$2
    shift 2

    "$BCFTOOLS" view --no-version -Ov "$@" "$input" > "$tmp/$name.base.vcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" view --no-version -Ov "$@" "$input" > "$tmp/$name.lazy.vcf" 2> "$tmp/$name.stats"
    "$BCFTOOLS" view --no-version -Ou "$tmp/$name.base.vcf" > "$tmp/$name.base.norm.bcf"
    "$BCFTOOLS" view --no-version -Ou "$tmp/$name.lazy.vcf" > "$tmp/$name.lazy.norm.bcf"
    cmp "$tmp/$name.base.norm.bcf" "$tmp/$name.lazy.norm.bcf"
}

compare_view_vcfgz_semantic()
{
    local name=$1
    local input=$2
    shift 2

    "$BCFTOOLS" view --no-version -Oz "$@" "$input" > "$tmp/$name.base.vcf.gz"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" view --no-version -Oz "$@" "$input" > "$tmp/$name.lazy.vcf.gz" 2> "$tmp/$name.stats"
    "$BCFTOOLS" view --no-version -Ou "$tmp/$name.base.vcf.gz" > "$tmp/$name.base.norm.bcf"
    "$BCFTOOLS" view --no-version -Ou "$tmp/$name.lazy.vcf.gz" > "$tmp/$name.lazy.norm.bcf"
    cmp "$tmp/$name.base.norm.bcf" "$tmp/$name.lazy.norm.bcf"
}

compare_filter_vcf()
{
    local name=$1
    local expr=$2
    shift 2

    compare_view_vcf "$name" "$tmp/filter.vcf" -i "$expr"
    for pattern in "$@"; do
        grep -Eq "$pattern" "$tmp/$name.stats"
    done
}

compare_filter_cmd_vcf()
{
    local name=$1
    local input=$2
    local opt=$3
    local expr=$4
    shift 4

    "$BCFTOOLS" filter --no-version -Ov "$opt" "$expr" "$input" > "$tmp/$name.base.vcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" filter --no-version -Ov "$opt" "$expr" "$input" > "$tmp/$name.lazy.vcf" 2> "$tmp/$name.stats"
    cmp "$tmp/$name.base.vcf" "$tmp/$name.lazy.vcf"
    for pattern in "$@"; do
        grep -Eq "$pattern" "$tmp/$name.stats"
    done
}

compare_filter_cmd_bcf()
{
    local name=$1
    local input=$2
    local opt=$3
    local expr=$4
    shift 4

    "$BCFTOOLS" filter --no-version -Ou "$opt" "$expr" "$input" > "$tmp/$name.base.bcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" filter --no-version -Ou "$opt" "$expr" "$input" > "$tmp/$name.lazy.bcf" 2> "$tmp/$name.stats"
    cmp "$tmp/$name.base.bcf" "$tmp/$name.lazy.bcf"
    for pattern in "$@"; do
        grep -Eq "$pattern" "$tmp/$name.stats"
    done
}

compare_filter_cmd_bcf_args()
{
    local name=$1
    local input=$2
    shift 2

    "$BCFTOOLS" filter --no-version -Ou "$@" "$input" > "$tmp/$name.base.bcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" filter --no-version -Ou "$@" "$input" > "$tmp/$name.lazy.bcf" 2> "$tmp/$name.stats"
    cmp "$tmp/$name.base.bcf" "$tmp/$name.lazy.bcf"
}

compare_view_error()
{
    local name=$1
    local input=$2
    shift 2

    set +e
    "$BCFTOOLS" view --no-version "$@" "$input" > "$tmp/$name.base.out" 2> "$tmp/$name.base.err"
    local base_status=$?
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" view --no-version "$@" "$input" > "$tmp/$name.lazy.out" 2> "$tmp/$name.stats"
    local lazy_status=$?
    set -e
    [ "$base_status" -ne 0 ]
    [ "$lazy_status" -ne 0 ]
}

compare_view_ext_override()
{
    local name=$1
    local input=$2

    "$BCFTOOLS" view --no-version -Ov -o "$tmp/$name.base.bcf" "$input"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" view --no-version -Ov -o "$tmp/$name.lazy.bcf" "$input" 2> "$tmp/$name.stats"
    cmp "$tmp/$name.base.bcf" "$tmp/$name.lazy.bcf"
    "$BCFTOOLS" view --no-version -Ou "$tmp/$name.lazy.bcf" > "$tmp/$name.roundtrip.bcf"
}

compare_view_vcf raw_full "$tmp/gt_dp.vcf"
grep -Eq 'hits_raw=[1-9]' "$tmp/raw_full.stats"

compare_view_ext_override output_extension_bcf "$tmp/gt_dp.vcf"
grep -Eq 'hits_raw=0' "$tmp/output_extension_bcf.stats"

compare_view_vcf_semantic canonical_view "$tmp/filter_canon.vcf"
grep -Eq 'hits_raw=[1-9]' "$tmp/canonical_view.stats"
grep -q $'50.00\t.\tMQ=60.00\tAB\t0.5000' "$tmp/canonical_view.lazy.vcf"

compare_view_vcfgz_semantic canonical_view_gz "$tmp/filter_canon.vcf"
grep -Eq 'hits_raw=[1-9]' "$tmp/canonical_view_gz.stats"

compare_view_vcf_semantic canonical_filter "$tmp/filter_canon.vcf" -i 'QUAL>=10'
grep -Eq 'hits_filter=[1-9]' "$tmp/canonical_filter.stats"
grep -Eq 'hits_raw=[1-9]' "$tmp/canonical_filter.stats"
grep -q $'50.00\t.\tMQ=60.00\tAB\t0.5000' "$tmp/canonical_filter.lazy.vcf"

compare_view_error malformed_pos_vcf "$tmp/malformed_pos.vcf" -Ov
compare_view_error malformed_pos_vcfgz "$tmp/malformed_pos.vcf" -Oz
compare_view_error malformed_pos_sites "$tmp/malformed_pos.vcf" -Ov -G
compare_view_error malformed_pos_filter "$tmp/malformed_pos.vcf" -Ov -i 'QUAL>=10'

compare_view_vcf raw_sites "$tmp/gt_dp.vcf" -G
grep -Eq 'hits_sites=[1-9]' "$tmp/raw_sites.stats"

compare_view_vcf targets_single "$tmp/gt.vcf" -t 1:1-2
grep -Eq 'hits_raw=[1-9]' "$tmp/targets_single.stats"

compare_view_vcf targets_file "$tmp/gt.vcf" -T "$tmp/targets.txt"
grep -Eq 'hits_raw=[1-9]' "$tmp/targets_file.stats"

compare_view_vcf targets_exclude "$tmp/gt.vcf" -t ^1:2-3
grep -Eq 'hits_raw=[1-9]' "$tmp/targets_exclude.stats"

compare_view_vcf targets_file_exclude "$tmp/gt.vcf" -T "^$tmp/targets.txt"
grep -Eq 'hits_raw=[1-9]' "$tmp/targets_file_exclude.stats"

compare_view targets_bcf "$tmp/gt.vcf" -t 1:1-2
grep -Eq 'hits_gt=[1-9]' "$tmp/targets_bcf.stats"

compare_view targets_exclude_bcf "$tmp/gt.vcf" -t ^1:2-3
grep -Eq 'hits_gt=[1-9]' "$tmp/targets_exclude_bcf.stats"

compare_view_vcf targets_sites "$tmp/gt.vcf" -t 1:2-3 -G
grep -Eq 'hits_sites=[1-9]' "$tmp/targets_sites.stats"

if [ -x "$BGZIP" ] && [ -x "$TABIX" ]; then
    "$BGZIP" -c "$tmp/gt.vcf" > "$tmp/gt.vcf.gz"
    "$TABIX" -f -p vcf "$tmp/gt.vcf.gz"
    "$BGZIP" -c "$tmp/filter.vcf" > "$tmp/filter.vcf.gz"
    "$TABIX" -f -p vcf "$tmp/filter.vcf.gz"
    compare_view_vcf regions_default_overlap_decline "$tmp/gt.vcf.gz" -r 1:1-2
    grep -q 'declined=regions_overlap' "$tmp/regions_default_overlap_decline.stats"
    compare_view_vcf regions_single "$tmp/gt.vcf.gz" -r 1:1-2 --regions-overlap pos
    grep -Eq 'hits_raw=[1-9]' "$tmp/regions_single.stats"
    compare_view regions_bcf "$tmp/gt.vcf.gz" -r 1:1-2 --regions-overlap pos
    grep -Eq 'hits_gt=[1-9]' "$tmp/regions_bcf.stats"
    compare_view_vcf regions_sites "$tmp/gt.vcf.gz" -r 1:2-3 --regions-overlap pos -G
    grep -Eq 'hits_sites=[1-9]' "$tmp/regions_sites.stats"
    compare_view_vcf regions_filter_qual "$tmp/filter.vcf.gz" -r 1:1-2 --regions-overlap pos -i 'QUAL>=200'
    grep -Eq 'hits_filter=[1-9]' "$tmp/regions_filter_qual.stats"
    compare_view_vcf regions_filter_format "$tmp/filter.vcf.gz" -r 1:1-3 --regions-overlap pos -i 'FORMAT/DP>10'
    grep -Eq 'format_batch_tokens=[1-9]' "$tmp/regions_filter_format.stats"
    "$BCFTOOLS" filter --no-version -Ou -r 1:1-3 --regions-overlap pos -i 'FORMAT/DP[0]>10' "$tmp/filter.vcf.gz" > "$tmp/filter_cmd_regions.base.bcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" filter --no-version -Ou -r 1:1-3 --regions-overlap pos -i 'FORMAT/DP[0]>10' "$tmp/filter.vcf.gz" > "$tmp/filter_cmd_regions.lazy.bcf" 2> "$tmp/filter_cmd_regions.stats"
    cmp "$tmp/filter_cmd_regions.base.bcf" "$tmp/filter_cmd_regions.lazy.bcf"
    grep -Eq 'hits_filter=[1-9]' "$tmp/filter_cmd_regions.stats"
    "$BCFTOOLS" filter --no-version -Ou -R "$tmp/regions.txt" -i 'FORMAT/DP[0]>10' "$tmp/filter.vcf.gz" > "$tmp/filter_cmd_regions_file.base.bcf"
    BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
        "$BCFTOOLS" filter --no-version -Ou -R "$tmp/regions.txt" -i 'FORMAT/DP[0]>10' "$tmp/filter.vcf.gz" > "$tmp/filter_cmd_regions_file.lazy.bcf" 2> "$tmp/filter_cmd_regions_file.stats"
    cmp "$tmp/filter_cmd_regions_file.base.bcf" "$tmp/filter_cmd_regions_file.lazy.bcf"
    grep -q 'declined=regions_file' "$tmp/filter_cmd_regions_file.stats"
    compare_view_vcf regions_multi_decline "$tmp/gt.vcf.gz" -r 1:1-1,1:3-3 --regions-overlap pos
    grep -q 'declined=regions_multi' "$tmp/regions_multi_decline.stats"
    compare_view_vcf regions_file_decline "$tmp/gt.vcf.gz" -R "$tmp/regions.txt"
    grep -q 'declined=regions_file' "$tmp/regions_file_decline.stats"
    compare_view_vcf regions_overlap_decline "$tmp/gt.vcf.gz" -r 1:1-2 --regions-overlap record
    grep -q 'declined=regions_overlap' "$tmp/regions_overlap_decline.stats"
fi

compare_view_vcf targets_info_filter "$tmp/filter.vcf" -t 1:1-3 -i 'INFO/AF[0]>0.01'
grep -Eq 'hits_filter=[1-9]' "$tmp/targets_info_filter.stats"

compare_view_vcf targets_format_filter "$tmp/filter.vcf" -t 1:1-3 -i 'FORMAT/DP>10'
grep -Eq 'format_batch_tokens=[1-9]' "$tmp/targets_format_filter.stats"

compare_filter_vcf raw_filter_qual 'QUAL>=200' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_info 'INFO/MQ>=50' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_info_af_index 'INFO/AF[0]>0.3' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_info_ac_vector 'INFO/AC[1]>3' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_info_ac_vector_list 'INFO/AC[0,1]>6' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_id_eq 'ID="rs1"' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_id_ne 'ID!="rs1"' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_filter_eq 'FILTER="q10"' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_filter_ne 'FILTER!="PASS"' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]'
compare_filter_vcf raw_filter_format 'FORMAT/VAF>0.5' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=[1-9]'
compare_filter_vcf raw_filter_format_dp 'FORMAT/DP>10' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=[1-9]'
compare_filter_vcf raw_filter_format_ab 'FORMAT/AB>0.5' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=[1-9]'
compare_filter_vcf raw_filter_format_ad 'FORMAT/AD[:1]>5' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=[1-9]'
compare_filter_vcf raw_filter_format_pl 'FORMAT/PL[:2]>50' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=[1-9]'
compare_filter_vcf raw_filter_format_multi 'FORMAT/AB>0.5 & FORMAT/DP>10' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=9'
compare_filter_vcf raw_filter_format_three 'FORMAT/AB>0.5 & FORMAT/DP>10 & FORMAT/AD[:1]>5' \
    'format_batch_tokens=9' 'format_sample_splits=9'
compare_filter_vcf raw_filter_format_four 'FORMAT/AB>0.5 & FORMAT/DP>10 & FORMAT/AD[:1]>5 & FORMAT/PL[:2]>50' \
    'format_batch_tokens=12' 'format_sample_splits=9'
compare_filter_vcf raw_filter_format_repeat 'FORMAT/DP>10 & FORMAT/DP<30' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=9'
compare_filter_vcf raw_filter_mixed_fixed_info_format 'QUAL>=100 & INFO/MQ>=40 & FORMAT/AB>0.5 & FORMAT/DP>10' \
    'format_batch_tokens=6' 'format_sample_splits=9'
compare_filter_vcf raw_filter_mixed_id_filter_info_format 'ID!="rs2" & FILTER!="q10" & INFO/AF[0]>0.01 & FORMAT/DP>10' \
    'format_batch_tokens=[1-9]' 'format_sample_splits=9'
compare_filter_vcf raw_filter_multi_vector_tags 'FORMAT/AD[:0,1]>5 & FORMAT/PL[:0-2]>50' \
    'format_batch_tokens=6' 'format_sample_splits=9' 'format_vector_list_fills=[1-9]'
compare_filter_vcf raw_filter_multi_sample_tags 'FORMAT/AB[0]>0.5 & FORMAT/DP[1]>10' \
    'format_batch_tokens=6' 'format_sample_splits=9'
compare_filter_vcf raw_filter_format_ad_all 'FORMAT/AD[]>5' 'format_vector_list_fills=[1-9]'
compare_filter_vcf raw_filter_format_ad_star 'FORMAT/AD[:*]>5' 'format_vector_list_fills=[1-9]'
compare_filter_vcf raw_filter_format_ad_list 'FORMAT/AD[:0,1]>5' 'format_vector_list_fills=[1-9]'
compare_filter_vcf raw_filter_format_ad_range 'FORMAT/AD[:0-1]>5' 'format_vector_list_fills=[1-9]'
compare_filter_vcf raw_filter_format_ad_open 'FORMAT/AD[:1-]>5' 'format_vector_list_fills=[1-9]'
compare_filter_vcf raw_filter_format_or 'FORMAT/AB>0.5 | FORMAT/DP>10' 'format_batch_tokens=[1-9]'
compare_filter_vcf raw_filter_format_and_vec 'FORMAT/AB>0.5 && FORMAT/DP>10' 'format_batch_tokens=[1-9]'
compare_filter_vcf raw_filter_format_or_vec 'FORMAT/AB>0.5 || FORMAT/DP>10' 'format_batch_tokens=[1-9]'
compare_filter_vcf raw_filter_format_sample 'FORMAT/AB[0]>0.5' 'format_batch_tokens=[1-9]'
compare_filter_vcf raw_filter_format_string_eq 'FORMAT/FT="PASS"' \
    'declined=filter_unsupported'
compare_filter_vcf raw_filter_format_string_ne 'FORMAT/FT!="PASS"' \
    'declined=filter_unsupported'
compare_filter_vcf raw_filter_format_unsupported 'FORMAT/FT~"PASS"' \
    'declined=filter_unsupported'

compare_view_vcf raw_view_type_snps "$tmp/type_filter.vcf" -v snps
grep -Eq 'hits_raw=1' "$tmp/raw_view_type_snps.stats"
grep -q 'rs_snp' "$tmp/raw_view_type_snps.lazy.vcf"
! grep -q 'rs_indel' "$tmp/raw_view_type_snps.lazy.vcf"
! grep -q 'rs_mnp' "$tmp/raw_view_type_snps.lazy.vcf"

compare_view_vcf raw_view_type_exclude_snps "$tmp/type_filter.vcf" -V snps
grep -Eq 'hits_raw=2' "$tmp/raw_view_type_exclude_snps.stats"
! grep -q 'rs_snp' "$tmp/raw_view_type_exclude_snps.lazy.vcf"
grep -q 'rs_indel' "$tmp/raw_view_type_exclude_snps.lazy.vcf"
grep -q 'rs_mnp' "$tmp/raw_view_type_exclude_snps.lazy.vcf"

compare_view_vcf raw_filter_pre_type "$tmp/type_filter.vcf" -v snps -i 'FORMAT/DP>10'
grep -Eq 'hits_raw=1' "$tmp/raw_filter_pre_type.stats"
grep -Eq 'format_batch_rows=1' "$tmp/raw_filter_pre_type.stats"
grep -q 'rs_snp' "$tmp/raw_filter_pre_type.lazy.vcf"
! grep -q 'rs_indel' "$tmp/raw_filter_pre_type.lazy.vcf"

compare_view bcf_filter_qual "$tmp/filter.vcf" -i 'QUAL>=200'
grep -q 'declined=filter_no_format' "$tmp/bcf_filter_qual.stats"

compare_view bcf_filter_pre_type_decline "$tmp/type_filter.vcf" -v snps -i 'FORMAT/DP>10'
grep -q 'declined=view_pre_filter_predicates' "$tmp/bcf_filter_pre_type_decline.stats"

compare_view_vcf raw_filter_unsupported "$tmp/filter.vcf" -i 'ID~"rs"'
grep -q 'declined=filter_unsupported' "$tmp/raw_filter_unsupported.stats"

set +e
"$BCFTOOLS" view --no-version -Ou -i 'FORMAT/DP[0]>10' "$tmp/filter_bad_unselected.vcf" > "$tmp/bad_unselected.base.bcf" 2> "$tmp/bad_unselected.base.err"
bad_base_status=$?
BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
    "$BCFTOOLS" view --no-version -Ou -i 'FORMAT/DP[0]>10' "$tmp/filter_bad_unselected.vcf" > "$tmp/bad_unselected.lazy.bcf" 2> "$tmp/bad_unselected.lazy.err"
bad_lazy_status=$?
set -e
[ "$bad_base_status" -ne 0 ]
[ "$bad_lazy_status" -ne 0 ]
grep -q 'format_filter_fallbacks=[1-9]' "$tmp/bad_unselected.lazy.err"

compare_filter_cmd_vcf filter_cmd_vcf_qual_decline "$tmp/filter.vcf" -i 'QUAL>=200' \
    'declined=filter_vcf_output'
compare_filter_cmd_vcf filter_cmd_vcf_info_decline "$tmp/filter.vcf" -i 'INFO/MQ>=50' \
    'declined=filter_vcf_output'
compare_filter_cmd_vcf filter_cmd_vcf_format_decline "$tmp/filter.vcf" -i 'FORMAT/DP[0]>10' \
    'declined=filter_vcf_output'
compare_filter_cmd_vcf filter_cmd_vcf_exclude_decline "$tmp/filter.vcf" -e 'FILTER="q10"' \
    'declined=filter_vcf_output'
compare_filter_cmd_vcf filter_cmd_canonical_decline "$tmp/filter_canon.vcf" -i 'FORMAT/AB>=0.5' \
    'declined=filter_vcf_output'
compare_filter_cmd_vcf filter_cmd_dot_pass "$tmp/filter_dot.vcf" -i 'QUAL>=200' \
    'declined=filter_vcf_output'
grep -q $'1\t1\t.\tA\tC\t250\tPASS' "$tmp/filter_cmd_dot_pass.lazy.vcf"
compare_filter_cmd_bcf filter_cmd_bcf_format "$tmp/filter.vcf" -i 'FORMAT/DP[0]>10' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]' 'format_batch_tokens=[1-9]'
compare_filter_cmd_bcf filter_cmd_bcf_format_multi "$tmp/filter.vcf" -i 'FORMAT/AB[0]>0.5 & FORMAT/DP[0]>10' \
    'hits_filter=[1-9]' 'filter_rejects=[1-9]' 'format_batch_tokens=[1-9]'
compare_filter_cmd_bcf filter_cmd_bcf_fixed_decline "$tmp/filter.vcf" -i 'QUAL>=200' \
    'declined=filter_no_format'
compare_filter_cmd_bcf_args filter_cmd_targets_exclude "$tmp/filter.vcf" -t ^1:2-3 -i 'FORMAT/DP[0]>10'
grep -Eq 'hits_filter=[1-9]' "$tmp/filter_cmd_targets_exclude.stats"
compare_filter_cmd_bcf_args filter_cmd_targets_overlap_decline "$tmp/filter.vcf" -t 1:1-3 --targets-overlap record -i 'FORMAT/DP[0]>10'
grep -q 'declined=targets_overlap' "$tmp/filter_cmd_targets_overlap_decline.stats"
compare_filter_cmd_bcf_args filter_cmd_set_gts_decline "$tmp/filter.vcf" -S . -i 'FORMAT/DP[0]>10'
grep -q 'declined=set_gts' "$tmp/filter_cmd_set_gts_decline.stats"
compare_filter_cmd_bcf_args filter_cmd_annot_mode_decline "$tmp/filter.vcf" -m x -i 'FORMAT/DP[0]>10'
grep -q 'declined=annot_mode' "$tmp/filter_cmd_annot_mode_decline.stats"
compare_filter_cmd_vcf filter_cmd_string_decline "$tmp/filter.vcf" -i 'FORMAT/FT="PASS"' \
    'declined=filter_vcf_output'
compare_filter_cmd_bcf filter_cmd_bcf_string_decline "$tmp/filter.vcf" -i 'FORMAT/FT="PASS"' \
    'declined=filter_unsupported'
compare_filter_cmd_bcf filter_cmd_bcf_regex_decline "$tmp/filter.vcf" -i 'FORMAT/FT~"PASS"' \
    'declined=filter_unsupported'
"$BCFTOOLS" filter --no-version -Ov -s LazyFail -i 'QUAL>=200' "$tmp/filter.vcf" > "$tmp/filter_cmd_soft.base.vcf"
BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
    "$BCFTOOLS" filter --no-version -Ov -s LazyFail -i 'QUAL>=200' "$tmp/filter.vcf" > "$tmp/filter_cmd_soft.lazy.vcf" 2> "$tmp/filter_cmd_soft.stats"
cmp "$tmp/filter_cmd_soft.base.vcf" "$tmp/filter_cmd_soft.lazy.vcf"
grep -q 'declined=soft_filter' "$tmp/filter_cmd_soft.stats"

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

compare_view targets_overlap_decline "$tmp/gt.vcf" -t 1:1-2 --targets-overlap record
grep -q 'declined=targets_overlap' "$tmp/targets_overlap_decline.stats"
