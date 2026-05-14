/*  vcf_lazy.h -- private lazy VCF reader experiment for bcftools view.

    Copyright (C) 2026 Genome Research Ltd.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.  */

#ifndef BCFTOOLS_VCF_LAZY_H
#define BCFTOOLS_VCF_LAZY_H

#include <stdint.h>
#include <htslib/vcf.h>

typedef struct _filter_t filter_t;
typedef struct vcf_lazy_reader_t vcf_lazy_reader_t;

typedef struct
{
    const char *tag;
    int idx;
    const int *idxs;
    int nidxs;
    int nuidxs;
    int field_idx;
    int is_float;
    int nsamples;
    const uint8_t *usmpl;
    double **values;
    int *mvalues;
    int *nvalues;
    int *nval1;
}
vcf_lazy_format_req_t;

enum
{
    VCF_LAZY_COL_CHROM = 0,
    VCF_LAZY_COL_POS,
    VCF_LAZY_COL_ID,
    VCF_LAZY_COL_REF,
    VCF_LAZY_COL_ALT,
    VCF_LAZY_COL_QUAL,
    VCF_LAZY_COL_FILTER,
    VCF_LAZY_COL_INFO,
    VCF_LAZY_COL_FORMAT
};

int vcf_lazy_enabled(void);
int vcf_lazy_stats_enabled(void);
void vcf_lazy_report_decline(const char *reason);

vcf_lazy_reader_t *vcf_lazy_reader_open(const char *fname, int n_threads);
vcf_lazy_reader_t *vcf_lazy_reader_open_region(const char *fname,
                                               int n_threads,
                                               const char *seq,
                                               hts_pos_t start,
                                               hts_pos_t end);
int vcf_lazy_prepare_single_region(const char *regions_list,
                                   int regions_is_file,
                                   int regions_overlap,
                                   char **seq_out,
                                   hts_pos_t *start_out,
                                   hts_pos_t *end_out,
                                   const char **reason);
void vcf_lazy_reader_set_sites_only(vcf_lazy_reader_t *reader, int sites_only);
int vcf_lazy_reader_next_raw(vcf_lazy_reader_t *reader);
int vcf_lazy_reader_validate_current(vcf_lazy_reader_t *reader, int nsamples);
int vcf_lazy_reader_parse_shared_current(vcf_lazy_reader_t *reader,
                                         const bcf_hdr_t *hdr);
int vcf_lazy_reader_shared_current(vcf_lazy_reader_t *reader,
                                   const bcf_hdr_t *hdr,
                                   bcf1_t **line_out);
int vcf_lazy_reader_materialize_current(vcf_lazy_reader_t *reader,
                                        const bcf_hdr_t *hdr,
                                        bcf1_t **line_out);
int vcf_lazy_reader_get_fixed(vcf_lazy_reader_t *reader, int col,
                              const char **ptr, int *len);
int vcf_lazy_reader_get_info(vcf_lazy_reader_t *reader, const char *tag,
                             const char **ptr, int *len, int *has_value);
int vcf_lazy_reader_fill_format_batch(vcf_lazy_reader_t *reader,
                                      vcf_lazy_format_req_t *reqs,
                                      int nreqs);
int vcf_lazy_reader_write_raw_current(vcf_lazy_reader_t *reader,
                                      htsFile *out);
int vcf_lazy_reader_write_sites_current(vcf_lazy_reader_t *reader,
                                        htsFile *out);
void vcf_lazy_reader_count_filter(vcf_lazy_reader_t *reader, int pass);
void vcf_lazy_reader_count_filter_materialize(vcf_lazy_reader_t *reader);
void vcf_lazy_reader_count_format_filter_fallback(vcf_lazy_reader_t *reader);
int filter_can_test_lazy(filter_t *filter);
int filter_lazy_uses_format(filter_t *filter);
int filter_test_lazy(filter_t *filter, vcf_lazy_reader_t *reader,
                     const uint8_t **samples);
int vcf_lazy_reader_next(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr,
                         bcf1_t **line_out);
int vcf_lazy_reader_errnum(vcf_lazy_reader_t *reader);
void vcf_lazy_reader_print_stats(vcf_lazy_reader_t *reader);
void vcf_lazy_reader_close(vcf_lazy_reader_t *reader);

#endif
