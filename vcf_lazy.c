/*  vcf_lazy.c -- private lazy VCF reader experiment for bcftools view.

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

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <htslib/hts.h>
#include <htslib/hts_endian.h>
#include <htslib/kstring.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/tbx.h>
#include "bcftools.h"
#include "vcf_lazy.h"

#define VCF_LAZY_MAX_FMT 64
#define VCF_LAZY_MAX_WIDTH 256
#define VCF_LAZY_MAX_CSI_COOR ((1LL << (14 + 30)) - 1)

typedef enum
{
    VCF_LAZY_REASON_NOT_FORMAT = 0,
    VCF_LAZY_REASON_NCOLS,
    VCF_LAZY_REASON_FMT_TAG,
    VCF_LAZY_REASON_FMT_TYPE,
    VCF_LAZY_REASON_FMT_NUMBER,
    VCF_LAZY_REASON_DUP_TAG,
    VCF_LAZY_REASON_WIDTH,
    VCF_LAZY_REASON_PLOIDY,
    VCF_LAZY_REASON_ALLELE,
    VCF_LAZY_REASON_PARSE,
    VCF_LAZY_REASON_SHARED_PARSE,
    VCF_LAZY_REASON_PACK,
    VCF_LAZY_REASON_LEGACY_PARSE,
    VCF_LAZY_REASON_OTHER,
    VCF_LAZY_N_REASONS
}
vcf_lazy_reason_t;

typedef struct
{
    const char *ptr;
    int len;
}
vcf_lazy_span_t;

typedef struct
{
    int key;
    int htype;
    int vl_type;
    int number;
    int width;
    int measured_width;
    int is_gt;
    size_t offset;
}
vcf_lazy_fmt_op_t;

struct vcf_lazy_reader_t
{
    htsFile *fp;
    tbx_t *tbx_idx;
    hts_itr_t *itr;
    bcf1_t *line;
    kstring_t raw;
    kstring_t parse;
    vcf_lazy_span_t fixed[9];
    vcf_lazy_span_t *sample_cols;
    vcf_lazy_span_t *format_keys;
    vcf_lazy_span_t *format_sample_spans;
    vcf_lazy_span_t *spans;
    size_t m_sample_cols;
    size_t m_format_keys;
    size_t m_format_sample_spans;
    size_t m_spans;
    int32_t *ivals;
    size_t m_ivals;
    float *fvals;
    size_t m_fvals;
    char *svals;
    size_t m_svals;
    char *unsupported_format;
    size_t unsupported_format_len;
    vcf_lazy_reason_t unsupported_reason;
    int raw_spans_valid;
    int raw_has_format;
    int raw_nsamples;
    int shared_valid;
    int format_schema_valid;
    int format_sample_spans_valid;
    int format_sample_spans_nkeys;
    int n_format_keys;
    int sites_only;
    int errnum;
    uint64_t records;
    uint64_t hits_filter;
    uint64_t filter_rejects;
    uint64_t filter_materialize;
    uint64_t format_filter_fallbacks;
    uint64_t format_batch_rows;
    uint64_t format_batch_tokens;
    uint64_t format_sample_splits;
    uint64_t format_vector_list_fills;
    uint64_t hits_raw;
    uint64_t hits_sites;
    uint64_t hits_format;
    uint64_t hits_gt;
    uint64_t fallbacks;
    uint64_t fallback_reason[VCF_LAZY_N_REASONS];
};

static const char *vcf_lazy_reason_name[VCF_LAZY_N_REASONS] =
{
    "not_format",
    "ncols",
    "fmt_tag",
    "fmt_type",
    "fmt_number",
    "dup_tag",
    "width",
    "ploidy",
    "allele",
    "parse",
    "shared_parse",
    "pack",
    "legacy_parse",
    "other"
};

static int vcf_lazy_try_format(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr);

int vcf_lazy_enabled(void)
{
    const char *env = getenv("BCFTOOLS_LAZY_VCF");
    return env && strcmp(env, "1") == 0;
}

int vcf_lazy_stats_enabled(void)
{
    const char *env = getenv("BCFTOOLS_LAZY_VCF_STATS");
    return env && strcmp(env, "1") == 0;
}

void vcf_lazy_report_decline(const char *reason)
{
    if (vcf_lazy_stats_enabled())
        fprintf(stderr, "[lazy-vcf] declined=%s\n", reason ? reason : "unknown");
}

static int vcf_lazy_copy_line(kstring_t *dst, const kstring_t *src)
{
    if (ks_resize(dst, src->l + 1) < 0)
        return -1;
    memcpy(dst->s, src->s, src->l);
    dst->s[src->l] = 0;
    dst->l = src->l;
    return 0;
}

static vcf_lazy_reader_t *vcf_lazy_reader_open_core(const char *fname,
                                                    int n_threads,
                                                    const char *seq,
                                                    hts_pos_t start,
                                                    hts_pos_t end)
{
    vcf_lazy_reader_t *reader = (vcf_lazy_reader_t *)calloc(1, sizeof(*reader));
    if (!reader)
        return NULL;

    reader->fp = hts_open(fname, "r");
    if (!reader->fp)
    {
        goto fail;
    }
    if (n_threads > 0 && hts_set_threads(reader->fp, n_threads) < 0)
    {
        goto fail;
    }

    bcf_hdr_t *hdr = bcf_hdr_read(reader->fp);
    if (!hdr)
    {
        goto fail;
    }
    bcf_hdr_destroy(hdr);

    reader->line = bcf_init1();
    if (!reader->line)
    {
        goto fail;
    }

    if (seq)
    {
        int tid;

        if (start < 0 || end < start || end >= VCF_LAZY_MAX_CSI_COOR)
            goto fail;
        reader->tbx_idx = tbx_index_load3(fname, NULL,
                                          HTS_IDX_SAVE_REMOTE|HTS_IDX_SILENT_FAIL);
        if (!reader->tbx_idx)
            goto fail;
        tid = tbx_name2id(reader->tbx_idx, seq);
        if (tid < 0)
            goto fail;
        reader->itr = tbx_itr_queryi(reader->tbx_idx, tid, start, end + 1);
        if (!reader->itr)
            goto fail;
    }

    return reader;

fail:
    if (reader->itr)
        tbx_itr_destroy(reader->itr);
    if (reader->tbx_idx)
        tbx_destroy(reader->tbx_idx);
    if (reader->line)
        bcf_destroy1(reader->line);
    if (reader->fp)
        hts_close(reader->fp);
    free(reader);
    return NULL;
}

vcf_lazy_reader_t *vcf_lazy_reader_open(const char *fname, int n_threads)
{
    return vcf_lazy_reader_open_core(fname, n_threads, NULL, 0, 0);
}

vcf_lazy_reader_t *vcf_lazy_reader_open_region(const char *fname,
                                               int n_threads,
                                               const char *seq,
                                               hts_pos_t start,
                                               hts_pos_t end)
{
    return vcf_lazy_reader_open_core(fname, n_threads, seq, start, end);
}

int vcf_lazy_prepare_single_region(const char *regions_list,
                                   int regions_is_file,
                                   int regions_overlap,
                                   char **seq_out,
                                   hts_pos_t *start_out,
                                   hts_pos_t *end_out,
                                   const char **reason)
{
    bcf_sr_regions_t *reg;
    char *seq;
    hts_pos_t start, end;

    *seq_out = NULL;
    if (regions_is_file)
    {
        *reason = "regions_file";
        return 0;
    }
    if (!regions_list)
    {
        *reason = "regions_positional";
        return 0;
    }
    if (regions_overlap != 0)
    {
        *reason = "regions_overlap";
        return 0;
    }

    reg = bcf_sr_regions_init(regions_list, 0, 0, 1, -2);
    if (!reg)
    {
        *reason = "regions_parse";
        return 0;
    }
    if (bcf_sr_regions_next(reg) < 0)
    {
        bcf_sr_regions_destroy(reg);
        *reason = "regions_empty";
        return 0;
    }

    seq = strdup(reg->seq_names[reg->iseq]);
    start = reg->start;
    end = reg->end;
    if (!seq)
    {
        bcf_sr_regions_destroy(reg);
        *reason = "regions_alloc";
        return 0;
    }
    if (bcf_sr_regions_next(reg) == 0)
    {
        free(seq);
        bcf_sr_regions_destroy(reg);
        *reason = "regions_multi";
        return 0;
    }
    bcf_sr_regions_destroy(reg);

    *seq_out = seq;
    *start_out = start;
    *end_out = end;
    return 1;
}

void vcf_lazy_reader_set_sites_only(vcf_lazy_reader_t *reader, int sites_only)
{
    if (reader)
        reader->sites_only = sites_only;
}

static int vcf_lazy_ensure_spans(vcf_lazy_reader_t *reader, size_t n)
{
    if (n <= reader->m_spans)
        return 0;
    vcf_lazy_span_t *spans = (vcf_lazy_span_t *)realloc(reader->spans, n * sizeof(*spans));
    if (!spans)
        return -1;
    reader->spans = spans;
    reader->m_spans = n;
    return 0;
}

static int vcf_lazy_ensure_sample_cols(vcf_lazy_reader_t *reader, size_t n)
{
    if (n <= reader->m_sample_cols)
        return 0;
    vcf_lazy_span_t *spans = (vcf_lazy_span_t *)realloc(reader->sample_cols,
                                                        n * sizeof(*spans));
    if (!spans)
        return -1;
    reader->sample_cols = spans;
    reader->m_sample_cols = n;
    return 0;
}

static void vcf_lazy_reset_row_cache(vcf_lazy_reader_t *reader)
{
    reader->raw_spans_valid = 0;
    reader->raw_has_format = 0;
    reader->raw_nsamples = 0;
    reader->shared_valid = 0;
    reader->format_schema_valid = 0;
    reader->format_sample_spans_valid = 0;
    reader->format_sample_spans_nkeys = 0;
    reader->n_format_keys = 0;
}

static int vcf_lazy_ensure_format_keys(vcf_lazy_reader_t *reader, size_t n)
{
    if (n <= reader->m_format_keys)
        return 0;
    vcf_lazy_span_t *keys = (vcf_lazy_span_t *)realloc(reader->format_keys,
                                                       n * sizeof(*keys));
    if (!keys)
        return -1;
    reader->format_keys = keys;
    reader->m_format_keys = n;
    return 0;
}

static int vcf_lazy_ensure_format_sample_spans(vcf_lazy_reader_t *reader,
                                               size_t n)
{
    if (n <= reader->m_format_sample_spans)
        return 0;
    vcf_lazy_span_t *spans = (vcf_lazy_span_t *)realloc(reader->format_sample_spans,
                                                        n * sizeof(*spans));
    if (!spans)
        return -1;
    reader->format_sample_spans = spans;
    reader->m_format_sample_spans = n;
    return 0;
}

static int vcf_lazy_ensure_ints(vcf_lazy_reader_t *reader, size_t n)
{
    if (n <= reader->m_ivals)
        return 0;
    int32_t *ivals = (int32_t *)realloc(reader->ivals, n * sizeof(*ivals));
    if (!ivals)
        return -1;
    reader->ivals = ivals;
    reader->m_ivals = n;
    return 0;
}

static int vcf_lazy_ensure_floats(vcf_lazy_reader_t *reader, size_t n)
{
    if (n <= reader->m_fvals)
        return 0;
    float *fvals = (float *)realloc(reader->fvals, n * sizeof(*fvals));
    if (!fvals)
        return -1;
    reader->fvals = fvals;
    reader->m_fvals = n;
    return 0;
}

static int vcf_lazy_ensure_chars(vcf_lazy_reader_t *reader, size_t n)
{
    if (n <= reader->m_svals)
        return 0;
    char *svals = (char *)realloc(reader->svals, n);
    if (!svals)
        return -1;
    reader->svals = svals;
    reader->m_svals = n;
    return 0;
}

static int vcf_lazy_find_format_samples(const kstring_t *line, int nsamples,
                                        const char **format_start,
                                        const char **format_end,
                                        const char **sample_start,
                                        vcf_lazy_reason_t *reason)
{
    const char *start = line->s;
    const char *end = line->s + line->l;
    const char *col = start;
    int icol = 0;

    *format_start = NULL;
    *format_end = NULL;
    *sample_start = NULL;
    if (nsamples <= 0)
    {
        *reason = VCF_LAZY_REASON_NOT_FORMAT;
        return 0;
    }

    for (const char *p = start; p <= end; p++)
    {
        if (p < end && *p != '\t')
            continue;
        if (icol == 8)
        {
            if (p == col)
            {
                *reason = VCF_LAZY_REASON_NOT_FORMAT;
                return 0;
            }
            if (p == end)
            {
                *reason = VCF_LAZY_REASON_NCOLS;
                return 0;
            }
            *format_start = col;
            *format_end = p;
            *sample_start = p + 1;
            return 1;
        }
        icol++;
        col = p + 1;
    }

    *reason = VCF_LAZY_REASON_NCOLS;
    return 0;
}


static int vcf_lazy_format_is_negative_cached(vcf_lazy_reader_t *reader,
                                              const char *format_start,
                                              const char *format_end,
                                              vcf_lazy_reason_t *reason)
{
    size_t len = (size_t)(format_end - format_start);
    if (!reader->unsupported_format || reader->unsupported_format_len != len)
        return 0;
    if (memcmp(reader->unsupported_format, format_start, len) != 0)
        return 0;
    *reason = reader->unsupported_reason;
    return 1;
}

static void vcf_lazy_remember_unsupported(vcf_lazy_reader_t *reader,
                                          const char *format_start,
                                          const char *format_end,
                                          vcf_lazy_reason_t reason)
{
    size_t len = (size_t)(format_end - format_start);
    char *copy = (char *)malloc(len + 1);
    if (!copy)
        return;
    memcpy(copy, format_start, len);
    copy[len] = 0;
    free(reader->unsupported_format);
    reader->unsupported_format = copy;
    reader->unsupported_format_len = len;
    reader->unsupported_reason = reason;
}

static int vcf_lazy_parse_shared(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr)
{
    if (vcf_lazy_copy_line(&reader->parse, &reader->raw) < 0)
    {
        reader->errnum = ENOMEM;
        return -1;
    }

    reader->line->max_unpack = BCF_UN_INFO;
    if (vcf_parse(&reader->parse, hdr, reader->line) < 0)
    {
        reader->line->max_unpack = 0;
        return 0;
    }
    reader->line->max_unpack = 0;
    return 1;
}

static int vcf_lazy_expected_width(const vcf_lazy_fmt_op_t *op, const bcf1_t *line)
{
    if (op->is_gt)
        return 2;
    if (op->htype == BCF_HT_STR || op->measured_width)
        return 0;

    switch (op->vl_type)
    {
        case BCF_VL_FIXED:
            return op->number > 0 ? op->number : 0;
        case BCF_VL_A:
            return line->n_allele > 1 ? line->n_allele - 1 : 0;
        case BCF_VL_R:
            return line->n_allele;
        case BCF_VL_G:
        {
            int64_t n = line->n_allele;
            int64_t width = n * (n + 1) / 2;
            return width > INT_MAX ? INT_MAX : (int)width;
        }
        default:
            return 0;
    }
}

static int vcf_lazy_compile_format(const bcf_hdr_t *hdr, bcf1_t *line,
                                   const char *format_start,
                                   const char *format_end,
                                   vcf_lazy_fmt_op_t *ops, int *n_ops,
                                   vcf_lazy_reason_t *reason)
{
    const char *tok = format_start;
    int n = 0;

    while (tok <= format_end)
    {
        const char *next = memchr(tok, ':', (size_t)(format_end - tok));
        if (!next)
            next = format_end;
        if (next == tok)
        {
            *reason = VCF_LAZY_REASON_FMT_TAG;
            return 0;
        }
        if (n >= VCF_LAZY_MAX_FMT)
        {
            *reason = VCF_LAZY_REASON_FMT_NUMBER;
            return 0;
        }

        size_t len = (size_t)(next - tok);
        char tag[256];
        if (len >= sizeof(tag))
        {
            *reason = VCF_LAZY_REASON_FMT_TAG;
            return 0;
        }
        memcpy(tag, tok, len);
        tag[len] = 0;

        int key = bcf_hdr_id2int(hdr, BCF_DT_ID, tag);
        if (key < 0 || !bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, key))
        {
            *reason = VCF_LAZY_REASON_FMT_TAG;
            return 0;
        }
        for (int i = 0; i < n; i++)
        {
            if (ops[i].key == key)
            {
                *reason = VCF_LAZY_REASON_DUP_TAG;
                return 0;
            }
        }

        int htype = bcf_hdr_id2type(hdr, BCF_HL_FMT, key);
        int vl_type = bcf_hdr_id2length(hdr, BCF_HL_FMT, key);
        int number = bcf_hdr_id2number(hdr, BCF_HL_FMT, key);
        int is_gt = len == 2 && tok[0] == 'G' && tok[1] == 'T';
        int measured_width = 0;

        if (is_gt)
        {
            if (htype != BCF_HT_STR || vl_type != BCF_VL_FIXED || number != 1)
            {
                *reason = VCF_LAZY_REASON_FMT_TYPE;
                return 0;
            }
        }
        else if (htype == BCF_HT_INT || htype == BCF_HT_REAL)
        {
            if (vl_type == BCF_VL_VAR)
                measured_width = 1;
            else if (vl_type != BCF_VL_FIXED && vl_type != BCF_VL_A &&
                     vl_type != BCF_VL_R && vl_type != BCF_VL_G)
            {
                *reason = VCF_LAZY_REASON_FMT_NUMBER;
                return 0;
            }
        }
        else if (htype == BCF_HT_STR)
        {
            if (vl_type != BCF_VL_FIXED || number != 1)
            {
                *reason = VCF_LAZY_REASON_FMT_NUMBER;
                return 0;
            }
            measured_width = 1;
        }
        else
        {
            *reason = VCF_LAZY_REASON_FMT_TYPE;
            return 0;
        }

        ops[n].key = key;
        ops[n].htype = htype;
        ops[n].vl_type = vl_type;
        ops[n].number = number;
        ops[n].measured_width = measured_width;
        ops[n].is_gt = is_gt;
        ops[n].width = vcf_lazy_expected_width(&ops[n], line);
        if (!measured_width && ops[n].width <= 0)
        {
            *reason = VCF_LAZY_REASON_WIDTH;
            return 0;
        }
        n++;

        if (next == format_end)
            break;
        tok = next + 1;
    }

    if (n == 0)
    {
        *reason = VCF_LAZY_REASON_NOT_FORMAT;
        return 0;
    }

    int has_string = 0, has_float_vector = 0, has_int_vector = 0;
    for (int i = 0; i < n; i++)
    {
        int is_vector = ops[i].vl_type != BCF_VL_FIXED || ops[i].number != 1;
        if (ops[i].is_gt)
            continue;
        if (ops[i].htype == BCF_HT_STR)
            has_string = 1;
        else if (ops[i].htype == BCF_HT_REAL && is_vector)
            has_float_vector = 1;
        else if (ops[i].htype == BCF_HT_INT && is_vector)
            has_int_vector = 1;
    }
    if (has_string && has_float_vector && !has_int_vector)
    {
        *reason = VCF_LAZY_REASON_FMT_TYPE;
        return 0;
    }

    *n_ops = n;
    return 1;
}

static int vcf_lazy_fill_spans(vcf_lazy_reader_t *reader, const char *sample_start,
                               int nsamples, int n_ops,
                               vcf_lazy_reason_t *reason)
{
    const char *end = reader->raw.s + reader->raw.l;
    const char *p = sample_start;

    if (vcf_lazy_ensure_spans(reader, (size_t)nsamples * n_ops) < 0)
    {
        reader->errnum = ENOMEM;
        *reason = VCF_LAZY_REASON_OTHER;
        return -1;
    }

    for (int sample = 0; sample < nsamples; sample++)
    {
        if (p > end)
        {
            *reason = VCF_LAZY_REASON_NCOLS;
            return 0;
        }
        const char *sample_end = p;
        while (sample_end < end && *sample_end != '\t')
            sample_end++;

        const char *field = p;
        for (int j = 0; j < n_ops; j++)
        {
            const char *q = field;
            while (q < sample_end && *q != ':')
                q++;
            reader->spans[(size_t)j * nsamples + sample].ptr = field;
            reader->spans[(size_t)j * nsamples + sample].len = (int)(q - field);

            if (j + 1 < n_ops)
            {
                if (q == sample_end || *q != ':')
                {
                    *reason = VCF_LAZY_REASON_NCOLS;
                    return 0;
                }
                field = q + 1;
            }
            else if (q != sample_end)
            {
                *reason = VCF_LAZY_REASON_NCOLS;
                return 0;
            }
        }

        if (sample + 1 < nsamples)
        {
            if (sample_end == end)
            {
                *reason = VCF_LAZY_REASON_NCOLS;
                return 0;
            }
            p = sample_end + 1;
        }
        else if (sample_end != end)
        {
            *reason = VCF_LAZY_REASON_NCOLS;
            return 0;
        }
    }

    return 1;
}

static int vcf_lazy_span_count_values(const vcf_lazy_span_t *span)
{
    const char *p = span->ptr;
    const char *end = p + span->len;
    int n = 1;

    if (span->len == 0)
        return 1;
    while (p < end)
    {
        if (*p == ',')
        {
            if (p + 1 == end)
                return -1;
            n++;
        }
        p++;
    }
    return n;
}

static int vcf_lazy_measure_widths(vcf_lazy_reader_t *reader,
                                   vcf_lazy_fmt_op_t *ops, int n_ops,
                                   int nsamples,
                                   vcf_lazy_reason_t *reason)
{
    for (int j = 0; j < n_ops; j++)
    {
        vcf_lazy_fmt_op_t *op = &ops[j];
        int should_measure = op->measured_width ||
                             (!op->is_gt && op->htype != BCF_HT_STR &&
                              op->vl_type != BCF_VL_FIXED);
        if (!should_measure)
        {
            if (op->width > VCF_LAZY_MAX_WIDTH)
            {
                *reason = VCF_LAZY_REASON_WIDTH;
                return 0;
            }
            continue;
        }

        int width = 0;

        for (int i = 0; i < nsamples; i++)
        {
            const vcf_lazy_span_t *span = &reader->spans[(size_t)j * nsamples + i];
            int n;
            if (op->htype == BCF_HT_STR)
            {
                if (span->len == 0)
                {
                    *reason = VCF_LAZY_REASON_WIDTH;
                    return 0;
                }
                n = span->len + 1;
            }
            else
            {
                n = vcf_lazy_span_count_values(span);
                if (n < 0)
                {
                    *reason = VCF_LAZY_REASON_PARSE;
                    return 0;
                }
            }
            if (width < n)
                width = n;
        }
        if (width <= 0 || width > VCF_LAZY_MAX_WIDTH)
        {
            *reason = VCF_LAZY_REASON_WIDTH;
            return 0;
        }
        op->width = width;
    }
    return 1;
}

static int vcf_lazy_has_measured_width(const vcf_lazy_fmt_op_t *ops, int n_ops)
{
    for (int i = 0; i < n_ops; i++)
        if (ops[i].measured_width)
            return 1;
    return 0;
}

static int vcf_lazy_parse_gt_allele(char c, int phased, int n_allele,
                                    int32_t *out)
{
    if (c == '.')
    {
        *out = phased ? 1 : bcf_gt_missing;
        return 1;
    }
    if (c < '0' || c > '9')
        return 0;
    int allele = c - '0';
    if (allele >= n_allele)
        return 0;
    *out = phased ? bcf_gt_phased(allele) : bcf_gt_unphased(allele);
    return 1;
}

static int vcf_lazy_parse_gt_span(const vcf_lazy_span_t *span, int n_allele,
                                  int32_t *out)
{
    const char *p = span->ptr;
    if (span->len != 3 || (p[1] != '/' && p[1] != '|'))
        return 0;
    if (n_allele > 10)
        return 0;

    int phased = p[1] == '|';
    return vcf_lazy_parse_gt_allele(p[0], phased, n_allele, &out[0]) &&
           vcf_lazy_parse_gt_allele(p[2], phased, n_allele, &out[1]);
}


static int vcf_lazy_pack_gt_direct(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr,
                                   int nsamples)
{
    int gt_id = bcf_hdr_id2int(hdr, BCF_DT_ID, "GT");
    if (gt_id < 0 || !bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, gt_id))
        return 0;

    bcf1_t *line = reader->line;
    line->indiv.l = 0;
    if (bcf_enc_int1(&line->indiv, gt_id) < 0 ||
        bcf_enc_vint(&line->indiv, nsamples * 2, reader->ivals, 2) < 0)
    {
        reader->errnum = ENOMEM;
        return -1;
    }

    line->n_sample = nsamples;
    line->n_fmt = 1;
    line->unpacked &= ~BCF_UN_FMT;
    line->d.indiv_dirty = 0;
    return 1;
}

static int vcf_lazy_try_gt_direct(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr,
                                  const char *sample_start, int nsamples,
                                  vcf_lazy_reason_t *reason)
{
    const char *end = reader->raw.s + reader->raw.l;
    const char *p = sample_start;

    if (vcf_lazy_ensure_ints(reader, (size_t)nsamples * 2) < 0)
    {
        reader->errnum = ENOMEM;
        *reason = VCF_LAZY_REASON_OTHER;
        return -1;
    }

    for (int i = 0; i < nsamples; i++)
    {
        const char *q = p;
        while (q < end && *q != '\t')
            q++;
        vcf_lazy_span_t span = { p, (int)(q - p) };
        if (!vcf_lazy_parse_gt_span(&span, reader->line->n_allele,
                                    reader->ivals + (size_t)i * 2))
        {
            *reason = span.len == 3 ? VCF_LAZY_REASON_ALLELE : VCF_LAZY_REASON_PLOIDY;
            return 0;
        }
        if (i + 1 < nsamples)
        {
            if (q == end)
            {
                *reason = VCF_LAZY_REASON_NCOLS;
                return 0;
            }
            p = q + 1;
        }
        else if (q != end)
        {
            *reason = VCF_LAZY_REASON_NCOLS;
            return 0;
        }
    }

    return vcf_lazy_pack_gt_direct(reader, hdr, nsamples);
}

static int vcf_lazy_parse_int_value(const char **sp, const char *end,
                                    int32_t *out)
{
    const char *s = *sp;
    int neg = 0;
    uint64_t val = 0;
    uint64_t limit;
    uint64_t limit_d_10, limit_m_10;
    int saw_digit = 0;

    if (s >= end)
    {
        *out = bcf_int32_missing;
        return 1;
    }
    if (*s == '.' && s + 1 == end)
    {
        *out = bcf_int32_missing;
        *sp = s + 1;
        return 1;
    }
    if (*s == '-')
    {
        neg = 1;
        s++;
    }
    else if (*s == '+')
    {
        s++;
    }

    limit = neg ? (uint64_t)(-(int64_t)BCF_MIN_BT_INT32) : BCF_MAX_BT_INT32;
    limit_d_10 = limit / 10;
    limit_m_10 = limit - 10 * limit_d_10;
    while (s < end)
    {
        unsigned int d = (unsigned int)(*s - '0');
        if (d >= 10)
            break;
        saw_digit = 1;
        if (val > limit_d_10 || (val == limit_d_10 && d > limit_m_10))
            return 0;
        val = val * 10 + d;
        s++;
    }
    if (!saw_digit)
        return 0;
    *out = neg ? -(int32_t)val : (int32_t)val;
    *sp = s;
    return 1;
}

static int vcf_lazy_parse_int_span(const vcf_lazy_span_t *span, int width,
                                   int32_t *out, int *n_read)
{
    const char *p = span->ptr;
    const char *end = p + span->len;
    int i = 0;

    if (span->len == 0)
    {
        out[i++] = bcf_int32_missing;
        if (n_read)
            *n_read = i;
        while (i < width)
            out[i++] = bcf_int32_vector_end;
        return 1;
    }

    for (;;)
    {
        if (i >= width || !vcf_lazy_parse_int_value(&p, end, &out[i]))
            return 0;
        i++;
        if (p == end)
            break;
        if (*p != ',')
            return 0;
        p++;
        if (p == end)
            return 0;
    }
    if (n_read)
        *n_read = i;
    while (i < width)
        out[i++] = bcf_int32_vector_end;
    return 1;
}

static int vcf_lazy_parse_float_value(const char **sp, const char *end,
                                      float *out)
{
    const char *s = *sp;
    char *q = NULL;

    if (s >= end)
    {
        bcf_float_set_missing(*out);
        return 1;
    }
    if (*s == '.' && (s + 1 == end || !isdigit((unsigned char)s[1])))
    {
        bcf_float_set_missing(*out);
        *sp = s + 1;
        return 1;
    }

    errno = 0;
    *out = strtof(s, &q);
    if (q == s || q > end || errno == ERANGE)
        return 0;
    *sp = q;
    return 1;
}

static int vcf_lazy_parse_float_span(const vcf_lazy_span_t *span, int width,
                                     float *out, int *n_read)
{
    const char *p = span->ptr;
    const char *end = p + span->len;
    int i = 0;

    if (span->len == 0)
    {
        bcf_float_set_missing(out[i++]);
        if (n_read)
            *n_read = i;
        while (i < width)
            bcf_float_set_vector_end(out[i++]);
        return 1;
    }

    for (;;)
    {
        if (i >= width || !vcf_lazy_parse_float_value(&p, end, &out[i]))
            return 0;
        i++;
        if (p == end)
            break;
        if (*p != ',')
            return 0;
        p++;
        if (p == end)
            return 0;
    }
    if (n_read)
        *n_read = i;
    while (i < width)
        bcf_float_set_vector_end(out[i++]);
    return 1;
}

static int vcf_lazy_copy_string_span(const vcf_lazy_span_t *span, int width,
                                     char *out)
{
    if (span->len <= 0 || span->len > width)
        return 0;
    memcpy(out, span->ptr, span->len);
    if (span->len < width)
        memset(out + span->len, 0, (size_t)(width - span->len));
    return 1;
}

static int vcf_lazy_encode_floats(kstring_t *dst, int width, int nsamples,
                                  const float *values)
{
    size_t n = (size_t)width * nsamples;
    size_t bytes = n * sizeof(float);
    uint8_t *p;

    if (width < 0 || nsamples < 0 || bytes / sizeof(float) != n)
        return -1;
    if (bcf_enc_size(dst, width, BCF_BT_FLOAT) < 0)
        return -1;
    if (ks_resize(dst, dst->l + bytes) < 0)
        return -1;

    p = (uint8_t *)dst->s + dst->l;
    for (size_t i = 0; i < n; i++)
    {
        float_to_le(values[i], p);
        p += sizeof(float);
    }
    dst->l += bytes;
    return 0;
}

static int vcf_lazy_prepare_fixed_buffers(vcf_lazy_reader_t *reader,
                                          vcf_lazy_fmt_op_t *ops, int n_ops,
                                          int nsamples,
                                          vcf_lazy_reason_t *reason)
{
    size_t n_ints = 0, n_floats = 0;

    for (int j = 0; j < n_ops; j++)
    {
        vcf_lazy_fmt_op_t *op = &ops[j];
        size_t n_values;

        if (op->width <= 0 || op->width > VCF_LAZY_MAX_WIDTH)
        {
            *reason = VCF_LAZY_REASON_WIDTH;
            return 0;
        }
        n_values = (size_t)nsamples * op->width;
        if (nsamples && n_values / (size_t)nsamples != (size_t)op->width)
        {
            *reason = VCF_LAZY_REASON_WIDTH;
            return 0;
        }
        if (n_values > INT_MAX)
        {
            *reason = VCF_LAZY_REASON_WIDTH;
            return 0;
        }

        if (op->is_gt || op->htype == BCF_HT_INT)
        {
            op->offset = n_ints;
            if (SIZE_MAX - n_ints < n_values)
            {
                *reason = VCF_LAZY_REASON_WIDTH;
                return 0;
            }
            n_ints += n_values;
        }
        else if (op->htype == BCF_HT_REAL)
        {
            op->offset = n_floats;
            if (SIZE_MAX - n_floats < n_values)
            {
                *reason = VCF_LAZY_REASON_WIDTH;
                return 0;
            }
            n_floats += n_values;
        }
        else
        {
            *reason = VCF_LAZY_REASON_FMT_TYPE;
            return 0;
        }
    }

    if ((n_ints && vcf_lazy_ensure_ints(reader, n_ints) < 0) ||
        (n_floats && vcf_lazy_ensure_floats(reader, n_floats) < 0))
    {
        reader->errnum = ENOMEM;
        *reason = VCF_LAZY_REASON_OTHER;
        return -1;
    }
    return 1;
}

static int vcf_lazy_pack_fixed_width(vcf_lazy_reader_t *reader,
                                     const bcf_hdr_t *hdr,
                                     vcf_lazy_fmt_op_t *ops, int n_ops,
                                     const char *sample_start, int nsamples,
                                     vcf_lazy_reason_t *reason)
{
    const char *end = reader->raw.s + reader->raw.l;
    const char *p = sample_start;
    bcf1_t *line = reader->line;
    int max_counts[VCF_LAZY_MAX_FMT] = {0};

    int prep_ret = vcf_lazy_prepare_fixed_buffers(reader, ops, n_ops, nsamples,
                                                  reason);
    if (prep_ret <= 0)
        return prep_ret;

    for (int sample = 0; sample < nsamples; sample++)
    {
        if (p > end)
        {
            *reason = VCF_LAZY_REASON_NCOLS;
            return 0;
        }

        const char *sample_end = p;
        while (sample_end < end && *sample_end != '\t')
            sample_end++;

        const char *field = p;
        for (int j = 0; j < n_ops; j++)
        {
            vcf_lazy_fmt_op_t *op = &ops[j];
            const char *q = field;
            vcf_lazy_span_t span;

            while (q < sample_end && *q != ':')
                q++;
            span.ptr = field;
            span.len = (int)(q - field);

            if (op->is_gt || op->htype == BCF_HT_INT)
            {
                int32_t *out = reader->ivals + op->offset +
                               (size_t)sample * op->width;
                if (op->is_gt)
                {
                    if (!vcf_lazy_parse_gt_span(&span, line->n_allele, out))
                    {
                        *reason = span.len == 3 ? VCF_LAZY_REASON_ALLELE : VCF_LAZY_REASON_PLOIDY;
                        return 0;
                    }
                }
                else
                {
                    int n_read = 0;
                    if (!vcf_lazy_parse_int_span(&span, op->width, out,
                                                 &n_read))
                    {
                        *reason = VCF_LAZY_REASON_PARSE;
                        return 0;
                    }
                    if (op->width > 1 && max_counts[j] < n_read)
                        max_counts[j] = n_read;
                }
            }
            else if (op->htype == BCF_HT_REAL)
            {
                float *out = reader->fvals + op->offset +
                             (size_t)sample * op->width;
                int n_read = 0;
                if (!vcf_lazy_parse_float_span(&span, op->width, out,
                                               &n_read))
                {
                    *reason = VCF_LAZY_REASON_PARSE;
                    return 0;
                }
                if (op->width > 1 && max_counts[j] < n_read)
                    max_counts[j] = n_read;
            }
            else
            {
                *reason = VCF_LAZY_REASON_FMT_TYPE;
                return 0;
            }

            if (j + 1 < n_ops)
            {
                if (q == sample_end || *q != ':')
                {
                    *reason = VCF_LAZY_REASON_NCOLS;
                    return 0;
                }
                field = q + 1;
            }
            else if (q != sample_end)
            {
                *reason = VCF_LAZY_REASON_NCOLS;
                return 0;
            }
        }

        if (sample + 1 < nsamples)
        {
            if (sample_end == end)
            {
                *reason = VCF_LAZY_REASON_NCOLS;
                return 0;
            }
            p = sample_end + 1;
        }
        else if (sample_end != end)
        {
            *reason = VCF_LAZY_REASON_NCOLS;
            return 0;
        }
    }

    for (int j = 0; j < n_ops; j++)
    {
        if (!ops[j].is_gt && ops[j].width > 1 &&
            max_counts[j] && max_counts[j] != ops[j].width)
        {
            *reason = VCF_LAZY_REASON_WIDTH;
            return 0;
        }
    }

    line->indiv.l = 0;
    for (int j = 0; j < n_ops; j++)
    {
        vcf_lazy_fmt_op_t *op = &ops[j];
        size_t n_values = (size_t)nsamples * op->width;

        if (bcf_enc_int1(&line->indiv, op->key) < 0)
            goto mem_error;

        if (op->is_gt || op->htype == BCF_HT_INT)
        {
            if (bcf_enc_vint(&line->indiv, (int)n_values,
                             reader->ivals + op->offset, op->width) < 0)
                goto mem_error;
        }
        else if (op->htype == BCF_HT_REAL)
        {
            if (vcf_lazy_encode_floats(&line->indiv, op->width, nsamples,
                                       reader->fvals + op->offset) < 0)
                goto mem_error;
        }
        else
        {
            *reason = VCF_LAZY_REASON_FMT_TYPE;
            return 0;
        }
    }

    line->n_sample = bcf_hdr_nsamples(hdr);
    line->n_fmt = n_ops;
    line->unpacked &= ~BCF_UN_FMT;
    line->d.indiv_dirty = 0;
    return 1;

mem_error:
    reader->errnum = ENOMEM;
    *reason = VCF_LAZY_REASON_OTHER;
    return -1;
}

static int vcf_lazy_pack_format(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr,
                                vcf_lazy_fmt_op_t *ops, int n_ops,
                                int nsamples, vcf_lazy_reason_t *reason)
{
    bcf1_t *line = reader->line;
    line->indiv.l = 0;

    for (int j = 0; j < n_ops; j++)
    {
        vcf_lazy_fmt_op_t *op = &ops[j];
        size_t n_values = (size_t)nsamples * op->width;

        if (bcf_enc_int1(&line->indiv, op->key) < 0)
            goto mem_error;

        if (op->is_gt || op->htype == BCF_HT_INT)
        {
            if (vcf_lazy_ensure_ints(reader, n_values) < 0)
                goto mem_error;
            for (int i = 0; i < nsamples; i++)
            {
                const vcf_lazy_span_t *span = &reader->spans[(size_t)j * nsamples + i];
                int32_t *out = reader->ivals + (size_t)i * op->width;
                if (op->is_gt)
                {
                    if (!vcf_lazy_parse_gt_span(span, line->n_allele, out))
                    {
                        *reason = span->len == 3 ? VCF_LAZY_REASON_ALLELE : VCF_LAZY_REASON_PLOIDY;
                        return 0;
                    }
                }
                else if (!vcf_lazy_parse_int_span(span, op->width, out, NULL))
                {
                    *reason = VCF_LAZY_REASON_PARSE;
                    return 0;
                }
            }
            if (bcf_enc_vint(&line->indiv, (int)n_values, reader->ivals, op->width) < 0)
                goto mem_error;
        }
        else if (op->htype == BCF_HT_REAL)
        {
            if (vcf_lazy_ensure_floats(reader, n_values) < 0)
                goto mem_error;
            for (int i = 0; i < nsamples; i++)
            {
                const vcf_lazy_span_t *span = &reader->spans[(size_t)j * nsamples + i];
                float *out = reader->fvals + (size_t)i * op->width;
                if (!vcf_lazy_parse_float_span(span, op->width, out, NULL))
                {
                    *reason = VCF_LAZY_REASON_PARSE;
                    return 0;
                }
            }
            if (vcf_lazy_encode_floats(&line->indiv, op->width, nsamples, reader->fvals) < 0)
                goto mem_error;
        }
        else if (op->htype == BCF_HT_STR)
        {
            if (vcf_lazy_ensure_chars(reader, n_values) < 0)
                goto mem_error;
            for (int i = 0; i < nsamples; i++)
            {
                const vcf_lazy_span_t *span = &reader->spans[(size_t)j * nsamples + i];
                char *out = reader->svals + (size_t)i * op->width;
                if (!vcf_lazy_copy_string_span(span, op->width, out))
                {
                    *reason = VCF_LAZY_REASON_PARSE;
                    return 0;
                }
            }
            if (bcf_enc_size(&line->indiv, op->width, BCF_BT_CHAR) < 0 ||
                kputsn(reader->svals, n_values, &line->indiv) < 0)
                goto mem_error;
        }
        else
        {
            *reason = VCF_LAZY_REASON_FMT_TYPE;
            return 0;
        }
    }

    line->n_sample = bcf_hdr_nsamples(hdr);
    line->n_fmt = n_ops;
    line->unpacked &= ~BCF_UN_FMT;
    line->d.indiv_dirty = 0;
    return 1;

mem_error:
    reader->errnum = ENOMEM;
    *reason = VCF_LAZY_REASON_OTHER;
    return -1;
}

static int vcf_lazy_parse_legacy(vcf_lazy_reader_t *reader,
                                 const bcf_hdr_t *hdr,
                                 vcf_lazy_reason_t reason)
{
    reader->fallbacks++;
    reader->fallback_reason[reason]++;
    bcf_clear1(reader->line);
    reader->shared_valid = 0;

    if (vcf_lazy_copy_line(&reader->parse, &reader->raw) < 0)
    {
        reader->errnum = ENOMEM;
        return -1;
    }
    reader->line->max_unpack = 0;
    if (vcf_parse(&reader->parse, hdr, reader->line) < 0)
    {
        reader->fallback_reason[VCF_LAZY_REASON_LEGACY_PARSE]++;
        reader->errnum = EINVAL;
        return -1;
    }
    reader->line->max_unpack = 0;
    return 0;
}

int vcf_lazy_reader_next_raw(vcf_lazy_reader_t *reader)
{
    int ret = reader->itr ?
              tbx_itr_next(reader->fp, reader->tbx_idx, reader->itr, &reader->raw) :
              hts_getline(reader->fp, '\n', &reader->raw);
    if (ret < -1)
    {
        reader->errnum = errno ? errno : EIO;
        return -1;
    }
    if (ret < 0)
        return 0;

    vcf_lazy_reset_row_cache(reader);
    reader->records++;
    return 1;
}

int vcf_lazy_reader_validate_current(vcf_lazy_reader_t *reader, int nsamples)
{
    const char *start = reader->raw.s;
    const char *end = reader->raw.s + reader->raw.l;
    const char *col = start;
    int icol = 0;
    int sample = 0;

    reader->raw_spans_valid = 0;
    reader->raw_has_format = 0;
    reader->raw_nsamples = 0;
    reader->format_schema_valid = 0;
    reader->format_sample_spans_valid = 0;
    reader->format_sample_spans_nkeys = 0;
    reader->n_format_keys = 0;
    memset(reader->fixed, 0, sizeof(reader->fixed));

    if (nsamples > 0 && vcf_lazy_ensure_sample_cols(reader, (size_t)nsamples) < 0)
    {
        reader->errnum = ENOMEM;
        return 0;
    }

    for (const char *p = start; p <= end; p++)
    {
        if (p < end && *p != '\t')
            continue;

        if (icol < 9)
        {
            reader->fixed[icol].ptr = col;
            reader->fixed[icol].len = (int)(p - col);
            if (icol == VCF_LAZY_COL_FORMAT)
                reader->raw_has_format = 1;
        }
        else
        {
            if (sample >= nsamples)
                return 0;
            reader->sample_cols[sample].ptr = col;
            reader->sample_cols[sample].len = (int)(p - col);
            sample++;
        }

        icol++;
        col = p + 1;
    }

    if (nsamples > 0)
    {
        if (icol != nsamples + 9 || sample != nsamples)
            return 0;
    }
    else if (icol != 8)
        return 0;

    reader->raw_nsamples = nsamples;
    reader->raw_spans_valid = 1;
    return 1;
}

int vcf_lazy_reader_parse_shared_current(vcf_lazy_reader_t *reader,
                                         const bcf_hdr_t *hdr)
{
    int ret;

    if (reader->shared_valid)
        return 1;
    bcf_clear1(reader->line);
    ret = vcf_lazy_parse_shared(reader, hdr);
    if (ret < 0)
        return -1;
    if (ret > 0)
    {
        reader->shared_valid = 1;
        return 1;
    }
    return 0;
}

int vcf_lazy_reader_shared_current(vcf_lazy_reader_t *reader,
                                   const bcf_hdr_t *hdr,
                                   bcf1_t **line_out)
{
    int ret = vcf_lazy_reader_parse_shared_current(reader, hdr);
    if (ret > 0 && line_out)
        *line_out = reader->line;
    return ret;
}

int vcf_lazy_reader_materialize_current(vcf_lazy_reader_t *reader,
                                        const bcf_hdr_t *hdr,
                                        bcf1_t **line_out)
{
    if (!reader->shared_valid)
        bcf_clear1(reader->line);
    if (vcf_lazy_try_format(reader, hdr) < 0)
        return -1;

    *line_out = reader->line;
    return 1;
}

int vcf_lazy_reader_get_fixed(vcf_lazy_reader_t *reader, int col,
                              const char **ptr, int *len)
{
    if (!reader || !reader->raw_spans_valid || col < 0 || col > VCF_LAZY_COL_FORMAT)
        return 0;
    if (col == VCF_LAZY_COL_FORMAT && !reader->raw_has_format)
        return 0;
    *ptr = reader->fixed[col].ptr;
    *len = reader->fixed[col].len;
    return 1;
}

int vcf_lazy_reader_get_info(vcf_lazy_reader_t *reader, const char *tag,
                             const char **ptr, int *len, int *has_value)
{
    const char *info, *end, *p;
    size_t tag_len;

    if (!reader || !reader->raw_spans_valid || !tag)
        return -1;

    info = reader->fixed[VCF_LAZY_COL_INFO].ptr;
    end = info + reader->fixed[VCF_LAZY_COL_INFO].len;
    if (info == end || (end - info == 1 && *info == '.'))
        return 0;

    tag_len = strlen(tag);
    p = info;
    while (p < end)
    {
        const char *field_end = p;
        const char *eq;

        while (field_end < end && *field_end != ';')
            field_end++;
        eq = memchr(p, '=', (size_t)(field_end - p));
        if (!eq)
            eq = field_end;

        if ((size_t)(eq - p) == tag_len && memcmp(p, tag, tag_len) == 0)
        {
            if (eq < field_end)
            {
                *ptr = eq + 1;
                *len = (int)(field_end - (eq + 1));
                *has_value = 1;
            }
            else
            {
                *ptr = field_end;
                *len = 0;
                *has_value = 0;
            }
            return 1;
        }

        p = field_end < end ? field_end + 1 : end;
    }

    return 0;
}

static int vcf_lazy_format_key_equal(const vcf_lazy_span_t *key,
                                     const char *tag, size_t tag_len)
{
    return (size_t)key->len == tag_len && memcmp(key->ptr, tag, tag_len) == 0;
}

static int vcf_lazy_parse_format_schema(vcf_lazy_reader_t *reader)
{
    const char *fmt, *fmt_end, *p;
    int idx = 0;

    if (!reader || !reader->raw_spans_valid || !reader->raw_has_format)
        return -1;

    fmt = reader->fixed[VCF_LAZY_COL_FORMAT].ptr;
    fmt_end = fmt + reader->fixed[VCF_LAZY_COL_FORMAT].len;
    if (fmt == fmt_end || (fmt_end - fmt == 1 && *fmt == '.'))
        return -1;

    reader->n_format_keys = 0;
    p = fmt;
    while (p <= fmt_end)
    {
        const char *next = memchr(p, ':', (size_t)(fmt_end - p));
        if (!next)
            next = fmt_end;
        if (next == p)
            return -1;
        if (vcf_lazy_ensure_format_keys(reader, (size_t)idx + 1) < 0)
        {
            reader->errnum = ENOMEM;
            return -1;
        }
        for (int i = 0; i < idx; i++)
        {
            if (reader->format_keys[i].len == next - p &&
                memcmp(reader->format_keys[i].ptr, p, (size_t)(next - p)) == 0)
                return -1;
        }
        reader->format_keys[idx].ptr = p;
        reader->format_keys[idx].len = (int)(next - p);
        idx++;
        if (next == fmt_end)
            break;
        p = next + 1;
    }

    reader->n_format_keys = idx;
    reader->format_schema_valid = 1;
    return 1;
}

static int vcf_lazy_reader_format_index(vcf_lazy_reader_t *reader,
                                        const char *tag)
{
    size_t tag_len;

    if (!reader || !tag)
        return -1;
    if (!reader->format_schema_valid)
        if (vcf_lazy_parse_format_schema(reader) < 0)
            return -1;

    tag_len = strlen(tag);
    for (int i = 0; i < reader->n_format_keys; i++)
        if (vcf_lazy_format_key_equal(&reader->format_keys[i], tag, tag_len))
            return i;

    return -2;
}

static int vcf_lazy_reader_split_format_samples(vcf_lazy_reader_t *reader,
                                                int nkeys)
{
    int ret;

    if (!reader || !reader->raw_spans_valid || !reader->raw_has_format)
        return -1;
    if (reader->format_sample_spans_valid &&
        reader->format_sample_spans_nkeys >= nkeys)
        return 1;
    if (!reader->format_schema_valid)
    {
        ret = vcf_lazy_parse_format_schema(reader);
        if (ret < 0)
            return -1;
    }
    if (reader->n_format_keys <= 0)
        return -1;
    if (nkeys <= 0 || nkeys > reader->n_format_keys)
        nkeys = reader->n_format_keys;

    size_t nspans = (size_t)reader->raw_nsamples * nkeys;
    if (vcf_lazy_ensure_format_sample_spans(reader, nspans) < 0)
    {
        reader->errnum = ENOMEM;
        return -1;
    }

    for (int i = 0; i < reader->raw_nsamples; i++)
    {
        const char *p = reader->sample_cols[i].ptr;
        const char *end = p + reader->sample_cols[i].len;

        reader->format_sample_splits++;
        for (int j = 0; j < nkeys; j++)
        {
            const char *next = memchr(p, ':', (size_t)(end - p));
            if (!next)
                next = end;
            reader->format_sample_spans[(size_t)i * nkeys + j].ptr = p;
            reader->format_sample_spans[(size_t)i * nkeys + j].len = (int)(next - p);
            if (next == end)
            {
                if (j + 1 != reader->n_format_keys && j + 1 < nkeys)
                    return -1;
                break;
            }
            if (j + 1 == reader->n_format_keys)
                return -1;
            p = next + 1;
        }
    }

    reader->format_sample_spans_valid = 1;
    reader->format_sample_spans_nkeys = nkeys;
    return 1;
}

static const vcf_lazy_span_t *vcf_lazy_reader_format_span(vcf_lazy_reader_t *reader,
                                                          int field_idx,
                                                          int sample)
{
    if (!reader || !reader->format_sample_spans_valid ||
        field_idx < 0 || field_idx >= reader->format_sample_spans_nkeys ||
        sample < 0 || sample >= reader->raw_nsamples)
        return NULL;
    return &reader->format_sample_spans[(size_t)sample * reader->format_sample_spans_nkeys + field_idx];
}

static int vcf_lazy_select_format_index(const char *ptr, int len, int idx,
                                        const char **out, int *out_len)
{
    const char *p = ptr, *end = ptr + len;

    if (idx < 0)
        return 0;
    for (int i = 0; ; i++)
    {
        const char *q = p;
        while (q < end && *q != ',')
            q++;
        if (i == idx)
        {
            *out = p;
            *out_len = (int)(q - p);
            return 1;
        }
        if (q == end)
            return 0;
        p = q + 1;
    }
}

static int vcf_lazy_parse_filter_numeric(const char *ptr, int len,
                                         int is_float, double *out,
                                         int *missing)
{
    const char *p = ptr, *end = ptr + len;

    *missing = 0;
    if (len == 0 || (len == 1 && ptr[0] == '.'))
    {
        *missing = 1;
        return 1;
    }
    if (is_float)
    {
        float val;
        if (!vcf_lazy_parse_float_value(&p, end, &val) || p != end)
            return 0;
        if (bcf_float_is_missing(val))
            *missing = 1;
        else
            *out = val;
        return 1;
    }
    else
    {
        int32_t val;
        if (!vcf_lazy_parse_int_value(&p, end, &val) || p != end)
            return 0;
        if (val == bcf_int32_missing)
            *missing = 1;
        else
            *out = val;
        return 1;
    }
}

static int vcf_lazy_fill_numeric_value(const vcf_lazy_span_t *span, int idx,
                                       int is_float, double *dst)
{
    const char *val;
    int val_len, missing;

    if (!vcf_lazy_select_format_index(span->ptr, span->len, idx, &val, &val_len))
    {
        bcf_double_set_vector_end(*dst);
        return 1;
    }
    if (!vcf_lazy_parse_filter_numeric(val, val_len, is_float, dst, &missing))
        return -1;
    if (missing)
        bcf_double_set_missing(*dst);
    return 1;
}

static int vcf_lazy_count_format_values(const vcf_lazy_span_t *span)
{
    int n = 1;

    if (!span || span->len <= 0)
        return 1;
    for (int i = 0; i < span->len; i++)
        if (span->ptr[i] == ',')
            n++;
    return n;
}

static int vcf_lazy_measure_format_width(vcf_lazy_reader_t *reader,
                                         int field_idx)
{
    int width = 1;

    for (int i = 0; i < reader->raw_nsamples; i++)
    {
        const vcf_lazy_span_t *span = vcf_lazy_reader_format_span(reader,
                                                                  field_idx,
                                                                  i);
        int n;
        if (!span)
            return -1;
        n = vcf_lazy_count_format_values(span);
        if (n > width)
            width = n;
    }
    return width;
}

static int vcf_lazy_request_nval1(const vcf_lazy_format_req_t *req,
                                  int src_width)
{
    if (req->idx >= 0)
        return 1;
    if (req->nuidxs)
        return req->nuidxs;
    return src_width > 0 ? src_width : 1;
}

static int vcf_lazy_fill_numeric_request(vcf_lazy_reader_t *reader,
                                         vcf_lazy_format_req_t *req,
                                         int field_idx)
{
    int src_width = req->idx == 0 ? 1 :
                    vcf_lazy_measure_format_width(reader, field_idx);
    int nval1;

    if (src_width < 0)
        return -1;
    if (req->idx == -2 && req->nidxs > 0 &&
        req->idxs[req->nidxs - 1] >= 0 && req->nidxs > src_width)
        return -1;

    nval1 = vcf_lazy_request_nval1(req, src_width);
    if (nval1 <= 0 || !req->values || !req->mvalues ||
        !req->nvalues || !req->nval1)
        return -1;

    *req->nval1 = nval1;
    *req->nvalues = nval1 * req->nsamples;
    if (*req->nvalues > *req->mvalues)
    {
        double *values = (double *)realloc(*req->values,
                                           (size_t)*req->nvalues * sizeof(**req->values));
        if (!values)
        {
            reader->errnum = ENOMEM;
            return -1;
        }
        *req->values = values;
        *req->mvalues = *req->nvalues;
    }
    for (int i = 0; i < *req->nvalues; i++)
        bcf_double_set_missing((*req->values)[i]);

    if (req->idx == -2)
        reader->format_vector_list_fills++;

    for (int i = 0; i < req->nsamples; i++)
    {
        const vcf_lazy_span_t *span;
        int selected = !req->usmpl || req->usmpl[i];

        span = vcf_lazy_reader_format_span(reader, field_idx, i);
        if (!span)
            return -1;

        if (req->idx >= 0)
        {
            double tmp;
            double *dst = selected ? &(*req->values)[i] : &tmp;

            if (req->idx >= src_width)
            {
                if (selected)
                    bcf_double_set_missing((*req->values)[i]);
                continue;
            }
            if (vcf_lazy_fill_numeric_value(span, req->idx, req->is_float,
                                            dst) < 0)
                return -1;
        }
        else if (req->idx == -2)
        {
            double *dst = *req->values + (size_t)i * nval1;
            int kend = req->idxs[req->nidxs - 1] < 0 ? nval1 : req->nidxs;
            int j = 0;

            for (int k = 0; k < kend; k++)
            {
                if (k < req->nidxs && !req->idxs[k])
                    continue;
                if (selected)
                {
                    if (vcf_lazy_fill_numeric_value(span, k, req->is_float,
                                                    &dst[j]) < 0)
                        return -1;
                }
                else
                {
                    double tmp;
                    if (vcf_lazy_fill_numeric_value(span, k, req->is_float,
                                                    &tmp) < 0)
                        return -1;
                }
                if (!selected)
                {
                    j++;
                    continue;
                }
                j++;
            }
            if (!selected)
                continue;
            if (j == 0)
                bcf_double_set_missing(dst[j++]);
            while (j < nval1)
                bcf_double_set_vector_end(dst[j++]);
        }
        else
            return -1;
    }

    return 1;
}

int vcf_lazy_reader_fill_format_batch(vcf_lazy_reader_t *reader,
                                      vcf_lazy_format_req_t *reqs,
                                      int nreqs)
{
    int max_field_idx = -1;

    if (!reader || !reqs || nreqs < 0)
        return -1;
    if (nreqs == 0)
        return 1;

    reader->format_batch_rows++;
    reader->format_batch_tokens += (uint64_t)nreqs;
    for (int i = 0; i < nreqs; i++)
    {
        reqs[i].field_idx = vcf_lazy_reader_format_index(reader, reqs[i].tag);
        if (reqs[i].field_idx < -1)
        {
            if (reqs[i].nvalues)
                *reqs[i].nvalues = 0;
            continue;
        }
        if (reqs[i].field_idx < 0)
            return -1;
        if (reqs[i].field_idx > max_field_idx)
            max_field_idx = reqs[i].field_idx;
    }
    if (max_field_idx >= 0 &&
        vcf_lazy_reader_split_format_samples(reader, max_field_idx + 1) < 0)
        return -1;

    for (int i = 0; i < nreqs; i++)
    {
        int ret;

        if (reqs[i].field_idx < 0)
            continue;
        ret = vcf_lazy_fill_numeric_request(reader, &reqs[i], reqs[i].field_idx);
        if (ret < 0)
            return -1;
    }

    return 1;
}

int vcf_lazy_reader_write_raw_current(vcf_lazy_reader_t *reader,
                                      htsFile *out)
{
    if (!reader || !out || !reader->raw.s)
        return -1;
    if (vcf_write_line(out, &reader->raw) < 0)
    {
        reader->errnum = EIO;
        return -1;
    }
    reader->hits_raw++;
    return 0;
}

int vcf_lazy_reader_write_sites_current(vcf_lazy_reader_t *reader,
                                        htsFile *out)
{
    const char *end;
    size_t len;

    if (!reader || !out || !reader->raw_spans_valid)
        return -1;

    end = reader->fixed[VCF_LAZY_COL_INFO].ptr + reader->fixed[VCF_LAZY_COL_INFO].len;
    len = (size_t)(end - reader->raw.s);
    reader->parse.l = 0;
    if (kputsn(reader->raw.s, len, &reader->parse) < 0)
    {
        reader->errnum = ENOMEM;
        return -1;
    }
    if (vcf_write_line(out, &reader->parse) < 0)
    {
        reader->errnum = EIO;
        return -1;
    }
    reader->hits_sites++;
    return 0;
}

void vcf_lazy_reader_count_filter(vcf_lazy_reader_t *reader, int pass)
{
    if (!reader)
        return;
    reader->hits_filter++;
    if (!pass)
        reader->filter_rejects++;
}

void vcf_lazy_reader_count_filter_materialize(vcf_lazy_reader_t *reader)
{
    if (reader)
        reader->filter_materialize++;
}

void vcf_lazy_reader_count_format_filter_fallback(vcf_lazy_reader_t *reader)
{
    if (reader)
        reader->format_filter_fallbacks++;
}

static int vcf_lazy_try_format(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr)
{
    const char *format_start = NULL, *format_end = NULL, *sample_start = NULL;
    vcf_lazy_reason_t reason = VCF_LAZY_REASON_OTHER;
    vcf_lazy_fmt_op_t ops[VCF_LAZY_MAX_FMT];
    int n_ops = 0;
    int nsamples = bcf_hdr_nsamples(hdr);

    if (reader->sites_only)
    {
        int shared_ret = reader->shared_valid ? 1 : vcf_lazy_parse_shared(reader, hdr);
        if (shared_ret <= 0)
        {
            bcf_clear1(reader->line);
            reader->shared_valid = 0;
            if (shared_ret < 0)
                return -1;
            return vcf_lazy_parse_legacy(reader, hdr, VCF_LAZY_REASON_SHARED_PARSE);
        }
        reader->shared_valid = 1;
        reader->hits_sites++;
        return 0;
    }

    if (!vcf_lazy_find_format_samples(&reader->raw, nsamples, &format_start,
                                      &format_end, &sample_start, &reason))
        return vcf_lazy_parse_legacy(reader, hdr, reason);

    if (vcf_lazy_format_is_negative_cached(reader, format_start, format_end, &reason))
        return vcf_lazy_parse_legacy(reader, hdr, reason);

    int shared_ret = reader->shared_valid ? 1 : vcf_lazy_parse_shared(reader, hdr);
    if (shared_ret <= 0)
    {
        bcf_clear1(reader->line);
        reader->shared_valid = 0;
        if (shared_ret < 0)
            return -1;
        return vcf_lazy_parse_legacy(reader, hdr, VCF_LAZY_REASON_SHARED_PARSE);
    }
    reader->shared_valid = 1;

    if (format_end - format_start == 2 && format_start[0] == 'G' && format_start[1] == 'T')
    {
        int gt_ret = vcf_lazy_try_gt_direct(reader, hdr, sample_start, nsamples, &reason);
        if (gt_ret > 0)
        {
            reader->hits_format++;
            reader->hits_gt++;
            return 0;
        }
        bcf_clear1(reader->line);
        reader->shared_valid = 0;
        if (gt_ret < 0)
            return -1;
        return vcf_lazy_parse_legacy(reader, hdr, reason);
    }

    if (!vcf_lazy_compile_format(hdr, reader->line, format_start, format_end,
                                 ops, &n_ops, &reason))
    {
        vcf_lazy_remember_unsupported(reader, format_start, format_end, reason);
        bcf_clear1(reader->line);
        reader->shared_valid = 0;
        return vcf_lazy_parse_legacy(reader, hdr, reason);
    }
    if (!vcf_lazy_has_measured_width(ops, n_ops))
    {
        int fixed_ret = vcf_lazy_pack_fixed_width(reader, hdr, ops, n_ops,
                                                 sample_start, nsamples, &reason);
        if (fixed_ret > 0)
        {
            reader->hits_format++;
            return 0;
        }
        bcf_clear1(reader->line);
        reader->shared_valid = 0;
        if (fixed_ret < 0)
            return -1;
        return vcf_lazy_parse_legacy(reader, hdr, reason);
    }

    if (!vcf_lazy_fill_spans(reader, sample_start, nsamples, n_ops, &reason) ||
        !vcf_lazy_measure_widths(reader, ops, n_ops, nsamples, &reason))
    {
        bcf_clear1(reader->line);
        reader->shared_valid = 0;
        return vcf_lazy_parse_legacy(reader, hdr, reason);
    }

    int pack_ret = vcf_lazy_pack_format(reader, hdr, ops, n_ops, nsamples, &reason);
    if (pack_ret <= 0)
    {
        bcf_clear1(reader->line);
        reader->shared_valid = 0;
        if (pack_ret < 0)
            return -1;
        return vcf_lazy_parse_legacy(reader, hdr, reason);
    }

    reader->hits_format++;
    if (n_ops == 1 && ops[0].is_gt)
        reader->hits_gt++;
    return 0;
}

int vcf_lazy_reader_next(vcf_lazy_reader_t *reader, const bcf_hdr_t *hdr,
                         bcf1_t **line_out)
{
    int ret = vcf_lazy_reader_next_raw(reader);

    if (ret <= 0)
        return ret;

    if (vcf_lazy_reader_materialize_current(reader, hdr, line_out) < 0)
        return -1;

    return 1;
}

int vcf_lazy_reader_errnum(vcf_lazy_reader_t *reader)
{
    return reader ? reader->errnum : EINVAL;
}

void vcf_lazy_reader_print_stats(vcf_lazy_reader_t *reader)
{
    if (!reader || !vcf_lazy_stats_enabled())
        return;

    fprintf(stderr,
            "[lazy-vcf] records=%"PRIu64" hits_filter=%"PRIu64" filter_rejects=%"PRIu64" filter_materialize=%"PRIu64" format_filter_fallbacks=%"PRIu64" format_batch_rows=%"PRIu64" format_batch_tokens=%"PRIu64" format_sample_splits=%"PRIu64" format_vector_list_fills=%"PRIu64" hits_raw=%"PRIu64" hits_sites=%"PRIu64" hits_format=%"PRIu64" hits_gt=%"PRIu64" fallbacks=%"PRIu64,
            reader->records, reader->hits_filter, reader->filter_rejects,
            reader->filter_materialize, reader->format_filter_fallbacks,
            reader->format_batch_rows, reader->format_batch_tokens,
            reader->format_sample_splits, reader->format_vector_list_fills,
            reader->hits_raw, reader->hits_sites, reader->hits_format, reader->hits_gt,
            reader->fallbacks);
    for (int i = 0; i < VCF_LAZY_N_REASONS; i++)
        if (reader->fallback_reason[i])
            fprintf(stderr, " %s=%"PRIu64,
                    vcf_lazy_reason_name[i], reader->fallback_reason[i]);
    fputc('\n', stderr);
}

void vcf_lazy_reader_close(vcf_lazy_reader_t *reader)
{
    if (!reader)
        return;
    if (reader->itr)
        tbx_itr_destroy(reader->itr);
    if (reader->tbx_idx)
        tbx_destroy(reader->tbx_idx);
    if (reader->fp)
        hts_close(reader->fp);
    if (reader->line)
        bcf_destroy1(reader->line);
    free(reader->raw.s);
    free(reader->parse.s);
    free(reader->sample_cols);
    free(reader->format_keys);
    free(reader->format_sample_spans);
    free(reader->spans);
    free(reader->ivals);
    free(reader->fvals);
    free(reader->svals);
    free(reader->unsupported_format);
    free(reader);
}
