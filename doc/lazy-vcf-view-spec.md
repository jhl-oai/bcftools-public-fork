# Lazy VCF backend experiment

This is a bcftools-local experiment for James Bonfield's proposed lazy VCF
record model: keep a VCF row as text until a command actually asks for a field,
then materialize through the existing `bcf1_t` path only when needed. The goal is
to prove useful API shapes and real speedups without adding public htslib API or
ABI surface.

The current branch is intentionally conservative. It is opt-in, command-local,
and biased toward declining to the existing synced-reader path when parity is not
obvious.

## Activation

- `BCFTOOLS_LAZY_VCF=1` enables the experimental path when the command shape is
  supported.
- `BCFTOOLS_LAZY_VCF_STATS=1` emits one stderr summary at exit.
- Unset, `0`, and unknown values use normal bcftools behavior.

Supported lazy BCF-output paths must be byte-identical to default bcftools
output in the focused tests. For `bcftools view` VCF output, the lazy raw path
uses a narrower semantic-equivalence contract: accepted records may be written as
their original VCF text rather than bcftools' typed canonical rendering. The
record contents must parse back to byte-identical BCF. Unsupported command
shapes decline before per-record lazy work and fall back to the existing command
loop.

## Current Design

The private implementation lives in `vcf_lazy.c` and is used by `vcfview.c` and a
narrow hard-filter path in `vcffilter.c`.

- The lazy reader owns raw record text, fixed-column spans, optional target and
  region checks, optional INFO lookup, optional FORMAT schema/sample spans, and
  fallback materialization.
- `filter.c` owns filter token/RPN internals. `vcfview.c` and `vcffilter.c` ask
  `filter_can_test_lazy()` and `filter_test_lazy()`; they do not parse filter
  expressions themselves.
- Accepted records that are written by `bcftools view` normally materialize and
  pass through the normal `subset_vcf()` plus `bcf_write1()` path. The exception
  is VCF output in non-mutating `view` shapes, where accepted rows can be written
  from raw text after lazy target/filter checks.
- `bcftools filter` lazy mode is only enabled for BCF output and FORMAT-dependent
  hard filters. Accepted records are materialized and written through the normal
  filter writer.

Raw accepted-row VCF writing is deliberately scoped to `bcftools view`, not
`bcftools filter`. The important finding is that default bcftools canonicalizes
typed values after materialization, for example `50.00` to `50` and `AF=1.2300`
to `AF=1.23`. Raw writing is therefore not a byte-identity optimization, but it
is a valid `view` optimization when the command is only selecting records and not
rewriting them. Tests for this mode compare semantic BCF equivalence and include
a lexical-preservation fixture. Raw rows are emitted only after the shared
record parse succeeds, so malformed fixed/INFO records retain default error
behavior instead of becoming blind text passthrough.

## Supported Surface

| Area | Lazy support | Deliberate decline or fallback |
| --- | --- | --- |
| Commands | `bcftools view`; `bcftools filter -i/-e` only for BCF-output hard FORMAT filters | Other commands |
| Inputs | Single-reader VCF input from a file | stdin, non-VCF input, multiple readers |
| Output | BCF output; `bcftools view` VCF output in non-mutating shapes via raw text; VCF/BCF sites-only `view -G` | `bcftools filter -Ov` declines as `filter_vcf_output`; mutating `view` shapes materialize accepted rows |
| Regions | One indexed command-line `-r` interval with `--regions-overlap pos` | `-R`, multiple `-r` intervals, positional regions, default/non-pos region overlap modes |
| Targets | `-t` and `-T` position-overlap targets, including `^` exclusion | Non-position target overlap modes and allele targets |
| Fixed/view filters | `QUAL`, `POS`, `CHROM`, `REF`, `ALT`, simple `ID` equality/inequality, simple `FILTER` equality/inequality, and view-side `-k/-n`, `-m/-M`, `-v/-V` predicates for raw `view -Ov/-Oz`; fixed filters can also participate in supported mixed FORMAT expressions | Standalone fixed-only filters for non-raw BCF/materialized output decline as `filter_no_format`; view-side prefilter predicates for non-raw materialized output decline as `view_pre_filter_predicates`; regex/hash string forms decline |
| INFO filters | Scalar numeric/string/flag lookup and numeric vector selectors such as `INFO/AF[0]`, `INFO/AC[0,1]` for raw `view -Ov/-Oz`, and as part of supported mixed FORMAT expressions | Standalone INFO-only filters for non-raw BCF/materialized output decline as `filter_no_format`; ambiguous vector semantics, computed tags, regex/hash/list-valued string cases decline |
| FORMAT construction | GT-only direct path; general field-major construction for supported integer, float, and scalar string FORMAT rows | Duplicate tags, unsafe widths, unsupported Type/Number layouts, malformed rows |
| FORMAT filters | Batch numeric extraction for scalar tags, indexed vectors such as `FORMAT/AD[:1]`, `FORMAT/PL[:2]`, vector-list selectors, repeated tags, and multi-token numeric predicates | FORMAT strings, regex/hash, GT-derived subscripts such as `FORMAT/AD[:GT]`, genotype-category predicates, aggregate functions, unsupported vector arithmetic |
| `bcftools filter` | BCF-output `-i/-e` hard filters when the expression uses supported numeric FORMAT tokens | Fixed-only and INFO-only hard filters decline as `filter_no_format`; VCF output, soft filters, mask filters, genotype rewriting, gap-buffered filtering, annotation modes, and write-index mode decline |

## Stats

With `BCFTOOLS_LAZY_VCF_STATS=1`, the summary reports:

- `records`: raw records seen by the lazy reader.
- `hits_filter` and `filter_rejects`: records evaluated by the lazy filter path
  and rejected before materialization.
- `filter_materialize`: lazy filter evaluation failures that forced fallback
  materialization. This does not count ordinary accepted-record materialization.
- `format_filter_fallbacks`: FORMAT-token parse failures caught by the lazy
  filter path.
- `format_batch_rows`, `format_batch_tokens`, `format_sample_splits`, and
  `format_vector_list_fills`: FORMAT filter batch-extractor activity.
- `hits_raw`: full raw VCF rows written by `bcftools view`.
- `hits_sites`, `hits_format`, and `hits_gt`: sites-only raw/construction hits,
  general FORMAT construction, and direct GT construction hits.
- `fallbacks` plus reason counters such as `fmt_type`, `fmt_number`, and
  `shared_parse`.

Command-level declines are printed as `declined=reason` when stats are enabled.

## Correctness Tests

Run:

```sh
make HTSDIR=../htslib-vcf-avx-sanity bcftools
BCFTOOLS=./bcftools ./test/test_lazy_vcf_view.sh
BCFTOOLS=./bcftools python3 test/test_lazy_vcf_view_random.py
git diff --check
```

The shell test compares default and lazy output with `cmp` and `--no-version`,
except for the view-only raw VCF canonicalization fixture. That fixture writes
lazy output as original text, verifies lexical preservation, then reparses both
outputs to BCF and compares those normalized records byte-for-byte.
It covers:

- environment disabled/unknown behavior and stdin decline;
- GT hits, sample subsets, general integer/float/string FORMAT construction, and
  unsupported FORMAT fallback;
- raw full-row VCF passthrough, `view -G`, target lists/files, target exclusion,
  supported single-region `-r` with `--regions-overlap pos`, and unsupported
  region/target declines;
- raw-output safety for malformed fixed-column rows and filename extension
  overrides such as `-Ov -o out.bcf`;
- lazy fixed, view-side type/known/allele-count predicates, INFO, scalar numeric FORMAT, indexed vector FORMAT, vector-list,
  repeated-tag, two-token, three-token, four-token, and mixed fixed/INFO/FORMAT
  predicates;
- unsupported FORMAT string equality/regex decline before lazy per-record work;
- malformed unselected FORMAT values still preserving default error behavior;
- `bcftools filter` BCF-output FORMAT hard filters plus decline tests for VCF
  output, fixed-only filters, soft filters, genotype rewriting, annotation mode,
  unsupported string filters, and unsupported region/target shapes.

The randomized Python test generates mixed FORMAT rows and compares default
versus lazy BCF output for the retained numeric FORMAT subset plus unsupported
string-decline cases. It is now wired into both `check-no-plugins` and
`check-plugins`.

## Benchmark Snapshot

Local timing sanity snapshot after adding view-only raw VCF output, May 14,
2026. Each case was checked by reparsing default and lazy VCF output to BCF and
comparing hashes before timing. Rows are one-run checks. Numeric FORMAT cases use
`../htslib-vcf-avx-sanity/bench/format-shape/large/synthetic/large_ccdg_likelihood_2048s.vcf.gz`;
the unsupported string case uses
`../htslib-vcf-avx-sanity/bench/format-shape/large/synthetic/large_float_string_2048s.vcf.gz`.

| case | command shape | default real | lazy real | result |
| --- | --- | ---: | ---: | --- |
| Plain full VCF.gz output | `view --no-version -Oz` | 19.88 s | 14.91 s | 1.33x faster; `hits_raw=20000` |
| Sites-only VCF.gz | `view --no-version -Oz -G` | 4.11 s | 1.81 s | 2.27x faster; `hits_sites=20000` |
| Fixed filter, pass-all VCF.gz | `view --no-version -Oz -i 'QUAL>=50'` | 19.48 s | 14.92 s | 1.31x faster; `hits_filter=20000`, `hits_raw=20000` |
| Numeric FORMAT filter, VCF.gz | `view --no-version -Oz -i 'FORMAT/AB[0]>0.5'` | 9.54 s | 7.15 s | 1.33x faster; rejected rows skipped, accepted rows raw-written |
| Type prefilter, VCF.gz | `view --no-version -Oz -v snps` | 20.60 s | 15.59 s | 1.32x faster; shared columns classify records, accepted rows raw-written |
| Type prefilter plus FORMAT filter, VCF.gz | `view --no-version -Oz -v snps -i 'FORMAT/DP>10'` | 20.45 s | 16.89 s | 1.21x faster; all rows pass in this all-SNP corpus, accepted rows raw-written |
| Unsupported FORMAT string filter | `view --no-version -Oz -i 'FORMAT/FT="PASS"'` | 15.26 s | 15.26 s | declined as `filter_unsupported`; neutral |
| Fixed filter, BCF output | `view --no-version -Ob -i 'QUAL>=50'` | 6.24 s | 6.09 s | declined as `filter_no_format`; avoids pass-all materialization regression |
| Numeric FORMAT filter, BCF output | `view --no-version -Ob -i 'FORMAT/AB[0]>0.5'` | 4.88 s | 4.49 s | 1.09x faster; rejected rows skipped, accepted rows materialized once |
| Mixed type and FORMAT filter, BCF output | `view --no-version -Ob -v snps -i 'FORMAT/DP>10'` | 6.35 s | 6.35 s | declined as `view_pre_filter_predicates`; avoids lazy FORMAT pass-all regression on materialized output |

The retained high-ROI win is avoiding FORMAT/sample construction entirely for
sites-only output and for rejected-row filter cases. View-only raw VCF output
also removes accepted-row materialization, but it still has to decompress the
input text and compress the output stream, so full-record `-Oz` speedups are
useful rather than dramatic. `bcftools filter` remains conservative and keeps
VCF output on the default path.

## Remaining Production Gaps

- General `-r`/`-R` iterator parity is not implemented. The current lazy region
  subset is a single indexed `-r` interval in POS-overlap mode.
- `bcftools filter` only uses lazy mode where it can plausibly win after accepted
  rows are materialized: BCF-output FORMAT-dependent hard filters.
- Lazy FORMAT string filtering is deliberately removed. String expressions
  decline before lazy per-record work.
- Accepted-row materialization remains the main bottleneck for BCF output,
  `bcftools filter`, and mutating `bcftools view` shapes. View-side
  prefilter predicates are therefore enabled only for raw `view` output; the
  materialized-output case still declines unless another path can prove a
  net win.
- This remains a bcftools-private proving ground, not the public htslib VCF API
  Bonfield described. The useful north-star shape is present: raw spans,
  demand-driven field access, and fallback materialization behind a private
  consumer-facing contract.
