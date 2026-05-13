# Lazy VCF view backend experiment

This document specifies a bcftools-local experiment for a lazy or transposed
VCF text parser, following James Bonfield's suggestion in
samtools/htslib#2005 that a more radical VCF API should first be incubated in
bcftools, alongside the legacy htslib API, before any attempt to promote it
into htslib proper.

The goal is to test whether `bcftools view` can get most of the performance
benefit of FORMAT-aware parsing without adding another large, public htslib
surface immediately. The experiment must preserve existing behavior by
returning normal `bcf1_t` records to the existing `bcftools view` pipeline.

## Scope

In scope:

- Add an opt-in, bcftools-only reader path for `bcftools view`.
- Keep the existing `subset_vcf()` and `bcf_write1()` path unchanged wherever
  possible.
- Parse VCF text records into ordinary `bcf1_t` objects.
- Support row-level fallback to the existing parser for records that are not
  proven safe.
- Provide correctness tests that compare lazy mode against default mode with
  byte-identical output.
- Benchmark GT-only, likelihood-heavy, reordered likelihood, sample-subset, and
  string/float negative-control workloads.

Out of scope:

- New public htslib APIs.
- Replacing `bcf_srs_t` globally.
- Changing default bcftools behavior.
- Dropping support for any existing `bcftools view` option. Unsupported cases
  must silently use the legacy path unless stats are explicitly requested.

## Activation

The feature must be off by default.

Suggested environment variables:

- `BCFTOOLS_LAZY_VCF=1`: enable the experimental reader when it can preserve
  parity.
- `BCFTOOLS_LAZY_VCF_STATS=1`: emit one stderr summary at exit with attempts,
  hits, fallbacks, and fallback reasons.

Unset, `0`, and unknown values should behave exactly like current bcftools.

## Integration point

The current `bcftools view` hot path is in `vcfview.c`:

```c
if ( !bcf_sr_add_reader(args->files, fname) ) error(...);

init_data(args);
bcf_hdr_t *out_hdr = args->hnull ? args->hnull : (args->hsub ? args->hsub : args->hdr);
...
while ( bcf_sr_next_line(args->files) )
{
    bcf1_t *line = args->files->readers[0].buffer[0];
    if ( line->errcode && out_hdr!=args->hdr ) error(...);
    if ( subset_vcf(args, line) && bcf_write1(args->out, out_hdr, line)!=0 ) error(...);
}
```

The lazy path should replace only the reader loop when enabled and applicable:

```c
if ( lazy_view_enabled() && lazy_view_can_use(args, fname) )
    ret = lazy_view_loop(args, fname, out_hdr);
else
    ret = legacy_view_loop(args, out_hdr);
```

The important constraint is that records entering `subset_vcf(args, line)` must
look like records from the normal htslib reader. That keeps filtering, sample
subsetting, AC/AN updates, sites-only output, phased checks, indexing, and
writers on the existing, tested path.

Because `args_t` and `subset_vcf()` are local to `vcfview.c`, keep the first
implementation mechanically simple. Either:

- Put the command-level loop in `vcfview.c` and put only reader primitives in
  `vcf_lazy.c`; or
- Add `vcfview_lazy.c` as a private helper included by `vcfview.c`.

Do not make `args_t` a new public bcftools interface just for this experiment.

## Suggested files

- `vcf_lazy.c`: lazy VCF reader implementation.
- `vcf_lazy.h`: private declarations used by `vcfview.c`.
- `test/test_lazy_vcf_view.sh`: correctness and fallback tests.
- `doc/lazy-vcf-view-spec.md`: this design note.

The Makefile currently has `OBJS` near the top. Add `vcf_lazy.o` there if using
a separate translation unit, plus any needed dependency line near the existing
`vcfview.o` dependencies.

## Reader contract

The reader is private to bcftools. A possible shape is:

```c
typedef struct lazy_vcf_reader_t lazy_vcf_reader_t;

typedef struct
{
    int enable_stats;
    int require_seek_regions;
    int n_samples;
    const int *imap;
} lazy_vcf_conf_t;

lazy_vcf_reader_t *lazy_vcf_open(const char *fname, const lazy_vcf_conf_t *conf,
                                 bcf_hdr_t **hdr_out);
int lazy_vcf_next(lazy_vcf_reader_t *r, bcf1_t **line_out);
int lazy_vcf_errno(lazy_vcf_reader_t *r);
void lazy_vcf_print_stats(lazy_vcf_reader_t *r);
void lazy_vcf_close(lazy_vcf_reader_t *r);
```

The exact interface can change, but the contract should not:

- `lazy_vcf_next()` returns a fully usable `bcf1_t`.
- Unsupported records are parsed through the legacy parser from their original
  text, not partially interpreted.
- A command-level unsupported condition declines lazy mode before the main
  loop, then uses the existing `bcf_sr_next_line()` path.
- A record-level unsupported condition falls back only for that record when
  possible.

## Applicability and fallback

The first implementation should be conservative. It is acceptable for lazy mode
to decline many command shapes, because default behavior remains the legacy
path. It is not acceptable for enabled lazy mode to change output.

Command-level fallback should be used for:

- Non-VCF inputs.
- Multiple readers.
- Stdin if retaining original row text is inconvenient.
- Regions and targets until the lazy reader has equivalent iterator behavior.
- Options whose behavior is tightly coupled to synced-reader internals.
- Any input mode where the lazy reader cannot preserve header or indexing
  semantics.

Record-level fallback should be used for:

- Undefined tags or header metadata mismatches.
- Duplicate FORMAT tags.
- Unsupported FORMAT Type or Number models.
- Variable ploidy within a row, unless implemented.
- GT encodings outside the proven subset.
- Malformed field separators.
- Mixed row shapes that would require reallocating in a way that risks
  divergence.
- Any parse uncertainty.

When `BCFTOOLS_LAZY_VCF_STATS=1`, fallback reasons should be counted with
stable short names such as `cmd_regions`, `fmt_type`, `fmt_number`,
`gt_variable_ploidy`, `malformed`, and `legacy_parse_error`.

## Parsing strategy

Start with a simple, parity-first implementation and grow it only after tests
are byte-identical.

Milestone 1: skeleton and parity

- Add the environment gate.
- Add an alternate loop that can be selected and can cleanly fall back to the
  legacy loop.
- Add stats counters.
- Add tests proving disabled, unknown-value, enabled-but-declined, and enabled
  modes all match default output.

Milestone 2: GT-only fast row parser

- Detect FORMAT exactly `GT` or equivalent single GT field.
- Require all samples in the row to have the same simple ploidy initially.
- Support common diploid unphased and phased encodings, including missing
  alleles.
- Fall back for multi-digit alleles, high ALT counts, or variable ploidy until
  those cases are deliberately implemented.
- Build the BCF FORMAT/GT vector directly and leave downstream `subset_vcf()`
  behavior unchanged.

Milestone 3: field-major FORMAT parser

- Tokenize sample columns into a small block of sample spans, for example 128
  or 256 samples at a time.
- For each FORMAT key, scan that field across the block and append one BCF
  vector.
- Prefer offset and length pairs into a stable line buffer over direct pointers
  that can be invalidated by reallocation.
- Specialize by broad field class, not by many micro-width functions:
  - GT
  - fixed-width integer
  - fixed-width float
  - variable or unsupported fallback
- Keep row-local width discovery explicit. If a row's measured width does not
  match the planned writer, fall back for the row.

This is the "lazy transposed" idea: the parser pivots one textual row from
sample-major text into field-major BCF arrays only for the fields and samples
that are needed, instead of repeatedly walking each sample through the full
generic parser state machine.

## Shared fields

The initial lazy reader still needs correct CHROM, POS, ID, REF, ALT, QUAL,
FILTER, and INFO output. There are two acceptable approaches:

- Use the existing htslib text parser as a fallback for the entire record until
  FORMAT-specific direct construction is ready, then replace shared-field
  construction only when parity tests demand it.
- Implement shared-field BCF construction in bcftools-local code, but keep it
  narrow and covered by byte-comparison tests.

Do not use a partial parse that accidentally normalizes or rewrites shared
fields differently from the current htslib parser.

## Correctness tests

Add a test script that builds `bcftools`, runs default mode and lazy mode, and
compares outputs with `cmp`.

Minimum cases:

- GT-only diploid VCF.
- GT-only phased and missing genotypes.
- Multi-allelic GT fallback.
- Fixed integer FORMAT field.
- Fixed float FORMAT field.
- String or variable FORMAT negative control.
- Sample subset with `-s` and `-S`.
- `-G` sites-only output.
- Filter expression forcing FORMAT unpack, such as `-i 'GT="alt"'` or an
  equivalent existing test expression.
- Region or target command proving command-level fallback if not implemented.

For every new fast path, add at least one test where lazy mode hits it and one
nearby test where lazy mode falls back.

## Benchmark plan

Use the existing FORMAT planner corpus in the sibling htslib worktree when
available:

```sh
make HTSDIR=../htslib-vcf-avx-sanity bcftools

BCFTOOLS_LAZY_VCF=0 ./bcftools view -Ou INPUT.vcf.gz > baseline.bcf
BCFTOOLS_LAZY_VCF=1 ./bcftools view -Ou INPUT.vcf.gz > lazy.bcf
cmp baseline.bcf lazy.bcf
```

Benchmark at least:

- GT-only full chr22 or the closest local GT-only corpus.
- CCDG-like likelihood-heavy FORMAT rows.
- Reordered likelihood-heavy FORMAT rows.
- String/float negative control expected to fall back or show no regression.
- A sample-subset case, for example two retained samples.

Record wall time, user time, system time, hit counts, fallback counts, and any
declined command shapes. A result with no speedup is still useful if the code is
small, correct, and demonstrates where the cost really is.

## Stop conditions

Stop when all of the following are true:

- Lazy mode is off by default.
- Lazy mode never changes output versus default mode in the added tests.
- Unsupported command shapes retain full functionality by using the legacy path.
- At least one real fast path is implemented, preferably GT-only first.
- Stats explain whether benchmark rows hit, fell back, or were declined.
- The benchmark summary reports speedups, slowdowns, and correctness checks.

If the direct parser becomes too invasive, stop at the smallest working
GT-only implementation and document what blocked the broader transposed parser.

## Phase 2: lazy record API and raw VCF output

The first implementation still returns a full `bcf1_t` for most records.  That
is useful for compatibility, but it misses the central Bonfield observation:
many `bcftools view` commands can decide what to do without ever converting the
sample FORMAT columns, and some commands do not need to convert the record at
all.

The next step is to make the bcftools-local reader expose a private lazy record
surface:

- Raw record text from the input line.
- Validated column boundaries for the eight fixed VCF fields.
- Optional FORMAT/sample boundaries, discovered only when needed.
- Helpers that materialize the current raw record as a normal `bcf1_t` when
  the existing downstream path is still required.
- Helpers that write the original raw record, or a sites-only splice of it, to
  VCF output when no record mutation is needed.

This is deliberately not a public htslib API yet.  It is a proving ground for
the API shape: a record can remain text until a consumer asks for a field, and
the fallback path is still the existing parser.

### Phase 2 applicability

Raw VCF output is allowed only when all of the following are true:

- `BCFTOOLS_LAZY_VCF=1` is set.
- Input is single-reader VCF and the lazy reader has already accepted the
  command.
- Output is VCF or compressed VCF, not BCF.
- Output indexing is disabled, because raw line writes do not currently push
  tabix index offsets.
- There is no include/exclude expression, no sample subset, no genotype
  predicate, no AC/AF/private/uncalled/phased/type/known/novel/min-allele
  filtering, and no allele trimming.

Two raw modes are useful first:

- Full-record passthrough: validate shared fields, then write the original body
  line after the already formatted output header.
- Sites-only splice: for `bcftools view -G`, write only the first eight VCF
  columns after shared-field validation, leaving FORMAT and sample text
  untouched and unparsed.

If raw validation fails for a record, the loop must materialize that record and
use the normal `subset_vcf()` plus `bcf_write1()` path.  This keeps the feature
conservative: raw writing is a fast path, not a behavior change.

### Phase 2 implementation checklist

- [x] Keep the feature opt-in via `BCFTOOLS_LAZY_VCF=1`.
- [x] Document the lazy-record/raw-output design in this file.
- [x] Add raw-record iteration over the current lazy reader.
- [x] Add fixed-column validation for the current raw record.
- [x] Add full raw VCF body writing for unmodified `view -Ov` style commands.
- [x] Add sites-only raw VCF body splicing for unmodified `view -G -Ov` style
      commands.
- [x] Add stats counters for raw full-record and raw sites-only hits.
- [x] Add focused tests comparing default and lazy VCF text output.
- [x] Verify existing BCF-output lazy tests still pass.
- [x] Benchmark raw full-record and raw sites-only VCF output separately from
      BCF materialization benchmarks.

## Phase 3: lazy filter evaluation

The raw-output path currently declines include/exclude expressions because
existing bcftools filtering is `bcf1_t`-centric. Calling the normal
`filter_test()` from the raw loop would materialize the current record before
the filter can run, which defeats the Bonfield-style lazy-parser design for
common commands such as:

```sh
bcftools view -i 'QUAL>=200' -Ov input.vcf.gz
bcftools view -i 'INFO/MQ>=50' -Ov input.vcf.gz
bcftools view -i 'FORMAT/VAF>0.5' -Ov input.vcf.gz
```

The next step is to give `filter.c` a private lazy-record backend. The filter
expression parser, token representation, and RPN evaluator should stay inside
`filter.c`; `vcfview.c` should not parse or inspect filter expressions itself.
Instead, `filter.c` should decide whether each token can be satisfied from the
lazy record, ask `vcf_lazy.c` for only the requested field spans, and fall back
to the existing `bcf1_t` evaluator when a token cannot be handled lazily.

This keeps the experiment aligned with the provisional API idea: raw VCF text
remains authoritative until a consumer asks for `QUAL`, a specific `INFO` key,
or a specific `FORMAT` field. Passing records can then be written unchanged for
VCF output. Rejected records can be skipped without ever constructing FORMAT
BCF. For BCF output, lazy filtering can still avoid materializing rejected
records, but accepted records must eventually be converted before writing.

### Phase 3 API sketch

Keep the interface private to bcftools. A possible shape is:

```c
typedef struct vcf_lazy_filter_rec_t vcf_lazy_filter_rec_t;

int filter_test_lazy(filter_t *flt, vcf_lazy_filter_rec_t *rec,
                     const uint8_t **samples, int *was_materialized);
int filter_can_test_lazy(filter_t *flt);
```

The exact names can change. The contract should not:

- `filter_test_lazy()` evaluates the same expression semantics as
  `filter_test()` for the supported subset.
- Unsupported tokens either materialize the record and delegate to
  `filter_test()`, or cause command-level lazy raw filtering to decline before
  the loop starts.
- `filter.c` owns the decision because its token internals are private.
- `vcf_lazy.c` owns raw-field access and fallback materialization.

The lazy record should expose accessors for:

- fixed columns: CHROM, POS, ID, REF, ALT, QUAL, FILTER
- INFO key presence and scalar values, by key name
- FORMAT key index lookup, by key name
- per-sample FORMAT value spans, by FORMAT key and sample index
- fallback materialization to a normal `bcf1_t`

### Phase 3 implementation checklist

- [x] Add raw line span storage for the eight fixed VCF columns to the lazy
      reader state, rather than only validating the tab count.
- [x] Add lazy INFO lookup that scans the INFO field only when a queried
      `INFO/TAG` token needs it.
- [x] Add lazy FORMAT key lookup that scans the FORMAT column only when a
      queried `FORMAT/TAG` token needs it.
- [x] Add lazy per-sample FORMAT value span lookup without tokenizing every
      sample column up front.
- [x] Add a private `filter_test_lazy()` entry point in `filter.c`; keep filter
      token structures private.
- [x] Support the first site-only filter subset: QUAL, POS, CHROM, REF, ALT,
      and simple comparisons/logical combinations already represented by the
      existing RPN evaluator. `ID` and `FILTER` still use comparator callbacks
      that require a materialized record and therefore decline lazy filtering.
- [x] Add `INFO` scalar and flag support for simple integer, float, string, and
      presence tests.
- [x] Add a narrow FORMAT scalar MVP for `Number=1` integer and float tags,
      for example `FORMAT/VAF>0.5`, after site and INFO filters are
      byte-identical.
- [x] Fall back to materialized `bcf1_t` evaluation for unsupported functions,
      genotype-category predicates, computed AC/AN/AF-style tags, complex
      sample aggregations, and any token with ambiguous lazy semantics.
- [x] Wire raw VCF output so lazy-supported filters can skip rejected records
      without materializing and raw-write accepted records unchanged.
- [x] For BCF output, allow lazy-supported filters to skip rejected records
      lazily, then materialize only accepted records before writing.
- [x] Add stats counters for lazy-filter hits, filter-triggered
      materializations, and unsupported filter fallbacks.
- [x] Add tests comparing default and lazy output for `QUAL`, `INFO`, and one
      FORMAT filter, plus an unsupported expression that proves fallback.
- [x] Benchmark at least Bonfield's `QUAL>=200` style case, one INFO scalar
      case, and one FORMAT scalar case on the existing corpus.

### Phase 3 current status

Implemented in this branch:

- `filter.c` exposes a private `filter_can_test_lazy()` and
  `filter_test_lazy()` path. The filter token structures and RPN evaluator
  remain private to `filter.c`.
- The lazy evaluator reuses the normal comparison, arithmetic, and boolean
  evaluator. Only the value-fetch step changes: supported token setters read
  raw spans from `vcf_lazy.c` instead of unpacked `bcf1_t` fields.
- Supported fixed-column setters are `QUAL`, `POS`, `CHROM`, `REF`, and `ALT`.
  Simple `ID` and `FILTER` expressions are deliberately not lazy yet because
  their current filter implementation uses comparator callbacks that inspect a
  materialized `bcf1_t`.
- Supported INFO filters are scalar integer, float, string, and flag lookups.
  Vector/list INFO access still materializes.
- Supported FORMAT filters are `Number=1` integer and float tags, evaluated
  sample-wise from requested FORMAT/sample spans. FORMAT strings, GT category
  predicates, GT-derived subscripts, and aggregate functions still materialize.
- Raw VCF output can now evaluate supported filters lazily, skip rejected rows
  before FORMAT construction, and raw-write accepted rows unchanged.
- Non-raw output can use the same lazy filter to skip rejected rows before
  materialization. Accepted rows are materialized and then pass through the
  existing `subset_vcf()`/`bcf_write1()` path.
- Stats now include `hits_filter`, `filter_rejects`, and
  `filter_materialize`.

Focused test:

```sh
make HTSDIR=../htslib-vcf-avx-sanity bcftools
BCFTOOLS=./bcftools ./test/test_lazy_vcf_view.sh
```

The test compares byte-identical baseline and lazy output for raw VCF `QUAL`,
raw VCF `INFO/MQ`, raw VCF `FORMAT/VAF`, BCF-output `QUAL`, and an unsupported
`ID="rs1"` expression that proves the raw path declines to the materialized
filter route.

Filter benchmark snapshot, local run on May 13, 2026:

```sh
make HTSDIR=../htslib-vcf-avx-sanity bcftools
# Baseline/lazy output was compared with shasum before timing.
/usr/bin/time -p ./bcftools view --no-version -Ov -i EXPR INPUT >/dev/null
/usr/bin/time -p env BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
  ./bcftools view --no-version -Ov -i EXPR INPUT >/dev/null
```

| case | input | expression | check | baseline median real | lazy median real | speedup | lazy stats |
| --- | --- | --- | --- | ---: | ---: | ---: | --- |
| QUAL filter | public CCDG chr22 10k | `QUAL>=200` | OK | 3.92 s | 0.96 s | 4.08x | `records=10000 hits_raw=7325 hits_filter=10000 filter_rejects=2675 filter_materialize=0 fallbacks=0` |
| INFO scalar filter | public CCDG chr22 10k | `INFO/MQ>=50` | OK | 2.77 s | 0.91 s | 3.04x | `records=10000 hits_raw=522 hits_filter=10000 filter_rejects=9478 filter_materialize=0 fallbacks=0` |
| FORMAT scalar filter | large CCDG-like synthetic, 2,048 samples | `FORMAT/AB>0.5` | OK | 7.13 s | 3.73 s | 1.91x | `records=20000 hits_raw=20000 hits_filter=20000 filter_rejects=0 filter_materialize=0 fallbacks=0` |

## Phase 4: FORMAT-filter throughput

The Phase 3 filter MVP proves the lazy API shape, but it also makes the next
priority clear. Fixed-field and INFO filters are already mostly I/O plus raw
line validation. FORMAT filters are now the primary remaining bottleneck:
`FORMAT/AB>0.5` on the 2,048-sample CCDG-like synthetic corpus improved from
7.13 s to 3.73 s, but it is still much slower than site-only lazy filters
because the MVP finds a requested FORMAT value by re-walking sample text for
each queried field and sample.

The next phase should optimize FORMAT access itself, not broaden site filters.
The goal is to keep Bonfield's lazy principle while making FORMAT predicates
fast enough to matter for real `bcftools view -i/-e` workloads:

- Parse the row FORMAT schema once.
- Compile the filter's referenced FORMAT tags into row-local field indices.
- Scan sample columns in a field-major way for only the referenced FORMAT tags.
- Fill filter token value arrays directly from raw text, without constructing
  BCF FORMAT blocks for rejected rows.
- Preserve existing filter semantics for sample-wise `&` and `&&` logic.

### Phase 4 implementation checklist

- [ ] Profile the current Phase 3 FORMAT filter path and record where time is
      spent: FORMAT key lookup, sample-column slicing, numeric conversion,
      token filling, or raw output.
- [ ] Add row-local FORMAT schema caching to `vcf_lazy.c`, including tag name,
      field index, and sample field count validation.
- [ ] Avoid rescanning the FORMAT column once per sample. Resolve each queried
      FORMAT tag to an index once per row, then reuse it for all samples.
- [ ] Add a field-major FORMAT filter extractor that scans each sample column
      once for all FORMAT fields referenced by the filter, or once per queried
      tag if that is simpler and still faster.
- [ ] Extend lazy FORMAT numeric support beyond `Number=1` to indexed vector
      queries such as `FORMAT/AD[:1]`, `FORMAT/PL[:2]`, and fixed-width
      integer/float fields where filter semantics are unambiguous.
- [ ] Keep GT-derived subscripts, genotype-category predicates, FORMAT strings,
      regex/string hashes, and aggregate functions materialized until they have
      dedicated tests and a clear lazy semantic model.
- [ ] Preserve sample masks and existing sample-wise filter behavior, including
      the difference between site-level `|`/`&` and sample-level `||`/`&&`.
- [ ] Add focused tests for `FORMAT/DP`, `FORMAT/AB`, indexed `FORMAT/AD`,
      a multi-FORMAT predicate such as `FORMAT/AB>0.5 & FORMAT/DP>10`, and an
      unsupported FORMAT expression that proves fallback.
- [ ] Add stats that distinguish FORMAT filter token hits, FORMAT schema cache
      hits/misses, FORMAT sample scans, and FORMAT materialization fallback.
- [ ] Benchmark the same expressions on small fixtures and on the large
      2,048-sample corpus. The main comparison target is the Phase 3
      `FORMAT/AB>0.5` result: 7.13 s baseline, 3.73 s lazy, 1.91x speedup.
- [ ] Stop if a simpler field-major extractor reaches a broad FORMAT speedup;
      do not add micro-specialized width-specific parsers unless the benchmark
      proves they are needed.

## Current implementation snapshot

Implemented in this branch:

- `BCFTOOLS_LAZY_VCF=1` enables an alternate `bcftools view` loop for single-reader VCF input.
- `BCFTOOLS_LAZY_VCF_STATS=1` emits records, raw full-record hits, raw sites-only hits, lazy-filter evaluations, filter rejects, filter-triggered materializations, sites-only BCF hits, FORMAT hits, GT hits, fallbacks, and fallback reasons.
- Unsupported command shapes decline to the legacy `bcf_sr_next_line()` loop before processing records. Current command-level declines include stdin, regions, targets, apply-filters, non-VCF input, and multiple readers.
- For unmodified VCF output, the lazy reader validates the raw row shape, parses shared fields, and writes the original body line directly after the formatted output header without materializing FORMAT/sample data.
- For unmodified `bcftools view -G` VCF output, the lazy reader validates the raw row shape, parses shared fields, and writes only the first eight VCF columns without materializing FORMAT/sample data.
- For supported filter expressions, the lazy reader evaluates `QUAL`/`POS`/`CHROM`/`REF`/`ALT`, scalar INFO, and scalar numeric FORMAT predicates from raw spans. Rejected rows are skipped before FORMAT construction; accepted VCF-output rows can still be raw-written unchanged.
- For safe `bcftools view -G` commands, the lazy reader parses only shared fields and skips FORMAT/sample construction entirely.
- The row fast path handles FORMAT exactly `GT` with diploid, single-character allele encodings.
- The general FORMAT path tokenizes sample text into field-major spans and packs ordinary `bcf1_t.indiv` FORMAT blocks for GT, integer, float, and scalar string fields. Integer and float fields support fixed width, `Number=A`, `Number=R`, `Number=G`, and measured row-local widths for `Number=.`.
- Unsupported or unprofitable rows fall back by reparsing the original line with `vcf_parse()`. Current fallback examples include unsupported Number models, duplicate tags, malformed columns, unsafe widths, and string/float-vector layouts that measured slower than legacy parsing.
- Downstream behavior still runs through `subset_vcf()` and `bcf_write1()`.

Focused test:

```sh
make HTSDIR=../htslib-vcf-avx-sanity bcftools
test/test_lazy_vcf_view.sh
```

The script compares baseline and `BCFTOOLS_LAZY_VCF=1` output with `cmp` using `--no-version` to avoid timestamped command-header noise. It covers GT hits, sample subsetting, `-G` sites-only skipping, `-G -g het` FORMAT-dependent filtering, lazy `QUAL`/`INFO`/`FORMAT` filters, unsupported filter fallback, general integer/float/string FORMAT hits, unsupported FORMAT fallback, disabled unknown env behavior, and stdin and target command-level declines.

It also compares raw VCF text output for full-record passthrough and `-G`
sites-only splicing.

Raw VCF timing sanity check, local run on May 13, 2026:

```sh
make HTSDIR=../htslib-vcf-avx-sanity bcftools
/usr/bin/time -p ./bcftools view --no-version -Ov INPUT.vcf.gz >/dev/null
/usr/bin/time -p env BCFTOOLS_LAZY_VCF=1 BCFTOOLS_LAZY_VCF_STATS=1 \
  ./bcftools view --no-version -Ov INPUT.vcf.gz >/dev/null
```

| case | command | baseline real | lazy real | speedup | lazy stats |
| --- | --- | ---: | ---: | ---: | --- |
| CCDG-like likelihood | `view -Ov` | 6.79 s | 1.20 s | 5.66x | `records=20000 hits_raw=20000 hits_raw_sites=0 fallbacks=0` |
| CCDG-like likelihood | `view -G -Ov` | 4.28 s | 1.28 s | 3.34x | `records=20000 hits_raw=0 hits_raw_sites=20000 fallbacks=0` |
| Float/string negative control | `view -Ov` | 6.04 s | 0.69 s | 8.75x | `records=16000 hits_raw=16000 hits_raw_sites=0 fallbacks=0` |
| Float/string negative control | `view -G -Ov` | 3.07 s | 0.71 s | 4.32x | `records=16000 hits_raw=0 hits_raw_sites=16000 fallbacks=0` |

Benchmark snapshot, local run on May 13, 2026:

```sh
make HTSDIR=../htslib-vcf-avx-sanity bcftools
# For each case: verify baseline/lazy SHA-256 equality, collect one stats run,
# then time repeated baseline and lazy runs to /dev/null.
```

Sites-only `bcftools view -G --no-version -Ou`:

| case | check | baseline median real | lazy median real | speedup | lazy stats |
| --- | --- | ---: | ---: | ---: | --- |
| GT-only full | OK | 26.271 s | 3.034 s | 8.66x | `records=1103547 hits_sites=1103547 hits_format=0 hits_gt=0 fallbacks=0` |
| CCDG-like likelihood | OK | 4.309 s | 1.105 s | 3.90x | `records=20000 hits_sites=20000 hits_format=0 hits_gt=0 fallbacks=0` |
| Reordered likelihood | OK | 3.077 s | 0.869 s | 3.54x | `records=20000 hits_sites=20000 hits_format=0 hits_gt=0 fallbacks=0` |
| Multiallelic likelihood | OK | 3.317 s | 0.843 s | 3.93x | `records=16000 hits_sites=16000 hits_format=0 hits_gt=0 fallbacks=0` |
| Mixed `GT:AD:DP:GQ:PL` | OK | 2.273 s | 0.557 s | 4.08x | `records=12000 hits_sites=12000 hits_format=0 hits_gt=0 fallbacks=0` |
| Float/string negative control | OK | 3.052 s | 0.606 s | 5.04x | `records=16000 hits_sites=16000 hits_format=0 hits_gt=0 fallbacks=0` |
| Two-string float control | OK | 2.414 s | 0.477 s | 5.06x | `records=12000 hits_sites=12000 hits_format=0 hits_gt=0 fallbacks=0` |

Full-FORMAT `bcftools view --no-version -Ou` remains more mixed. Exact GT-only remains a large win, while general non-GT FORMAT construction is byte-identical but currently modest to neutral because integer conversion and BCF writing dominate once FORMAT must be materialized. The point of this MVP is therefore twofold: prove a bcftools-local lazy API can avoid FORMAT work entirely when a command does not need it, and provide a correctness-tested field-major executor for future non-GT FORMAT optimization without adding public htslib API surface yet.
