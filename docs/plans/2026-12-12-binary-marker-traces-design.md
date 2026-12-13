# Lossless binary marker traces

Keep text as the default. Add `marker_trace_format=:binary` to `runMCMC`
for one self-contained file per genotype term and trait. For each draw,
compare the exact size of dense values, UInt32 indices with values and
a one-bit mask with values. Store the smallest representation in the
sampler's original precision. Preserve signed zeros. Avoid changing the
RNG, retention interval or posterior summaries.

Use a versioned file signature, length-prefixed UTF-8 marker IDs, term and
trait names, sample count, burn-in and sampling interval. Each draw includes
its iteration and encoding. Protect metadata and draw contents with CRC32c.
Reject truncation, incompatible records and mismatched markers. Use dense
size as the upper bound for the existing disk checks. The budget remains
a hard limit, and a 1 GiB estimate only warns.

Provide metadata, selected matrix reads, a streaming iterator and CSV export.
Teach GWAS to recognize the format directly for model frequencies, windows
and paired-trait analyses. Match IDs explicitly. Keep the historical text
precision used by GWAS while returning the original samples in the reader.
Support packed genotypes without expanding the whole genotype matrix.

Test all encodings and both precisions, compare seeded fits and GWAS by key,
exercise malformed input and compare measured write, read, fit and GWAS times
and file sizes. Include one million markers in the file benchmark. Limit
temporary space by measuring a few draws at a time and cleaning up each run.
