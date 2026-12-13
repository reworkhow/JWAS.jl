# Packing a QC’d hard-call CSV

The input is a headered CSV with one individual per row and hard calls of 0, 1, or 2. A 50,000 by 1,000,000 input needs 200 GB as a Float32 matrix and 12.5 GB as packed genotypes. The goal is to build the existing packed file efficiently with bounded memory while retaining the supplied markers and IDs.

Use the existing `conversion_mode=:lowmem, quality_control=false` options. Count the input rows for the disk preflight, then calculate marker statistics and write the row-major spool in a single parsing pass. Recognize single-byte hard calls directly and retain support for the numeric spellings and missing-value conventions accepted by the existing parser. Validate the row count again during conversion.

For wide inputs, transpose bounded groups of markers from the spool and write each group contiguously in marker-major order. This reduces the number of tiny output writes. Keep peak scratch space bounded by the size of a group. Use the existing transpose when its access pattern is cheaper.

The packed format, per-marker statistics, marker order, and BayesC arithmetic stay compatible with existing files and callers. Check the required disk space before the spool is created and again before writing the final payload. Regression tests should cover odd dimensions, headers, missing values, and matching marker statistics and packed calls across the two conversion paths.
