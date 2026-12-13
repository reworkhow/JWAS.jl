# Packed hard-call conversion implementation

Use `prepare_streaming_genotypes(file; conversion_mode=:lowmem, quality_control=false)` when the input has already passed QC. The converter counts rows in bounded chunks to check disk space, then reads hard calls once to write the spool, record IDs, and accumulate marker statistics. It checks for changes in row count during conversion. Single-byte calls use a direct numeric conversion and other spellings use the standard numeric parser.

The converter selects marker groups for wide inputs when it estimates fewer I/O operations. Each group transposes from byte-aligned spool segments into a contiguous destination buffer, including padding for a partial final observation byte. The output-space check uses byte counts for IDs and all four binary sidecars. The manifest is published after the sidecars.

Regression coverage checks odd dimensions, named and headerless inputs, custom delimiters, missing calls, marker order, malformed row cleanup, and both contiguous and strided reads. The production benchmark compares packed payloads and sidecars by exact bytes and verifies both ID lists. [Conversion benchmark](../../benchmarks/reports/2026-12-06-prechecked-hard-call-conversion.md)

All 77 targeted assertions passed on Julia 1.11.6. All 2,442 assertions in the default test suite passed on Julia 1.12.3 with freshly resolved dependencies. The local documentation build completed successfully.
