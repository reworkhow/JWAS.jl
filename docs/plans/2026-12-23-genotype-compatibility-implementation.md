# Genotype compatibility and fast-block usability in JWAS v3.6.0

## Import and alignment

For #177, `get_genotypes` makes one typed copy of direct matrix inputs
by default. The original matrix and any backing file are preserved.
`copy_genotypes=false` opts into preparing a matching-precision matrix
in place. File, DataFrame and packed inputs keep their own readers.

For #178, `runMCMC` defaults to `shared_genotypes=:auto`. The same dense
BayesC model and precision checks determine eligibility. For each of
training and prediction, reuse all matching rows, view a consecutive
range, or gather irregular rows in the requested order. Explicit
`true` enforces sharing and `false` uses conventional alignment. The
memory guard counts unique retained parents, including mixed selections.

## Fast blocks

The schedule resolver retains the request and resolved counts for display.
Automatic and numeric widths still divide the requested chain length by
the block width. Explicit starts still use the full request. The startup
summary identifies sequential or approximate independent updates. The
warning for 1 to 9 saved draws is informational and remains visible when
model printing is disabled. The existing zero-draw error is unchanged.

Packed CPU and Metal fast blocks use `packed_gram_cache=:auto`. A digest
of the version 4 header identifies a file for the panel and layout.
JWAS validates the header, payload checksum and marker norms. It checks
available space including planned marker output on the same disk, then
publishes the complete file atomically. Concurrent writers validate the
winner. Automatic cache failures warn and leave the fit in memory.
Explicit file paths stay strict and `nothing` disables persistence.
Replacing a panel retires recognized automatic files for the old generation.
Each layout occupies disk space and the active matrices still require RAM.

## Verification on Apple M2 Ultra, Julia 1.13.5

- 119 dense compatibility checks covered typed conversion, repeated
  imports, writable memory maps, automatic and strict alignment, and
  retained storage. Another 72 checks included eight BayesC fits with
  interleaved, repeated and reordered selections at seeds 73 and 123.
  Marker estimates, standard deviations, inclusion frequencies, breeding
  values and prediction error variances matched conventional alignment.
- 204 packed fast-block checks covered CPU and Metal, including 37 checks
  of automatic reuse, changed boundaries, damaged files, disk reservations,
  concurrent writers, source changes and cleanup.
- Used v3.5.0 to prepare the simulated annotations panel with 400 animals
  and 964 markers. Compared 12 full BayesC fits across seeds 177 and 178,
  CPU and Metal, and three settings per device and seed (v3.5.0, v3.6.0
  automatic and v3.6.0 with caching disabled). The automatic width of 20
  turned 2,000 requested iterations into 100 passes. After 20 burn-in
  passes, saving every second pass retained 40 draws. The CPU built one
  cache and the remaining three automatic fits loaded it.
- Normalized IDs, verified expected unique keys and complete one-to-one
  joins and spot-checked aligned rows including marker m179. All 23,136
  comparisons of marker estimates, standard deviations and inclusion
  frequencies matched v3.5.0 exactly on the corresponding device. CPU
  and Metal can differ from each other in floating-point rounding.
- The manual built with Documenter. The local link check covered 24 HTML
  pages, 553 page or file links and 581 section references. All resolved.
