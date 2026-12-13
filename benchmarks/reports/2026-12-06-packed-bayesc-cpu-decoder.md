# CPU decode and read-ahead for packed BayesC

The prototype runs the current JWAS `runMCMC` and ordinary single-trait BayesC update loop with an in-process replacement for the packed decoder. The decoder unpacks four calls per byte in a branchless loop. Read-ahead groups up to 2,048 packed SNPs per read using a reusable 25.6 MB buffer at 50,000 individuals. The genotype file layout, marker visitation order, and Gibbs updates follow the baseline path.

All runs used an Apple M2 Ultra and Julia 1.11.6 with one Julia thread and one BLAS thread. The fixture generator, phenotype, fixed exclusion probabilities, and seeds match the [packed baseline timing](2026-12-06-packed-bayesc-5000-sweeps.md). Warm-up fits and genotype preparation are outside the steady sweep times. Posterior summaries were enabled and raw marker-effect draws, EBVs, and heritability output were disabled.

## Decoder and read-ahead pilot

All pilot configurations ran five sweeps with 50,000 individuals and 100,000 SNPs. The table uses the mean of the last two sweep times.

| Decoder | Sparse case | High-inclusion case |
| --- | ---: | ---: |
| Baseline | 4.040 s | 4.634 s |
| Four calls per byte | 1.723 s |  |
| Four calls per byte with read-ahead | 1.598 s | 2.217 s |

In this pilot, the byte-wise decoder accounted for most of the gain. The sparse comparison also isolates the effect of read-ahead, which brought the byte-wise run from 1.723 to 1.598 seconds per sweep. At one million markers, a full ordered sweep needs 489 read-ahead windows.

The pilot matched the baseline decoded calls for an odd row count and for centered and uncentered missing calls. All 100,000 normalized marker IDs were unique and aligned by ID for each seeded comparison. Effect estimates, standard deviations, and inclusion frequencies matched exactly. Sample joined marker IDs included `snp1`, `snp2`, and `snp100000`.

## Full-size timing

The same prototype completed three sweeps per exclusion prior on the full 50,000-individual, 1-million-SNP fixture. The baseline values come from the earlier run on the same host and synthetic input, with the same seeds and output settings. The table uses the mean of sweeps 2 and 3, then multiplies by 5,000 for the runtime projection.

| Case | Baseline sweep | Prototype sweep | Baseline projection | Prototype projection |
| --- | ---: | ---: | ---: | ---: |
| Sparse, exclusion probability 0.99 | 38.76 s | 14.37 s | 53.83 h | 19.96 h |
| High inclusion, exclusion probability 0.10 | 45.17 s | 20.46 s | 62.74 h | 28.41 h |

The prototype's process peak RSS through the timed runs was 1.26 GiB. This figure excludes filesystem cache. Both output comparisons joined by normalized SNP ID after asserting unique keys, matching key sets, and the expected one-million-row join. Estimates, standard deviations, and inclusion frequencies matched exactly in both seeded runs. The timing is a measurement of the trial decoder in the production sampling loop, with 5,000 sweeps projected from the full-size timing runs.
