# Packed Metal fast-block benchmark

The benchmark exercises production `get_genotypes(...; storage=:stream)` and
`runMCMC(...; fast_blocks=true, packed_compute=:metal, packed_gram_cache=...)`.
The host is an Apple M2 Ultra with 64 GiB of unified RAM. Julia 1.11.6 uses
eight Julia threads, four OpenBLAS threads, and Metal.jl 1.13.0.

The synthetic fits use one intercept, unit residual weights, and fixed
exclusion probabilities of 0.99 and 0.10 with seeds 73 and 314. The same
genotype and phenotype generators were used by the resident dense comparison.
Each benchmark pair creates a cache in its sparse fit and verifies that the
high-inclusion fit loads the same file. Timing excludes fixture generation
and phenotype preparation. Marker effects are summarized online with
per-draw marker files, EBVs, and heritability disabled.

Default block widths are 223 SNPs for 50,000 individuals and 1,000 for one
million. The requested `chain_length=100_000` corresponds to 448 and 100
outer passes. Short benchmark fits measure whole-block traversals and
project to those pass counts. The projections cover runtime and leave
posterior convergence to longer chains.

The packed genotype payload is 12.5 GB at 50,000 rows and 250 GB at one
million rows with one million SNPs. The smaller fixture uses the internal
SSD with ordinary macOS file caching. The full million-row fixture uses
an external USB SSD with macOS file caching disabled for the packed file
descriptor. Device-wide transfer counters corroborate the external I/O.
Gram cache files use the internal SSD in both cases.

The current workspace keeps full Gram columns in host RAM and only one
decoded genotype block on the GPU. Process RSS is the lifetime high-water
mark, including the warm-up and both fits. The Metal allocator high-water
mark is sampled roughly every 250 ms. The calculated workspace is the sum
of the Gram vector and the primary Metal buffers, including the cold-build
slab. Metal allocations and process memory can overlap on Apple unified
memory. Filesystem cache is additional system memory. Disk capacities use
decimal GB and measured memory uses GiB.

## Full-width results

The full-width runs use one million SNPs. The 50,000-individual timing
averages measured passes 2 and 3 for each seed. The million-individual timing
measures the first complete pass after the workspace is ready and includes
sampler initialization. The 100,000 setting gives 448 and 100 outer passes,
respectively. Sampling projections multiply the measured pass time by the
corresponding count. Workspace setup is a one-time cost per fit.

| Individuals | Seed and inclusion case | Measured outer passes | Gram setup | Seconds per pass | Projected sampling |
| ---: | --- | ---: | ---: | ---: | ---: |
| 50,000 | 73, sparse | 3 | 11.82 s, built | 10.21 | 1.27 h |
| 50,000 | 314, high inclusion | 3 | 2.74 s, loaded | 23.15 | 2.88 h |
| 1,000,000 | 73, sparse | 1 | 470.02 s, built | 349.54 | 9.71 h |
| 1,000,000 | 314, high inclusion | 1 | 12.19 s, loaded | 459.46 | 12.76 h |

| Individuals | Packed input | Saved Gram file | Calculated workspace | Peak RSS | Peak process physical footprint | Peak Metal allocations |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50,000 | 12.50 GB | 0.892 GB | 0.955 GB | 2.77 GiB | 2.36 GiB | 0.067 GiB |
| 1,000,000 | 250.00 GB | 4.000 GB | 8.291 GB | 5.79 GiB | 9.46 GiB | 4.49 GiB |

Physical footprint is the per-process macOS lifetime peak sampled by
`proc_pid_rusage`. It accounts for physical memory charged to the process.
Each outer pass visits the packed payload once. At 50,000 individuals,
that corresponds to 5.6 TB of logical packed reads over 448 passes. macOS
can serve those reads from its file cache. The full million-individual
projection involves 25 TB of logical packed reads over 100 passes. The
external drive transferred 487.6 GB during the cold sparse fit, which
includes one complete genotype read for setup and one for sampling. It
transferred 250.0 GB in the second fit, which reused the Gram cache.

The 50,000-individual `runMCMC` calls took 43.75 s cold and 72.75 s with a
saved cache for three passes each. The million-individual calls took
821.56 s cold and 473.55 s with a saved cache for one pass each. The
million-individual fits included 3,061 and 884,326 active markers,
respectively, at the end of the measured pass. Adding one setup to each
million-individual sampling projection gives 9.84 h for the sparse cold
case and 12.77 h for the high-inclusion reuse case.

For each panel, the two marker summaries joined to all one million
expected unique marker IDs. All 16 simulated signal markers had the
expected effect sign in each fit. The full-width runs calibrate speed and
memory at each shape. The longer-chain posterior depends on the model and
sampling settings.

During development, specializing the CPU marker loop reduced sparse
50,000-individual passes from 48.02 s to 10.30 s on the same seeded fit.
The comparison matched all one million rows by normalized unique marker
ID and found identical effect estimates, standard deviations, and inclusion
frequencies. Five joined rows were inspected across the panel.

The one-million-person preflight used 8,000 SNPs and three outer passes per
seed. The corrected kernel produced eight finite, symmetric Gram blocks. A
comparison over all 8,000 unique marker IDs found that both fits recovered
the sign of all 16 simulated effects and included them in every saved draw.
The sparse and high-inclusion pass times were 0.72 s and 1.62 s. This
two-gigabyte fixture received much of its data from the macOS file cache.
The full-size projection uses the million-SNP runs.

## Reproducing the measurement

Run the [benchmark driver](../packed_metal_fast_blocks.jl) in a Julia
environment with JWAS and Metal installed. The fixture and warm-up arguments
are packed dataset prefixes. Choose a fresh cache path for the cold build.
The optional last argument names the external physical disk to monitor.

```sh
julia --project=/path/to/metal-environment --threads=8 --startup-file=no \
  benchmarks/packed_metal_fast_blocks.jl PACKED_PREFIX WARMUP_PREFIX \
  OUTPUT_DIR GRAM_CACHE OUTER_PASSES [SSD_DEVICE]
```

The driver checks the actual outer-pass count, the saved variance draws,
and the full marker ID set for each fit. It also verifies that reuse keeps
the same Gram file inode, size, and modification time.
