# Hybrid marker annotations on the Mac Studio

Automatic storage with fixed order reduced median end-to-end time in
all 12 main cases relative to JWAS 3.3.3. On one million SNPs and 155
annotations, single-trait BayesC used **86.7% less design storage** and
**46.3% less peak process memory**. Median time across both run orders
fell **53.4%** for the 32-sweep fit. Setup accounted for much of that
saving. All fixed-order marker summaries checked against the baseline
matched exactly.

## Experiment

The [benchmark](../../hybrid_annotations.jl) compares the unmodified JWAS
snapshot at `6a1706bc` with three candidate configurations. Auto uses the
defaults. Dense sets `annotation_storage=:dense` with the default fixed
order. Shuffle sets `shuffle_annotations=true` with automatic storage.
The dense control includes the new validation and update code.

All fits use 128 simulated individuals, two independent Bernoulli draws
per genotype, 12 causal SNPs, Float64 genotypes and ordinary sweeps.
Genotype QC is disabled. Input annotations are dense Float64 matrices.
The panel seed is 171. Each fit uses one of seeds 1711, 1712 and 1713.
Except for the million-marker check, there are 64 sweeps, 16 for burn-in
and 12 saved draws per fit at interval four. We use these short runs to
measure costs and test fixed-order
reproducibility. They cannot establish convergence, mixing or prediction
accuracy.

* The main panel has 8,192 SNPs and 48 annotations. Each of the four
  configurations runs single- and two-trait BayesC and BayesR. Binary
  columns contain 5% ones. Mixed panels repeat groups of six columns
  consisting of one binary column followed by numeric columns with 5%,
  10%, 25%, 30% and 100% nonzeros. Fully dense panels have 100% numeric
  nonzeros. Numeric values are standard normal at the sampled indices.
* The larger panel has 65,536 SNPs and 120 mixed annotations. It compares
  the baseline and automatic storage for single-trait BayesC and
  two-trait BayesR.
* A separate density check uses single-trait BayesC on 32,768 SNPs and
  96 numeric annotations of equal density. These runs follow the main
  measurements in the auto and dense processes.
* The [million-marker check](../../hybrid_annotations_million.jl) uses
  single-trait BayesC, 120 binary columns with 5% ones, 20 numeric columns
  with 5% nonzeros and 15 dense numeric columns. Seed 172 supplies the
  numeric weights. Each fit runs 32 sweeps, discards eight and saves six
  draws at interval four.

### Timing and memory

Each configuration starts a fresh Julia 1.13.5 process on an Apple M2
Ultra. We use one thread for fitting, one for sampling resident memory
and one BLAS thread. The main, larger and million-marker panels run in
separate processes. Each process first fits each applicable method and
trait count on 1,024 SNPs (2,048 for the million-marker check) with mixed
annotations for four untimed sweeps. A full garbage
collection precedes each timed call. [Per-fit results](runs.csv) include
`get_genotypes` and `build_model` setup, `runMCMC` including output, and
their combined time. Panel generation and copying summaries for analysis
are outside the timer. Marker traces, breeding values and heritability
output are disabled.

Design and legacy `lhs` sizes use `Base.summarysize` on the fitted
annotation object fields. Cumulative allocated bytes include transient
arrays. Process high-water RSS uses `Sys.maxrss()` after the last fit in
each panel, before the density check. It includes compilation, warm-up,
the caller's input arrays and all prior fits in that process. A separate
column records the highest RSS sampled at roughly 5 ms intervals during
each timed fit using macOS `proc_pidinfo`. These samples can miss short
peaks. Process memory is sensitive to GC and Julia heap reuse.
MB and GB are decimal throughout.

## One million markers

For 155 mixed annotations, the design shrank from **1,248 MB to 166 MB**
(86.7%). The original cross-product cost another 194,736 bytes. The user
input remained dense in both processes. These results apply to single-trait
BayesC with 128 individuals. Larger sample sizes can shift more of the cost
to genotype processing.

We discarded a pilot where process setup overlapped the last baseline fit.
In the [first sequential run](million-runs.csv), all three fits finished
sooner overall, but MCMC alone was slower for seed 1713. To check
timing sensitivity we [reversed the order](reverse/million-runs.csv)
using the same three seeds. These are repeated timings of the same
chains. We report both orders, including the slower measurements.

Each time is the median of three fits. The range covers combined wall
time across seeds. Peak RSS is the high-water mark of the entire process.

| Run order | Storage | Setup (s) | MCMC (s) | Combined (s) | Range (s) | Peak RSS (GB) |
|---|---|---:|---:|---:|---:|---:|
| Baseline first | Baseline | 7.605 | 11.808 | 19.420 | 19.34–24.62 | 11.109 |
| Baseline first | Auto | 0.533 | 13.078 | 13.601 | 8.96–14.59 | 5.971 |
| Auto first | Baseline | 7.476 | 11.767 | 19.238 | 19.22–19.48 | 11.122 |
| Auto first | Auto | 0.533 | 8.446 | 8.996 | 8.95–9.05 | 5.961 |

Across the six timings per version, median combined time fell from
19.38 to 9.02 seconds. Median setup fell from 7.54 to 0.53 seconds
and median sampling from 11.79 to 8.48 seconds. Each median is
computed separately. The highest RSS of either run fell from 11.12
to 5.97 GB. All six paired fits were faster overall. Sampling alone
was faster in five of six pairs, with substantial variation in the
first run. The combined percentage should not be extrapolated to
long chains.

## Larger panel

For 65,536 SNPs and 120 mixed annotations, automatic storage cut the
design from **63.44 to 27.86 MB**. The baseline also allocated a
117,176-byte cross-product. Peak process RSS fell from **3.397 to
1.964 GB** across both models in the larger process. Each table entry
is the median across the three seeds.

| Model | Storage | Setup (s) | MCMC (s) | Combined (s) | Allocated (GB) |
|---|---|---:|---:|---:|---:|
| Single-trait BayesC | Baseline | 0.395 | 1.480 | 1.887 | 1.45 |
| Single-trait BayesC | Auto | 0.026 | 1.217 | 1.243 | 0.83 |
| Two-trait BayesR | Baseline | 0.386 | 9.510 | 9.896 | 24.46 |
| Two-trait BayesR | Auto | 0.040 | 7.184 | 7.224 | 2.36 |

Combined time fell 34% for single-trait BayesC and 27% for two-trait
BayesR. MCMC alone fell 18% and 24%, respectively. Lower setup costs
matter most for short fits.

## Main panel

Median combined times in seconds for 8,192 SNPs and 48 annotations
decreased by 5–30% with automatic storage relative to baseline.
The dense control also improved in all 12 cases. This separates the
benefit of the shared changes from storage-specific effects. For example,
on mixed two-trait BayesR, the dense control was slightly faster than
automatic storage. With three trials per case, small differences between
the current modes are sensitive to system load and garbage collection.

| Annotations | Model | Traits | Baseline | Auto | Dense control | Shuffle |
|---|---|---:|---:|---:|---:|---:|
| Binary | BayesC | 1 | 0.144 | 0.120 | 0.133 | 0.126 |
| Binary | BayesC | 2 | 0.780 | 0.698 | 0.714 | 0.708 |
| Binary | BayesR | 1 | 0.297 | 0.207 | 0.223 | 0.214 |
| Binary | BayesR | 2 | 0.805 | 0.655 | 0.669 | 0.641 |
| Mixed | BayesC | 1 | 0.146 | 0.132 | 0.134 | 0.129 |
| Mixed | BayesC | 2 | 0.767 | 0.729 | 0.731 | 0.733 |
| Mixed | BayesR | 1 | 0.287 | 0.234 | 0.226 | 0.232 |
| Mixed | BayesR | 2 | 0.819 | 0.685 | 0.671 | 0.681 |
| Dense | BayesC | 1 | 0.152 | 0.135 | 0.138 | 0.149 |
| Dense | BayesC | 2 | 0.788 | 0.725 | 0.731 | 0.775 |
| Dense | BayesR | 1 | 0.288 | 0.227 | 0.229 | 0.251 |
| Dense | BayesR | 2 | 0.846 | 0.670 | 0.671 | 0.666 |

The design occupied 3.211 MB in the baseline and dense control. The
baseline alone kept another 19,256 bytes in `lhs`. Automatic and shuffled
designs occupied 0.133 MB for binary annotations, 1.414 MB for mixed and
3.147 MB for fully dense. The respective process peaks were 2.474 GB
for baseline, 1.864 GB for auto, 1.778 GB for dense and 1.783 GB for
shuffle. Whole-process peaks reflect much more than design storage.

## Numeric storage threshold

In the [numeric density check](density.csv), automatic storage saved
63% of design bytes and 8% of combined time at 25% density. At 30%
and 50% both configurations stored the numeric columns densely and
times were within 1%. The automatic design still omits the intercept
column. This supports retaining the 25% cutoff on these inputs. The
experiment did not force sparse storage above 25%, so it cannot locate
an optimal cutoff.

| Nonzeros | Auto design (MB) | Dense design (MB) | Auto time (s) | Dense time (s) |
|---|---:|---:|---:|---:|
| 5% | 1.89 | 25.43 | 0.495 | 0.634 |
| 10% | 3.78 | 25.43 | 0.527 | 0.628 |
| 25% | 9.44 | 25.43 | 0.583 | 0.636 |
| 30% | 25.17 | 25.43 | 0.640 | 0.636 |
| 50% | 25.17 | 25.43 | 0.641 | 0.639 |

## Numerical agreement

The [comparison](../../hybrid_annotations_compare.jl) normalizes quoted,
numeric and SNP-prefixed IDs to integer indices. For each seed and case,
it requires the expected number of traits, every SNP index exactly once
per trait and the same keys on both sides of the join. It checks those
conditions again after joining by trait and SNP. Coefficients are joined
by annotation and probit step. We inspected SNPs 1, 10 and the final SNP
on both traits for mixed BayesR at seed 1711. For example, on the larger
panel, SNP 10 had trait-one mean effect −0.00082416 and inclusion
frequency 0.58333 in both fits.

Across the 8,192 and 65,536 SNP panels, all **1,474,560 fixed-order comparisons** of
trait-specific SNP rows had exactly matching effect means, standard
deviations, inclusion frequencies and, for BayesR, class frequencies.
Maximum absolute differences in annotation coefficient means and SDs
were 8.89 × 10⁻¹⁶ and 3.34 × 10⁻¹⁶ or smaller. The dense control matched
the baseline exactly in the [measured fits](comparisons.csv).

The million-marker [first run](million-comparisons.csv) and
[repeat](reverse/million-comparisons.csv) each verified three million
trait-specific SNP rows. In both, marker means, SDs and inclusion
frequencies matched exactly. The largest absolute difference in
annotation coefficient means was below 2.52 × 10⁻¹⁶. We inspected
SNPs 1, 10 and 1,000,000 at seed 1711. For SNP 10 both estimates
were 0.000345432 with inclusion frequency 1/6.

Exact agreement on these inputs and this machine does not guarantee
identical chains on other inputs or platforms. The shuffled option
changes random draws and coefficient order. Its matched-seed differences
are descriptive only. We did not test whether shuffling improves mixing.

## Reproduction on macOS

Run from the candidate checkout with the local Julia 1.13 dependencies
already installed. The baseline uses the same manifest. The commands save
the full joined tables to the scratch directory and write the
summary CSV files under `report`.

```sh
work=$(mktemp -d)
mkdir "$work/baseline"
git archive 6a1706bc | tar -x -C "$work/baseline"
cp Manifest-v1.13.toml "$work/baseline/"
run_panel() {
    julia --project="$1" --startup-file=no --compiled-modules=existing --threads=1,1 \
        benchmarks/hybrid_annotations.jl "$2" "$work/$3" "$4"
}
run_panel "$work/baseline" baseline original main
run_panel "$work/baseline" baseline large-original large
run_panel . auto large-auto large
for mode in auto dense shuffle
do
    run_panel . "$mode" "$mode" main
done
julia --project=. --startup-file=no --compiled-modules=existing --threads=1 \
    benchmarks/hybrid_annotations_compare.jl "$work" "$work/report"
julia --project="$work/baseline" --startup-file=no --threads=1,1 \
    benchmarks/hybrid_annotations_million.jl baseline "$work"
julia --project=. --startup-file=no --threads=1,1 \
    benchmarks/hybrid_annotations_million.jl auto "$work"
julia --project=. --startup-file=no --threads=1 \
    benchmarks/hybrid_annotations_million.jl compare "$work" "$work/report"
julia --project=. --startup-file=no --threads=1,1 \
    benchmarks/hybrid_annotations_million.jl auto "$work/reverse"
julia --project="$work/baseline" --startup-file=no --threads=1,1 \
    benchmarks/hybrid_annotations_million.jl baseline "$work/reverse"
julia --project=. --startup-file=no --threads=1 \
    benchmarks/hybrid_annotations_million.jl compare "$work/reverse" "$work/report/reverse"
```
