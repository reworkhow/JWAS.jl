
![JWAS](assets/JWAS.png)

JWAS is a Julia software platform for analyses of univariate and multivariate Bayesian mixed effects models. These models support
routine single-trait and multi-trait genomic prediction and genome-wide association studies using complete and incomplete
genomic data workflows. JWAS provides Bayesian whole-genome methods including shrinkage estimation, variable selection, annotation-aware
marker priors, and dense or packed genotype storage. The features of JWAS include:

* Univariate (single-trait) analysis
* Multivariate (multi-trait) analysis  
* No limitations on fixed effects (e.g., herd, year, age, sex)
* Random effects other than markers (e.g., litter, pen)                                  
* Random effects using pedigree information
  - Additive genetic effects
  - Maternal effects
* Random permanent environmental effects  
* Correlated residuals		
* Correlated random effects
* Unknown (or known) variance components
* Use of genomic information
  - Complete genomic data                                      		
  - Incomplete genomic data (single-step)
  - Dense genotype matrices
  - [Packed genotypes on CPU or Apple GPU](manual/genotype_storage.md) for large marker panels
  - Exact fast-block sampling with `fast_blocks`
  - Approximate independent block sampling with `independent_blocks=true`
* Bayesian whole-genome marker models
  - BayesA, BayesB, BayesC, and BayesR workflows
  - Annotated BayesC and Annotated BayesR
  - Dense and packed two-trait Annotated BayesC


## Supporting and Citing

We hope the friendly user interface and fast computing speed of JWAS will provide power and convenience for users in both industry
and academia to analyze large datasets. Further, as a well-documented open-source software tool, we hope JWAS will also be used by a
group of active community members, who will contribute to the source code and help maintain the project. Junior scientists can
understand and learn the methodologies for whole-genome analyses by using JWAS and reading the tutorials and source code.

If you would like to help support JWAS, please star the repository on the upper right corner
[here](https://github.com/reworkhow/JWAS.jl) as such statistic will help to demonstrate the
active involvement of the community. If you use JWAS for your research, teaching, or other activities,
we would be grateful if you could cite our work following [Citing](@ref).


## The trouble, the error and the new feature

If you have trouble using JWAS, want new features or find errors in JWAS, please post it in our [discussion group](https://groups.io/g/qtlrocks), [open an issue](https://github.com/reworkhow/JWAS.jl/issues), or contact <qtlcheng@ucdavis.edu>.

## Tutorials

### Theory
```@contents
Pages = [
  "theory/theory.md"
]
Depth = 3
```

### Manual
```@contents
Pages = [
  "manual/getstarted.md",
  "manual/workflow.md",
  "manual/genotype_storage.md",
  "manual/streaming_genotype_backend.md",
  "manual/streaming_genotype_walkthrough.md",
  "manual/large_genotype_data_streaming.md",
  "manual/binary_marker_effects.md",
  "manual/bayesc_bayesr_comparison.md",
  "manual/annotated_bayesc.md",
  "manual/multitrait_annotated_bayesc.md",
  "manual/annotated_bayesr.md",
  "manual/block_bayesc.md",
  "manual/prototype_to_production_benchmarking.md",
  "manual/memory_usage.md",
  "manual/public.md",
  "manual/internals.md",
]
Depth = 3
```

### Examples
```@contents
Pages = [
  "examples/examples.md"
]
Depth = 2
```
