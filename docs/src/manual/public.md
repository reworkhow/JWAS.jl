# Public functions

Documentation for JWAS.jl's public interface. Below are functions available to general users.


## Index

```@index
Pages = ["public.md"]
Modules = [JWAS]
```

## Public Interface

```@docs
build_model
get_pedigree
get_genotypes
prepare_packed_genotypes
set_covariate
set_random
runMCMC
marker_trace_info
each_marker_draw
read_marker_effects
export_marker_effects
outputEBV
outputMCMCsamples
describe
solve
```

```@docs
GWAS
```

## [Packed genotype compatibility](@id JWAS.prepare_streaming_genotypes)

`prepare_streaming_genotypes` is an alias for [`prepare_packed_genotypes`](@ref).
The [genotype storage guide](genotype_storage.md) shows how to reopen
existing files and use the CPU or Apple GPU.
