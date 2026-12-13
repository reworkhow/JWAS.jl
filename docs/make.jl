using Documenter, JWAS

makedocs(
    modules = [JWAS,JWAS.Datasets,JWAS.PedModule],
    doctest=false,
    clean  =true,
#    format = Documenter.HTML(analytics = "UA-90474609-3",
#                             assets = ["assets/favicon.ico"],
#                             canonical="https://docs.juliadiffeq.org/stable/"),
    sitename = "JWAS.jl",
    authors = "Hao Cheng, Rohan Fernando, Dorian Garrick and contributors.",
    pages = Any[
        "Home" => "index.md",
        "Some Theory" => "theory/theory.md",
        "Citing" => "citing/citing.md",
        "Manual" => Any[
            "Get Started" => "manual/getstarted.md",
            "Workflow" => "manual/workflow.md",
            "Saving marker effects in binary" => "manual/binary_marker_effects.md",
            "BayesC and BayesR Comparison" => "manual/bayesc_bayesr_comparison.md",
            "Annotated BayesC" => "manual/annotated_bayesc.md",
            "Multi-Trait Annotated BayesC" => "manual/multitrait_annotated_bayesc.md",
            "Annotated BayesR" => "manual/annotated_bayesr.md",
            "Structural Equation Model (SEM)" => "manual/sem.md",
            "BayesR3 Block Strategy" => "manual/block_bayesc.md",
            "Prototype-to-Production Benchmarking" => "manual/prototype_to_production_benchmarking.md",
            "BayesC Shared Memory" => "manual/bayesc_shared_memory.md",
            "Memory Usage" => "manual/memory_usage.md",
            "Streaming Genotype Walkthrough" => "manual/streaming_genotype_walkthrough.md",
            "Public" => "manual/public.md",
            "Internals" => "manual/internals.md"
            ],
        "Examples" => Any[
            "Examples" => "examples/examples.md"
        ],
        "Frequently Asked Questions" => "FrequentlyAskedQuestions/FrequentlyAskedQuestions.md",

    ],
)

deploydocs(
    repo = "github.com/reworkhow/JWAS.jl.git",
    target = "build",
)
