# Select the extended suite before the regular suite's setup and cleanup.
if get(ENV, "RUN_LONG_TESTS", "false") == "true"
    include("extended/run.jl")
else
    include("regular.jl")
end
