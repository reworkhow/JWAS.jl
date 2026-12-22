module ExtendedValidation

using DataFrames

const SEEDS = (42611, 59203, 83743, 90149)
const TRAITS = ("y1", "y2")

finite(x) = x isa Real && isfinite(x)
positive(x) = finite(x) && x > 0

function check_keys(label, observed, expected)
    isempty(observed) && error("No $label results were produced")
    allunique(observed) || error("Duplicate $label keys")
    Set(observed) == expected || error("Incomplete or unexpected $label keys")
end

function marker_key(raw)
    id = strip(c -> isspace(c) || c in ('"', '\''), string(raw))
    occursin(r"^[+-]?\d+(?:\.0+)?$", id) ? string(parse(BigInt, first(split(id, '.')))) : String(id)
end

function check_reference(table, backends)
    expected = Set((b, w, scenario, trait, id, q)
        for b in string.(backends), w in (1, 2), scenario in ("complete", "partial", "gaussian"),
            trait in TRAITS, id in ("intercept", "snp1", "2", "snp10"), q in ("mean", "second", "pip")
        if id != "intercept" || q != "pip")
    keys = [(r.backend, r.width, r.scenario, r.Trait, marker_key(r.Marker_ID), r.quantity)
            for r in eachrow(table)]
    check_keys("posterior", keys, expected)
    # Each case must target the same exact posterior across all backends and schedules.
    targets = Dict{NTuple{4,String},Float64}()
    for (key, r) in zip(keys, eachrow(table))
        r.passed === true || error("Posterior comparison failed for $key")
        finite(r.target) && finite(r.estimate) || error("Invalid posterior values for $key")
        get!(targets, key[3:end], r.target) ≈ r.target || error("Inconsistent target for $key")
        if r.quantity == "pip"
            0 <= r.target <= 1 && 0 <= r.estimate <= 1 || error("Invalid inclusion probability for $key")
            if r.scenario == "gaussian"
                r.target == r.estimate == 1 && iszero(r.mcse) === true &&
                    ismissing(r.ess) && ismissing(r.rhat) || error("Invalid fixed inclusion for $key")
                continue
            end
        end
        positive(r.ess) && 400 <= r.ess <= 4 * 4096 && positive(r.rhat) && r.rhat < 1.05 &&
            positive(r.mcse) && abs(r.estimate - r.target) <= 6 * r.mcse ||
            error("Posterior uncertainty or mixing check failed for $key")
    end
    return true
end

function check_panel(chains, diagnostics, backend, width)
    label = "$backend width $width"
    expected = Set((string(backend), width, s) for s in SEEDS)
    check_keys("chain ($label)", collect(zip(chains.backend, chains.width, chains.seed)), expected)
    for r in eachrow(chains)
        isequal((r.chain_length, r.passes, r.burnin, r.saved_draws), (1000 * width, 1000, 200, 800)) ||
            error("Unexpected schedule for $label seed $(r.seed)")
        positive(r.seconds) && positive(r.output_bytes) || error("Invalid resources for $label seed $(r.seed)")
    end
    seconds = sum(chains.seconds)
    expected = Set((string(backend), width, t, q) for t in TRAITS, q in ("active_snps", "score_584"))
    keys = [(r.backend, r.width, r.trait, r.quantity) for r in eachrow(diagnostics)]
    check_keys("mixing ($label)", keys, expected)
    for (key, r) in zip(keys, eachrow(diagnostics))
        finite(r.estimate) && positive(r.mcse) && positive(r.ess) && 100 <= r.ess <= sum(chains.saved_draws) &&
            positive(r.rhat) && r.rhat < 1.1 || error("Invalid estimate or poor mixing for $key")
        positive(r.peak_rss_bytes) && positive(r.total_seconds) && r.total_seconds ≈ seconds &&
            positive(r.ess_per_hour) && r.ess_per_hour ≈ 3600 * r.ess / seconds ||
            error("Inconsistent resource or throughput measurements for $key")
    end
    return true
end

end
