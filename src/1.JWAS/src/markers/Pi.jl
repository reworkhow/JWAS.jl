################################################################################
#
# Sample parameter for the indicator variable : π
#
################################################################################
#single-trait
function samplePi(nEffects::Number, nTotal::Number)
    return rand(Beta(nTotal-nEffects+1, nEffects+1))
end

function samplePi(delta::AbstractVector{<:Integer}, nclasses::Integer)
    class_counts = zeros(Float64, nclasses)
    for klass in delta
        class_counts[klass] += 1.0
    end
    return rand(Dirichlet(class_counts .+ 1.0))
end

#multi-trait
function sample_bayesr_joint_pi(deltaArray, rng::AbstractRNG=Random.default_rng())
    length(deltaArray) == 2 || throw(ArgumentError("Joint BayesR Pi requires two traits."))
    first_trait, second_trait = deltaArray
    # One observation per marker, even if a fast block visited it multiple times.
    # The unit Dirichlet prior allows initially empty classes to acquire mass.
    concentration = ones(Float64, length(ANNOTATED_BAYESR_MT_STATES))
    for j in eachindex(first_trait, second_trait)
        state = (first_trait[j], second_trait[j])
        concentration[annotated_bayesr_mt_state_index(state)] += 1
    end
    return rand(rng, Dirichlet(concentration))
end

function samplePi(deltaArray::Union{Array{Array{Float64,1},1},Array{Array{Float32,1},1}},BigPi)
  temp = deltaArray[1]
  ntraits = size(deltaArray,1)
  for traiti = 2:ntraits
    temp = [temp deltaArray[traiti]]
  end

  iloci = 1
  nLoci_array=zeros(length(BigPi))
  for i in keys(BigPi) #assume order of key won't change
    temp2 = broadcast(-,temp,i')
    nLoci =  sum(mean(abs.(temp2),dims=2).==0.0)
    nLoci_array[iloci] = nLoci +1
    iloci = iloci +1
  end
  tempPi = rand(Dirichlet(nLoci_array))

  iloci = 1
  for i in keys(BigPi)
    BigPi[i] = tempPi[iloci]
    iloci = iloci +1
  end
end
