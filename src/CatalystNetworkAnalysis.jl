module CatalystNetworkAnalysis

using Catalyst
using PrecompileTools: @compile_workload, @setup_workload

# Algebraic functionality
using Oscar

# Linear programming (for concordance + deficiency)
using JuMP, HiGHS
const M::Float64 = 1.0e4
const ϵ::Float64 = 1.0e-4

using LinearAlgebra
using Graphs
using Combinatorics
using SparseArrays

# Polytope analysis (EFMs)
using MixedSubdivisions, DynamicPolynomials
using Polyhedra
import CDDLib

import SymbolicUtils

include("persistence.jl")
export ispersistent, minimalsiphons, iscritical, isconservative, isconsistent
include("concordance.jl")
export isconcordant
include("deficiencytheory.jl")
export deficiencyonealgorithm
include("steadystates.jl")
export networksummary, SFR
include("concentrationrobustness.jl")
export isconcentrationrobust

include("utils.jl")
include("lp_utils.jl")
include("cycles.jl")
export elementary_flux_modes

include("translated.jl")
export WRDZ_translation

@setup_workload begin
    S_pc = [1 -1; -1 1]
    @compile_workload begin
        has_positive_solution(S_pc)
    end
end

end
