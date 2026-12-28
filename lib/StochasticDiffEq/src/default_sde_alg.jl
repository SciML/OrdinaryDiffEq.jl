# Default algorithm selection for SDEs
# Moved from DifferentialEquations.jl as part of modularization effort

using LinearAlgebra: I
using ADTypes: AutoFiniteDiff

# Helper function to extract alg_hints from keyword arguments
function get_alg_hints(o)
    return :alg_hints ∈ keys(o) ? alg_hints = o[:alg_hints] : alg_hints = Symbol[:auto]
end

function default_algorithm(
        prob::SciMLBase.AbstractSDEProblem{uType, tType, isinplace, ND};
        kwargs...
    ) where {uType, tType, isinplace, ND}
    o = Dict{Symbol, Any}(kwargs)
    alg = SOSRI() # Standard default

    alg_hints = get_alg_hints(o)

    if :commutative ∈ alg_hints
        alg = RKMilCommute()
    end

    is_stiff = :stiff ∈ alg_hints
    is_stratonovich = :stratonovich ∈ alg_hints
    if is_stiff || prob.f.mass_matrix !== I
        alg = ImplicitRKMil(autodiff = AutoFiniteDiff())
    end

    if is_stratonovich
        if is_stiff || prob.f.mass_matrix !== I
            alg = ImplicitRKMil(
                autodiff = AutoFiniteDiff(),
                interpretation = SciMLBase.AlgorithmInterpretation.Stratonovich
            )
        else
            alg = RKMil(interpretation = SciMLBase.AlgorithmInterpretation.Stratonovich)
        end
    end

    if prob.noise_rate_prototype != nothing || prob.noise != nothing
        if is_stratonovich
            if is_stiff || prob.f.mass_matrix !== I
                alg = ImplicitEulerHeun(autodiff = AutoFiniteDiff())
            else
                alg = LambaEulerHeun()
            end
        else
            if is_stiff || prob.f.mass_matrix !== I
                alg = ISSEM(autodiff = AutoFiniteDiff())
            else
                alg = LambaEM()
            end
        end
    end

    if :additive ∈ alg_hints
        if is_stiff || prob.f.mass_matrix !== I
            alg = SKenCarp(autodiff = AutoFiniteDiff())
        else
            alg = SOSRA()
        end
    end

    return alg
end

SciMLBase.supports_solve_rng(::SciMLBase.AbstractSDEProblem, ::Nothing) = true

# The default algorithm is only known at runtime. Reading the function out of a `Ref{Any}`
# stops inference from compiling `__init`/`__solve` for every candidate against the user's
# problem type while, unlike `invokelatest`, keeping the caller's world age.
function SciMLBase.__init(
        prob::SciMLBase.AbstractSDEProblem, ::Nothing, args...; kwargs...
    )
    alg = default_algorithm(prob; kwargs...)
    init_alg = Ref{Any}(SciMLBase.__init)[]
    return init_alg(prob, alg, args...; kwargs...)
end

function SciMLBase.__solve(
        prob::SciMLBase.AbstractSDEProblem, ::Nothing, args...; kwargs...
    )
    alg = default_algorithm(prob; kwargs...)
    solve_alg = Ref{Any}(SciMLBase.__solve)[]
    return solve_alg(prob, alg, args...; kwargs...)
end
