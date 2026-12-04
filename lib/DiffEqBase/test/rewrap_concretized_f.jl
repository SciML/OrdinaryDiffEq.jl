using DiffEqBase, SciMLBase, ForwardDiff, Test
import FunctionWrappersWrappers

struct ChunkedForwardDiffAlgorithm{CS} <: SciMLBase.AbstractODEAlgorithm end
SciMLBase.forwarddiffs_model(::ChunkedForwardDiffAlgorithm) = true
SciMLBase.forwarddiff_chunksize(::ChunkedForwardDiffAlgorithm{CS}) where {CS} = Val(CS)

struct NonForwardDiffAlgorithm <: SciMLBase.AbstractODEAlgorithm end

function decay!(du, u, p, t)
    du .= -p[1] .* u
    return nothing
end

concretize(prob, alg) = DiffEqBase.get_concrete_problem(prob, true; alg)

const DualTag = ForwardDiff.Tag{DiffEqBase.OrdinaryDiffEqTag, Float64}

# Calls `f` with the chunk-`CS` duals of a ForwardDiff Jacobian and returns the result.
function call_with_duals(prob, ::Val{CS}) where {CS}
    seeds = ntuple(i -> ntuple(j -> Float64(i == j), CS), CS)
    u = [ForwardDiff.Dual{DualTag}(prob.u0[i], seeds[i]...) for i in 1:CS]
    du = similar(u)
    t = first(prob.tspan)
    @test typeof((du, u, prob.p, t)) in FunctionWrappersWrappers.wrapped_signatures(prob.f.f)
    prob.f(du, u, prob.p, t)
    return du
end

@testset "a concretized f is rewrapped when its signatures do not cover the algorithm" begin
    for spec in (SciMLBase.AutoSpecialize, SciMLBase.AutoDespecialize)
        prob = ODEProblem{true, spec}(decay!, [1.0, 2.0, 3.0], (0.0, 1.0), [0.5])
        chunk3 = ChunkedForwardDiffAlgorithm{3}()
        fresh3 = concretize(prob, chunk3)

        for first_alg in (ChunkedForwardDiffAlgorithm{1}(), NonForwardDiffAlgorithm())
            @testset "$(nameof(spec)) after $(nameof(typeof(first_alg)))" begin
                first = concretize(prob, first_alg)
                @test first.f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper
                if first_alg isa NonForwardDiffAlgorithm
                    plain = typeof((first.u0, first.u0, first.p, first.tspan[1]))
                    @test FunctionWrappersWrappers.wrapped_signatures(first.f.f) == (plain,)
                end

                again = concretize(first, chunk3)
                @test typeof(again.f) === typeof(fresh3.f)
                @test again.f.f !== first.f.f
                du = call_with_duals(again, Val(3))
                @test ForwardDiff.value.(du) == [-0.5, -1.0, -1.5]
                @test ForwardDiff.partials.(du) == [
                    ForwardDiff.Partials((-0.5, 0.0, 0.0)),
                    ForwardDiff.Partials((0.0, -0.5, 0.0)),
                    ForwardDiff.Partials((0.0, 0.0, -0.5)),
                ]
            end
        end

        @test concretize(fresh3, chunk3).f.f === fresh3.f.f
        @test concretize(fresh3, NonForwardDiffAlgorithm()).f.f === fresh3.f.f
    end
end

@testset "rewrapping preserves AutoSpecialize inference" begin
    prob = ODEProblem{true, SciMLBase.AutoSpecialize}(decay!, [1.0, 2.0, 3.0], (0.0, 1.0), [0.5])
    chunk1 = ChunkedForwardDiffAlgorithm{1}()
    first = concretize(prob, chunk1)

    @testset "reuse" begin
        reused = @inferred concretize(first, chunk1)
        @test reused.f.f === first.f.f
    end
    @testset "rebuild" begin
        rebuilt = @inferred concretize(first, ChunkedForwardDiffAlgorithm{3}())
        @test rebuilt.f.f !== first.f.f
    end
end

@testset "a concretized f keeps its wrapper for a view of the state" begin
    prob = ODEProblem{true, SciMLBase.AutoDespecialize}(
        decay!, [1.0, 2.0, 3.0], (0.0, 1.0), [0.5]
    )
    first = concretize(prob, ChunkedForwardDiffAlgorithm{1}())
    u0_view = view(prob.u0, :)
    remade = remake(first; u0 = u0_view)

    for alg in (ChunkedForwardDiffAlgorithm{3}(), NonForwardDiffAlgorithm())
        @testset "$(typeof(alg))" begin
            again = concretize(remade, alg)
            @test again.u0 === u0_view
            @test again.f.f === first.f.f
            @test again.p isa SciMLBase.DespecializedParameters
            du = similar(u0_view)
            again.f(du, again.u0, again.p, 0.0)
            @test du == [-0.5, -1.0, -1.5]
        end
    end
end
