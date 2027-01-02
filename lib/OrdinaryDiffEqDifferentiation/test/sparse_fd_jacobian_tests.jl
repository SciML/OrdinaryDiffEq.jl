using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqCore, OrdinaryDiffEqRosenbrock
using ADTypes: AutoFiniteDiff
using SparseArrays, Test
import DifferentiationInterface as DI

# The sparse finite-difference Jacobian takes its colour count for `stats.nf` from
# the cached preparation, so `calc_J!` no longer recomputes a colouring. Julia < 1.12
# still reports a constant 48 bytes when measured at testset scope (3 KB at N = 30
# before this change, growing with N), hence the small bound.
# Forward differences count the real `f` calls exactly; central differences have
# always reported 2 * colours (FiniteDiff makes one extra base evaluation).
const N = 30
const NCALLS = Ref(0)
function diffusion!(du, u, p, t)
    NCALLS[] += 1
    for i in 1:N
        du[i] = (i > 1 ? u[i - 1] : 0.0) - 2u[i] + (i < N ? u[i + 1] : 0.0)
    end
    return nothing
end
tridiag = spdiagm(-1 => ones(N - 1), 0 => ones(N), 1 => ones(N - 1))
prob = ODEProblem(
    ODEFunction(diffusion!; jac_prototype = tridiag), [sin(pi * i / N) for i in 1:N], (0.0, 1.0)
)

@testset "fdtype = $fdtype" for (fdtype, ncalls) in
    ((Val(:forward), 4), (Val(:central), 6))
    integ = init(prob, Rodas5P(autodiff = AutoFiniteDiff(fdtype = fdtype)); save_everystep = false)
    step!(integ)
    cache = integ.cache
    OrdinaryDiffEqDifferentiation.calc_J!(cache.J, integ, cache)
    nf0, calls0 = integ.stats.nf, NCALLS[]
    OrdinaryDiffEqDifferentiation.calc_J!(cache.J, integ, cache)
    @test integ.stats.nf - nf0 == ncalls
    fdtype == Val(:forward) && @test NCALLS[] - calls0 == ncalls
    @test (@allocated OrdinaryDiffEqDifferentiation.calc_J!(cache.J, integ, cache)) <= 128
end

# `jacobian!` is a developer hook: a caller may wrap the DI preparation in its own
# type. A plain wrapper has no `ncolors` method; a `SparseJacobianPrep` subtype has
# DI's, which reads a `coloring_result` field that a wrapper may lack, leave `nothing`
# or leave unset.
struct WrappedPrep{P}
    prep::P
end
struct SubtypedPrep{SIG, P} <: DI.SparseJacobianPrep{SIG}
    prep::P
end
SubtypedPrep(prep::DI.SparseJacobianPrep{SIG}) where {SIG} = SubtypedPrep{SIG, typeof(prep)}(prep)
struct UncoloredPrep{SIG, P} <: DI.SparseJacobianPrep{SIG}
    prep::P
    coloring_result::Nothing
end
UncoloredPrep(prep::DI.SparseJacobianPrep{SIG}) where {SIG} =
    UncoloredPrep{SIG, typeof(prep)}(prep, nothing)
struct UnsetPrep{SIG, P} <: DI.SparseJacobianPrep{SIG}
    prep::P
    coloring_result::Any
    UnsetPrep{SIG, P}(prep) where {SIG, P} = new{SIG, P}(prep)
end
UnsetPrep(prep::DI.SparseJacobianPrep{SIG}) where {SIG} = UnsetPrep{SIG, typeof(prep)}(prep)
const Wrappers = Union{WrappedPrep, SubtypedPrep, UncoloredPrep, UnsetPrep}
function DI.jacobian!(f!::F, y, J, config::Wrappers, backend, x) where {F}
    return DI.jacobian!(f!, y, J, config.prep, backend, x)
end

@testset "wrapped preparation: $Wrapper" for Wrapper in
    (WrappedPrep, SubtypedPrep, UncoloredPrep, UnsetPrep)
    integ = init(prob, Rodas5P(autodiff = AutoFiniteDiff(fdtype = Val(:forward))); save_everystep = false)
    step!(integ)
    cache = integ.cache
    prep = OrdinaryDiffEqDifferentiation.sparse_jacobian_prep(cache.jac_config[1])
    wrapped = (Wrapper(prep), Wrapper(prep))
    wrapped_jacobian!() = OrdinaryDiffEqDifferentiation.jacobian!(
        cache.J, cache.uf, integ.uprev, cache.du1, integ, wrapped
    )
    wrapped_jacobian!()
    nf0, calls0 = integ.stats.nf, NCALLS[]
    wrapped_jacobian!()
    @test integ.stats.nf - nf0 == 4
    @test NCALLS[] - calls0 == 4
end
