using Test
import OrdinaryDiffEqTaylorSeries as TS

@testset "Joint polynomial kernels respect the requested Jacobian layout" begin
    # The shift has a k-th coefficient Jacobian on subdiagonal k, scaled by 1/k!.
    function shift!(du, u, p, t)
        du[1] = zero(u[1])
        for i in 2:length(u)
            du[i] = u[i - 1]
        end
        return nothing
    end
    n = 8
    u = collect(1.0:n)
    weights = ((0.0, 1.0, 1.0, 1.0),)
    specs = (
        (coefficient_sets = weights, coefficient_jacobians = 1),
        (coefficient_sets = weights, coefficient_jacobians = 3),
    )
    args = (shift!, Val(true), nothing, specs, n)
    accept(n, l, u) = true
    reject(n, l, u) = false
    dense = TS.build_polynomial_bundles(args...)
    @test dense isa Tuple && length(dense) == 2
    narrow, band = TS.build_polynomial_bundles(args..., accept)
    @test band == (3, 0)
    @test first(TS.build_polynomial_bundles(args..., accept)) === narrow
    @test TS.build_polynomial_bundles(args...) === dense
    fallback, layout = TS.build_polynomial_bundles(args..., reject)
    @test layout === nothing
    @test fallback === dense
    # A new key forces the rejected policy to build the dense kernel itself.
    uncached = (shift!, Val(true), (), specs, n)
    rejected, layout = TS.build_polynomial_bundles(uncached..., reject)
    @test layout === nothing
    @test TS.build_polynomial_bundles(uncached...) === rejected
    for (idx, degree) in enumerate((1, 3))
        full = fill(NaN, n, n, degree)
        compact = fill(NaN, 4, n, degree)
        a, b = similar(u), similar(u)
        dense[idx](a, full, u, 0.0, 0.1)
        narrow[idx](b, compact, u, 0.0, 0.1)
        @test a == b
        restored = fill(NaN, size(full))
        rejected[idx](b, restored, u, 0.0, 0.1)
        @test restored == full
        @test a == b
        @test all(isfinite, compact)
        for k in 1:degree, j in 1:n, i in 1:n
            expected = i == j + k ? 1 / factorial(k) : 0.0
            @test full[i, j, k] ≈ expected
            if 0 <= i - j <= 3
                @test compact[1 + i - j, j, k] ≈ expected
            end
        end
    end
end

@testset "Concurrent polynomial requests share a complete kernel" begin
    calls = Threads.Atomic{Int}(0)
    function counted!(du, u, p, t)
        Threads.atomic_add!(calls, 1)
        du .= p .* u
        return nothing
    end
    specs = ((coefficient_sets = ((0.0, 1.0),), coefficient_jacobians = 1),)
    jobs = map(1:8) do _
        Threads.@spawn TS.build_polynomial_bundles(counted!, Val(true), -2.0, specs, 3)
    end
    results = fetch.(jobs)
    @test calls[] == 1
    @test all(r -> r === first(results), results)
    out = zeros(3)
    jac = zeros(3, 3, 1)
    only(first(results))(out, jac, ones(3), 0.0, 0.25)
    @test out == fill(-0.5, 3)
    @test all(jac[i, j, 1] == (i == j ? -2.0 : 0.0) for i in 1:3, j in 1:3)
end
