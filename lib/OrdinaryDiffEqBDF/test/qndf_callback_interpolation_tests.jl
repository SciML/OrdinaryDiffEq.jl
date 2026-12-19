using OrdinaryDiffEqBDF, Test

# A ContinuousCallback truncates the step it finds its event in, and the step saved up to
# the event keeps QNDF's backward differences for interpolation. They must describe the
# completed step's polynomial on the truncated step (rebased to its length and endpoint):
# the dense output inside the truncated step is then as accurate as elsewhere.

# u = (sin t, cos t, exp(-t)): smooth, with the event where sin t crosses 0.9
f!(du, u, p, t) = (du[1] = u[2]; du[2] = -u[1]; du[3] = -u[3]; nothing)
f(u, p, t) = [u[2], -u[1], -u[3]]
exact(t) = [sin(t), cos(t), exp(-t)]
condition(u, t, integrator) = u[1] - 0.9
affect!(integrator) = nothing

# The largest error of the dense output inside the steps that end at the event, and
# inside all other steps
function dense_errors(prob, alg, t_event)
    sol = solve(prob, alg; callback = ContinuousCallback(condition, affect!), abstol = 1.0e-10, reltol = 1.0e-10)
    at_event, elsewhere = 0.0, 0.0
    for k in 1:(length(sol.t) - 1)
        a, b = sol.t[k], sol.t[k + 1]
        b > a || continue
        e = maximum(maximum(abs.(sol(τ) .- exact(τ))) for τ in range(a, b, length = 21))
        if abs(b - t_event) < 1.0e-8
            at_event = max(at_event, e)
        else
            elsewhere = max(elsewhere, e)
        end
    end
    return at_event, elsewhere
end

t_event = asin(0.9)
@testset "QNDF dense output in a step truncated by a callback" begin
    for prob in (ODEProblem(f!, [0.0, 1.0, 1.0], (0.0, 2.0)), ODEProblem(f, [0.0, 1.0, 1.0], (0.0, 2.0)))
        for alg in (QNDF(), QBDF(), FBDF())
            at_event, elsewhere = dense_errors(prob, alg, t_event)
            @test at_event > 0              # the event's step was found
            @test at_event < 10 * max(elsewhere, 1.0e-9)
            @test at_event < 1.0e-7
        end
    end
end

@testset "QNDF callback interpolation near the start of a step" begin
    for event in (1.0e-15, 1.0f-3)
        prob = ODEProblem((u, p, t) -> 2t, zero(event), (zero(event), one(event)))
        integrator = init(prob, QNDF(); calck = true)
        (; cache) = integrator
        # Supply exact endpoints and differences for p(t) = t^2 on the completed unit step.
        cache.dtprev = one(event)
        cache.prevorder = cache.order = 2
        cache.D[1] = one(event)
        cache.D[2] = 2 * one(event)
        integrator.u = event^2
        integrator.t = integrator.dt = event
        SciMLBase.reeval_internals_due_to_modification!(integrator)
        @test integrator(event, Val{1}) ≈ 2 * event
    end
end

@testset "QNDF near-start callback interpolation with a shifted state" begin
    event = 2.0^-30
    tspan = (0.0, 1.0)
    for prob in (
            ODEProblem((u, p, t) -> t, 1.0, tspan),
            ODEProblem((u, p, t) -> [t], [1.0], tspan),
            ODEProblem((du, u, p, t) -> (du[1] = t; nothing), [1.0], tspan),
        )
        integrator = init(
            prob, QNDF(kappa = ntuple(_ -> 0.0, 5)); dt = 1.0, adaptive = false,
            save_everystep = false, calck = true, save_end = false
        )
        step!(integrator)
        (; cache, k) = integrator
        # Supply the exact completed-step data for p(t) = 1 + t^2.
        cache.prevorder = 2
        uprev = integrator.uprev
        unit = one.(uprev)
        @test integrator.u == 2 .* unit
        if uprev isa Number
            k[1] = cache.D[1] = 1.0
            k[2] = cache.D[2] = 2.0
        else
            k[1] .= cache.D[1] .= 1.0
            k[2] .= cache.D[2] .= 2.0
        end

        SciMLBase.change_t_via_interpolation!(integrator, event)
        @test integrator.u == unit
        @test integrator(event, Val{1}) ≈ (2 * event) .* unit

        if uprev isa Number
            integrator.u += 0.5
        else
            integrator.u .+= 0.5
        end
        SciMLBase.reeval_internals_due_to_modification!(integrator)
        @test integrator(0.0) == uprev
        @test integrator(event) == 1.5 .* unit
    end
end

# The scalar path (the constant cache with a Number state): u = exp(-t), event at 0.5
@testset "QNDF dense output in a truncated step, scalar state" begin
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 2.0))
    t_half = log(2.0)
    sol = solve(
        prob, QNDF(); callback = ContinuousCallback((u, t, integrator) -> u - 0.5, affect!),
        abstol = 1.0e-10, reltol = 1.0e-10
    )
    k = findfirst(t -> abs(t - t_half) < 1.0e-8, sol.t)
    @test k !== nothing
    a, b = sol.t[k - 1], sol.t[k]
    @test maximum(abs(sol(τ) - exp(-τ)) for τ in range(a, b, length = 21)) < 1.0e-8
end

@testset "QNDF callback interpolation after an order change" begin
    decay(u, p, t) = -u
    decay!(du, u, p, t) = (du .= .-u; nothing)
    tspan = (0.0, 2.0)
    for prob in (
                ODEProblem(decay, 1.0, tspan),
                ODEProblem(decay, [1.0, 2.0], tspan),
                ODEProblem(decay!, [1.0, 2.0], tspan),
            ), (completed_order, next_order) in ((2, 3), (3, 2))
        @testset "$(typeof(prob.u0)), in-place=$(SciMLBase.isinplace(prob)), order $completed_order → $next_order" begin
            integrator = init(
                prob, QNDF(); save_everystep = false, calck = true,
                abstol = 1.0e-10, reltol = 1.0e-10
            )
            step!(integrator)
            while integrator.cache.prevorder != completed_order && integrator.t < 1.0
                step!(integrator)
            end
            @test integrator.cache.prevorder == completed_order

            # Set the controller's next order explicitly to cover both transitions.
            integrator.cache.order = next_order
            completed_dt = integrator.dt
            event = (integrator.tprev + integrator.t) / 2
            midpoint = (integrator.tprev + event) / 2
            value = integrator(midpoint)
            # Measure derivative agreement on the completed step's time scale.
            slope = completed_dt * integrator(midpoint, Val{1})

            SciMLBase.change_t_via_interpolation!(integrator, event)
            @test integrator(midpoint) ≈ value atol = 1.0e-13 rtol = 0
            @test completed_dt * integrator(midpoint, Val{1}) ≈ slope atol = 1.0e-13 rtol = 0
        end
    end
end
