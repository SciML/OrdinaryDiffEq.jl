using OrdinaryDiffEq, Test

f(u, p, t) = u
prob = ODEProblem(f, 1.0, (0.0, 100eps(1.0)))
dt = 4.7eps(1.0)
cond(u, p, t) = u - exp(70eps(1.0))

c = Ref(0)
function affect!(integrator)
    c[] += 1
    return
end
cb = ContinuousCallback(cond, affect!)
@info "Event Repeat Test 1"
sol = solve(prob, Tsit5(); adaptive = false, callback = cb, dt, save_everystep = false)
@test c[] == 1

function condition_v(out, u, t, integrator)
    out[1] = u - exp(50eps(1.0))
    out[2] = u - exp(60eps(1.0))
    out[3] = u - exp(70eps(1.0))
    out[4] = u - exp(80eps(1.0))
    out[5] = u - exp(90eps(1.0))
    return
end

c1 = Ref(0)
c2 = Ref(0)
c3 = Ref(0)
c4 = Ref(0)
c5 = Ref(0)

function affect_v!(integrator, events)
    for (idx, dir) in enumerate(events)
        iszero(dir) && continue
        if idx == 1
            c1[] += 1
        elseif idx == 2
            c2[] += 1
        elseif idx == 3
            c3[] += 1
        elseif idx == 4
            c4[] += 1
        elseif idx == 5
            c5[] += 1
        end
    end
    return
end

cb = VectorContinuousCallback(condition_v, affect_v!, 5)
@info "Event Repeat Test 2"
sol = solve(prob, Tsit5(); adaptive = false, callback = cb, dt, save_everystep = false)

@test c1[] == 1
@test c2[] == 1
@test c3[] == 1
@test c4[] == 1
@test c5[] == 1

@testset "Scaled simultaneous VectorContinuousCallback crossings (#5497)" begin
    line_rhs!(du, u, p, t) = (du[1] = 1.0; nothing)
    ball_rhs!(du, u, p, t) = (du[1] = u[2]; du[2] = -9.8; nothing)
    note_affect!(integrator, events) = nothing
    bounce_affect!(integrator, events) = (integrator.u[2] *= -0.8; nothing)

    for s in (10, 100)
        events = Ref(0)
        cond_line!(out, u, t, integrator) = (out .= (1, s) .* (u[1] - 0.5); nothing)
        cb_line = VectorContinuousCallback(cond_line!, (integ, k) -> (events[] += 1; note_affect!(integ, k)), 2)
        sol_line = solve(ODEProblem(line_rhs!, [0.0], (0.0, 1.0)), Tsit5(); callback = cb_line, maxiters = 10_000)
        @test SciMLBase.successful_retcode(sol_line)
        @test events[] == 1

        events[] = 0
        cond_ball!(out, u, t, integrator) = (out .= (1, s) .* u[1]; nothing)
        cb_ball = VectorContinuousCallback(
            cond_ball!, (integ, k) -> (events[] += 1; bounce_affect!(integ, k)), 2;
            rootfind = SciMLBase.RightRootFind
        )
        sol_ball = solve(ODEProblem(ball_rhs!, [1.0, 0.0], (0.0, 3.2)), Tsit5(); callback = cb_ball, maxiters = 10_000)
        @test SciMLBase.successful_retcode(sol_ball)
        @test events[] == 7
        @test sol_ball.u[end][1] > 0.0
    end
end
