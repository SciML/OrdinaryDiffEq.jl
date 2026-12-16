# Trajectories solved on several threads share `p`, so the reverse passes of their
# `solve_up` rules all add to the same shadow. The array is long so that the additions of
# different threads overlap.
using DiffEqBase, OrdinaryDiffEqTsit5, SciMLSensitivity, Test
using Enzyme: Enzyme

@test Threads.nthreads() > 1

f!(du, u, p, t) = (du[1] = sum(p) * u[1]; nothing)
trajectory(p) = sum(
    Array(solve(ODEProblem(f!, [1.0], (0.0, 1.0), p), Tsit5(); dt = 0.5, adaptive = false))
)
function threaded_loss(p, n)
    out = zeros(n)
    Threads.@threads for i in 1:n
        out[i] = trajectory(p)
    end
    return sum(out)
end

p = fill(1.0e-6, 10^6)
mode = Enzyme.set_runtime_activity(Enzyme.Reverse)
single = Enzyme.gradient(mode, trajectory, p)[1]
n = 64
for _ in 1:5
    g = Enzyme.gradient(mode, threaded_loss, p, Enzyme.Const(n))[1]
    @test maximum(abs, g .- n .* single) < 1.0e-8
end
