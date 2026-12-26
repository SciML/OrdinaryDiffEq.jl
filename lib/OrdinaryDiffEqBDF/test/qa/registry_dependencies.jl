using Pkg, Test, TOML

# Use OrdinaryDiffEqBDF as an installed package: its sibling packages come from the registry,
# with OrdinaryDiffEqNonlinearSolve at its compat floor. A floor that is not registered yet
# cannot be resolved, so the test is marked as skipped until it is.
const CONSUMER_SCRIPT = """
using OrdinaryDiffEqBDF
decay!(du, u, p, t) = (du .= .-u; nothing)
sol = solve(ODEProblem(decay!, [1.0], (0.0, 1.0)), FBDF(); abstol = 1.0e-8, reltol = 1.0e-8)
SciMLBase.successful_retcode(sol) || error("retcode: ", sol.retcode)
isapprox(sol.u[end][1], exp(-1); rtol = 1.0e-6) || error("endpoint: ", sol.u[end][1])
"""

function latest_registered(names)
    return Pkg.activate(mktempdir()) do
        withenv(() -> Pkg.add(names), "JULIA_PKG_PRECOMPILE_AUTO" => "0")
        Dict(d.name => d.version for d in values(Pkg.dependencies()) if d.name in names)
    end
end

@testset "FBDF with registered dependencies" begin
    bdf = dirname(dirname(@__DIR__))
    project = TOML.parsefile(joinpath(bdf, "Project.toml"))
    siblings = [name for name in keys(project["sources"]) if haskey(project["deps"], name)]
    floors = Dict(name => VersionNumber(project["compat"][name]) for name in siblings)
    latest = latest_registered(siblings)
    unregistered = [name => floors[name] for name in siblings if latest[name] < floors[name]]
    if isempty(unregistered)
        consumer = mktempdir()
        package = joinpath(consumer, "OrdinaryDiffEqBDF")
        mkpath(package)
        cp(joinpath(bdf, "src"), joinpath(package, "src"))
        delete!(project, "sources")
        open(io -> TOML.print(io, project), joinpath(package, "Project.toml"), "w")
        Pkg.activate(consumer) do
            Pkg.develop(; path = package)
            name = "OrdinaryDiffEqNonlinearSolve"
            Pkg.add(; name, version = floors[name])
        end
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$consumer -e $CONSUMER_SCRIPT`
        @test success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => "@:@stdlib"); stdout, stderr))
    else
        @info "Skipped: these compat floors are not registered yet" unregistered
        @test_skip isempty(unregistered)
    end
end
