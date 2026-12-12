using Pkg, TOML, Test

function standalone_package(source, dest)
    mkpath(dest)
    project = TOML.parsefile(joinpath(source, "Project.toml"))
    delete!(project, "sources")
    open(io -> TOML.print(io, project), joinpath(dest, "Project.toml"), "w")
    for dir in ("src", "ext")
        isdir(joinpath(source, dir)) && cp(joinpath(source, dir), joinpath(dest, dir))
    end
    return project
end

previous_core, bdf_source, core_source = abspath.(ARGS)
mktempdir() do scratch
    bdf_path = joinpath(scratch, "bdf")
    minimum_core_path = joinpath(scratch, "minimum-core")
    previous_core_path = joinpath(scratch, "previous-core")
    bdf = standalone_package(bdf_source, bdf_path)
    minimum_core = standalone_package(core_source, minimum_core_path)
    previous = standalone_package(previous_core, previous_core_path)
    core_floor = VersionNumber(bdf["compat"]["OrdinaryDiffEqCore"])

    @testset "BDF Core dependency floor" begin
        @test VersionNumber(previous["version"]) < core_floor
        @test VersionNumber(minimum_core["version"]) == core_floor

        Pkg.activate(joinpath(scratch, "incompatible"))
        @test_throws "Unsatisfiable requirements detected for package OrdinaryDiffEqCore" Pkg.develop(
            [
                PackageSpec(path = bdf_path), PackageSpec(path = previous_core_path),
            ]
        )

        env = joinpath(scratch, "compatible")
        Pkg.activate(env)
        Pkg.develop([PackageSpec(path = bdf_path), PackageSpec(path = minimum_core_path)])
        @test Pkg.dependencies()[Base.UUID(minimum_core["uuid"])].version == core_floor
        smoke_test = raw"""
        using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, Test
        prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
            sol = solve(
                prob, QNDF2(); controller = OrdinaryDiffEqCore.PIDController(QNDF2()),
                abstol = 1.0e-10, reltol = 1.0e-7,
            )
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ exp(-1) rtol = 0.002
        println("Standalone PID solve: ", sol.retcode, ", t = ", sol.t[end])
        halve!(u, integrator, p, t) = (u .*= 0.5; nothing)
        limited = solve(
            ODEProblem((du, u, p, t) -> fill!(du, 0.0), [1.0], (0.0, 1.0)), MOOSE234();
            step_limiter = halve!, dt = 1.0, abstol = 1.0e-6, reltol = 1.0e-6,
        )
        @test limited.u[end] == [0.5]
        @test limited(0.5) ≈ [0.75]
        println("Standalone MOOSE234 limiter midpoint: ", only(limited(0.5)))
        """
        run(`$(Base.julia_cmd()) --startup-file=no --project=$env -e $smoke_test`)
    end
end
