using Pkg, Test, TOML

@testset "Declared dependency minima" begin
    lib_dir = joinpath(@__DIR__, "..", "..", "lib")
    for (package, dependencies) in (
            ("ImplicitDiscreteSolve", ("NonlinearSolveBase", "SymbolicIndexingInterface")),
            ("OrdinaryDiffEqIMEXMultistep", ("OrdinaryDiffEqDifferentiation", "OrdinaryDiffEqNonlinearSolve")),
        )
        @testset "$package" begin
            project = TOML.parsefile(joinpath(lib_dir, package, "Project.toml"))
            # Resolve against registered sibling releases.
            delete!(project, "sources")
            compat = project["compat"]
            for dep in ("SciMLBase", "DiffEqBase", "OrdinaryDiffEqCore", dependencies...)
                compat[dep] = "=$(VersionNumber(compat[dep]))"
            end

            mktempdir() do dir
                open(io -> TOML.print(io, project), joinpath(dir, "Project.toml"), "w")
                active_project = Base.active_project()
                try
                    Pkg.activate(dir; io = devnull)
                    Pkg.resolve(; io = devnull)
                    @test isfile(joinpath(dir, "Manifest.toml"))
                finally
                    Pkg.activate(dirname(active_project); io = devnull)
                end
            end
        end
    end
end
