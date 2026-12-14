using OrdinaryDiffEqCore
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF, OrdinaryDiffEqFIRK, OrdinaryDiffEqTsit5
using LinearAlgebra, Logging, SparseArrays, Test
using OrdinaryDiffEqCore: DEVerbosity, NoInit, ode_determine_initdt
import OrdinaryDiffEqCore.SciMLLogging as SciMLLogging
using SciMLOperators: MatrixOperator, ScalarOperator, AbstractSciMLOperator
using Unitful

struct NonInvertibleMassMatrixOp <: AbstractSciMLOperator{Float64} end
Base.size(::NonInvertibleMassMatrixOp) = (2, 2)
Base.size(::NonInvertibleMassMatrixOp, d::Int) = d <= 2 ? 2 : 1

@testset "Issue #5248 reproducer (IIP & OOP)" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    f(u, p, t) = -u
    M = Matrix(2.0I, 2, 2)
    u0 = [1.0, 1.0]

    without_M = ODEProblem((u, p, t) -> -u / 2, u0, (0.0, 1.0))
    ref_dt = init(without_M, Rodas5P()).dt

    for fun in (f!, f)
        with_M = ODEProblem(ODEFunction(fun; mass_matrix = M), u0, (0.0, 1.0))
        dt = init(with_M, Rodas5P()).dt
        @test dt != 1.0e-6
        @test dt ≈ ref_dt rtol = 1.0e-12
    end
end

@testset "Invertible mass matrices across solvers (IIP & OOP)" begin
    u0 = [1.0, 2.0]
    u0_3 = [1.0, 2.0, 0.5]
    M_tri = [2.0 1.0; 0.0 3.0]
    M_full = [-2.0 1.0 4.0; 4.0 -2.0 1.0; 2.0 1.0 3.0]
    M_diag = Diagonal([2.0, 3.0])
    M_sparse = sparse([2.0 1.0; 0.0 3.0])
    M_unif = 2.0 * I
    M_scalar_op = ScalarOperator(2.0)
    M_mat_op = MatrixOperator(copy(M_tri))

    cases = [
        ("Upper triangular", M_tri, u0),
        ("Full dense", M_full, u0_3),
        ("Diagonal", M_diag, u0),
        ("SparseMatrixCSC", M_sparse, u0),
        ("UniformScaling", M_unif, u0),
        ("ScalarOperator", M_scalar_op, u0),
        ("MatrixOperator", M_mat_op, u0),
    ]

    for alg in (Rodas5P(), FBDF(), RadauIIA5())
        @testset "$(typeof(alg).name.name) - $label" for (label, M, state0) in cases
            M_solve = M isa MatrixOperator ? M.A : M isa ScalarOperator ? convert(Number, M) : M
            f_iip!(du, u, p, t) = (@. du = -u - 0.1 * t; nothing)
            f_oop(u, p, t) = @. -u - 0.1 * t
            f_ref(u, p, t) = M_solve \ (@. -u - 0.1 * t)

            ref_dt = init(ODEProblem(f_ref, state0, (0.0, 1.0)), alg).dt

            for fun in (f_iip!, f_oop)
                prob = ODEProblem(ODEFunction(fun; mass_matrix = M), state0, (0.0, 1.0))
                dt = init(prob, alg).dt
                @test dt != 1.0e-6
                @test dt ≈ ref_dt rtol = 1.0e-12
            end
        end
    end

    @testset "Scalar OOP with UniformScaling and ScalarOperator" begin
        prob_unif = ODEProblem(ODEFunction((u, p, t) -> -u - 0.1 * t; mass_matrix = 2.0 * I), 1.0, (0.0, 1.0))
        prob_unif_ref = ODEProblem((u, p, t) -> (-u - 0.1 * t) / 2.0, 1.0, (0.0, 1.0))
        @test init(prob_unif, Rodas5P()).dt ≈ init(prob_unif_ref, Rodas5P()).dt rtol = 1.0e-12

        # Exercise scalar OOP ScalarOperator directly via ode_determine_initdt
        prob_op = ODEProblem(ODEFunction((u, p, t) -> -u - 0.1 * t; mass_matrix = ScalarOperator(2.5)), 1.0, (0.0, 1.0))
        prob_op_ref = ODEProblem((u, p, t) -> (-u - 0.1 * t) / 2.5, 1.0, (0.0, 1.0))
        integ_ref = init(prob_op_ref, Tsit5())
        dt_op = ode_determine_initdt(
            1.0, 0.0, 1.0, 1.0, integ_ref.opts.abstol, integ_ref.opts.reltol,
            integ_ref.opts.internalnorm, prob_op, integ_ref
        )
        @test dt_op ≈ integ_ref.dt rtol = 1.0e-12
    end
end

@testset "Time-varying operator mass matrices" begin
    u0 = [1.0, 1.0]
    f_tv!(du, u, p, t) = (@. du = -u - t; nothing)
    f_tv(u, p, t) = @. -u - t

    # Time-varying ScalarOperator
    mm_scalar_tv = ScalarOperator(2.0; update_func = (a, u, p, t) -> 2.0 + t)
    ref_scalar = ODEProblem((u, p, t) -> (@. (-u - t) / (2.0 + t)), u0, (0.0, 1.0))
    ref_scalar_dt = init(ref_scalar, Rodas5P()).dt
    for fun in (f_tv!, f_tv)
        prob = ODEProblem(ODEFunction(fun; mass_matrix = mm_scalar_tv), u0, (0.0, 1.0))
        @test init(prob, Rodas5P()).dt ≈ ref_scalar_dt rtol = 1.0e-12
    end

    # Time-varying MatrixOperator with out-of-place update_func
    mm_mat_oop = MatrixOperator(
        [2.0 0.0; 0.0 4.0];
        update_func = (A, u, p, t) -> [2.0 + t 0.5 * t; 0.0 4.0 + 2.0 * t]
    )
    ref_mat = ODEProblem(
        (u, p, t) -> [2.0 + t 0.5 * t; 0.0 4.0 + 2.0 * t] \ (@. -u - t),
        u0, (0.0, 1.0)
    )
    ref_mat_dt = init(ref_mat, Rodas5P()).dt
    for fun in (f_tv!, f_tv)
        prob = ODEProblem(ODEFunction(fun; mass_matrix = mm_mat_oop), u0, (0.0, 1.0))
        @test init(prob, Rodas5P()).dt ≈ ref_mat_dt rtol = 1.0e-12
    end

    # Time-varying MatrixOperator with in-place update_func! only must restore (u0, p, t)
    A_init = [2.0 0.0; 0.0 4.0]
    mm_mat_iip = MatrixOperator(
        copy(A_init);
        update_func! = (A, u, p, t) -> (
            A[1, 1] = 2.0 + t;
            A[1, 2] = 0.5 * t;
            A[2, 1] = 0.0;
            A[2, 2] = 4.0 + 2.0 * t;
            nothing
        )
    )
    for fun in (f_tv!, f_tv)
        prob = ODEProblem(ODEFunction(fun; mass_matrix = mm_mat_iip), u0, (0.0, 1.0))
        dt = init(prob, Rodas5P()).dt
        @test dt ≈ ref_mat_dt rtol = 1.0e-12
        @test mm_mat_iip.A == A_init
    end
end

@testset "Matrix-shaped state" begin
    u0_mat = [1.0 2.0; 3.0 4.0]
    M_diag = Diagonal([2.0, 3.0, 4.0, 5.0])
    M_dense = [2.0 0.5 0.0 0.0; 0.0 3.0 0.0 0.0; 0.0 0.0 4.0 0.5; 0.0 0.0 0.0 5.0]
    f_mat!(du, u, p, t) = (du .= -u; nothing)
    f_mat(u, p, t) = -u

    for M in (M_diag, M_dense)
        prob_ref = ODEProblem((u, p, t) -> reshape(M \ vec(-u), size(u)), u0_mat, (0.0, 1.0))
        ref_dt = init(prob_ref, Rodas5P()).dt
        for fun in (f_mat!, f_mat)
            prob = ODEProblem(ODEFunction(fun; mass_matrix = M), u0_mat, (0.0, 1.0))
            @test init(prob, Rodas5P()).dt ≈ ref_dt rtol = 1.0e-12
        end
    end
end

@testset "Reversed timespan" begin
    M_inv = [2.0 1.0; 0.0 3.0]
    M_sing = [1.0 1.0; 1.0 1.0]
    u0 = [1.0, 2.0]
    f_rev!(du, u, p, t) = (du .= -u; nothing)
    f_rev(u, p, t) = -u

    ref_dt = init(ODEProblem((u, p, t) -> M_inv \ (-u), u0, (1.0, 0.0)), Rodas5P()).dt
    @test ref_dt < 0

    for fun in (f_rev!, f_rev)
        prob_inv = ODEProblem(ODEFunction(fun; mass_matrix = M_inv), u0, (1.0, 0.0))
        @test init(prob_inv, Rodas5P()).dt ≈ ref_dt rtol = 1.0e-12

        prob_sing = ODEProblem(ODEFunction(fun; mass_matrix = M_sing), u0, (1.0, 0.0))
        @test init(prob_sing, Rodas5P(); initializealg = NoInit()).dt == -1.0e-6
    end
end

@testset "Singular and failing mass matrices fall back to smalldt" begin
    u0 = [1.0, 1.0]
    f_s!(du, u, p, t) = (du .= -u; nothing)
    f_s(u, p, t) = -u
    warn_verbose = DEVerbosity(near_singular = SciMLLogging.WarnLevel())

    # Invertible mass matrix must NOT emit :near_singular
    prob_inv = ODEProblem(ODEFunction(f_s!; mass_matrix = [2.0 0.0; 0.0 3.0]), u0, (0.0, 1.0))
    @test_logs min_level = Logging.Warn init(prob_inv, Rodas5P(); verbose = warn_verbose)

    # Consistent singular-mass-matrix problems go through isdae = true -> smalldt
    for M in (Diagonal([1.0, 0.0]), [1.0 1.0; 1.0 1.0], 0.0 * I)
        for fun in (f_s!, f_s)
            prob = ODEProblem(ODEFunction(fun; mass_matrix = M), u0, (0.0, 1.0))
            dt = init(prob, Rodas5P(); initializealg = NoInit(), verbose = warn_verbose).dt
            @test dt == 1.0e-6
        end
    end

    # Time-varying MatrixOperator that is invertible at t0 = 0.0 but singular at t + dt0
    mm_becomes_singular = MatrixOperator(
        [2.0 0.0; 0.0 2.0];
        update_func = (A, u, p, t) -> iszero(t) ? [2.0 0.0; 0.0 2.0] : [1.0 1.0; 1.0 1.0]
    )
    for fun in (f_s!, f_s)
        prob = ODEProblem(ODEFunction(fun; mass_matrix = mm_becomes_singular), u0, (0.0, 1.0))
        dt = @test_logs (:warn, r"Mass matrix appears singular") init(
            prob, Rodas5P(); initializealg = NoInit(), verbose = warn_verbose
        ).dt
        @test dt == 1.0e-6
    end

    # Direct ode_determine_initdt tests with non-invertible/singular operators (isdae = false path)
    integ = init(prob_inv, Rodas5P(); verbose = warn_verbose)
    for M_fail in (
            ScalarOperator(0.0),
            NonInvertibleMassMatrixOp(),
            Diagonal([1.0, 0.0]),
            [1.0 1.0; 1.0 1.0],
            0.0 * I,
        )
        for fun in (f_s!, f_s)
            prob_fail = ODEProblem(ODEFunction(fun; mass_matrix = M_fail), u0, (0.0, 1.0))
            dt = @test_logs (:warn, r"Mass matrix appears singular") ode_determine_initdt(
                u0, 0.0, 1.0, 1.0, integ.opts.abstol, integ.opts.reltol,
                integ.opts.internalnorm, prob_fail, integ
            )
            @test dt == 1.0e-6
        end
    end
end

@testset "Float32, Int mass matrix, and Unitful" begin
    u0_32 = Float32[1.0, 2.0]
    f32!(du, u, p, t) = (du .= -u; nothing)
    f32(u, p, t) = -u

    for M in (Float32[2.0 1.0; 0.0 3.0], Diagonal([2, 2]))
        prob_ref = ODEProblem((u, p, t) -> Float32.(M \ (-u)), u0_32, (0.0f0, 1.0f0))
        ref_dt = init(prob_ref, Rodas5P()).dt
        for fun in (f32!, f32)
            prob = ODEProblem(ODEFunction(fun; mass_matrix = M), u0_32, (0.0f0, 1.0f0))
            dt = init(prob, Rodas5P()).dt
            @test dt isa Float32
            @test dt ≈ ref_dt rtol = 1.0f-5
        end
    end

    # Exercise Unitful state with invertible mass matrix via ode_determine_initdt
    u0_u = [1.0u"m", 2.0u"m"]
    M_u = [2.0 0.0; 0.0 4.0]
    fu!(du, u, p, t) = (du .= -u ./ 1.0u"s"; nothing)
    fu(u, p, t) = -u ./ 1.0u"s"
    prob_u_iip_ref = ODEProblem((du, u, p, t) -> (du .= M_u \ (-u ./ 1.0u"s"); nothing), u0_u, (0.0u"s", 1.0u"s"))
    prob_u_oop_ref = ODEProblem((u, p, t) -> M_u \ (-u ./ 1.0u"s"), u0_u, (0.0u"s", 1.0u"s"))
    integ_u_iip_ref = init(prob_u_iip_ref, Tsit5())
    integ_u_oop_ref = init(prob_u_oop_ref, Tsit5())
    for (fun, integ_ref) in ((fu!, integ_u_iip_ref), (fu, integ_u_oop_ref))
        prob_u = ODEProblem(ODEFunction(fun; mass_matrix = M_u), u0_u, (0.0u"s", 1.0u"s"))
        dt_u = ode_determine_initdt(
            u0_u, 0.0u"s", 1.0, 1.0u"s", integ_ref.opts.abstol, integ_ref.opts.reltol,
            integ_ref.opts.internalnorm, prob_u, integ_ref
        )
        @test dt_u ≈ integ_ref.dt rtol = 1.0e-12
    end
end
