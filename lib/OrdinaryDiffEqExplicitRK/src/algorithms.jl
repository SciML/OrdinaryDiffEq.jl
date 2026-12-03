"""
    constructDormandPrince()

Constructs the tableau object for the Dormand-Prince Order 4/5 method.
"""
function constructDormandPrince(::Type{T} = Float64, ::Type{T_time} = T) where {T, T_time}
    A = [
        0 0 0 0 0 0 0
        1 // 5 0 0 0 0 0 0
        3 // 40 9 // 40 0 0 0 0 0
        44 // 45 -56 // 15 32 // 9 0 0 0 0
        19372 // 6561 -25360 // 2187 64448 // 6561 -212 // 729 0 0 0
        9017 // 3168 -355 // 33 46732 // 5247 49 // 176 -5103 // 18656 0 0
        35 // 384 0 500 // 1113 125 // 192 -2187 // 6784 11 // 84 0
    ]
    c = [0; 1 // 5; 3 // 10; 4 // 5; 8 // 9; 1; 1]
    α = [35 // 384; 0; 500 // 1113; 125 // 192; -2187 // 6784; 11 // 84; 0]
    αEEst = [
        5179 // 57600,
        0,
        7571 // 16695,
        393 // 640,
        -92097 // 339200,
        187 // 2100,
        1 // 40,
    ]
    A = map(T, A)
    α = map(T, α)
    αEEst = map(T, αEEst)
    c = map(T_time, c)
    return (
        DiffEqBase.ExplicitRKTableau(
            A, c, α, 5; αEEst, adaptiveorder = 4,
            fsal = true, stability_size = 3.3066
        )
    )
end

# ============================================================================
# Tsit5 Interpolation Coefficients in Matrix Form
# ============================================================================

"""
    construct_tsit5_interp_matrix(::Type{T}) where {T <: Union{Float32, Float64}}

Constructs the interpolation coefficient matrix for Tsit5 method.
The matrix B_interp has dimensions (7, 5) where:
- Row i contains coefficients for stage i's interpolation polynomial
- Column j contains coefficients for Θ^(j-1) term
"""
function construct_tsit5_interp_matrix(::Type{T}) where {T <: Union{Float32, Float64}}
    r11 = convert(T, 1.0)
    r12 = convert(T, -2.763706197274826)
    r13 = convert(T, 2.9132554618219126)
    r14 = convert(T, -1.0530884977290216)

    r22 = convert(T, 0.13169999999999998)
    r23 = convert(T, -0.2234)
    r24 = convert(T, 0.1017)

    r32 = convert(T, 3.9302962368947516)
    r33 = convert(T, -5.941033872131505)
    r34 = convert(T, 2.490627285651253)

    r42 = convert(T, -12.411077166933676)
    r43 = convert(T, 30.33818863028232)
    r44 = convert(T, -16.548102889244902)

    r52 = convert(T, 37.50931341651104)
    r53 = convert(T, -88.1789048947664)
    r54 = convert(T, 47.37952196281928)

    r62 = convert(T, -27.896526289197286)
    r63 = convert(T, 65.09189467479366)
    r64 = convert(T, -34.87065786149661)

    r72 = convert(T, 1.5)
    r73 = convert(T, -4.0)
    r74 = convert(T, 2.5)

    B_interp = zeros(T, 7, 5)
    B_interp[1, :] = [0, r11, r12, r13, r14]
    B_interp[2, :] = [0, 0, r22, r23, r24]
    B_interp[3, :] = [0, 0, r32, r33, r34]
    B_interp[4, :] = [0, 0, r42, r43, r44]
    B_interp[5, :] = [0, 0, r52, r53, r54]
    B_interp[6, :] = [0, 0, r62, r63, r64]
    B_interp[7, :] = [0, 0, r72, r73, r74]

    return B_interp
end

construct_tsit5_interp_matrix() = construct_tsit5_interp_matrix(Float64)

"""
    construct_tsit5_interp_matrix(::Type{T}) where {T}

High-precision version for BigFloat and other arbitrary-precision types.
"""
function construct_tsit5_interp_matrix(::Type{T}) where {T}
    r11 = convert(T, big"0.999999999999999974283372471559910888475488471328")
    r12 = convert(T, big"-2.763706197274825911336735930481400260916070804192")
    r13 = convert(T, big"2.91325546182191274375068099306808")
    r14 = convert(T, -1.0530884977290216)

    r22 = convert(T, big"0.13169999999999999727")
    r23 = convert(T, big"-0.22339999999999999818")
    r24 = convert(T, 0.1017)

    r32 = convert(T, big"3.93029623689475152850687446709813398")
    r33 = convert(T, big"-5.94103387213150473470249202589458001")
    r34 = convert(T, big"2.490627285651252793")

    r42 = convert(T, big"-12.411077166933676983734381540685453484102414134010752")
    r43 = convert(T, big"30.3381886302823215981729903691836576")
    r44 = convert(T, big"-16.54810288924490272")

    r52 = convert(T, big"37.50931341651103919496903965334519631242339792120440212")
    r53 = convert(T, big"-88.1789048947664011014276693541209817")
    r54 = convert(T, big"47.37952196281928122")

    r62 = convert(T, big"-27.896526289197287805948263144598643896")
    r63 = convert(T, big"65.09189467479367152629021928716553658")
    r64 = convert(T, big"-34.87065786149660974")

    r72 = convert(T, 1.5)
    r73 = convert(T, -4.0)
    r74 = convert(T, 2.5)

    B_interp = zeros(T, 7, 5)
    B_interp[1, :] = [0, r11, r12, r13, r14]
    B_interp[2, :] = [0, 0, r22, r23, r24]
    B_interp[3, :] = [0, 0, r32, r33, r34]
    B_interp[4, :] = [0, 0, r42, r43, r44]
    B_interp[5, :] = [0, 0, r52, r53, r54]
    B_interp[6, :] = [0, 0, r62, r63, r64]
    B_interp[7, :] = [0, 0, r72, r73, r74]

    return B_interp
end

"""
    constructTsit5ExplicitRK(::Type{T}) where {T <: Union{Float32, Float64}}

Constructs the Tsitouras 5/4 method in ExplicitRK tableau format with compiled float coefficients.
"""
function constructTsit5ExplicitRK(::Type{T}) where {T <: Union{Float32, Float64}}
    A = [
        0.0        0.0         0.0         0.0          0.0          0.0       0.0
        0.161      0.0         0.0         0.0          0.0          0.0       0.0
        -0.008480655492356989  0.335480655492357  0.0  0.0  0.0  0.0  0.0
        2.8971530571054935   -6.359448489975075   4.3622954328695815  0.0  0.0  0.0  0.0
        5.325864828439257   -11.748883564062828   7.4955393428898365  -0.09249506636175525  0.0  0.0  0.0
        5.86145544294642    -12.92096931784711    8.159367898576159   -0.071584973281401   -0.028269050394068383  0.0  0.0
        0.09646076681806523   0.01  0.4798896504144996  1.379008574103742  -3.290069515436081  2.324710524099774  0.0
    ]

    c = [0.0, 0.161, 0.327, 0.9, 0.9800255409045097, 1.0, 1.0]

    # The solution is advanced with the 5th-order weights b, which equal the last row of
    # `A` (FSAL). `btilde = b̂ - b`, where b̂ are the 4th-order embedded weights.
    α = A[7, :]

    btilde = [
        -0.0017800110522257714, -0.0008164344596567469, 0.007880878010261995,
        -0.1447110071732629, 0.5823571654525552, -0.45808210592918697,
        0.015151515151515152,
    ]

    αEEst = α .+ btilde

    A = map(T, A)
    α = map(T, α)
    αEEst = map(T, αEEst)
    c = map(T, c)
    B_interp = construct_tsit5_interp_matrix(T)

    return DiffEqBase.ExplicitRKTableau(
        A, c, α, 5;
        αEEst,
        adaptiveorder = 4,
        fsal = true,
        stability_size = 2.9,
        B_interp
    )
end

constructTsit5ExplicitRK() = constructTsit5ExplicitRK(Float64)

# Exact value of a decimal literal such as "-.848e-2", as a `Rational{BigInt}`.
function exact_decimal(s::AbstractString)
    mantissa, exponent = occursin('e', s) ? split(s, 'e') : (s, "0")
    whole, fraction = occursin('.', mantissa) ? split(mantissa, '.') : (mantissa, "")
    return parse(BigInt, whole * fraction) // big(10)^length(fraction) *
        (big(10) // 1)^parse(Int, exponent)
end

"""
    constructTsit5ExplicitRK(::Type{T}, ::Type{T_time}) where {T, T_time}

High-precision version for BigFloat and other arbitrary-precision types.
Second type parameter controls the time coefficient type (`c`).
"""
function constructTsit5ExplicitRK(::Type{T}, ::Type{T_time} = T) where {T, T_time}
    # Same coefficients as the generic `Tsit5ConstantCacheActual` in OrdinaryDiffEqTsit5,
    # kept as exact rationals and converted to `T` at the end, so that the row sums of `A`
    # match `c` to the precision of `T`.
    A = zeros(Rational{BigInt}, 7, 7)
    A[2, 1] = 161 // 1000
    A[3, 1] = exact_decimal("-.8480655492356988544426874250230774675121177393430391537369234245294192976164141156943e-2")
    A[3, 2] = exact_decimal(".3354806554923569885444268742502307746751211773934303915373692342452941929761641411569")
    A[4, 1] = exact_decimal("2.897153057105493432130432594192938764924887287701866490314866693455023795137503079289")
    A[4, 2] = exact_decimal("-6.359448489975074843148159912383825625952700647415626703305928850207288721235210244366")
    A[4, 3] = exact_decimal("4.362295432869581411017727318190886861027813359713760212991062156752264926097707165077")
    A[5, 1] = exact_decimal("5.325864828439256604428877920840511317836476253097040101202360397727981648835607691791")
    A[5, 2] = exact_decimal("-11.74888356406282787774717033978577296188744178259862899288666928009020615663593781589")
    A[5, 3] = exact_decimal("7.495539342889836208304604784564358155658679161518186721010132816213648793440552049753")
    A[5, 4] = exact_decimal("-.9249506636175524925650207933207191611349983406029535244034750452930469056411389539635e-1")
    A[6, 1] = exact_decimal("5.861455442946420028659251486982647890394337666164814434818157239052507339770711679748")
    A[6, 2] = exact_decimal("-12.92096931784710929170611868178335939541780751955743459166312250439928519268343184452")
    A[6, 3] = exact_decimal("8.159367898576158643180400794539253485181918321135053305748355423955009222648673734986")
    A[6, 4] = exact_decimal("-.7158497328140099722453054252582973869127213147363544882721139659546372402303777878835e-1")
    A[6, 5] = exact_decimal("-.2826905039406838290900305721271224146717633626879770007617876201276764571291579142206e-1")
    A[7, 1] = exact_decimal(".9646076681806522951816731316512876333711995238157997181903319145764851595234062815396e-1")
    A[7, 2] = 1 // 100
    A[7, 3] = exact_decimal(".4798896504144995747752495322905965199130404621990332488332634944254542060153074523509")
    A[7, 4] = exact_decimal("1.379008574103741893192274821856872770756462643091360525934940067397245698027561293331")
    A[7, 5] = exact_decimal("-3.290069515436080679901047585711363850115683290894936158531296799594813811049925401677")
    A[7, 6] = exact_decimal("2.324710524099773982415355918398765796109060233222962411944060046314465391054716027841")

    c = [
        0; 161 // 1000; 327 // 1000; 9 // 10;
        exact_decimal(".9800255409045096857298102862870245954942137979563024768854764293221195950761080302604");
        1; 1
    ]

    # 5th-order weights b = last row of `A` (FSAL); `btilde = b̂ - b`.
    α = A[7, :]

    btilde = [
        exact_decimal("-1.780011052225771443378550607539534775944678804333659557637450799792588061629796e-03"),
        exact_decimal("-8.164344596567469032236360633546862401862537590159047610940604670770447527463931e-04"),
        exact_decimal("7.880878010261996010314727672526304238628733777103128603258129604952959142646516e-03"),
        exact_decimal("-1.44711007173262907537165147972635116720922712343167677619514233896760819649515e-01"),
        exact_decimal("5.823571654525552250199376106520421794260781239567387797673045438803694038950012e-01"),
        exact_decimal("-4.580821059291869466616365188325542974428047279788398179474684434732070620889539e-01"),
        1 // 66,
    ]

    # b̂ = b + btilde, summed exactly on the coefficients.
    αEEst = α .+ btilde

    A = map(T, A)
    α = map(T, α)
    αEEst = map(T, αEEst)
    c = map(T_time, c)
    B_interp = construct_tsit5_interp_matrix(T)

    return DiffEqBase.ExplicitRKTableau(
        A, c, α, 5;
        αEEst,
        adaptiveorder = 4,
        fsal = true,
        stability_size = 2.9,
        B_interp
    )
end

"""
    ODE_DEFAULT_TABLEAU

Sets the default tableau for the ODE solver. Currently Dormand-Prince 4/5.
"""
const ODE_DEFAULT_TABLEAU = constructDormandPrince()

@doc raw"""
    ExplicitRK(; tableau = ODE_DEFAULT_TABLEAU)

A generic explicit Runge-Kutta method that allows you to define a custom tableau.
The default tableau is Dormand-Prince 4/5. This solver is primarily for research
purposes or when you need a specific tableau not already implemented.

# Parameters
- `tableau`: A `DiffEqBase.ExplicitRKTableau` object defining the Runge-Kutta tableau.

For most applications, prefer the named methods like `DP5()`, `Tsit5()`, etc.
"""
Base.@kwdef struct ExplicitRK{TabType, StageLimiter, StepLimiter} <:
    OrdinaryDiffEqAdaptiveAlgorithm
    tableau::TabType = ODE_DEFAULT_TABLEAU
    stage_limiter!::StageLimiter = trivial_limiter!
    step_limiter!::StepLimiter = trivial_limiter!
end
function ExplicitRK(tableau)
    return ExplicitRK(tableau, trivial_limiter!, trivial_limiter!)
end

@truncate_stacktrace ExplicitRK

OrdinaryDiffEqCore.has_stage_limiter(::ExplicitRK) = true
