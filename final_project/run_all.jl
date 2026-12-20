# run_all.jl: every figure and table of the write-up, from scratch, into output/.

using Pkg: Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()
ENV["GKSwstype"] = "100"                 # write figures without opening windows
using LinearAlgebra, SparseArrays, Statistics, Printf, Plots

for name in (
    "model",
    "household",
    "aggregation",
    "equilibrium",
    "perturbation",
    "reiter",
    "diagnostics",
    "figures",
    "experiments",
)
    include(joinpath(@__DIR__, "src", name * ".jl"))
end

using Plots.PlotMeasures: mm
default(;
    left_margin=10mm,
    right_margin=5mm,
    bottom_margin=8mm,
    top_margin=5mm,
    guidefontsize=9,
    tickfontsize=8,
    titlefontsize=11,
    legendfontsize=8,
)

const OUT = joinpath(@__DIR__, "output")

function main()
    t_start = time()
    mkpath(joinpath(OUT, "figures"))
    mkpath(joinpath(OUT, "tables"))
    rm(joinpath(OUT, "log.txt"); force=true) # avoid a stale completion message
    par = EconomicParameters()
    mpar = NumericalParameters(; crit_pol=1e-12, crit_dist=1e-13)
    T_irf = 60                         # annual observations, impact included
    shock_Z, shock_m = 0.01, 0.01       # 1% log-TFP; 1 pp mandate (local linear responses)

    println("\n1. STATIONARY ECONOMY AND HOUSEHOLD HETEROGENEITY")
    calibration_table(par, mpar, OUT)
    base = solve_baseline(par, mpar, OUT)
    econ = stationary_economics(base, par, mpar, OUT)

    println("\n2. STATIONARY NUMERICAL ACCURACY")
    rows = stationary_checks(base.r, base.agg, base.ss, par, mpar, base.gri)
    report_checks(rows, OUT, "stationary_checks")
    numbers = econ.numbers
    append!(numbers, aiyagari_validation(base, par, mpar, OUT))
    ee = euler_validation(base, par, OUT)
    append!(numbers, ee.numbers)
    sensitivity_validation(base, par, mpar, ee.a99, OUT)
    refined = solve_refined(base, par, mpar, OUT)
    append!(numbers, refined.nums)

    println("\n3. AGGREGATE AND DISTRIBUTIONAL DYNAMICS AND VALIDATION")
    append!(numbers, run_dynamics(base, refined, econ, par, mpar, T_irf, shock_Z, shock_m, OUT))

    # All results are deterministic. No Monte Carlo seeds are required.
    push!(numbers, ("ShockTFP", 100*shock_Z, "%.2f"), ("ShockMandate", 100*shock_m, "%.2f"))
    runtime = time()-t_start
    push!(numbers, ("TotalRuntime", runtime, "%.1f"))
    numbers_file(numbers, table_path(OUT, "numbers"))
    report = @sprintf(
        "All baseline checks completed.\nTotal runtime (excluding environment setup): %.1f s\nJulia %s\n",
        runtime,
        VERSION
    )
    write(joinpath(OUT, "log.txt"), report)
    println(report)
    return nothing
end

main()
