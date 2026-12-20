# Numerical experiments and output, called by the single launch file.
# All computation uses the same source functions as the verified exploration.

table_path(out, name) = joinpath(out, "tables", name * ".tex")
figure_path(out, name) = joinpath(out, "figures", name * ".pdf")
function report_checks(rows, out, name)
    return table_file(
        ["Diagnostic", "Error", "Tolerance"],
        [(r.name, r.error, r.tolerance) for r in rows],
        ("%s", "%.3e", "%.1e"),
        table_path(out, name),
    )
end

function numerical_settings(mpar; kwargs...)
    base = (;
        na=mpar.na,
        nz=mpar.nz,
        amax=mpar.amax,
        crit_pol=mpar.crit_pol,
        crit_dist=mpar.crit_dist,
        crit_r=mpar.crit_r,
        crit_market=mpar.crit_market,
        maxiter=mpar.maxiter,
    )
    return NumericalParameters(; merge(base, (; kwargs...))...)
end

# Stationary supply curve also brackets the equilibrium, as in the exploration.
function solve_baseline(par, mpar, out)
    eco = inelastic_demand_economy(par, mpar)
    r_grid = collect(range(0.01, 0.035; length=26))
    supply, demand = zeros(length(r_grid)), zeros(length(r_grid))
    warm = nothing
    trial = numerical_settings(mpar; crit_pol=1e-10, crit_dist=1e-12)
    for (i, r) in enumerate(r_grid)
        warm = aggregate(r, eco.income(r), par, trial, eco.gri; warm=warm)
        supply[i], demand[i] = warm.A, eco.demand(r)
    end
    excess = supply-demand
    k = findfirst(i -> excess[i] <= 0 <= excess[i + 1], 1:(length(r_grid) - 1))
    @assert k !== nothing "No equilibrium bracket found."
    lo, hi = r_grid[k], r_grid[k + 1]
    t_eq = @elapsed begin
        r, agg, it = stationary_equilibrium(eco, par, mpar, lo, hi)
    end
    ss = stationary_prices(r, par)
    @printf("Stationary equilibrium: r = %.9f%%, %d bisection steps, %.3f s\n", 100*r, it, t_eq)
    return (; r, agg, ss, gri=eco.gri, lo, hi, it, t_eq)
end

function stationary_economics(base, par, mpar, out)
    r, agg, ss, gri = base.r, base.agg, base.ss, base.gri
    C = sum(agg.lam .* agg.C)
    MPC = mpc_policy(agg.C, r, gri)
    @assert minimum(MPC) >= -1e-10 && maximum(MPC) <= 1+1e-10
    groups = wealth_groups(agg.lam, gri)
    @assert all(abs(sum(g)-0.2)<1e-12 for g in groups)
    @assert maximum(abs, reduce(+, groups)-agg.lam ./ sum(agg.lam)) < 1e-12
    a = [sum(g .* gri.a)/sum(g) for g in groups]
    y = [ss.yd*sum(g .* gri.z')/sum(g) for g in groups]
    c = [sum(g .* agg.C)/sum(g) for g in groups]
    mpc = [sum(g .* MPC)/sum(g) for g in groups]
    wealth_share = [sum(g .* gri.a)/(agg.A/sum(agg.lam)) for g in groups]
    _, _, gini = lorenz_curve(agg.lam, gri)
    MPC_agg = sum(agg.lam .* MPC)/sum(agg.lam)
    exposure = sum(agg.lam .* gri.a .* MPC)
    MPC_wealth = exposure/agg.A
    @assert abs(sum(wealth_share)-1) < 1e-10
    @assert abs(dot(sum.(groups), mpc)-MPC_agg) < 1e-10
    lower = agg.G .<= gri.a[1]+1e-10
    zero_mass, constrained = sum(agg.lam[1, :]), sum(agg.lam[lower])

    rows = [
        ("Interest rate (\\%)", 100*r, "%.4f"),
        ("Capital", ss.K, "%.4f"),
        ("Output", ss.Y, "%.4f"),
        ("Investment", ss.I, "%.4f"),
        ("Consumption", C, "%.4f"),
        ("Wage", ss.w, "%.4f"),
        ("Household wealth", agg.A, "%.4f"),
        ("Capital price", ss.Q, "%.4f"),
        ("Bond price", ss.q, "%.4f"),
        ("Capital share (\\%)", 100*ss.ω, "%.2f"),
        ("Government debt (face value)", ss.B, "%.4f"),
        ("Taxes", ss.T, "%.4f"),
        ("Disposable income per efficiency unit", ss.yd, "%.4f"),
        ("Capital/output", ss.K/ss.Y, "%.4f"),
        ("Investment/output (\\%)", 100*ss.I/ss.Y, "%.2f"),
        ("Market debt/output (\\%)", 100*ss.q*ss.B/ss.Y, "%.2f"),
        ("Wealth Gini", gini, "%.4f"),
        ("Zero-asset households (\\%)", 100*zero_mass, "%.4f"),
        ("Borrowing-constrained households (\\%)", 100*constrained, "%.4f"),
        ("Average MPC", MPC_agg, "%.4f"),
        ("Wealth-weighted MPC", MPC_wealth, "%.4f"),
    ]
    equilibrium_table(rows, table_path(out, "equilibrium"))
    table_file(
        ["Quintile", "Assets", "Labour inc.", "Disp. inc.", "Cons.", "MPC", "Wealth (\\%)"],
        [("Q$k", a[k], ss.w*y[k]/ss.yd, y[k], c[k], mpc[k], 100*wealth_share[k]) for k in eachindex(groups)],
        ("%s", "%.4f", "%.4f", "%.4f", "%.4f", "%.4f", "%.2f"),
        table_path(out, "wealth_quintiles"),
    )
    policy_figure(agg, gri, figure_path(out, "policies"))
    wealth_figure(agg.lam, gri, figure_path(out, "wealth"))
    mpc_figure(MPC, gri, figure_path(out, "mpc"))

    numbers = [
        ("rstar", 100*r, "%.4f"),
        ("Kstar", ss.K, "%.4f"),
        ("Ystar", ss.Y, "%.4f"),
        ("Cstar", C, "%.4f"),
        ("Astar", agg.A, "%.4f"),
        ("Bstar", ss.B, "%.4f"),
        ("Tstar", ss.T, "%.4f"),
        ("qstar", ss.q, "%.4f"),
        ("Gini", gini, "%.4f"),
        ("ZeroMass", 100*zero_mass, "%.2f"),
        ("ConstrainedMass", 100*constrained, "%.2f"),
        ("AverageMPC", MPC_agg, "%.4f"),
        ("WealthMPC", MPC_wealth, "%.4f"),
        ("WealthExposure", exposure, "%.4f"),
        ("PoorMPC", 100*mpc[1], "%.2f"),
        ("RichMPC", 100*mpc[end], "%.2f"),
        ("RichWealthShare", 100*wealth_share[end], "%.2f"),
        ("BisectionSteps", base.it, "%d"),
        ("BaselineTime", base.t_eq, "%.3f"),
    ]
    return (; MPC, groups, c, numbers)
end

function calibration_table(par, mpar, out)
    rows = [
        (raw"Risk aversion $\gamma$", par.γ, "%.2f"),
        (raw"Discount factor $\beta$", par.β, "%.2f"),
        (raw"Income persistence $\rho$", par.ρ, "%.2f"),
        (raw"Income innovation s.d. $\sigma_\varepsilon$", par.sig_eps, "%.2f"),
        (raw"Capital share $\alpha$", par.α, "%.2f"),
        (raw"Depreciation $\delta$", par.δ, "%.2f"),
        (raw"Target capital share $\bar\omega$", par.ωbar, "%.2f"),
        (raw"Adjustment cost $\eta$", par.η, "%.2f"),
        (raw"TFP persistence $\rho_Z$", par.ρ_Z, "%.2f"),
        (raw"Mandate persistence $\rho_m$", par.ρ_m, "%.2f"),
    ]
    equilibrium_table(rows, table_path(out, "calibration"))
    return table_file(
        ["Setting", "Value"],
        [
            ("Asset grid points", mpar.na),
            ("Income states", mpar.nz),
            ("Lower asset bound", 0),
            ("Upper asset bound", mpar.amax),
            ("Policy tolerance", tex_entry(mpar.crit_pol, "%.1e")),
            ("Distribution tolerance", tex_entry(mpar.crit_dist, "%.1e")),
            ("Market tolerance", tex_entry(mpar.crit_market, "%.1e")),
            ("Interest rate bracket tolerance", tex_entry(mpar.crit_r, "%.1e")),
            ("Maximum iterations", mpar.maxiter),
        ],
        ("%s", "%.0f"),
        table_path(out, "numerical_parameters"),
    )
end

# Accuracy block 1: stationary equilibrium and Aiyagari limiting case.
function aiyagari_validation(base, par, mpar, out)
    eco = aiyagari_economy(par, mpar)
    r, agg, _ = stationary_equilibrium(eco, par, mpar, 0.02, 0.035)
    K, C = agg.A, sum(agg.lam .* agg.C)
    Y = output(K, par, eco.gri)
    p = EconomicParameters(;
        γ=par.γ,
        β=par.β,
        ρ=par.ρ,
        sig_eps=par.sig_eps,
        α=par.α,
        δ=par.δ,
        ωbar=0.999999,
        η=par.η,
        κ=par.κ,
        ρ_Z=par.ρ_Z,
        ρ_m=par.ρ_m,
        Zbar=par.Zbar,
        mbar=par.mbar,
    )
    ec = inelastic_demand_economy(p, mpar)
    rl, aggl, _ = stationary_equilibrium(ec, p, mpar, 0.02, 0.035)
    sl = stationary_prices(rl, p)
    Cl = sum(aggl.lam .* aggl.C)
    @assert abs(rl-r)<1e-6
    @assert abs(sl.K-K)/K<1e-5
    @assert abs(Cl-C)/C<1e-5
    ss = base.ss
    table_file(
        ["Statistic", "Aiyagari", "Limit", "Baseline"],
        [
            ("Interest rate (\\%)", 100*r, 100*rl, 100*base.r),
            ("Capital", K, sl.K, ss.K),
            ("Output", Y, sl.Y, ss.Y),
            ("Consumption", C, Cl, sum(base.agg.lam .* base.agg.C)),
            ("Household wealth", agg.A, aggl.A, base.agg.A),
            ("Government debt", 0.0, sl.B, ss.B),
            ("Taxes", 0.0, sl.T, ss.T),
        ],
        ("%s", "%.6f", "%.6f", "%.6f"),
        table_path(out, "aiyagari_limit"),
    )
    return [
        ("rAiyagari", 100*r, "%.4f"),
        ("KAiyagari", K, "%.4f"),
        ("InterestRateIncrease", 10000*(base.r-r), "%.2f"),
    ]
end

# Accuracy block 2: original and dense Euler evaluation, including peak locations.
function euler_validation(base, par, out)
    agg, gri, ss, r = base.agg, base.gri, base.ss, base.r
    mass = vec(sum(agg.lam; dims=2))
    a99 = gri.a[searchsortedfirst(cumsum(mass ./ sum(mass)), 0.99)]
    e = euler_accuracy(agg.C, r, ss.yd, par, gri)
    full, window = euler_summary(e, gri), euler_summary(e, gri; amax=a99)
    selections = [("Full grid", last(gri.a), full), ("99\\% window", a99, window)]
    table_file(
        ["Evaluation", raw"$a_{\mathrm{max}}$", "Mean", "Max", "Mean log10", "Peak assets", "Income state"],
        [
            (name, upper, s.mean_error, s.max_error, s.mean_log_error, s.peak_a, s.peak_income) for
            (name, upper, s) in selections
        ],
        ("%s", "%.3f", "%.3e", "%.3e", "%.3f", "%.4f", "%d"),
        table_path(out, "euler_errors"),
    )
    rows = []
    for m in eachindex(gri.z)
        ids = findall(e.interior[:, m])
        isempty(ids) && continue
        errors = abs.(e.E[ids, m])
        push!(rows, (string(m), gri.z[m], mean(errors), maximum(errors), gri.a[ids[argmax(errors)]]))
    end
    table_file(
        ["State", "Efficiency", "Mean error", "Max error", "Peak assets"],
        rows,
        ("%s", "%.4f", "%.3e", "%.3e", "%.4f"),
        table_path(out, "euler_by_income"),
    )
    weighted = sum(agg.lam[e.interior] .* abs.(e.E[e.interior]))/sum(agg.lam[e.interior])
    table_file(
        ["Diagnostic", "Value"],
        [
            ("Mass-weighted mean Euler error (interior)", weighted),
            ("Mass choosing upper grid bound", sum(agg.lam[e.upper])),
            ("Mass at maximum asset point", sum(agg.lam[end, :])),
            ("Mass above 90\\% of maximum assets", sum(mass[gri.a .>= 0.9 * last(gri.a)])),
        ],
        ("%s", "%.3e"),
        table_path(out, "euler_weighted_and_bounds"),
    )
    euler_figure(e, gri, a99, figure_path(out, "euler_errors"))
    numbers = [
        ("EulerWindow", a99, "%.3f"),
        ("EulerMean", full.mean_error, "%.3e"),
        ("EulerMax", full.max_error, "%.3e"),
        ("EulerMeanWindow", window.mean_error, "%.3e"),
        ("EulerMaxWindow", window.max_error, "%.3e"),
        ("EulerPeakAssets", full.peak_a, "%.4f"),
        ("EulerPeakIncome", full.peak_income, "%d"),
        ("EulerWeighted", weighted, "%.3e"),
    ]
    return (; a99, full, window, numbers)
end

# Accuracy block 3: one change at a time; combined refinement for dynamic validation.
function sensitivity_validation(base, par, mpar, a99, out)
    settings = [
        ("Baseline", mpar),
        ("Coarse assets", numerical_settings(mpar; na=100)),
        ("Fine assets", numerical_settings(mpar; na=400)),
        ("Larger bound", numerical_settings(mpar; amax=200.0)),
        ("Combined refinement", numerical_settings(mpar; na=400, amax=200.0)),
        ("More income states", numerical_settings(mpar; nz=11)),
        ("Looser policy", numerical_settings(mpar; crit_pol=100*mpar.crit_pol)),
        ("Tighter policy", numerical_settings(mpar; crit_pol=0.1*mpar.crit_pol)),
        ("Looser distribution", numerical_settings(mpar; crit_dist=100*mpar.crit_dist)),
        ("Tighter distribution", numerical_settings(mpar; crit_dist=0.1*mpar.crit_dist)),
    ]
    accuracy_case(par, mpar, base.r, a99)       # warm up before timing
    specs, accuracy, efficiency, upper = [], [], [], []
    for (name, mp) in settings
        println("Stationary sensitivity: ", name)
        push!(specs, (name, mp.na, mp.nz, mp.amax, mp.crit_pol, mp.crit_dist))
        local res
        try
            res = accuracy_case(par, mp, base.r, a99)
        catch err
            # This deliberately looser setting failed in the verified exploration.
            msg = sprint(showerror, err)
            if name=="Looser distribution" && occursin("without market clearing", msg)
                println("Expected tolerance experiment failure: ", msg)
                match_res = match(r"Residual: ([0-9.eE+\-]+)", msg)
                residual = match_res===nothing ? missing : parse(Float64, match_res.captures[1])
                push!(
                    accuracy, (name, missing, missing, missing, missing, missing, missing, residual, "Failed")
                )
                push!(
                    efficiency,
                    (name, missing, missing, missing, missing, missing, missing, missing, missing, missing),
                )
                push!(upper, (name, missing))
                continue
            end
            rethrow()
        end
        push!(
            accuracy,
            (name, 100*res.r, res.K, res.C, res.ee_mean, res.ee_max, res.ee_max_full, res.market_error, "OK"),
        )
        push!(
            efficiency,
            (
                name,
                res.it_pol,
                res.it_dist,
                res.it_eq,
                res.t_pol,
                res.t_dist,
                1000*res.t_pol/res.it_pol,
                1000*res.t_dist/res.it_dist,
                res.t_eq,
                res.t_Q,
            ),
        )
        push!(upper, (name, res.mass_top))
    end
    labels = Dict(
        "Baseline" => raw"Baseline ($N_a=200,\ N_z=7,\ a_{\max}=100$)",
        "Coarse assets" => raw"Coarse assets ($N_a=100$)",
        "Fine assets" => raw"Fine assets ($N_a=400$)",
        "Larger bound" => raw"Larger bound ($a_{\max}=200$)",
        "Combined refinement" => raw"Combined ($N_a=400,\ a_{\max}=200$)",
        "More income states" => raw"More income states ($N_z=11$)",
        "Looser policy" => raw"Looser policy ($\varepsilon_{\mathrm{pol}}=10^{-10}$)",
        "Tighter policy" => raw"Tighter policy ($\varepsilon_{\mathrm{pol}}=10^{-13}$)",
        "Looser distribution" => raw"Looser dist. ($\varepsilon_{\mathrm{dist}}=10^{-11}$)",
        "Tighter distribution" => raw"Tighter dist. ($\varepsilon_{\mathrm{dist}}=10^{-14}$)",
    )
    accuracy_labeled = [(labels[row[1]], row[2:end]...) for row in accuracy]
    efficiency_labeled = [(labels[row[1]], row[2:end]...) for row in efficiency]
    table_file(
        ["Experiment", raw"$N_a$", raw"$N_z$", raw"$a_{max}$", "Policy tol.", "Dist. tol."],
        specs,
        ("%s", "%d", "%d", "%.0f", "%.1e", "%.1e"),
        table_path(out, "sensitivity_settings"),
    )
    table_file(
        [
            "Experiment",
            raw"$r$ (\%)",
            "Capital",
            "Cons.",
            "Mean EE",
            "Max EE",
            "Full max EE",
            "Market err.",
            "Status",
        ],
        accuracy_labeled,
        ("%s", "%.6f", "%.4f", "%.4f", "%.2e", "%.2e", "%.2e", "%.2e", "%s"),
        table_path(out, "grid_tolerance_sensitivity"),
    )
    table_file(
        [
            "Experiment",
            "EGM it.",
            "Young it.",
            "Bisect.",
            "EGM (s)",
            "Young (s)",
            "ms/EGM",
            "ms/Young",
            "Equil. (s)",
            "Transition (s)",
        ],
        efficiency_labeled,
        ("%s", "%d", "%d", "%d", "%.4f", "%.4f", "%.4f", "%.4f", "%.3f", "%.4f"),
        table_path(out, "computational_efficiency"),
    )
    return table_file(
        ["Experiment", "Mass at maximum assets"], upper, ("%s", "%.3e"), table_path(out, "upper_grid_mass")
    )
end

function solve_refined(base, par, mpar, out)
    mp = numerical_settings(mpar; na=400, amax=200.0)
    eco = inelastic_demand_economy(par, mp)
    t_eq = @elapsed begin
        r, agg, it = stationary_equilibrium(eco, par, mp, base.lo, base.hi)
    end
    ss = stationary_prices(r, par)
    @assert abs(agg.A-ss.A_d)/ss.A_d < mp.crit_market
    ee1 = euler_summary(euler_accuracy(base.agg.C, base.r, base.ss.yd, par, base.gri), base.gri)
    ee2 = euler_summary(euler_accuracy(agg.C, r, ss.yd, par, eco.gri), eco.gri)
    _, _, gini1 = lorenz_curve(base.agg.lam, base.gri)
    _, _, gini2 = lorenz_curve(agg.lam, eco.gri)
    stats = [
        ("Interest rate (\\%)", 100*base.r, 100*r),
        ("Capital", base.ss.K, ss.K),
        ("Output", base.ss.Y, ss.Y),
        ("Consumption", sum(base.agg.lam .* base.agg.C), sum(agg.lam .* agg.C)),
        ("Household wealth", base.agg.A, agg.A),
        ("Debt", base.ss.B, ss.B),
        ("Gini", gini1, gini2),
        ("Mean Euler error", ee1.mean_error, ee2.mean_error),
        ("Max Euler error", ee1.max_error, ee2.max_error),
    ]
    table_file(
        ["Statistic", "Baseline", "Refined", "Change (\\%)"],
        [(name, b, f, 100*(f/b-1)) for (name, b, f) in stats],
        ("%s", "%.5e", "%.5e", "%.4f"),
        table_path(out, "stationary_refinement"),
    )
    nums = [("GridInterestChange", 10000*(r-base.r), "%.3f"), ("RefinedEulerMax", ee2.max_error, "%.3e")]
    return (; r, agg, ss, gri=eco.gri, t_eq, nums)
end

# Accuracy blocks 4 and 5: Reiter/Klein and linear IRF consistency.
function klein_row(label, ctx, sol)
    return (
        label,
        ctx.ns,
        ctx.nx-ctx.ns,
        sol.info.n_stable,
        sol.info.largest_root,
        sol.err,
        sol.t_jac,
        sol.t_klein,
    )
end

function make_shocks(ctx, shock_Z, shock_m)
    z, m = zeros(ctx.ns), zeros(ctx.ns)
    z[2], m[3] = shock_Z, shock_m
    return z, m
end

function regime_irfs(sol, xss, par, ctx, T, z, m)
    tfp = aggregate_irfs(sol.G, sol.H, xss, par, ctx, T, z)
    mandate = aggregate_irfs(sol.G, sol.H, xss, par, ctx, T, m)
    return (; tfp, mandate)
end

function write_impact_table(irfs, out)
    labels = [
        (:Q, "Capital price (\\%)"),
        (:q, "Bond price (\\%)"),
        (:I, "Investment (\\%)"),
        (:C, "Consumption (\\%)"),
        (:Y, "Output (\\%)"),
        (:RF, "Fund return (pp)"),
        (:ω, "Capital share (pp)"),
        (:wedge, "Return wedge (pp)"),
        (:T, "Taxes (\\% of GDP)"),
    ]
    rows = [
        (
            label,
            irf_scale(irfs.tfp, k)*response(irfs.tfp, k)[1],
            irf_scale(irfs.mandate, k)*response(irfs.mandate, k)[1],
        ) for (k, label) in labels
    ]
    table_file(
        ["Impact response", "TFP", "Mandate"],
        rows,
        ("%s", "%.4f", "%.4f"),
        table_path(out, "impact_responses"),
    )
    nums = [
        ("TFPInvestmentImpact", irf_scale(irfs.tfp, :I)*response(irfs.tfp, :I)[1], "%.3f"),
        ("MandateConsumptionImpact", irf_scale(irfs.mandate, :C)*response(irfs.mandate, :C)[1], "%.3f"),
        ("MandateInvestmentImpact", irf_scale(irfs.mandate, :I)*response(irfs.mandate, :I)[1], "%.3f"),
        ("MandateBondImpact", irf_scale(irfs.mandate, :q)*response(irfs.mandate, :q)[1], "%.3f"),
        ("MandateCapitalPriceImpact", irf_scale(irfs.mandate, :Q)*response(irfs.mandate, :Q)[1], "%.3f"),
    ]
    return nums
end

function irf_sensitivity(base, alternative)
    fields = (:Q, :q, :I, :C, :Y, :RF, :ω, :wedge)
    labels = (
        "Capital price",
        "Bond price",
        "Investment",
        "Consumption",
        "Output",
        "Fund return",
        "Capital share",
        "Return wedge",
    )
    return [
        (
            label,
            maximum(abs, response(alternative.tfp, k)-response(base.tfp, k)),
            maximum(abs, response(alternative.mandate, k)-response(base.mandate, k)),
        ) for (k, label) in zip(fields, labels)
    ]
end

function write_irf_sensitivity(rows, out, name)
    return table_file(
        ["Variable", "TFP max difference", "Mandate max difference"],
        rows,
        ("%s", "%.3e", "%.3e"),
        table_path(out, name),
    )
end

# Accuracy block 6: evaluate the nonlinear equations along scaled local IRFs.
function nonlinear_validation(irfs, xss, par, ctx, shock_Z, shock_m, out)
    residuals, feasibility = [], []
    for (name, irf, original) in (("TFP", irfs.tfp, shock_Z), ("Mandate", irfs.mandate, shock_m))
        for amplitude in (0.001, 0.005, 0.01, 0.02)
            z = nonlinear_accuracy(irf, xss, par, ctx; scale=amplitude/original, κ=0.0)
            push!(
                residuals,
                (name, 100*amplitude, z.raw_error, z.net_error, z.dist_error, z.hh_error, z.agg_error),
            )
            push!(
                feasibility,
                (name, 100*amplitude, z.egm_error, z.goods_error, 100*z.negative_mass, z.savings_violation),
            )
        end
    end
    table_file(
        ["Shock", "Size", "Raw max F", "Net max F", "Distribution", "Households", "Aggregate"],
        residuals,
        ("%s", "%.2f", "%.3e", "%.3e", "%.3e", "%.3e", "%.3e"),
        table_path(out, "nonlinear_residuals"),
    )
    return table_file(
        ["Shock", "Size", "EGM residual", "Goods resid.", "Negative mass (\\%)", "Saving viol."],
        feasibility,
        ("%s", "%.2f", "%.3e", "%.3e", "%.3e", "%.3e"),
        table_path(out, "nonlinear_feasibility"),
    )
end

function run_dynamics(base, refined, econ, par, mpar, T, shock_Z, shock_m, out)
    xss, ctx = reference_state(base.r, base.agg, base.ss, par, base.gri)
    reference_rows = reference_checks(xss, ctx, base.agg, base.ss, par)
    z, m = make_shocks(ctx, shock_Z, shock_m)
    klein, checks, group_results = [], [], Dict{Float64,Any}()
    irfs = Dict{Float64,Any}()

    # Small-grid sanity check, separate from the formal smoke test.
    println("Small-grid Klein validation")
    mp = numerical_settings(mpar; na=40)
    eco = inelastic_demand_economy(par, mp)
    r, agg, _ = stationary_equilibrium(eco, par, mp, 0.01, 0.035)
    st = stationary_prices(r, par)
    xs, cs = reference_state(r, agg, st, par, eco.gri)
    small_residual = maximum(abs, F_reiter(xs, xs, par, cs; κ=0.0))
    @assert small_residual < 2e-7
    push!(reference_rows, check_row("Small-grid stationary residual", small_residual, 2e-7))
    report_checks(reference_rows, out, "reiter_stationary_checks")
    small = solve_regime(xs, par, cs; κ=0.0)
    push!(klein, klein_row("40 assets, rigid", cs, small))
    small = nothing
    GC.gc()

    # Baseline mandate regimes.
    for κ in (0.0, 1.0, 10.0, Inf)
        println("Dynamic regime: ", regime_label(κ))
        sol = solve_regime(xss, par, ctx; κ=κ)
        push!(klein, klein_row(regime_tex(κ), ctx, sol))
        irfs[κ] = regime_irfs(sol, xss, par, ctx, T, z, m)
        sol = nothing
        GC.gc()

        for (name, irf) in (("TFP", irfs[κ].tfp), ("Mandate", irfs[κ].mandate))
            e = irf_checks(irf, par, xss, ctx; mandate=name=="Mandate")
            push!(checks, (regime_tex(κ), name, e.goods, e.balance, e.capital_law, e.marginal))
        end
    end

    for key in (:Q, :q, :Y, :C, :I, :RF, :ω, :wedge)
        @assert maximum(abs, response(irfs[Inf].mandate, key)) < 1e-6
    end

    plot_aggregate_irfs(irfs, :tfp, figure_path(out, "irf_tfp"))
    plot_aggregate_irfs(irfs, :mandate, figure_path(out, "irf_mandate"))
    nums = write_impact_table(irfs[0.0], out)

    # Distributional impulse responses.
    println("Distributional impulse responses")

    t_flow = @elapsed begin
        Jflow = flow_jacobian(xss, par, ctx; h=1e-5)
    end

    @printf(
        "Flow Jacobian: %d x %d, %d stored entries, %.2f s\n",
        size(Jflow, 1),
        size(Jflow, 2),
        nnz(Jflow),
        t_flow
    )

    for κ in sort(collect(keys(irfs)))
        tfp = group_irfs(irfs[κ].tfp, econ.groups, xss, par, ctx; Jflow)
        mandate = group_irfs(irfs[κ].mandate, econ.groups, xss, par, ctx; Jflow)

        group_checks(tfp)
        group_checks(mandate)

        group_results[κ] = (; tfp, mandate)
    end

    Jflow = nothing
    GC.gc()

    quintile_figure(group_results, :tfp, figure_path(out, "quintile_tfp"))
    quintile_figure(group_results, :mandate, figure_path(out, "quintile_mandate"))

    g = group_results[0.0].mandate

    table_file(
        ["Quintile", "Consumption impact (level)", "Consumption impact (\\%)"],
        [("Q$k", g.dC[1, k], 100*g.dC[1, k]/g.C0[1, k]) for k in axes(g.dC, 2)],
        ("%s", "%.5f", "%.3f"),
        table_path(out, "mandate_quintile_impact"),
    )

    append!(
        nums,
        [
            ("PoorConsumptionImpact", 100*g.dC[1, 1]/g.C0[1, 1], "%.3f"),
            ("RichConsumptionImpact", 100*g.dC[1, end]/g.C0[1, end], "%.3f"),
        ],
    )

    # Alternative differentiation step, keeping the baseline equilibrium and grid.
    println("Finite-difference sensitivity")
    sol = solve_regime(xss, par, ctx; κ=0.0, h=1e-6)
    push!(klein, klein_row("Step 1e-6", ctx, sol))
    irf_h = regime_irfs(sol, xss, par, ctx, T, z, m)

    for (name, irf) in (("TFP", irf_h.tfp), ("Mandate", irf_h.mandate))
        e = irf_checks(irf, par, xss, ctx; mandate=name=="Mandate")
        push!(checks, ("Step 1e-6", name, e.goods, e.balance, e.capital_law, e.marginal))
    end

    rows_h = irf_sensitivity(irfs[0.0], irf_h)
    write_irf_sensitivity(rows_h, out, "finite_difference_sensitivity")
    sol = nothing
    GC.gc()

    # Nonlinear residual checks.
    nonlinear_validation(irfs[0.0], xss, par, ctx, shock_Z, shock_m, out)

    # Refined dynamic grid: the last and most memory-intensive experiment.
    println("Dynamic grid refinement (400 assets, upper bound 200)")
    xr, cr = reference_state(refined.r, refined.agg, refined.ss, par, refined.gri)
    zr, mr = make_shocks(cr, shock_Z, shock_m)
    sol = solve_regime(xr, par, cr; κ=0.0)
    push!(klein, klein_row("400 assets, rigid", cr, sol))
    irf_refined = regime_irfs(sol, xr, par, cr, T, zr, mr)

    for (name, irf) in (("TFP", irf_refined.tfp), ("Mandate", irf_refined.mandate))
        e = irf_checks(irf, par, xr, cr; mandate=name=="Mandate")
        push!(checks, ("400 assets", name, e.goods, e.balance, e.capital_law, e.marginal))
    end

    table_file(
        ["Regime/grid", "Shock", "Goods", "Balance sheet", "Capital law", "Income marginal"],
        checks,
        ("%s", "%s", "%.3e", "%.3e", "%.3e", "%.3e"),
        table_path(out, "aggregate_irf_checks"),
    )

    rows_ref = irf_sensitivity(irfs[0.0], irf_refined)
    write_irf_sensitivity(rows_ref, out, "dynamic_grid_refinement")

    # Klein validation table: descriptive experiment labels.
    klein_labels = Dict(
        "0.0" => raw"Baseline ($\kappa=0$)",
        "1.0" => raw"Baseline ($\kappa=1$)",
        "10.0" => raw"Baseline ($\kappa=10$)",
        "Elastic" => raw"Baseline ($\kappa=\infty$)",
        "40 assets, rigid" => raw"Coarse grid ($N_a=40,\ \kappa=0$)",
        "Step 1e-6" => raw"Smaller step ($h=10^{-6},\ \kappa=0$)",
        "400 assets, rigid" => raw"Refined grid ($N_a=400,\ a_{\max}=200,\ \kappa=0$)",
    )

    # Report baseline regimes first, robustness experiments second.
    klein_ordered = klein[[2, 3, 4, 5, 1, 6, 7]]

    klein_labeled = [(klein_labels[row[1]], row[2:6]...) for row in klein_ordered]

    table_file(
        ["Specification / regime", "States", "Controls", "Stable roots", "Largest root", "Linear err."],
        klein_labeled,
        ("%s", "%d", "%d", "%d", "%.6f", "%.3e"),
        table_path(out, "klein_validation"),
    )

    table_file(
        ["Regime/grid", "Jacobian (s)", "Klein (s)"],
        [(row[1], row[7], row[8]) for row in klein],
        ("%s", "%.3f", "%.3f"),
        table_path(out, "dynamic_runtime"),
    )

    append!(
        nums,
        [
            ("FlowJacobianTime", t_flow, "%.3f"),
            ("NumStates", ctx.ns, "%d"),
            ("NumControls", ctx.nx-ctx.ns, "%d"),
            ("NumVariables", ctx.nx, "%d"),
            ("KleinError", klein[2][6], "%.3e"),
            ("FiniteDiffMax", maximum(max(row[2], row[3]) for row in rows_h), "%.3e"),
            ("DynamicGridMax", maximum(max(row[2], row[3]) for row in rows_ref), "%.3e"),
        ],
    )

    return nums
end
