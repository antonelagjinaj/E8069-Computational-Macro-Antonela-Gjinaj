# Numerical accuracy and validation (stationary and dynamic).

function euler_accuracy(C, r, yd, par, gri; a_eval=gri.a, tol=1e-10)
    R = 1 + r
    nz = length(gri.z)
    Cq = zeros(length(a_eval), nz)

    for m in 1:nz
        Cq[:, m] = interp1(a_eval, gri.a, C[:, m])
    end

    cash = R .* a_eval .+ yd .* gri.z'
    Gq = cash .- Cq
    @assert minimum(Gq) >= gri.a[1] - 1e-8
    @assert maximum(Gq) <= gri.a[end] + 1e-8
    Gq = clamp.(Gq, gri.a[1], gri.a[end])
    Cq = cash .- Gq
    @assert minimum(Cq) > 0

    E = similar(Cq)
    for m in 1:nz
        EMU = zeros(length(a_eval))
        for n in 1:nz
            Cnext = interp1(Gq[:, m], gri.a, C[:, n])
            EMU .+= gri.Pi[m, n] .* Cnext .^ (-par.γ)
        end
        C_euler = (par.β .* R .* EMU) .^ (-1 / par.γ)
        E[:, m] = 1 .- C_euler ./ Cq[:, m]
    end

    lower = Gq .<= gri.a[1] + tol
    upper = Gq .>= gri.a[end] - tol
    interior = .!lower .& .!upper
    return (; a=a_eval, E, C=Cq, G=Gq, lower, upper, interior)
end

function euler_summary(d, gri; amin=first(d.a), amax=last(d.a))
    mask = d.interior .& (d.a .>= amin) .& (d.a .<= amax)
    errors = abs.(d.E[mask])
    @assert !isempty(errors) "No interior states in evaluation window."

    peak = findall(mask)[argmax(errors)]
    i, m = Tuple(peak)

    return (;
        mean_error=mean(errors),
        max_error=maximum(errors),
        mean_log_error=mean(log10.(max.(errors, 1e-16))),
        peak_a=d.a[i],
        peak_z=gri.z[m],
        peak_income=m,
        n=length(errors),
    )
end

function accuracy_case(par, mpar, r_eval, a_window)
    eco = inelastic_demand_economy(par, mpar)
    gri = eco.gri
    prices_eval = stationary_prices(r_eval, par)

    # Household and distribution iterations at a common interest rate
    t_pol = @elapsed begin
        C_eval, G_eval, it_pol = solve_household(r_eval, prices_eval.yd, par, mpar, gri)
    end

    t_Q = @elapsed begin
        Q_eval = transition_matrix(G_eval, gri)
    end

    t_dist = @elapsed begin
        lam_eval, it_dist = stationary_dist(Q_eval, mpar, gri)
    end

    # Stationary general equilibrium
    t_eq = @elapsed begin
        r_eq, agg, it_eq = stationary_equilibrium(eco, par, mpar, 0.01, 0.035)
    end

    ss = stationary_prices(r_eq, par)
    ee = euler_accuracy(agg.C, r_eq, ss.yd, par, gri)
    err_full = euler_summary(ee, gri)
    err_window = euler_summary(ee, gri; amax=a_window)

    market_error = abs(agg.A - ss.A_d) / ss.A_d

    return (;
        r=r_eq,
        K=ss.K,
        Y=ss.Y,
        C=sum(agg.lam .* agg.C),
        A=agg.A,
        ee_mean=err_window.mean_error,
        ee_max=err_window.max_error,
        ee_max_full=err_full.max_error,
        market_error,
        it_pol,
        it_dist,
        it_eq,
        t_pol,
        t_Q,
        t_dist,
        t_eq,
        mass_top=sum(agg.lam[end, :]),
    )
end

function dynamic_egm_residual(x_next, x, par, ctx)
    u, u1 = unpack(x, ctx), unpack(x_next, ctx)
    b, b1 = aggregate_block(u, par, ctx), aggregate_block(u1, par, ctx)

    # Reevaluate the EGM operator without imposing the fixed active set
    C_egm = egm_step_dynamic(u1.C, b.RF, b1.RF, b.yd, par, ctx.gri)
    return vec(u.C .- C_egm)
end

function nonlinear_accuracy(irf, xss, par, ctx; scale=1.0, κ=0.0)
    F0 = F_reiter(xss, xss, par, ctx; κ=κ)
    EGM0 = dynamic_egm_residual(xss, xss, par, ctx)
    goods0 = observables(xss, xss, par, ctx).goods

    raw_error, net_error = 0.0, 0.0
    dist_error, hh_error, agg_error = 0.0, 0.0, 0.0
    egm_error, goods_error = 0.0, 0.0
    negative_mass, savings_violation = 0.0, 0.0

    for t in 1:(size(irf.dx, 1) - 1)
        x = xss .+ scale .* view(irf.dx, t, :)
        x_next = xss .+ scale .* view(irf.dx, t+1, :)

        u = unpack(x, ctx)
        b = aggregate_block(u, par, ctx)
        @assert minimum(u.C) > 0 "Non-positive consumption on IRF path."

        # Evaluate the original nonlinear residual system
        F = F_reiter(x_next, x, par, ctx; κ=κ)
        dF = F .- F0

        raw_error = max(raw_error, maximum(abs, F))
        net_error = max(net_error, maximum(abs, dF))

        # Separate the residuals by equilibrium block
        dist_error = max(dist_error, maximum(abs, dF[4:ctx.ns]))
        hh_error = max(hh_error, maximum(abs, dF[(ctx.ns + 1):(end - 2)]))
        agg_error = max(agg_error, maximum(abs, dF[1:3]), maximum(abs, dF[(end - 1):end]))

        # Household optimality without fixing the active set
        dEGM = dynamic_egm_residual(x_next, x, par, ctx) .- EGM0
        egm_error = max(egm_error, maximum(abs, dEGM))

        # Goods market residual
        goods = observables(x_next, x, par, ctx).goods
        goods_error = max(goods_error, abs(goods - goods0))

        # Feasibility of the first-order savings policy and distribution
        G_raw = b.RF .* ctx.gri.a .+ b.yd .* ctx.gri.z' .- u.C
        savings_violation = max(
            savings_violation, 0.0, ctx.gri.a[1] - minimum(G_raw), maximum(G_raw) - ctx.gri.a[end]
        )

        negative_mass = max(negative_mass, sum(max.(-u.lam, 0.0)))
    end

    return (;
        raw_error,
        net_error,
        dist_error,
        hh_error,
        agg_error,
        egm_error,
        goods_error,
        negative_mass,
        savings_violation,
    )
end

# Each entry records the diagnostic, its measured error and the admissible tolerance.
check_row(name, error, tolerance) = (; name, error, tolerance)
function validate_rows(rows)
    for row in rows
        @assert isfinite(row.error) && row.error < row.tolerance "$(row.name) failed: $(row.error)"
    end
    return rows
end

function stationary_checks(r, agg, ss, par, mpar, gri)
    C, G, lam, A = agg.C, agg.G, agg.lam, agg.A
    Q = transition_matrix(G, gri)
    l, θ = lottery(G, gri)
    A_next, L = sum(lam .* G), sum(lam .* gri.z')
    C_agg = sum(lam .* C)
    cash = ss.RF .* gri.a .+ ss.yd .* gri.z'
    e = euler_accuracy(C, r, ss.yd, par, gri)
    logz = log.(gri.z)
    logz .-= dot(gri.lam_z, logz)
    var_z = dot(gri.lam_z, logz .^ 2)
    rho_z = dot(gri.lam_z .* logz, gri.Pi * logz) / var_z
    @assert minimum(C) > 0 && minimum(lam) >= 0
    @assert minimum(nonzeros(Q)) >= 0 && issparse(Q)
    @assert all(0 .<= θ .<= 1) && all(1 .<= l .< mpar.na)
    @assert par.β * ss.R < 1
    return validate_rows([
        check_row("Income transition row sums", maximum(abs, sum(gri.Pi; dims=2) .- 1), 1e-12),
        check_row("Income log standard deviation", abs(sqrt(var_z) - par.sig_eps/sqrt(1-par.ρ^2)), 1e-10),
        check_row("Income autocorrelation", abs(rho_z - par.ρ), 1e-10),
        check_row("Household budget (pointwise)", maximum(abs, cash .- C .- G), 1e-12),
        check_row("EGM fixed point", maximum(abs, egm_step(C, r, ss.yd, par, gri) .- C), mpar.crit_pol),
        check_row("Asset bound violation", max(0.0, gri.a[1]-minimum(G), maximum(G)-gri.a[end]), 1e-10),
        check_row("Consumption monotonicity violation", max(0.0, -minimum(diff(C; dims=1))), 1e-10),
        check_row("Saving monotonicity violation", max(0.0, -minimum(diff(G; dims=1))), 1e-10),
        check_row("Borrowing Euler inequality", maximum(max.(e.E[e.lower], 0.0); init=0.0), 1e-8),
        check_row("Upper-bound Euler inequality", maximum(max.(-e.E[e.upper], 0.0); init=0.0), 1e-8),
        check_row(
            "Lottery reconstruction", maximum(abs, (1 .- θ) .* gri.a[l] .+ θ .* gri.a[l .+ 1] .- G), 1e-12
        ),
        check_row("Policy transition row sums", maximum(abs, sum(Q; dims=2) .- 1), 1e-12),
        check_row("Transition saving expectation", maximum(abs, Q*repeat(gri.a, mpar.nz) .- vec(G)), 1e-12),
        check_row(
            "Distribution invariance (max norm)", maximum(abs, Q'*vec(lam) .- vec(lam)), mpar.crit_dist
        ),
        check_row("Probability mass", abs(sum(lam)-1), 1e-10),
        check_row("Income marginal", maximum(abs, vec(sum(lam; dims=1)) .- gri.lam_z), 1e-10),
        check_row("Labour normalization", abs(L-1), 1e-10),
        check_row("Asset market (relative)", abs(A-ss.A_d)/ss.A_d, mpar.crit_market),
        check_row("Capital market (relative)", abs(ss.Q*ss.K-ss.ω*A)/(ss.Q*ss.K), mpar.crit_market),
        check_row("Bond market (relative)", abs(ss.q*ss.B-(1-ss.ω)*A)/(ss.q*ss.B), mpar.crit_market),
        check_row("Balance sheet (relative)", abs(A-ss.Q*ss.K-ss.q*ss.B)/ss.A_d, mpar.crit_market),
        check_row("Goods market", abs(ss.Y-C_agg-ss.I-ss.Phi), 1e-9),
        check_row("Aggregate household budget", abs(C_agg+A_next-ss.RF*A-ss.yd*L), 1e-9),
        check_row("Asset stationarity", abs(A_next-A), 1e-9),
    ])
end

function reference_state(r, agg, ss, par, gri)
    ctx = reiter_setup(agg.lam, agg.C, agg.G, r, par, gri, ss.B)
    xss = pack(agg.lam, ss.K, ss.Z, ss.m, agg.C, ss.Q, ss.q, ctx)
    return xss, ctx
end

function reference_checks(xss, ctx, agg, ss, par)
    u = unpack(xss, ctx)
    b = aggregate_block(u, par, ctx)
    @assert u.C == agg.C && ctx.nx == length(xss)
    C_check = egm_step_dynamic(agg.C, ss.RF, ss.RF, ss.yd, par, ctx.gri)
    F0 = F_reiter(xss, xss, par, ctx; κ=0.0)
    @assert length(F0) == ctx.nx
    rows = [
        check_row("Distribution reconstruction", maximum(abs, u.lam-agg.lam), 1e-10),
        check_row("Income marginal", maximum(abs, vec(sum(u.lam; dims=1))-ctx.gri.lam_z), 1e-12),
        check_row("Pack and unpack", maximum(abs, pack(u.lam, u.K, u.Z, u.m, u.C, u.Q, u.q, ctx)-xss), 1e-12),
        check_row(
            "Stationary aggregate block",
            maximum(
                abs(getproperty(b, k)-getproperty(ss, k)) for
                k in (:Y, :w, :rk, :I, :Phi, :profit, :T, :RF, :yd, :ω)
            ),
            1e-8,
        ),
        check_row("Dynamic EGM fixed point", maximum(abs, C_check-agg.C), 1e-10),
        check_row("Dynamic saving policy", maximum(abs, saving_policy(u, b, ctx)-agg.G), 1e-7),
        check_row("Stationary state block", maximum(abs, F0[1:ctx.ns]), 2e-7),
        check_row("Stationary household block", maximum(abs, F0[(ctx.ns + 1):(end - 2)]), 2e-7),
        check_row("Stationary balance sheet", abs(F0[end - 1]), 2e-7),
        check_row("Stationary mandate", abs(F0[end]), 2e-7),
    ]
    return validate_rows(rows)
end

function irf_checks(irf, par, xss, ctx; mandate=false)
    goods, balance, capital_law = (maximum(abs, response(irf, k)) for k in (:goods, :balance, :capital_law))
    marginal = maximum(
        maximum(abs, vec(sum(unpack(xss .+ view(irf.dx, t, :), ctx).lam; dims=1))-ctx.gri.lam_z) for
        t in axes(irf.dx, 1)
    )
    @assert max(goods, balance, capital_law) < 1e-6
    @assert marginal < 1e-8
    if mandate
        @assert abs(response(irf, :Y)[1]) < 1e-8
        @assert abs(response(irf, :C)[1]+response(irf, :I)[1]) < 1e-6
        @assert abs(response(irf, :RF)[1]-(1-par.δ)*par.ωbar*response(irf, :Q)[1]) < 1e-7
    end
    return (; goods, balance, capital_law, marginal)
end

function group_checks(irf)
    @assert irf.err_cons < 1e-6 && irf.err_dist < 1e-5
    @assert irf.err_flow < 1e-5 && irf.err_mass < 1e-9
    return nothing
end
