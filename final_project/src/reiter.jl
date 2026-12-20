# Reiter: distribution coordinates, aggregate block and equilibrium residuals.

function reiter_setup(lam, C, G, r, par, gri, Bbar; tol=1e-10)
    na, nz = size(lam)
    N = na * nz
    omit = [N]                       # omit the last distribution coordinate
    keep = setdiff(1:N, omit)
    e = euler_errors(C, G, r, par, gri)
    lower = (G .<= gri.a[1] + tol) .& (e .< -tol)
    upper = (G .>= gri.a[end] - tol) .& (e .> tol)
    ns = 3 + length(keep)
    return (; gri, Bbar, na, nz, N, omit, keep, lower, upper, ns, nx=ns+N+2)
end

function pack(lam, K, Z, m, C, Q, q, ctx)
    return [K; log(Z); m; vec(lam)[ctx.keep]; vec(C); Q; q]
end

function unpack(x, ctx)
    K, Z, m = x[1], exp(x[2]), x[3]
    lam = zeros(ctx.na, ctx.nz)
    lam[ctx.keep] = x[4:ctx.ns]
    lam[end] = 1.0 - sum(lam)
    C = reshape(x[(ctx.ns + 1):(ctx.ns + ctx.N)], ctx.na, ctx.nz)
    return (; K, Z, m, lam, C, Q=x[end - 1], q=x[end])
end

function aggregate_block(x, par, ctx)
    K, Z, Q, q = x.K, x.Z, x.Q, x.q
    Y = Z * K^par.α
    w = (1 - par.α) * Y
    rk = par.α * Z * K^(par.α - 1)
    I = K * (par.δ + (Q - 1) / par.η)
    Knext = (1 - par.δ) * K + I
    Phi = par.η * K / 2 * (I / K - par.δ)^2
    profit = (Q - 1) * I - Phi
    T = (1 - q) * ctx.Bbar
    Ain = mean_assets(x.lam, ctx.gri)
    RF = ((rk + (1 - par.δ) * Q) * K + ctx.Bbar) / Ain
    yd = w + profit - T
    D = Q * Knext + q * ctx.Bbar
    ω = Q * Knext / D
    return (; Y, w, rk, I, Knext, Phi, profit, T, Ain, RF, yd, D, ω)
end

function saving_policy(x, b, ctx)
    G = b.RF .* ctx.gri.a .+ b.yd .* ctx.gri.z' .- x.C
    G[ctx.lower] .= ctx.gri.a[1]
    G[ctx.upper] .= ctx.gri.a[end]
    return G
end

function F_reiter(x_next, x, par, ctx; κ=par.κ)
    u, u1 = unpack(x, ctx), unpack(x_next, ctx)
    b, b1 = aggregate_block(u, par, ctx), aggregate_block(u1, par, ctx)
    C_egm = egm_step_dynamic(u1.C, b.RF, b1.RF, b.yd, par, ctx.gri)
    cash = b.RF .* ctx.gri.a .+ b.yd .* ctx.gri.z'
    C_egm[ctx.lower] = cash[ctx.lower] .- ctx.gri.a[1]
    C_egm[ctx.upper] = cash[ctx.upper] .- ctx.gri.a[end]
    G = saving_policy(u, b, ctx)
    lam_fwd = transition_matrix(G, ctx.gri)' * vec(u.lam)
    A = sum(u.lam .* G)
    wedge = (b1.rk + (1 - par.δ) * u1.Q) / u.Q - 1 / u.q
    mandate = isinf(κ) ? wedge : b.ω - par.ωbar - u.m - κ * wedge
    return [
        u1.K - b.Knext;
        log(u1.Z / par.Zbar) - par.ρ_Z * log(u.Z / par.Zbar);
        u1.m - par.mbar - par.ρ_m * (u.m - par.mbar);
        (vec(u1.lam) .- lam_fwd)[ctx.keep];
        vec(u.C .- C_egm);
        A - b.D;
        mandate
    ]
end

function observables(x_next, x, par, ctx)
    u, u1 = unpack(x, ctx), unpack(x_next, ctx)
    b, b1 = aggregate_block(u, par, ctx), aggregate_block(u1, par, ctx)
    C = sum(u.lam .* u.C)
    A = sum(u.lam .* saving_policy(u, b, ctx))
    wedge = (b1.rk + (1 - par.δ) * u1.Q) / u.Q - 1 / u.q
    return (;
        K=u.K,
        Z=u.Z,
        m=u.m,
        Q=u.Q,
        q=u.q,
        Y=b.Y,
        C,
        I=b.I,
        A,
        RF=b.RF,
        w=b.w,
        T=b.T,
        profit=b.profit,
        Phi=b.Phi,
        yd=b.yd,
        ω=b.ω,
        wedge,
        goods=b.Y-C-b.I-b.Phi,
        balance=A-b.D,
        capital_law=u1.K-b.Knext,
    )
end

function aggregate_irfs(G, H, xss, par, ctx, T, shock)
    s, v = impulse_response(G, H, ctx.ns, T, shock)
    dx = hcat(s, v)
    base = observables(xss, xss, par, ctx)
    names = collect(keys(base))
    d = zeros(T, length(names))
    for t in 1:T
        x = view(dx, t, :)
        snext = H * view(s, t, :)
        xnext = [snext; G * snext]
        h = 1e-4 / max(1.0, maximum(abs, x), maximum(abs, xnext))
        up = observables(xss .+ h .* xnext, xss .+ h .* x, par, ctx)
        down = observables(xss .- h .* xnext, xss .- h .* x, par, ctx)
        d[t, :] = (collect(values(up)) .- collect(values(down))) ./ (2h)
    end
    return (; s, v, dx, base, names, d)
end

response(irf, key) = irf.d[:, findfirst(==(key), irf.names)]

"""
    asset_flows(x, par, ctx)

Probability flows from current household states to future
asset nodes, before applying income transitions.
"""
function asset_flows(x, par, ctx)
    u = unpack(x, ctx)
    b = aggregate_block(u, par, ctx)
    G = saving_policy(u, b, ctx)
    l, w = lottery(G, ctx.gri)

    i = collect(1:ctx.N)
    lam, l, w = vec(u.lam), vec(l), vec(w)

    return sparse([i; i], [l; l .+ 1], [lam .* (1 .- w); lam .* w], ctx.N, ctx.na)
end

"""
    flow_jacobian(xss, par, ctx; h=1e-5)

Coordinatewise derivatives of probability flows, using
the same finite differences as the Reiter Jacobian.
"""
function flow_jacobian(xss, par, ctx; h=1e-5)
    rows, cols, vals = Int[], Int[], Float64[]
    xp, xm = copy(xss), copy(xss)

    for j in eachindex(xss)
        hj = h * max(1.0, abs(xss[j]))
        xp[j], xm[j] = xss[j] + hj, xss[j] - hj

        dF = (asset_flows(xp, par, ctx) - asset_flows(xm, par, ctx)) / (2 * hj)

        dropzeros!(dF)
        i, l, v = findnz(dF)

        append!(rows, i .+ (l .- 1) .* ctx.N)
        append!(cols, fill(j, length(v)))
        append!(vals, v)

        xp[j], xm[j] = xss[j], xss[j]
    end

    return sparse(rows, cols, vals, ctx.N * ctx.na, ctx.nx)
end

"""
    forward_flows(dF, share, ctx)

Allocate asset flows to a household group and apply
the exogenous income transition matrix.
"""
function forward_flows(dF, share, ctx)
    out = zeros(ctx.na, ctx.nz)
    for j in 1:ctx.nz
        ids = ((j - 1) * ctx.na + 1):(j * ctx.na)
        out[:, j] = transpose(view(dF, ids, :)) * view(share, ids)
    end
    return vec(out * ctx.gri.Pi)
end

"""
    group_irfs(irf, groups, xss, par, ctx; Jflow)

Distributional IRFs for fixed initial household groups,
consistent with the coordinatewise Reiter linearization.
"""
function group_irfs(irf, groups, xss, par, ctx; Jflow)
    u = unpack(xss, ctx)
    b = aggregate_block(u, par, ctx)
    QT = sparse(transition_matrix(saving_policy(u, b, ctx), ctx.gri)')

    μ = [copy(vec(group)) for group in groups]
    dμ = [zeros(ctx.N) for _ in groups]
    masses = sum.(μ)

    T, ng = size(irf.dx, 1), length(groups)
    C0, dCgroup, dAgroup = zeros(T, ng), zeros(T, ng), zeros(T, ng)
    a, c = repeat(ctx.gri.a, ctx.nz), vec(u.C)

    err_dist, err_flow, err_mass = 0.0, 0.0, 0.0

    for t in 1:T
        dx = view(irf.dx, t, :)
        dc = view(dx, (ctx.ns + 1):(ctx.ns + ctx.N))
        dlam = vec(unpack(xss .+ dx, ctx).lam .- u.lam)

        err_dist = max(err_dist, sum(abs.(reduce(+, dμ) .- dlam)))
        err_mass = max(err_mass, maximum(abs.(sum.(dμ))))

        # Group consumption and wealth responses
        for k in 1:ng
            C0[t, k] = dot(μ[k], c) / masses[k]
            dCgroup[t, k] = (dot(dμ[k], c) + dot(μ[k], dc)) / masses[k]
            dAgroup[t, k] = dot(dμ[k], a) / masses[k]
        end

        t == T && break

        # Probability-flow derivative from the Reiter convention
        dF = reshape(Jflow * dx, ctx.N, ctx.na)
        μtotal = reduce(+, μ)

        # Verify the implied aggregate distribution transition
        dxnext = view(irf.dx, t+1, :)
        dlam_next = vec(unpack(xss .+ dxnext, ctx).lam .- u.lam)

        err_flow = max(err_flow, sum(abs.(forward_flows(dF, ones(ctx.N), ctx) .- dlam_next)))

        # Propagate each initial household group
        for k in 1:ng
            share = ifelse.(μtotal .> 0.0, μ[k] ./ max.(μtotal, floatmin(Float64)), masses[k] / sum(masses))

            dμ[k] = forward_flows(dF, share, ctx) + QT * (dμ[k] .- share .* dlam)

            μ[k] = QT * μ[k]
        end
    end

    err_cons = maximum(abs, dCgroup * masses - response(irf, :C))

    return (; C0, dC=dCgroup, dA=dAgroup, masses, err_dist, err_cons, err_flow, err_mass)
end
