# The household problem: the endogenous grid method.
#
# Marginal utility, linear interpolation, one EGM step,
# policy iteration and Euler equation errors.

uprime(c, par) = c .^ (-par.γ)                 # marginal utility
uprime_inv(m, par) = m .^ (-1 / par.γ)         # inverse marginal utility

"""
    interp1(xq, xgrid, fgrid)

Linear interpolation at every query point in xq,
flat outside the grid.
"""
function interp1(xq, xgrid, fgrid)
    out = similar(xq, Float64)
    for (k, x) in enumerate(xq)
        i = clamp(searchsortedlast(xgrid, x), 1, length(xgrid) - 1)
        w = clamp((x - xgrid[i]) / (xgrid[i + 1] - xgrid[i]), 0.0, 1.0)
        out[k] = (1 - w) * fgrid[i] + w * fgrid[i + 1]
    end
    return out
end

"""
    egm_step(C, r, yd, par, gri)

One EGM step: from the consumption policy C on the grid
to the updated consumption policy.
"""
function egm_step(C, r, yd, par, gri)
    R = 1 + r
    EMU = uprime(C, par) * gri.Pi'                     # expected marginal utility
    ctilde = uprime_inv(par.β * R .* EMU, par)         # invert the Euler equation
    atilde = (ctilde .+ gri.a .- yd .* gri.z') ./ R    # endogenous asset grid

    # Interpolate back onto the original asset grid
    Cnew = similar(C)
    for m in 1:length(gri.z)
        Cnew[:, m] = interp1(gri.a, atilde[:, m], ctilde[:, m])
        below = gri.a .< atilde[1, m]                  # borrowing limit binds
        above = gri.a .> atilde[end, m]                # upper grid limit binds
        Cnew[below, m] = yd * gri.z[m] .+ R .* gri.a[below] .- gri.a[1]
        Cnew[above, m] = yd * gri.z[m] .+ R .* gri.a[above] .- gri.a[end]
    end
    return Cnew
end

"""
    solve_household(r, yd, par, mpar, gri; C0=nothing)

Iterate EGM until the consumption policy converges.
Returns consumption C, savings G and the iteration count.
C0 is an optional initial policy for a warm start.
"""
function solve_household(r, yd, par, mpar, gri; C0=nothing)
    R = 1 + r
    C = C0 === nothing ? max.(r .* gri.a .+ yd .* gri.z', 1e-6) : copy(C0)
    it, dist = 0, Inf
    while it < mpar.maxiter
        it += 1
        Cnew = egm_step(C, r, yd, par, gri)
        dist = maximum(abs.(Cnew .- C))
        C = Cnew
        dist < mpar.crit_pol && break
    end
    dist < mpar.crit_pol || error("EGM did not converge.")

    # Recover savings from the household budget constraint
    cash = yd .* gri.z' .+ R .* gri.a
    G = cash .- C

    # Check feasibility and remove floating-point boundary errors
    @assert minimum(G) >= gri.a[1] - 1e-10
    @assert maximum(G) <= gri.a[end] + 1e-10
    G = clamp.(G, gri.a[1], gri.a[end])
    C = cash .- G
    @assert all(isfinite, C) && minimum(C) > 0.0

    return C, G, it
end

"""
    euler_errors(C, G, r, par, gri)

Consumption-unit Euler equation errors at every household grid point.
Interior: error = 0; borrowing-constrained: error <= 0.
"""
function euler_errors(C, G, r, par, gri)
    R = 1 + r
    nz = length(gri.z)
    errors = similar(C)
    for m in 1:nz
        Cnext = hcat([interp1(G[:, m], gri.a, C[:, n]) for n in 1:nz]...)
        EMU = uprime(Cnext, par) * gri.Pi[m, :]
        c_euler = uprime_inv(par.β * R .* EMU, par)
        errors[:, m] = 1 .- c_euler ./ C[:, m]
    end
    return errors
end

"""
    mpc_policy(C, r, gri)

Current-resource MPC from local slopes of the consumption policy.
Right-hand slopes, except at the upper grid endpoint.
"""
function mpc_policy(C, r, gri)
    slopes = diff(C; dims=1) ./ diff(gri.a) ./ (1 + r)
    return vcat(slopes, slopes[end:end, :])
end

"""
    egm_step_dynamic(Cnext, R, Rnext, yd, par, gri)

One EGM step from tomorrow's consumption policy.
"""
function egm_step_dynamic(Cnext, R, Rnext, yd, par, gri)
    EMU = uprime(Cnext, par) * gri.Pi'
    ctilde = uprime_inv(par.β * Rnext .* EMU, par)
    atilde = (ctilde .+ gri.a .- yd .* gri.z') ./ R

    Cnew = similar(Cnext)
    for m in 1:length(gri.z)
        Cnew[:, m] = interp1(gri.a, atilde[:, m], ctilde[:, m])
        below = gri.a .< atilde[1, m]
        above = gri.a .> atilde[end, m]
        Cnew[below, m] = yd * gri.z[m] .+ R .* gri.a[below] .- gri.a[1]
        Cnew[above, m] = yd * gri.z[m] .+ R .* gri.a[above] .- gri.a[end]
    end
    return Cnew
end
