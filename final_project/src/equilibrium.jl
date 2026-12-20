# The stationary equilibrium: Aiyagari and inelastic asset demand.

struct Aggregates
    A::Float64                # mean household assets (asset supply)
    lam::Matrix{Float64}      # stationary distribution, N_a x N_z
    C::Matrix{Float64}        # consumption policy
    G::Matrix{Float64}        # savings policy
end

struct Economy
    gri::Grids                # asset and income grids
    income::Function          # disposable income per efficiency unit
    demand::Function          # demand for household funds D(r)
end

"""
    stationary_prices(r, par)

Stationary prices and quantities conditional on a candidate net return r,
under the zero-return-wedge stationary equilibrium
"""
function stationary_prices(r, par)
    R = 1.0 + r
    Z = par.Zbar
    m = par.mbar
    ω = par.ωbar

    # Admissibility conditions
    @assert r > 0.0 "The net return must be positive."
    @assert par.β * R < 1.0 "The return must satisfy βR < 1."
    @assert 0.0 < ω < 1.0 "The portfolio share must be interior."
    @assert Z > 0.0 "Aggregate productivity must be positive."
    @assert m == 0.0 "The stationary mandate shock must be zero."

    # Production and factor prices
    K = (par.α * Z / (r + par.δ))^(1 / (1 - par.α))  # capital demand
    Y = Z * K^par.α                                  # aggregate output
    w = (1 - par.α) * Y                              # wage per efficiency unit
    rk = par.α * Z * K^(par.α - 1)                   # rental rate of capital

    # Investment and capital producers
    Ibar = par.δ * K                                 # stationary investment
    Q = 1.0 + par.η * (Ibar / K - par.δ)             # capital price
    Phi = (par.η * K / 2) * (Ibar / K - par.δ)^2     # adjustment costs
    profit = (Q - 1.0) * Ibar - Phi                  # installation surplus

    # Financial intermediary
    q = 1.0 / R                                     # government bond price
    A_d = Q * K / ω                                 # demand for household funds
    B = (1.0 - ω) * A_d / q                         # face value of government debt
    RK = (rk + (1.0 - par.δ) * Q) / Q               # gross capital return
    RB = 1.0 / q                                    # gross bond return
    RF = ω * RK + (1.0 - ω) * RB                    # gross fund return

    # Government and households
    T = (1.0 - q) * B                               # government budget constraint
    yd = w + profit - T                             # disposable income per efficiency unit
    C_goods = Y - Ibar - Phi                        # goods-market consumption

    @assert yd > 0.0 "Disposable income must be positive."
    @assert C_goods > 0.0 "Aggregate consumption must be positive."

    return (; r, R, Z, m, K, Y, w, rk, I=Ibar, Q, Phi, profit, ω, q, A_d, B, RK, RB, RF, T, yd, C_goods)
end

"""
    aggregate(r, yd, par, mpar, gri; warm=nothing)

Household problem -> policy chain -> stationary distribution -> asset supply.
warm: the Aggregates of a nearby r, or nothing for a cold start.
"""
function aggregate(r, yd, par, mpar, gri; warm=nothing)
    C, G, _ = solve_household(r, yd, par, mpar, gri; C0=warm === nothing ? nothing : warm.C)
    Q = transition_matrix(G, gri)
    lam, _ = stationary_dist(Q, mpar, gri; lam0=warm === nothing ? nothing : warm.lam)
    return Aggregates(mean_assets(lam, gri), lam, C, G)
end

"""
    stationary_equilibrium(eco, par, mpar, lo, hi)

Bisection on excess asset supply A(r) - D(r), with warm starts.
Returns r*, the associated aggregates, and the number of bisection steps.
"""
function stationary_equilibrium(eco, par, mpar, lo, hi)
    @assert lo < hi "Invalid interest rate bracket."

    # Evaluate household asset supply and relative excess supply
    function evaluate(r; warm=nothing)
        D = eco.demand(r)
        @assert D > 0.0 "Asset demand must be positive."
        agg = aggregate(r, eco.income(r), par, mpar, eco.gri; warm=warm)
        excess = (agg.A - D) / D
        @assert isfinite(excess) "Non-finite market-clearing residual."
        return agg, excess
    end

    # Verify that the initial bracket contains a root
    agg_lo, excess_lo = evaluate(lo)
    agg_hi, excess_hi = evaluate(hi; warm=agg_lo)

    abs(excess_lo) < mpar.crit_market && return lo, agg_lo, 0
    abs(excess_hi) < mpar.crit_market && return hi, agg_hi, 0
    @assert excess_lo < 0.0 < excess_hi "The initial bracket does not contain a root."

    # Bisection with warm starts
    warm, k = agg_hi, 0
    while k < mpar.maxiter
        mid = (lo + hi) / 2
        warm, excess = evaluate(mid; warm=warm)
        k += 1

        abs(excess) < mpar.crit_market && return mid, warm, k

        if hi - lo <= mpar.crit_r || mid == lo || mid == hi
            error("Interest rate tolerance reached without market clearing. Residual: $(abs(excess))")
        end

        lo, hi = excess < 0 ? (mid, hi) : (lo, mid)
    end
    return error("Stationary equilibrium did not converge.")
end

"""
    aiyagari_economy(par, mpar)

Standard Aiyagari economy: capital rented to a competitive firm.
The borrowing limit is zero.
"""
function aiyagari_economy(par, mpar)
    gri = make_grids(0.0, par, mpar)
    L = gri.lam_z' * gri.z
    K_demand(r) = L * ((r + par.δ) / (par.α * par.Zbar))^(1 / (par.α - 1))
    wage(r) = (1 - par.α) * par.Zbar * (K_demand(r) / L)^par.α
    return Economy(gri, wage, K_demand)
end

"""
    inelastic_demand_economy(par, mpar)

Incomplete-markets economy with capital, government bonds,
and a mandate-constrained financial intermediary.
"""
function inelastic_demand_economy(par, mpar)
    gri = make_grids(0.0, par, mpar)
    income(r) = stationary_prices(r, par).yd
    demand(r) = stationary_prices(r, par).A_d
    return Economy(gri, income, demand)
end

"""
    output(K, par, gri)

Production Y = Z K^α L^(1 - α), with L = E[z].
"""
function output(K, par, gri)
    L = gri.lam_z' * gri.z
    return par.Zbar * K^par.α * L^(1 - par.α)
end
