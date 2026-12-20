# From the policy to the distribution: Young's method.
#
# The lottery, the policy chain as a sparse matrix, its stationary
# distribution, and the aggregates.

"""
    lottery(G, gri)

For every policy value a'_im: the index l of the grid point below it,
and the weight w_im on l + 1.
"""
function lottery(G, gri)
    na = length(gri.a)
    l = clamp.(searchsortedlast.(Ref(gri.a), G), 1, na - 1)
    w = (G .- gri.a[l]) ./ (gri.a[l .+ 1] .- gri.a[l])
    return l, clamp.(w, 0.0, 1.0)
end

"""
    transition_matrix(G, gri)

The policy chain Q as a sparse matrix:
Q[(i, m), (l, n)] = Pi[m, n] (1 - w_im)
Q[(i, m), (l + 1, n)] = Pi[m, n] w_im.
"""
function transition_matrix(G, gri)
    na, nz = length(gri.a), length(gri.z)
    idx = reshape(1:(na * nz), na, nz)  # index of state (a_i, z_m)
    l, w = lottery(G, gri)
    rows, cols, vals = Int[], Int[], Float64[]

    for m in 1:nz                       # income today
        for n in 1:nz                   # income tomorrow
            append!(rows, idx[:, m])    # mass on lower asset node
            append!(cols, idx[l[:, m], n])
            append!(vals, gri.Pi[m, n] .* (1 .- w[:, m]))
            append!(rows, idx[:, m])    # mass on upper asset node
            append!(cols, idx[l[:, m] .+ 1, n])
            append!(vals, gri.Pi[m, n] .* w[:, m])
        end
    end
    return sparse(rows, cols, vals, na * nz, na * nz)
end

"""
    stationary_dist(Q, mpar, gri; lam0=nothing)

Iterate lam_{n+1} = Q' lam_n until convergence in the maximum norm.
Returns the stationary distribution and iteration count.
"""
function stationary_dist(Q, mpar, gri; lam0=nothing)
    n = size(Q, 1)
    lam = lam0 === nothing ? fill(1 / n, n) : vec(lam0)
    QT = sparse(Q')                     # store the transpose once
    it, dist = 0, Inf
    while it < mpar.maxiter
        it += 1
        lam_new = QT * lam
        dist = maximum(abs.(lam_new .- lam))
        lam = lam_new
        dist < mpar.crit_dist && break
    end
    dist < mpar.crit_dist || error("Stationary distribution did not converge.")
    lam ./= sum(lam)                     # remove accumulated rounding error in probability mass
    return reshape(lam, length(gri.a), length(gri.z)), it
end

"""
    mean_assets(lam, gri)

Aggregate household wealth: A = Σ_{i,m} lam_im a_i.
"""
mean_assets(lam, gri) = sum(lam .* gri.a)

"""
    lorenz_curve(lam, gri)

The Lorenz curve of wealth and the Gini coefficient.
"""
function lorenz_curve(lam, gri)
    lam_a = vec(sum(lam; dims=2))
    pop = [0.0; cumsum(lam_a)]
    wealth = [0.0; cumsum(lam_a .* gri.a)]
    wealth = wealth ./ wealth[end]
    gini = 1 - sum((pop[2:end] .- pop[1:(end - 1)]) .* (wealth[2:end] .+ wealth[1:(end - 1)]))
    return pop, wealth, gini
end

"""
    wealth_groups(lam, gri; ng=5)

Equal-population wealth groups, splitting probability mass
at group boundaries. Returns ng joint subdistributions.
"""
function wealth_groups(lam, gri; ng=5)
    lam_norm = lam ./ sum(lam)
    lam_a = vec(sum(lam_norm; dims=2))
    cdf = [0.0; cumsum(lam_a)]
    groups = Matrix{Float64}[]

    for j in 1:ng
        lo, hi = (j - 1) / ng, j / ng
        mass = max.(0.0, min.(cdf[2:end], hi) .- max.(cdf[1:(end - 1)], lo))
        weights = zeros(length(gri.a))
        positive = lam_a .> 0.0
        weights[positive] = mass[positive] ./ lam_a[positive]
        push!(groups, lam_norm .* weights)
    end
    return groups
end
