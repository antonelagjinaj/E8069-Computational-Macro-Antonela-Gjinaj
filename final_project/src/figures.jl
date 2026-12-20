# Figures and tables of the write-up, written to output/ by the launch file.
#
# Every number that appears in the write-up is written here, to a .tex file that the write-up \input's.
# Nothing is typed into the text by hand.

"""
    wealth_figure(lam, gri, path)

Two panels: the distribution of wealth at the equilibrium, and its Lorenz curve.
"""
function wealth_figure(lam, gri, path)
    lam_a = vec(sum(lam; dims=2))               # the marginal distribution over assets
    pop, wealth, gini = lorenz_curve(lam, gri)
    edges = collect(0.0:1.0:60.0)               # bins of width one, as in the session 6 figures
    cdf = interp1(edges, gri.a, cumsum(lam_a))  # the distribution function, read off between grid points
    cdf[1] = 0.0                                # the first bin includes the mass at the limit
    mass = diff(cdf)
    left = bar(
        edges[1:(end - 1)] .+ 0.5,
        mass;
        bar_width=1.0,
        color="#4c72b0",
        linecolor="white",
        linewidth=0.3,
        legend=false,
        xlims=(0, 60),
        xlabel="assets a",
        ylabel="share of households per unit of a",
        title="Wealth distribution",
        titlelocation=:left,
    )
    note = @sprintf("%.1f percent at a = 0", 100 * lam_a[1])
    annotate!(left, 58, 0.95 * maximum(mass), text(note, 8, :right))
    right = plot(
        pop,
        wealth;
        color="#4c72b0",
        label=@sprintf("Lorenz curve, Gini %.2f", gini),
        xlabel="population share",
        ylabel="wealth share",
        title="Lorenz curve",
        titlelocation=:left,
        legend=:topleft,
    )
    plot!(right, [0, 1], [0, 1]; color="#999999", linewidth=0.8, label="equality")
    fig = plot(left, right; layout=(1, 2), size=(640, 260), titlefontsize=10, guidefontsize=8, tickfontsize=7)
    mkpath(dirname(path))
    savefig(fig, path)
    return nothing
end

"""
    equilibrium_table(rows, path)

A booktabs table from (label, value, format) rows, to be \\input into the write-up.
"""
function equilibrium_table(rows, path)
    lines = ["\\begin{tabular}{lr}", "\\toprule", "Statistic & Value \\\\", "\\midrule"]
    for (label, value, fmt) in rows
        push!(lines, label * " & " * Printf.format(Printf.Format(fmt), value) * " \\\\")
    end
    append!(lines, ["\\bottomrule", "\\end{tabular}", ""])
    mkpath(dirname(path))
    write(path, join(lines, "\n"))
    return nothing
end

"""
    numbers_file(numbers, path)

One LaTeX macro per number, so that the text of the write-up can cite results without retyping them.
"""
function numbers_file(numbers, path)
    fmtval(v, fmt) = begin
        val = tex_entry(v, fmt)
        startswith(val, "\$") ? "\\ensuremath{" * val[2:(end - 1)] * "}" : val
    end
    lines = ["\\newcommand{\\$name}{" * fmtval(v, fmt) * "}" for (name, v, fmt) in numbers]
    mkpath(dirname(path))
    write(path, join(lines, "\n") * "\n")
    return nothing
end

# Generalization of the professor's booktabs exporter to several columns.
# String entries are LaTeX labels; nonfinite results are displayed as unavailable.
function tex_entry(x, fmt)
    x isa AbstractString && return x
    x === missing && return "--"
    !isfinite(x) && return "--"
    s = Printf.format(Printf.Format(fmt), x)
    if occursin('e', s)
        mantissa, exponent = split(s, 'e')
        return "\$" * mantissa * "\\times 10^{" * string(parse(Int, exponent)) * "}\$"
    end
    return s
end

function table_file(headers, rows, formats, path)
    @assert length(headers) == length(formats)
    lines = [
        "\\begin{tabular}{l" * repeat("r", length(headers)-1) * "}",
        "\\toprule",
        join(headers, " & ") * " \\\\",
        "\\midrule",
    ]
    for row in rows
        @assert length(row) == length(headers)
        push!(lines, join([tex_entry(x, fmt) for (x, fmt) in zip(row, formats)], " & ") * " \\\\")
    end
    append!(lines, ["\\bottomrule", "\\end{tabular}", ""])
    mkpath(dirname(path))
    write(path, join(lines, "\n"))
    return nothing
end

function save_figure(p, path)
    mkpath(dirname(path))
    savefig(p, path)
    return nothing
end

function income_lines(gri)
    return zip((1, cld(length(gri.z), 2), length(gri.z)), ("Low income", "Middle income", "High income"))
end

function policy_figure(agg, gri, path; amax=30.0)
    pc = plot(;
        xlabel="Current assets",
        ylabel="Consumption",
        title="Consumption policy",
        legend=:topleft,
        xlims=(0, amax),
    )
    pg = plot(;
        xlabel="Current assets",
        ylabel="Next-period assets",
        title="Saving policy",
        legend=:topleft,
        xlims=(0, amax),
    )
    keep = gri.a .<= amax
    for (j, label) in income_lines(gri)
        plot!(pc, gri.a[keep], agg.C[keep, j]; label, linewidth=2)
        plot!(pg, gri.a[keep], agg.G[keep, j]; label, linewidth=2)
    end
    plot!(pg, [0, amax], [0, amax]; color=:black, linestyle=:dash, label="45-degree line")
    return save_figure(plot(pc, pg; layout=(1, 2), size=(850, 350)), path)
end

function market_figure(r_grid, supply, demand, r_ss, A_ss, path)
    p = plot(
        supply,
        100 .* r_grid;
        xlabel="Aggregate assets",
        ylabel="Net interest rate (%)",
        label="Asset supply",
        linewidth=2,
        legend=:topleft,
    )
    plot!(p, demand, 100 .* r_grid; label="Asset demand", linewidth=2)
    scatter!(p, [A_ss], [100*r_ss]; label="Stationary equilibrium", color=:black)
    hline!(p, [100*r_ss]; linestyle=:dash, color=:grey, label=false)
    vline!(p, [A_ss]; linestyle=:dash, color=:grey, label=false)
    return save_figure(p, path)
end

function mpc_figure(MPC, gri, path)
    p = plot(; xlabel="Current assets", ylabel="MPC (%)", xlims=(0, 20), legend=:topright)
    keep = gri.a .<= 20
    for (j, label) in income_lines(gri)
        plot!(p, gri.a[keep], 100 .* MPC[keep, j]; label, linewidth=2)
    end
    return save_figure(p, path)
end

function euler_figure(e, gri, a99, path)
    panels = []
    for (xmax, label) in ((last(e.a), "Full window"), (a99, "99% mass window"))
        p = plot(;
            xlabel="Current assets",
            ylabel="log10 |Euler error|",
            title=label,
            xlims=(0, xmax),
            legend=:topright,
        )
        for (j, income) in income_lines(gri)
            mask = e.interior[:, j] .& (e.a .<= xmax)
            plot!(p, e.a[mask], log10.(max.(abs.(e.E[mask, j]), 1e-16)); label=income, linewidth=1.5)
        end
        push!(panels, p)
    end
    return save_figure(plot(panels...; layout=(1, 2), size=(950, 420)), path)
end

# Percent deviations for quantities and prices; percentage points for rates/shares.
regime_label(κ) = isinf(κ) ? "Elastic" : "κ=$κ"
regime_tex(κ) = isinf(κ) ? "Elastic" : string(κ)

function irf_scale(irf, key)
    key in (:RF, :ω, :wedge) && return 100.0
    key == :T && return 100.0/irf.base.Y        # fiscal effect relative to steady-state GDP
    return 100.0/getproperty(irf.base, key)
end

function plot_aggregate_irfs(results, shock, path; fields=(:Q, :q, :I, :C, :Y, :RF, :ω, :wedge, :T))
    titles = Dict(
        :Q=>"Capital price",
        :q=>"Bond price",
        :I=>"Investment",
        :C=>"Consumption",
        :Y=>"Output",
        :RF=>"Fund return",
        :ω=>"Capital share",
        :wedge=>"Return wedge",
        :T=>"Taxes",
    )
    panels = []
    for key in fields
        unit = if key in (:RF, :ω, :wedge)
            "Percentage points"
        elseif key == :T
            "% of steady-state GDP"
        else
            "% deviation"
        end
        p = plot(;
            title=titles[key],
            xlabel="Years after shock",
            ylabel=unit,
            legend=key==first(fields) ? :best : false,
        )
        for κ in sort(collect(keys(results)))
            irf = getproperty(results[κ], shock)
            plot!(
                p,
                0:(size(irf.d, 1) - 1),
                irf_scale(irf, key) .* response(irf, key);
                label=regime_label(κ),
                linewidth=2,
            )
        end
        hline!(p, [0.0]; color=:black, linestyle=:dash, label=false)
        push!(panels, p)
    end
    return save_figure(plot(panels...; layout=(3, 3), size=(1100, 800)), path)
end

# Initial wealth groups are followed over time, including their changing composition.
# C0 is the unshocked consumption of the same initial group at each horizon.
function quintile_figure(results, shock, path)
    panels = []
    for κ in sort(collect(keys(results)))
        g = getproperty(results[κ], shock)
        p = plot(;
            title=regime_label(κ),
            xlabel="Years after shock",
            ylabel="Consumption deviation (%)",
            legend=κ==0.0 ? :best : false,
        )
        for k in axes(g.dC, 2)
            plot!(p, 0:(size(g.dC, 1) - 1), 100 .* g.dC[:, k] ./ g.C0[:, k]; label="Q$k", linewidth=2)
        end
        hline!(p, [0.0]; color=:black, linestyle=:dash, label=false)
        push!(panels, p)
    end
    return save_figure(plot(panels...; layout=(2, 2), size=(1000, 750)), path)
end
