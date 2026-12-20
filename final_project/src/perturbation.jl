# Central differences, Klein and impulse responses.

function jacobian(f, x0; h=1e-5)
    n, m = length(x0), length(f(x0))
    J = zeros(m, n)
    for j in 1:n
        e = zeros(n)
        e[j] = h * max(1.0, abs(x0[j]))
        J[:, j] = (f(x0 .+ e) .- f(x0 .- e)) ./ (2 * e[j])
    end
    return J
end

function linearize(F, xss, par; h=1e-5)
    A = jacobian(x_next -> F(x_next, xss, par), xss; h=h)
    B = -jacobian(x -> F(xss, x, par), xss; h=h)
    return A, B
end

function solve_klein(A, B, n_states; tol=1e-7, return_info=false)
    Fs = schur(A, B)
    a, b = abs.(Fs.α), abs.(Fs.β)
    tiny = 100 * eps(Float64) * max(1.0, maximum(a), maximum(b))
    any((a .<= tiny) .& (b .<= tiny)) && error("Possible singular pencil: near 0/0 root.")
    any(abs.(a .- b) .<= tol .* max.(a, b)) && error("Generalized root near the unit circle.")
    stable = b .< a
    n_stable = sum(stable)
    println("Klein: $n_stable stable eigenvalues for $n_states states")
    n_stable == n_states || error("Blanchard-Kahn root count failed.")
    ordschur!(Fs, stable)
    Z11, Z21 = Fs.Z[1:n_states, 1:n_states], Fs.Z[(n_states + 1):end, 1:n_states]
    S11, T11 = Fs.S[1:n_states, 1:n_states], Fs.T[1:n_states, 1:n_states]
    σ = svdvals(Z11)
    minimum(σ) > n_states * eps(Float64) * maximum(σ) || error("Singular state block.")
    G = Z21 / Z11
    H = Z11 * (S11 \ T11) / Z11
    eigs = [iszero(α) ? complex(Inf, 0.0) : β/α for (α, β) in zip(Fs.α, Fs.β)]
    info = (; n_stable, largest_root=maximum(abs, eigs[1:n_states]))
    return return_info ? (G, H, eigs, info) : (G, H, eigs)
end

function solution_error(A, B, G, H)
    ns = size(H, 1)
    V = [Matrix{Float64}(I, ns, ns); G]
    AV, BV = A * V, B * V
    return maximum(abs, AV * H - BV) / max(1.0, maximum(abs, BV))
end

function solve_regime(xss, par, ctx; κ=par.κ, h=1e-5)
    F = (x_next, x, p) -> F_reiter(x_next, x, p, ctx; κ=κ)
    t_jac = @elapsed begin
        A, B = linearize(F, xss, par; h=h)
    end
    @assert size(A) == size(B) == (ctx.nx, ctx.nx)
    @assert all(isfinite, A) && all(isfinite, B)
    t_klein = @elapsed begin
        G, H, eigs, info = solve_klein(A, B, ctx.ns; return_info=true)
    end
    @assert all(isfinite, G) && all(isfinite, H)
    @assert info.largest_root < 1.0
    err = solution_error(A, B, G, H)
    @printf("Relative linear solution residual: %.3e\n", err)
    @assert err < 1e-7
    return (; G, H, eigs, err, info, t_jac, t_klein)
end

function impulse_response(G, H, n_states, T, shock)
    s = zeros(T, n_states)
    s[1, :] = shock
    for t in 1:(T - 1)
        s[t + 1, :] = H * s[t, :]
    end
    return s, s * G'
end
