# Stage3_Vortex_Excitations/tests/runtests.jl
#
# Single-vortex benchmark, rungs 1-2, plus an exactly solvable DMC check.
#   julia --project=. -t auto Stage3_Vortex_Excitations/tests/runtests.jl

include(joinpath(@__DIR__, "..", "..", "common", "src", "CommonCore.jl"))
include(joinpath(@__DIR__, "..", "..", "Stage1_2D_Dipol_System", "src", "wavefunction.jl"))
include(joinpath(@__DIR__, "..", "src", "wavefunction.jl"))
include(joinpath(@__DIR__, "..", "src", "wavefunction_single.jl"))
using Test, LinearAlgebra, SparseArrays

Random.seed!(20)

function make_trial(N, L, l)
    R = 0.25L
    base = SingleLayerTrial(; R_match=R, Constants=calculate_constants(L, R))
    return VortexSingleTrial(; base, l=Float64(l), x_vortex=L/2, y_vortex=L/2)
end

"Jittered lattice: no near-contact pairs, so finite differences are clean."
function jittered(N, L)
    m = ceil(Int, sqrt(N)); s = L/m
    pts = [((i - 0.5)*s + 0.2s*(rand() - 0.5), (j - 0.5)*s + 0.2s*(rand() - 0.5)) for i in 1:m for j in 1:m][1:N]
    return (A = (x = first.(pts), y = last.(pts)),)
end

"""
Ground-state energy of -½∇² + l²/(2r²) (minimum image) on the periodic
square: finite differences on one quadrant, even reflection on every side.
"""
function exact_one_particle(L, l, m)
    h = (L/2)/m
    D1 = spdiagm(0 => [(i == 1 || i == m) ? 1.0 : 2.0 for i in 1:m], 1 => -ones(m-1), -1 => -ones(m-1)) / h^2
    Id = sparse(1.0I, m, m)
    c = [(i - 0.5)*h for i in 1:m]
    V = vec([l^2 / (2*(x^2 + y^2)) for x in c, y in c])
    H = 0.5*(kron(Id, D1) + kron(D1, Id)) + spdiagm(0 => V)
    F = cholesky(Symmetric(H)); v = normalize(ones(m^2))
    for _ in 1:60; v = normalize(F \ v); end
    return dot(v, H*v)
end

@testset "Single vortex" begin

    @testset "core amplitude derivatives" begin
        L = 4.0
        for l in (1.0, 2.0), r in (0.05, 0.3, 1.0, 1.9, 2.5)
            δ = 1e-4
            u(x) = u_vortex(x, l, L)
            @test u_vortex_prime(r, l, L) ≈ (u(r+δ) - u(r-δ)) / 2δ atol=1e-4
            @test u_vortex_second(r, l, L) ≈ (u(r+δ) - 2u(r) + u(r-δ)) / δ^2 rtol=1e-4 atol=1e-5
        end
    end

    @testset "drift, E_L and Δlogpsi vs finite differences of logpsi" begin
        N, L = 16, 4.0
        for l in (1, 2)
            t, c = make_trial(N, L, l), jittered(N, L)
            est, δ = energy_estimators(t, c, L), 1e-4
            lnψ0, T = logpsi(t, c, L), 0.0
            for i in 1:N
                shifted(dx, dy) = (q = copy_coords(c); q.A.x[i] += dx; q.A.y[i] += dy; logpsi(t, q, L))
                xp, xm, yp, ym = shifted(δ, 0), shifted(-δ, 0), shifted(0, δ), shifted(0, -δ)
                gx, gy = (xp - xm)/2δ, (yp - ym)/2δ
                @test est.drift.A.x[i] ≈ gx atol=1e-4
                @test est.drift.A.y[i] ≈ gy atol=1e-4
                T -= 0.5 * ((xp + xm + yp + ym - 4*lnψ0)/δ^2 + gx^2 + gy^2)
            end
            @test est.E_kinetic ≈ T rtol=1e-4
            @test est.E_total_local ≈ est.E_kinetic + est.E_interaction + phase_potential(t, c, L)

            xn, yn = 0.3, 1.1
            q = copy_coords(c); q.A.x[3] = xn; q.A.y[3] = yn
            @test Δlogpsi(t, c, :A, 3, xn, yn, L) ≈ logpsi(t, q, L) - lnψ0 atol=1e-9
        end
    end

    @testset "core limit of E_L" begin
        L = 4.0; k = π/L
        # One particle: 1/r² cancels, -½∇²u → |l|k²/3, and |∇u|² = l²(1/r² - 2k²/3) adds l²k²/3.
        for l in (1, 2), r in (1e-1, 1e-2, 1e-3, 1e-4)
            E = energy_estimators(make_trial(1, L, l), (A=(x=[L/2 + r], y=[L/2]),), L).E_total_local
            @test E ≈ (l + l^2) * k^2/3 atol=(10r^2 + 1e-6)
        end
        # Interacting: what is left is the cross term -|l| r̂·g/r, not a constant.
        t, c = make_trial(16, L, 1), jittered(16, L)
        for θ in (0.4, 2.0)
            r = 1e-5
            c.A.x[6] = L/2 + r*cos(θ); c.A.y[6] = L/2 + r*sin(θ)
            g = energy_estimators(t.base, c, L).drift.A
            @test r * energy_estimators(t, c, L).E_total_local ≈ -(cos(θ)*g.x[6] + sin(θ)*g.y[6]) atol=1e-2
        end
    end

    @testset "l = 0 is Stage I exactly" begin
        L = 4.0; t = make_trial(16, L, 0); c = jittered(16, L)
        a, b = energy_estimators(t, c, L), energy_estimators(t.base, c, L)
        for f in (:drift, :E_total_local, :E_total_drift, :E_total_laplacian, :E_kinetic, :E_interaction)
            @test getfield(a, f) == getfield(b, f)
        end
        @test logpsi(t, c, L) == logpsi(t.base, c, L)
        @test a.E_imag == 0
    end

    @testset "minimum-image V_ph of a uniform gas" begin
        # ⟨V_ph⟩ = πnl² ln(L/2a) + 0.3457 nl², checked on a fine midpoint grid.
        m = 1500
        for L in (4.0, 12.0), l in (1, 2)
            t = make_trial(1, L, l); a = L/20; n = 1.0; h = L/m
            I = sum(1:m) do i
                sum(1:m) do j
                    x, y = (i - 0.5)*h, (j - 0.5)*h
                    hypot(x - L/2, y - L/2) > a ? phase_potential(t, (A=(x=[x], y=[y]),), L) : 0.0
                end
            end * n * h^2
            @test I ≈ π*n*l^2*log(L/(2a)) + 0.3457*n*l^2 rtol=2e-3
        end
    end

    @testset "drift cap" begin
        Δτ = 0.01
        v = (A = (x=[0.0, 3.0, 1e6], y=[0.0, 4.0, 0.0]),)
        w = limit_drift(v, Δτ).A
        @test w.x[1] == 0
        b = 25Δτ
        @test w.x[2] ≈ 3 * (-1 + sqrt(1 + 2b))/b
        @test w.x[3]*Δτ ≈ sqrt(2Δτ) rtol=1e-3
        @test limit_drift(v, 1e-12).A.x[2] ≈ 3.0
    end

    @testset "VMC estimators agree" begin
        N, L = 16, 4.0
        t = make_trial(N, L, 1)
        δ, c = tune_delta(t, jittered(N, L), L)
        res = metropolis(t, (A=N,), 2*10^6, δ, L; coords_init=c, progress=false)
        for e in (res.energies_drift, res.energies_laplacian)
            m, err, _ = blocked_mean_error(res.energies .- e)
            @test abs(m) < 4err
        end
        m, err, _ = blocked_mean_error(res.observables.E_imag)
        @test abs(m) < 4err
    end

    @testset "DMC vs exact one-particle energy" begin
        L = 4.0
        E1, E2 = exact_one_particle(L, 1, 80), exact_one_particle(L, 1, 160)
        exact = E2 + (E2 - E1)/3
        @test abs(E2 - E1) < 5e-3
        t = make_trial(1, L, 1)
        δ, c = tune_delta(t, (A=(x=[1.0], y=[1.0]),), L)
        ws = sample_configs(t, c, 1000, δ, L)
        for Δτ in (0.02, 0.005)
            res = dmc(t, ws, 1000, round(Int, 120/Δτ), Δτ, L, exact, 1000; drift_cap=true, obs_every=100)
            println("Δτ=$Δτ: E=$(res.E_dmc) ± $(res.E_dmc_err), exact=$exact")
            Δτ == 0.005 && @test abs(res.E_dmc - exact) < 4res.E_dmc_err + 2e-3
        end
        @test_throws ErrorException dmc(t, ws, 1000, 10, 0.01, L, exact, 1000; drift_cap=true, quadratic=true)
    end

end
