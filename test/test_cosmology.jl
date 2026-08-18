@testset "cosmology interface" begin
    p = default_parameters()
    std = StandardCosmology(p)
    @test std isa AbstractCosmology
    @test build_cosmology(p) isa StandardCosmology

    # High-T radiation era: H ∝ T² and g_* ≈ 10.75 + small N_eff offset
    T = 10.0
    H10 = hubble(std, T)
    H5 = hubble(std, T / 2)
    @test H10 / H5 ≈ 4 rtol=0.02
    @test dTdt(std, T) < 0
    @test time_of_T(std, 1.0) > time_of_T(std, 10.0)
    gs = gstar(std, T)
    @test 10.5 < gs < 11.2

    # Analytic radiation formula: H = 0.2064 √g_* T² s⁻¹ at T in MeV
    # (calibrated to photons-only H(1 MeV) = 0.292 s⁻¹ for g_*=2)
    H_analytic = 0.2064 * sqrt(gs) * T^2
    @test H10 ≈ H_analytic rtol=0.03

    # After e± annihilation g_* drops toward 2 + 7/8*2*N_eff*(4/11)^{4/3}
    gs_low = gstar(std, 0.01)
    @test 3.3 < gs_low < 3.5
    @test neutrino_temperature(std, 0.01) / 0.01 ≈ (4 / 11)^(1 / 3) rtol=0.02
    @test neutrino_temperature(std, 10.0) / 10.0 ≈ 1 rtol=0.02

    # Stretch S=1 is identical to standard
    S1 = StretchedCosmology(std, PowerStretch(1.0, 0.0, 0.0, 1.0, :constant))
    @test hubble(S1, 1.0) ≈ hubble(std, 1.0) rtol=1e-12
    @test dTdt(S1, 1.0) ≈ dTdt(std, 1.0) rtol=1e-12

    # Stretch S=2 halves H
    S2 = StretchedCosmology(std, T -> 2.0)
    @test hubble(S2, 1.0) ≈ hubble(std, 1.0) / 2 rtol=1e-12

    # TOML stretch factory
    pS = load_parameters(joinpath(@__DIR__, "..", "configs", "stretch_example.toml"))
    stretch = build_cosmology(pS)
    @test stretch isa StretchedCosmology
    @test hubble(stretch, 1.0) ≈ hubble(std, 1.0) / 1.2 rtol=1e-12

    # Fossil A=0 is standard; A=0.1 raises H by √1.1
    F0 = FossilCosmology(std, T -> 0.0)
    @test hubble(F0, 1.0) ≈ hubble(std, 1.0) rtol=1e-10
    pF = load_parameters(joinpath(@__DIR__, "..", "configs", "fossil_example.toml"))
    fossil = build_cosmology(pF)
    @test fossil isa FossilCosmology
    @test hubble(fossil, 1.0) ≈ hubble(std, 1.0) * sqrt(1.1) rtol=1e-4

    # FunctionCosmology injection
    fn = FunctionCosmology(T -> 3.0 * T^2; eta=p.cosmology.eta)
    @test hubble(fn, 2.0) ≈ 12.0
    @test fn isa AbstractCosmology

    # Custom file via TOML
    pC = load_parameters(joinpath(@__DIR__, "..", "configs", "custom_H_example.toml"))
    custom = build_cosmology(pC)
    @test custom isa FunctionCosmology
    @test hubble(custom, 1.0) ≈ 1.1 * hubble(std, 1.0) rtol=1e-10

    # Tabulated H(T)
    mktempdir() do dir
        path = joinpath(dir, "H.dat")
        open(path, "w") do io
            println(io, "# T  H")
            for T in (10.0, 3.0, 1.0, 0.3, 0.1)
                println(io, T, "  ", hubble(std, T))
            end
        end
        pT = load_parameters(Dict(
            "cosmology" => Dict("type" => "tabulated", "file" => path),
        ))
        tab = build_cosmology(pT)
        @test tab isa TabulatedCosmology
        @test hubble(tab, 1.0) ≈ hubble(std, 1.0) rtol=0.02
    end

    # Network-facing helpers exist on every built-in type
    for c in (std, stretch, fossil, fn)
        @test baryon_density(c, 1.0) > 0 || eta(c) == 0
        @test neutron_lifetime(c) > 0
        @test gstar_s(c, 1.0) > 0
    end
end
