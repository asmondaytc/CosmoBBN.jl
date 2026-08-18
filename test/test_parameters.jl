@testset "parameters and TOML merge" begin
    p0 = default_parameters()
    @test p0.cosmology.eta > 0
    @test p0.cosmology.N_eff ≈ 3.044
    @test p0.cosmology.tau_n ≈ 878.4
    @test p0.cosmology.type === :standard
    @test p0.cosmology.omega_b_h2 !== nothing
    @test p0.numerical.T_start > p0.numerical.T_end
    @test "n" in p0.network.isotopes && "p" in p0.network.isotopes
    @test p0.network.methods == "both"
    platest_net = Network(p0)
    @test platest_net.rate_set == "modern"
    @test platest_net.weak_coulomb === true
    @test platest_net.weak_radiative === true

    ptrad = load_parameters(; methods="traditional")
    @test ptrad.network.methods == "traditional"
    @test ptrad.network.rate_set == "skm92"
    @test ptrad.network.weak_coulomb === true
    @test ptrad.network.weak_radiative === false
    # explicit keys still win over the pack
    pmix = load_parameters(; methods="traditional", rate_set="modern", weak_radiative=true)
    @test pmix.network.rate_set == "modern"
    @test pmix.network.weak_radiative === true

    # eta ↔ Ω_b h² round-trip
    cst = p0.constants
    η = p0.cosmology.eta
    om = ombh2_from_eta(η, p0.cosmology.T_cmb, cst)
    @test eta_from_ombh2(om, p0.cosmology.T_cmb, cst) ≈ η rtol=1e-10
    @test om ≈ p0.cosmology.omega_b_h2 rtol=1e-10
    @test 0.021 < om < 0.024   # Planck-era window

    # partial TOML overlay: only N_eff changes
    overlay = Dict(
        "cosmology" => Dict("N_eff" => 3.5),
    )
    p1 = load_parameters(overlay)
    @test p1.cosmology.N_eff ≈ 3.5
    @test p1.cosmology.eta ≈ p0.cosmology.eta
    @test p1.cosmology.tau_n ≈ p0.cosmology.tau_n
    @test p1.numerical.T_start ≈ p0.numerical.T_start

    # kwargs overlay
    p2 = load_parameters(; eta=6.1e-10, N_eff=3.2)
    @test p2.cosmology.eta ≈ 6.1e-10
    @test p2.cosmology.N_eff ≈ 3.2

    # omega_b_h2 sets eta
    p3 = load_parameters(; omega_b_h2=0.022)
    @test p3.cosmology.omega_b_h2 ≈ 0.022
    @test p3.cosmology.eta ≈ eta_from_ombh2(0.022, p3.cosmology.T_cmb, p3.constants)

    # real config file
    root = joinpath(@__DIR__, "..")
    p4 = load_parameters(joinpath(root, "configs", "stretch_example.toml"))
    @test p4.cosmology.type === :stretch
    @test p4.cosmology.stretch_S0 ≈ 1.2
    @test p4.cosmology.eta ≈ p0.cosmology.eta

    p5 = load_parameters(joinpath(root, "configs", "standard.toml"))
    @test p5.cosmology.type === :standard
    @test p5.cosmology.N_eff ≈ 3.044

    platest = load_parameters(joinpath(root, "configs", "latest_sm.toml"))
    @test platest.network.methods == "latest"
    @test platest.cosmology.omega_b_h2 ≈ 0.02242
    @test platest.cosmology.tau_n ≈ 879.4

    pnu = load_parameters(joinpath(root, "configs", "extra_neutrino.toml"))
    @test pnu.cosmology.N_eff ≈ 4.044
    @test pnu.cosmology.type === :standard
    pbeam = load_parameters(joinpath(root, "configs", "neutron_beam_lifetime.toml"))
    @test pbeam.cosmology.tau_n ≈ 887.7
    pfast = load_parameters(joinpath(root, "configs", "expansion_speedup.toml"))
    @test pfast.cosmology.type === :stretch
    @test pfast.cosmology.stretch_S0 ≈ 1 / 1.1 rtol=1e-4
    prs = load_parameters(joinpath(root, "configs", "residual_stretch.toml"))
    @test prs.cosmology.type === :stretch
    @test prs.cosmology.stretch_S0 ≈ 1.0

    @test_throws ArgumentError load_parameters(; eta=-1.0)
    @test_throws ArgumentError load_parameters(; T_start=0.001, T_end=1.0)
    @test_throws ArgumentError validate_parameters(load_parameters(Dict(
        "cosmology" => Dict("type" => "not_a_model"),
    )))
end
