@testset "network and weak rates" begin
    net = default_network()
    @test length(net) == 9
    @test net["n"] == 1
    @test net["p"] == 2
    @test net["He4"] >= 3
    @test net.rate_set == "modern"
    @test net.weak_coulomb
    @test net.weak_radiative
    @test net.include_strong

    p = default_parameters()
    c = p.constants
    Yn, Yp = equilibrium_np(10.0, c)
    @test Yn + Yp ≈ 1
    @test Yn / Yp ≈ exp(-delta_m_np(c) / 10.0)

    s = initial_abundances(net, 10.0, c)
    @test baryon_sum(s) ≈ 1
    @test s["D"] == 0
    @test s["n"] + s["p"] ≈ 1

    # Vacuum n→p rate is 1/τ_n with and without Coulomb; p→n vanishes
    τ = p.cosmology.tau_n
    q = delta_m_np(c) / c.m_e
    f0 = vacuum_phase_space(q)
    fC = vacuum_phase_space_coulomb(q, c.alpha; radiative=false, recoil=false)
    ffull = vacuum_phase_space_coulomb(q, c.alpha)
    @test f0 ≈ 1.636 atol=0.01
    @test 1.68 < fC < 1.72          # Fermi function alone
    @test 1.73 < ffull < 1.78       # Fermi + Sirlin + recoil
    @test ffull > fC > f0
    @test sirlin_factor(2.0, c.alpha, c.m_p / c.m_e) > 1
    λn0 = lambda_n_to_p(1e-6, 1e-6, τ, c; coulomb=true)
    λn0_nc = lambda_n_to_p(1e-6, 1e-6, τ, c; coulomb=false)
    λp0 = lambda_p_to_n(1e-6, 1e-6, τ, c)
    @test λn0 ≈ 1 / τ rtol=0.02
    @test λn0_nc ≈ 1 / τ rtol=0.02
    @test λp0 < 1e-10

    # High T: both rates large and detailed balance ~ exp(-Δm/T)
    T = 2.0
    Tν = T
    λn = lambda_n_to_p(T, Tν, τ, c)
    λp = lambda_p_to_n(T, Tν, τ, c)
    @test λn > 10
    @test λp / λn ≈ exp(-delta_m_np(c) / T) rtol=0.12

    # Analytic weak step preserves Y_n + Y_p and relaxes toward equilibrium
    Y = copy(s.Y)
    Ynp = Y[net["n"]] + Y[net["p"]]
    cosmo = StandardCosmology(p)
    weak_step!(Y, 1e-4, 2.0, cosmo, net)
    @test Y[net["n"]] + Y[net["p"]] ≈ Ynp atol=1e-14
    @test all(Y .>= 0)

    # Stub strong rates write nothing
    stub = Network(NetworkSettings(rate_set="stub", include_strong=false))
    dY = ones(length(stub))
    Ystub = initial_abundances(stub, 10.0, c).Y
    strong_rhs!(dY, Ystub, 0.1, cosmo, stub)
    @test dY == ones(length(stub))
end

@testset "SKM92 rates and implicit step" begin
    p = default_parameters()
    net = Network(p)
    cosmo = StandardCosmology(p)
    c = p.constants

    # Forward rates positive in the BBN window
    for T9 in (0.05, 0.1, 0.5, 1.0, 5.0)
        @test CosmoBBN.rate_pn_d(T9) > 0
        @test CosmoBBN.rate_dd_nhe3(T9) > 0
        @test CosmoBBN.rate_td_nhe4(T9) > 0
        @test CosmoBBN.rate_he3d_phe4(T9) > 0
    end
    # Descouvemont 2004 Table VI adopted rates at T9 = 0.8 (cm³ s⁻¹ mol⁻¹)
    @test CosmoBBN.rate_dp_he3_desc(0.8) ≈ 2.409e2 rtol=0.05
    @test CosmoBBN.rate_dd_nhe3_desc(0.8) ≈ 1.034e7 rtol=0.05
    @test CosmoBBN.rate_dd_pt_desc(0.8) ≈ 8.800e6 rtol=0.05
    # latest overlays: LUNA d(p,γ) and Leonard d+d
    @test CosmoBBN.rate_dp_he3_modern(0.8) > CosmoBBN.rate_dp_he3_desc(0.8)
    @test CosmoBBN.rate_dd_nhe3_modern(0.8) > CosmoBBN.rate_dd_nhe3(0.8)
    @test CosmoBBN.rate_dd_pt_modern(0.8) > CosmoBBN.rate_dd_pt(0.8)
    @test CosmoBBN.rate_he3a_be7_modern(0.8) ≈ 4.932 rtol=0.05
    @test CosmoBBN.rate_ta_li7_modern(0.8) ≈ 1.191e2 rtol=0.05
    @test CosmoBBN.rate_he3d_phe4_modern(0.8) ≈ 6.254e7 rtol=0.05
    @test CosmoBBN.rate_li7p_aa_modern(0.8) ≈ 1.314e5 rtol=0.05
    @test CosmoBBN.rate_he3n_tp_modern(0.8) ≈ 4.864e8 rtol=0.05
    # ³H(d,n) and ⁷Be(n,p) fits are only quoted to T9max = 0.5 / 0.2
    @test CosmoBBN.rate_td_nhe4_modern(0.1) ≈ 4.511e7 rtol=0.05
    @test CosmoBBN.rate_be7n_li7p_modern(0.2) ≈ 2.539e9 rtol=0.05
    @test CosmoBBN.rate_he3he3_2phe4(1.0) > 0
    @test CosmoBBN.rate_li7d_naa(1.0) > 0

    # p(n,γ)D reverse is photodisintegration: large at high T
    T_hi = 1.0   # MeV, T9 ≈ 11.6
    T_lo = 0.05
    rhob = CosmoBBN.baryon_mass_density(cosmo, T_hi)
    T9 = t9_from_mev(T_hi, c)
    f = CosmoBBN.rate_pn_d(T9)
    r = 0.471 * 1e10 * T9^1.5 * exp(-25.82 / T9) * f
    @test r > f * rhob     # photo dominates capture at 1 MeV

    T9l = t9_from_mev(T_lo, c)
    fl = CosmoBBN.rate_pn_d(T9l)
    rl = 0.471 * 1e10 * T9l^1.5 * exp(-25.82 / T9l) * fl
    rhobl = CosmoBBN.baryon_mass_density(cosmo, T_lo)
    @test rl < fl * rhobl  # capture wins at 0.05 MeV

    # Implicit step preserves baryon number and non-negativity
    s = initial_abundances(net, 1.0, c; rhob=rhob)
    Y = copy(s.Y)
    implicit_step!(Y, 1e-4, 1.0, cosmo, net)
    @test all(Y .>= 0)
    @test sum(net.isotopes[i].A * Y[i] for i in 1:length(net)) ≈ 1 atol=1e-10
end
