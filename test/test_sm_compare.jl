# Locked comparison against AlterBBN v2 stand_cosmo.x
# (Arbey et al. 2018, arXiv:1806.11095, §5.1) at that paper's defaults:
#   η = 6.09e-10, N_ν = 3.046, τ_n = 880.2 s
# plus network.methods = "traditional" (SKM92 + Kawano weak rates).
#
# This is the apple-to-apple method lock, not the current-research default.

const ALTERBBN_SM = (
    Yp = 0.2472,
    H2_over_H = 2.459e-5,
    He3_over_H = 1.033e-5,
    Li7_over_H = 5.382e-10,
    Li6_over_H = 1.083e-14,
    Be7_over_H = 5.094e-10,
)

@testset "AlterBBN SM comparison" begin
    r = run_bbn(joinpath(@__DIR__, "..", "configs", "alterbbn_sm.toml"))
    @test r.success
    @test r.parameters.cosmology.eta ≈ 6.09e-10
    @test r.parameters.cosmology.N_eff ≈ 3.046
    @test r.parameters.cosmology.tau_n ≈ 880.2
    @test r.parameters.network.methods == "traditional"
    @test r.parameters.network.rate_set == "skm92"
    @test r.parameters.network.weak_coulomb === true
    @test r.parameters.network.weak_radiative === false

    # Yp and ³He lock the expansion + Kawano weak treatment.
    # D/H and ⁷Li still differ from stand_cosmo.x because traditional
    # uses SKM92, not AlterBBN's REACLIB file.
    @test r.Yp ≈ ALTERBBN_SM.Yp rtol=0.008
    @test r.H2_over_H ≈ ALTERBBN_SM.H2_over_H rtol=0.07
    @test r.He3_over_H ≈ ALTERBBN_SM.He3_over_H rtol=0.03
    @test r.Li7_over_H ≈ ALTERBBN_SM.Li7_over_H rtol=0.22
    @test r.Be7_over_H > 0
    @test r.Li6_over_H > 0
end

# Locked comparison against PRIMAT 2021 Table 2 "This work"
# (Pitrou, Coc, Uzan, Vangioni, MNRAS 502, 2474 (2021), arXiv:2011.11320)
# at Planck 2018 CMB+BAO Ω_b h² = 0.02242, N_eff = 3.044, τ_n = 879.4 s.
#
# This is the current-research answer key for methods = "latest".
# Residual Yp is the incomplete weak/thermo package vs PRIMAT
# (finite nucleon mass, neutrino spectral distortions). Residual D/H
# is Leonard vs PRIMAT's Gómez Iñesta d+d evaluation — not a retune.

const PRIMAT_SM = (
    Yp = 0.24721,
    H2_over_H = 2.439e-5,
    He3_over_H = 1.039e-5,
    Li7_over_H = 5.464e-10,
)

@testset "PRIMAT 2021 SM comparison" begin
    r = run_bbn(joinpath(@__DIR__, "..", "configs", "latest_sm.toml"))
    @test r.success
    @test r.parameters.cosmology.omega_b_h2 ≈ 0.02242
    @test r.parameters.cosmology.N_eff ≈ 3.044
    @test r.parameters.cosmology.tau_n ≈ 879.4
    @test r.parameters.network.methods == "latest"
    @test r.parameters.network.rate_set == "modern"
    @test r.parameters.network.weak_radiative === true

    @test r.Yp ≈ PRIMAT_SM.Yp rtol=0.015
    @test r.H2_over_H ≈ PRIMAT_SM.H2_over_H rtol=0.04
    @test r.He3_over_H ≈ PRIMAT_SM.He3_over_H rtol=0.05
    @test r.Li7_over_H ≈ PRIMAT_SM.Li7_over_H rtol=0.08
    @test r.Be7_over_H > 0
    @test r.Li6_over_H > 0
end

@testset "observed primordial abundances" begin
    obs = OBSERVED_PRIMORDIAL
    @test obs.Yp ≈ 0.245 atol=0.001
    @test obs.H2_over_H ≈ 2.547e-5 rtol=0.01
    @test obs.He3_is_upper
    @test 1.2e-10 < obs.Li7_over_H < 2.0e-10

    r = run_bbn()
    # SM BBN overpredicts the Spite plateau by a factor of a few.
    @test r.latest.Li7_over_H / obs.Li7_over_H > 2
    @test r.traditional.Li7_over_H / obs.Li7_over_H > 2
    # Yp and D/H sit near the measured window (not a digit lock).
    @test abs(r.latest.Yp - obs.Yp) < 3 * obs.Yp_err
    @test abs(r.latest.H2_over_H - obs.H2_over_H) < 5 * obs.H2_err
    @test r.latest.He3_over_H < obs.He3_over_H

    v = observation_verdict(r)
    @test v.latest.status in (:compatible, :tension)
    @test v.traditional.status in (:compatible, :tension)
    @test v.latest.li7_factor > 2
    # ⁷Li must not drive an SM default to excluded
    @test v.latest.status !== :excluded
    # Theory floor enlarges D/H error; combined |σ| ≤ obs-only |σ|
    @test abs(v.latest.dh_sigma) ≤ abs(v.latest.dh_sigma_obs) + 1e-12
    @test abs(v.latest.yp_sigma) ≤ abs(v.latest.yp_sigma_obs) + 1e-12
    @test abs(v.traditional.dh_sigma) ≤ abs(v.traditional.dh_sigma_obs) + 1e-12
    # Pack switch must not flip a default SM run to excluded
    @test v.traditional.status !== :excluded

    vlock = observation_verdict(run_bbn(joinpath(@__DIR__, "..", "configs", "latest_sm.toml")))
    @test vlock isa ObservationVerdict
    @test vlock.status in (:compatible, :tension)

    # Wrong-file hint: default inputs are not a published lock
    @test occursin("not a published lock file",
                   sprint(show, MIME("text/plain"), r))
    @test occursin("matches configs/latest_sm.toml",
                   sprint(show, MIME("text/plain"),
                          run_bbn(joinpath(@__DIR__, "..", "configs", "latest_sm.toml"))))
    @test occursin("matches configs/alterbbn_sm.toml",
                   sprint(show, MIME("text/plain"),
                          run_bbn(joinpath(@__DIR__, "..", "configs", "alterbbn_sm.toml"))))

    # High N_eff should fail Yp vs the measured window even with the theory floor
    hot = observation_verdict(run_bbn(; methods="latest", N_eff=5.0))
    @test hot.status === :excluded
    @test hot.yp_sigma > 3
    @test hot.yp_sigma_obs > hot.yp_sigma
end
