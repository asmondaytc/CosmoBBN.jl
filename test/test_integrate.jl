using LinearAlgebra

@testset "integrator and hello-world run" begin
    r = run_bbn()
    @test r isa BBNCompare
    @test r.success
    @test r.traditional.success && r.latest.success
    @test r.traditional.parameters.network.methods == "traditional"
    @test r.latest.parameters.network.methods == "latest"
    @test r.cosmology isa StandardCosmology
    @test r.T[1] > r.T[end]
    @test r.t[end] > r.t[1]
    @test all(r.H .> 0)
    @test r.Y_final["D"] > 0
    @test r.Y_final["He4"] > 0
    @test 0.22 < r.Yp < 0.28
    @test 1e-6 < r.H2_over_H < 1e-3
    @test r.He3_over_H > 0
    @test r.Li7_over_H > 0
    # baryon conservation on the final vector
    @test sum(r.network.isotopes[i].A * r.Y[end, i] for i in 1:length(r.network)) ≈ 1 atol=1e-8

    # High-T sample still near weak equilibrium
    p = r.parameters
    Yn0, Yp0 = equilibrium_np(r.T[1], p.constants)
    @test r.Y[1, r.network["n"]] ≈ Yn0 rtol=0.05

    # Custom expansion via kwargs + injected cosmology
    std = r.cosmology
    faster = FunctionCosmology(T -> 1.1 * hubble(std, T);
                               constants=p.constants,
                               eta=p.cosmology.eta,
                               N_eff=p.cosmology.N_eff,
                               tau_n=p.cosmology.tau_n)
    r2 = run_bbn(; cosmology=faster)
    @test r2.success
    @test r2.cosmology === faster
    # Faster expansion → earlier freeze-out → more He
    @test r2.Yp > r.Yp

    r3 = run_bbn(joinpath(@__DIR__, "..", "configs", "stretch_example.toml"))
    @test r3.success
    @test r3.cosmology isa StretchedCosmology
    # Slower expansion → later freeze-out → less He
    @test r3.Yp < r.Yp

    r4 = run_bbn(; eta=6.1e-10, N_eff=3.044)
    @test r4.parameters.cosmology.eta ≈ 6.1e-10
    @test r4.success
    @test r4.Yp > 0.2

    # S(T)<0 at time_of_T's T_high=50 MeV (still S>0 on 10→0.001). Failed
    # run, not a throw. Numbers from BBsolver hours-run eval #4244.
    r_s = run_bbn(; methods="latest", cosmology_type="stretch",
                  stretch_mode="hubble", stretch_law="power",
                  stretch_S0=0.749008, stretch_A=-0.021499333,
                  stretch_n=0.85994, stretch_T_ref=0.32459041)
    @test r_s isa BBNResult
    @test !r_s.success
    @test occursin("stretch factor", r_s.message)

    # Same class of overlay failure as a singular 9-isotope Euler step:
    # caught as success=false, not thrown. (The hours-run SingularException
    # cases were combo overlays; the T=50 DomainError above is the
    # reproducible stretch-only crash.)
    @test CosmoBBN._is_unphysical_overlay(LinearAlgebra.SingularException(9))
    @test !CosmoBBN._is_unphysical_overlay(ArgumentError("unknown stretch mode"))
end
