"""
    CosmoBBN

Native Julia Big Bang nucleosynthesis, AlterBBN-inspired.

Defaults reproduce ordinary radiation-dominated BBN. Alternative expansion
histories (stretch timelines, fossil extra density, tabulated or user
`H(T)`) are first-class and are the only thing the nuclear network sees.

# Example

```julia
using CosmoBBN
r = run_bbn()                          # both packs vs codes and vs observations
r = run_bbn("configs/stretch_example.toml")
r = run_bbn(; eta=6.1e-10, N_eff=3.5)
```
"""
module CosmoBBN

using TOML
using LinearAlgebra
using Printf

include("Constants.jl")
include("Parameters.jl")
include("Thermodynamics.jl")
include("Cosmology.jl")
include("Network.jl")
include("Rates.jl")
include("Integrate.jl")

# Parameters / config
export PhysicalConstants, CosmologySettings, NumericalSettings, NetworkSettings
export Parameters, default_parameters, load_parameters, validate_parameters
export deep_merge
export eta_from_ombh2, ombh2_from_eta

# Cosmology interface
export AbstractCosmology
export StandardCosmology, StretchedCosmology, FossilCosmology
export FunctionCosmology, TabulatedCosmology
export hubble, dTdt, time_of_T, neutrino_temperature
export gstar, gstar_s, baryon_density, eta, neutron_lifetime
export constants, effective_neutrinos
export build_cosmology, expansion_snapshot
export PowerStretch, make_stretch_law

# Thermodynamics
export plasma_rho, photon_number_density, delta_m_np, vacuum_phase_space

# Network
export Network, Isotope, AbundanceState, default_network
export initial_abundances, equilibrium_np, baryon_sum, mass_fraction
export lambda_n_to_p, lambda_p_to_n, weak_step!, strong_rhs!
export implicit_step!, nse_deuterium, t9_from_mev
export SKM92_REACTIONS, MODERN_REACTIONS, reactions_for, apply_method_pack
export vacuum_phase_space_coulomb, pe_fermi, sirlin_factor, recoil_wm_factor

# Driver
export run_bbn, BBNResult, BBNCompare, ObservationVerdict, observation_verdict
export ALTERBBN_SM_TABLE, PRIMAT_SM_TABLE, OBSERVED_PRIMORDIAL

end # module
