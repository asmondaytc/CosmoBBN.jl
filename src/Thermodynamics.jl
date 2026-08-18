# Equilibrium thermodynamics of the SM plasma used by StandardCosmology.
#
# Photons + e± + neutrinos, with instantaneous neutrino decoupling. Entropy
# dumped by e± annihilation heats only the photons, so
#
#   T_ν / T_γ = (4/11 * g_{*s,em}(T) / 2)^{1/3}
#
# which interpolates from 1 (e± relativistic) to (4/11)^{1/3} (e± gone).
# N_eff scales the three-neutrino energy density; 3.044 is the SM target.

"""Fermi–Dirac integral I_ρ(z) = ∫_z^∞ u² √(u²-z²) / (e^u+1) du."""
function fermi_dirac_rho_integral(z; n=256)
    z <= 0 && return 7 * π^4 / 120
    z > 40 && return zero(z)
    return _fd_integral(z, n) do u, s
        u^2 * s
    end
end

"""Fermi–Dirac integral I_P(z) = ∫_z^∞ (u²-z²)^{3/2} / (e^u+1) du."""
function fermi_dirac_pressure_integral(z; n=256)
    z <= 0 && return 7 * π^4 / 120
    z > 40 && return zero(z)
    return _fd_integral(z, n) do u, s
        s^3
    end
end

# Map u = z + t, t ∈ [0, t_max], Simpson rule.
function _fd_integral(kernel, z, n)
    t_max = 50 + z  # generous; integrand ~ e^{-u} u^3
    n = iseven(n) ? n : n + 1
    h = t_max / n
    acc = kernel(z, zero(z)) / (exp(z) + 1)  # s=0 at the threshold
    umax = z + t_max
    smax = sqrt(umax^2 - z^2)
    acc += kernel(umax, smax) / (exp(umax) + 1)
    @inbounds for i in 1:n-1
        t = i * h
        u = z + t
        s = sqrt(u^2 - z^2)
        w = iseven(i) ? 2 : 4
        acc += w * kernel(u, s) / (exp(u) + 1)
    end
    return acc * h / 3
end

"""e± energy density in MeV^4. g_{e±} = 4."""
function electron_positron_rho(T, c::PhysicalConstants)
    z = c.m_e / T
    I = fermi_dirac_rho_integral(z)
    return (4 / (2 * π^2)) * T^4 * I
end

"""e± pressure in MeV^4."""
function electron_positron_pressure(T, c::PhysicalConstants)
    z = c.m_e / T
    I = fermi_dirac_pressure_integral(z)
    return (4 / (6 * π^2)) * T^4 * I
end

photon_rho(T) = (π^2 / 30) * 2 * T^4
photon_pressure(T) = photon_rho(T) / 3

"""Energy density of `N_eff` neutrino species at temperature T_ν, MeV^4."""
neutrino_rho(T_nu, N_eff) = N_eff * (7 * π^2 / 120) * T_nu^4
neutrino_pressure(T_nu, N_eff) = neutrino_rho(T_nu, N_eff) / 3

"""Electromagnetic (γ + e±) entropy degrees of freedom."""
function gstar_s_em(T, c::PhysicalConstants)
    ρ = photon_rho(T) + electron_positron_rho(T, c)
    P = photon_pressure(T) + electron_positron_pressure(T, c)
    s = (ρ + P) / T
    return s / (2 * π^2 * T^3 / 45)
end

"""
    neutrino_temperature(T, N_eff, constants)

T_ν given the photon temperature, under instantaneous decoupling.
`N_eff` is not used in the ratio itself; it only scales ρ_ν.
"""
function neutrino_temperature(T, _N_eff, c::PhysicalConstants)
    gs = gstar_s_em(T, c)
    return T * (4 / 11 * gs / 2)^(1 // 3)
end

"""Total energy density of the SM plasma, MeV^4."""
function plasma_rho(T, N_eff, c::PhysicalConstants)
    Tν = neutrino_temperature(T, N_eff, c)
    return photon_rho(T) + electron_positron_rho(T, c) + neutrino_rho(Tν, N_eff)
end

function plasma_pressure(T, N_eff, c::PhysicalConstants)
    Tν = neutrino_temperature(T, N_eff, c)
    return photon_pressure(T) + electron_positron_pressure(T, c) +
           neutrino_pressure(Tν, N_eff)
end

"""Effective energy degrees of freedom g_*(T)."""
function gstar(T, N_eff, c::PhysicalConstants)
    return plasma_rho(T, N_eff, c) / (π^2 * T^4 / 30)
end

"""Effective entropy degrees of freedom g_{*s}(T)."""
function gstar_s(T, N_eff, c::PhysicalConstants)
    ρ = plasma_rho(T, N_eff, c)
    P = plasma_pressure(T, N_eff, c)
    s = (ρ + P) / T
    return s / (2 * π^2 * T^3 / 45)
end

"""
    dln_gstar_s_dlnT(T, N_eff, constants)

Central finite difference of ln g_{*s} with respect to ln T. Used to convert
H into Ṫ when entropy is conserved in a comoving volume.
"""
function dln_gstar_s_dlnT(T, N_eff, c::PhysicalConstants; δ=1e-4)
    gp = gstar_s(T * exp(δ), N_eff, c)
    gm = gstar_s(T * exp(-δ), N_eff, c)
    return (log(gp) - log(gm)) / (2δ)
end

"""
    temperature_log_derivative(T, N_eff, constants)

d ln T / d ln a for a conserved comoving entropy. Equals -1 when g_{*s}
is constant, and is slightly larger than 1 in magnitude while e± annihilate
(photons are heated, so T drops more slowly than 1/a).

    Ṫ = (d ln T / d ln a) * H * T
"""
function temperature_log_derivative(T, N_eff, c::PhysicalConstants)
    return -1 / (1 + dln_gstar_s_dlnT(T, N_eff, c) / 3)
end
