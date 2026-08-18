# Physical constants and unit conversions.
#
# Units used throughout the package unless a docstring says otherwise:
#   temperature, mass, energy : MeV
#   time, 1/H                 : s
#   number density            : cm^-3
#   mass density (Friedmann)  : g cm^-3
#   Hubble rate               : s^-1
#
# Base constants are CODATA 2022 / PDG 2024. Derived conversions are computed
# from those values so a user override of G (for example) propagates.

"""
    PhysicalConstants{T}

Dimensionful constants. Override only if you intend to change the physics,
not for ordinary BBN parameter scans (those live in [`CosmologySettings`](@ref)).
"""
Base.@kwdef struct PhysicalConstants{T}
    c::T = T(2.99792458e10)              # cm s^-1 (exact)
    hbar_erg_s::T = T(1.054571817e-27)   # erg s
    k_B_erg::T = T(1.380649e-16)         # erg K^-1 (exact)
    G::T = T(6.67430e-8)                 # cm^3 g^-1 s^-2 (CODATA 2022)
    MeV_to_erg::T = T(1.602176634e-6)    # erg / MeV (exact)
    m_e::T = T(0.51099895069)            # MeV
    m_p::T = T(938.27208943)             # MeV
    m_n::T = T(939.56542194)             # MeV
    m_H_g::T = T(1.6735575e-24)          # g; hydrogen atom (baryon mass today)
    alpha::T = T(7.2973525643e-3)
    zeta3::T = T(1.202056903159594)
    gA_over_gV::T = T(1.2754)                # PDG 2024 λ = g_A/g_V
end

delta_m_np(c::PhysicalConstants) = c.m_n - c.m_p

"""k_B in MeV/K."""
k_B_mev(c::PhysicalConstants) = c.k_B_erg / c.MeV_to_erg

"""MeV → K."""
mev_to_K(c::PhysicalConstants) = 1 / k_B_mev(c)

"""ħc in MeV cm."""
hbarc_mev_cm(c::PhysicalConstants) = c.hbar_erg_s * c.c / c.MeV_to_erg

"""MeV → s^-1 (E/ħ)."""
mev_to_per_s(c::PhysicalConstants) = c.MeV_to_erg / c.hbar_erg_s

"""1 MeV^4 (energy density, ħ=c=1) → g cm^-3 (mass density)."""
function mev4_to_g_cm3(c::PhysicalConstants)
    hbarc = hbarc_mev_cm(c)
    return (1 / hbarc^3) * (c.MeV_to_erg / c.c^2)
end

"""H_100 = 100 km s^-1 Mpc^-1 in s^-1."""
const H100_PER_S = 3.240779289444365e-18

"""Critical mass density over h², g cm^-3, from the stored G."""
function rho_crit_over_h2(c::PhysicalConstants)
    return 3 * H100_PER_S^2 / (8 * π * c.G)
end

"""
    eta_from_ombh2(ombh2, T_cmb, constants)

Baryon-to-photon ratio implied by Ω_b h² and the present CMB temperature.
Uses today's hydrogen mass as the baryon mass.
"""
function eta_from_ombh2(ombh2, T_cmb, c::PhysicalConstants)
    T_mev = T_cmb * k_B_mev(c)
    n_gamma0 = 2 * c.zeta3 / π^2 * (T_mev / hbarc_mev_cm(c))^3
    n_b0 = ombh2 * rho_crit_over_h2(c) / c.m_H_g
    return n_b0 / n_gamma0
end

function ombh2_from_eta(eta, T_cmb, c::PhysicalConstants)
    T_mev = T_cmb * k_B_mev(c)
    n_gamma0 = 2 * c.zeta3 / π^2 * (T_mev / hbarc_mev_cm(c))^3
    n_b0 = eta * n_gamma0
    return n_b0 * c.m_H_g / rho_crit_over_h2(c)
end

"""Photon number density at temperature `T` (MeV), in cm^-3."""
function photon_number_density(T, c::PhysicalConstants)
    return 2 * c.zeta3 / π^2 * (T / hbarc_mev_cm(c))^3
end

"""
    vacuum_phase_space(q)

Tree-level neutron-decay phase-space factor (no Coulomb).
`q = (m_n - m_p)/m_e`. Physical q gives ≈ 1.636.
"""
function vacuum_phase_space(q)
    s = sqrt(q^2 - 1)
    return ((2q^4 - 9q^2 - 8) / 60) * s + (q / 4) * log(q + s)
end

"""
    fermi_coulomb(ε, α; repulsive=false)

Point-charge Fermi function. `ε = E_e / m_e`.

- `repulsive=false` (electron + proton): F = 2πν / (1 − e^{−2πν})
- `repulsive=true`  (positron + proton): F = 2πν / (e^{2πν} − 1)

ν = α ε / p is the Sommerfeld parameter. Returns `p*F` so the
threshold `p → 0` limit stays finite (`p F+ → 2π α ε`).
"""
function pe_fermi(ε, α; repulsive=false)
    p2 = ε * ε - 1
    p2 <= 0 && return zero(ε)
    p = sqrt(p2)
    ν = α * ε / p
    x = 2π * ν
    if repulsive
        F = x > 50 ? zero(ε) : x / expm1(x)
    else
        F = x < 1e-12 ? one(ε) : x / (-expm1(-x))
    end
    return p * F
end

"""Spence / dilog ∑_{n≥1} xⁿ/n², |x|≤1. Used by the Sirlin outer correction."""
function _dilog(x)
    s = zero(x)
    xn = x
    @inbounds for n in 1:50
        s += xn / (n * n)
        xn *= x
        abs(xn) < 1e-18 && break
    end
    return s
end

"""
    sirlin_factor(ε, α, mp_over_me)

Outer radiative correction 1 + (α/2π) g(ε) (Sirlin 1967; Lopez & Turner 1999).
`ε = E_e/m_e`. Includes the dilog term.
"""
function sirlin_factor(ε, α, mp_over_me)
    # Sirlin's g(ε) is an allowed-decay expansion. Cap at ε ≈ 4 (just
    # above the neutron endpoint q ≈ 2.53) so the high-T thermal tail
    # stays Coulomb-only. The vacuum integral lives entirely below q.
    ε = min(ε, 4.0)
    ε <= 1 && return one(ε) + (α / 2π) * (3 * log(mp_over_me) - 0.75)
    β2 = 1 - 1 / (ε * ε)
    β2 <= 0 && return one(ε) + (α / 2π) * (3 * log(mp_over_me) - 0.75)
    β = sqrt(β2)
    atanhβ = 0.5 * log((1 + β) / (1 - β))
    L2 = _dilog(2β / (1 + β))
    g = 3 * log(mp_over_me) - 0.75 +
        4 * (atanhβ / β - 1) * ((ε / β) * atanhβ - 1.5) +
        (4 / β) * L2
    return 1 + (α / 2π) * g
end

"""
    recoil_wm_factor(ε, ω, λ, M)

Leading O(1/M) recoil + weak-magnetism shape factor
(Wilkinson 1982; Lopez & Turner 1999, eq. 2.8).

`ε` = electron/positron energy in units of m_e,
`ω` = neutrino energy in units of m_e,
`λ` = g_A/g_V, `M` = m_N / m_e.
"""
function recoil_wm_factor(ε, ω, λ, M)
    ε <= 1 && return one(ε)
    d = 1 + 3 * λ^2
    t1 = (10 + 6λ + 2 * λ^2) / d * ε
    t2 = -(2 + 3λ + λ^2) / d * (ε + ω)
    t3 = -2λ * (λ + 1) / d / ε
    return 1 + (t1 + t2 + t3) / M
end

"""
Coulomb (+ optional Sirlin + recoil) vacuum phase space.
With all corrections this is ≈ 1.75–1.76.
"""
function vacuum_phase_space_coulomb(q, α; n=400, radiative=true, recoil=true,
                                    λ=1.2754, M=1837.4, mp_over_me=1836.15)
    n = iseven(n) ? n : n + 1
    h = (q - 1) / n
    acc = zero(q)
    @inbounds for i in 1:n-1
        ε = 1 + i * h
        w = iseven(i) ? 2 : 4
        kin = pe_fermi(ε, α; repulsive=false) * ε * (q - ε)^2
        radiative && (kin *= sirlin_factor(ε, α, mp_over_me))
        recoil && (kin *= recoil_wm_factor(ε, q - ε, λ, M))
        acc += w * kin
    end
    return acc * h / 3
end
