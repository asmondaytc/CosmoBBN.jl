# Light-element network: abundance vector, weak n↔p rates, stub strong rates.
#
# Abundances are number per baryon: Y_i = n_i / n_b. Mass fractions are
# X_i = A_i Y_i, and baryon conservation is Σ A_i Y_i = 1.
#
# Strong rates are identically zero in the `stub` rate set. The hook
# `strong_rhs!` is what a future rate library will fill in. The integrator
# and cosmology never look inside that hook.

const _ISOTOPE_DATA = Dict{String,NamedTuple{(:A, :Z, :name),Tuple{Int,Int,String}}}(
    "n"   => (A=1, Z=0, name="n"),
    "p"   => (A=1, Z=1, name="p"),
    "D"   => (A=2, Z=1, name="D"),
    "T"   => (A=3, Z=1, name="T"),
    "He3" => (A=3, Z=2, name="He3"),
    "He4" => (A=4, Z=2, name="He4"),
    "Li6" => (A=6, Z=3, name="Li6"),
    "Li7" => (A=7, Z=3, name="Li7"),
    "Be7" => (A=7, Z=4, name="Be7"),
)

struct Isotope
    name::String
    A::Int
    Z::Int
end

"""Nuclear network: ordered isotope list plus rate-set flags."""
struct Network
    isotopes::Vector{Isotope}
    index::Dict{String,Int}
    rate_set::String
    include_weak::Bool
    include_strong::Bool
    weak_coulomb::Bool
    weak_radiative::Bool
end

function Network(settings::NetworkSettings)
    settings = apply_method_pack(settings)
    # A Network is one pack. `both` is a driver mode for run_bbn.
    if settings.methods == "both"
        settings = apply_method_pack(NetworkSettings(
            methods = "latest",
            isotopes = settings.isotopes,
            include_weak = settings.include_weak,
            include_strong = settings.include_strong,
        ))
    end
    isos = Isotope[]
    index = Dict{String,Int}()
    for (k, name) in enumerate(settings.isotopes)
        haskey(_ISOTOPE_DATA, name) ||
            throw(ArgumentError("unknown isotope '$name' (add it to _ISOTOPE_DATA)"))
        d = _ISOTOPE_DATA[name]
        push!(isos, Isotope(d.name, d.A, d.Z))
        index[name] = k
    end
    haskey(index, "n") && haskey(index, "p") ||
        throw(ArgumentError("network must include at least n and p"))
    wc = settings.weak_coulomb
    wr = settings.weak_radiative
    (wc isa Bool && wr isa Bool) || throw(ArgumentError("weak flags unresolved"))
    return Network(isos, index, settings.rate_set, settings.include_weak,
                   settings.include_strong, wc, wr)
end

Network(p::Parameters) = Network(p.network)
default_network() = Network(NetworkSettings())

Base.length(net::Network) = length(net.isotopes)
Base.getindex(net::Network, name::AbstractString) = net.index[name]
Base.getindex(net::Network, name::Symbol) = net.index[String(name)]

mass_number(net::Network, i::Int) = net.isotopes[i].A

"""Abundance state Y_i = n_i / n_b, plus a baryon-conservation check."""
struct AbundanceState{T}
    Y::Vector{T}
    net::Network
end

function AbundanceState(net::Network, ::Type{T}=Float64) where {T}
    return AbundanceState{T}(zeros(T, length(net)), net)
end

function Base.getindex(s::AbundanceState, name::Union{AbstractString,Symbol})
    return s.Y[s.net[name]]
end

function Base.setindex!(s::AbundanceState, v, name::Union{AbstractString,Symbol})
    s.Y[s.net[name]] = v
    return v
end

function baryon_sum(s::AbundanceState)
    acc = zero(eltype(s.Y))
    for (i, iso) in enumerate(s.net.isotopes)
        acc += iso.A * s.Y[i]
    end
    return acc
end

function mass_fraction(s::AbundanceState, name)
    iso = s.net.isotopes[s.net[name]]
    return iso.A * s[name]
end

# ---------------------------------------------------------------------------
# Initial conditions: weak equilibrium, all baryons in n and p
# ---------------------------------------------------------------------------

"""
    equilibrium_np(T, constants) -> (Y_n, Y_p)

Weak-equilibrium abundances with Y_n + Y_p = 1:

    Y_n / Y_p = exp(-(m_n - m_p) / T)
"""
function equilibrium_np(T, c::PhysicalConstants)
    r = exp(-delta_m_np(c) / T)
    Yp = 1 / (1 + r)
    return r * Yp, Yp
end

function initial_abundances(net::Network, T, c::PhysicalConstants; rhob=0)
    s = AbundanceState(net)
    Yn, Yp = equilibrium_np(T, c)
    s["n"] = Yn
    s["p"] = Yp
    if rhob > 0 && haskey(net.index, "D")
        s["D"] = nse_deuterium(Yn, Yp, T, rhob, c)
        tot = baryon_sum(s)
        tot > 0 && (s.Y ./= tot)
    end
    return s
end

# ---------------------------------------------------------------------------
# Weak n ↔ p rates (lifetime-normalized integral)
# ---------------------------------------------------------------------------

"""
    lambda_n_to_p(T, T_nu, tau_n, constants; coulomb=true, radiative=true) → s^-1

Thermally averaged n → p rate: free decay + ν_e capture + e⁺ capture.
Normalized so that `lambda_n_to_p(0, 0, τ, c) = 1/τ`.

- `coulomb=true`: point-charge Fermi function (Kawano / AlterBBN-era).
- `radiative=true`: also Sirlin outer correction and Wilkinson recoil / WM.
  The vacuum phase space uses the same factors so the lifetime stays `τ`.
"""
function lambda_n_to_p(T, T_nu, tau_n, c::PhysicalConstants;
                      coulomb::Bool=true, radiative::Bool=true)
    return _weak_rate(T, T_nu, tau_n, c, true, coulomb, radiative)
end

"""Thermally averaged p → n rate (inverse of [`lambda_n_to_p`](@ref))."""
function lambda_p_to_n(T, T_nu, tau_n, c::PhysicalConstants;
                      coulomb::Bool=true, radiative::Bool=true)
    return _weak_rate(T, T_nu, tau_n, c, false, coulomb, radiative)
end

function _weak_rate(T, T_nu, tau_n, c::PhysicalConstants, n_to_p::Bool,
                    coulomb::Bool, radiative::Bool)
    me = c.m_e
    q = delta_m_np(c) / me
    if coulomb
        M = (c.m_n + c.m_p) / (2 * me)
        f0 = vacuum_phase_space_coulomb(q, c.alpha; λ=c.gA_over_gV, M=M,
                                        mp_over_me=c.m_p / me,
                                        radiative=radiative, recoil=radiative)
    else
        f0 = vacuum_phase_space(q)
    end
    K = 1 / (tau_n * f0)
    Tscale = max(T, T_nu, me / 20)
    ε_max = 1 + 40 * Tscale / me
    I = _simpson_ε(1, ε_max, 160) do ε
        _weak_integrand(ε, q, me, T, T_nu, n_to_p, c, coulomb, radiative)
    end
    return K * I
end

function _weak_integrand(ε, q, me, T, T_nu, n_to_p::Bool, c, coulomb::Bool, radiative::Bool)
    ε <= 1 && return zero(ε)
    if !coulomb
        pe_e = sqrt(ε^2 - 1)
        pe_p = pe_e
        corr_e = one(ε)
        rec_on = false
    else
        α = c.alpha
        pe_e = pe_fermi(ε, α; repulsive=false)
        pe_p = pe_fermi(ε, α; repulsive=true)
        corr_e = radiative ? sirlin_factor(ε, α, c.m_p / me) : one(ε)
        rec_on = radiative
    end
    rec(εe, εν) = rec_on ? recoil_wm_factor(εe, εν, c.gA_over_gV,
                                            (c.m_n + c.m_p) / (2 * me)) : one(ε)
    E_e = ε * me
    fe = 1 / (exp(E_e / T) + 1)
    if n_to_p
        Eν = (ε + q) * me
        fν = 1 / (exp(Eν / T_nu) + 1)
        pos = pe_p * ε * (ε + q)^2 * fe * (1 - fν) * rec(ε, ε + q)
        cap = zero(ε)
        if ε > q
            Eν = (ε - q) * me
            fν = 1 / (exp(Eν / T_nu) + 1)
            cap = pe_e * ε * (ε - q)^2 * fν * (1 - fe) * rec(ε, ε - q)
        end
        dec = zero(ε)
        if ε < q
            Eν = (q - ε) * me
            fν = 1 / (exp(Eν / T_nu) + 1)
            dec = pe_e * ε * (q - ε)^2 * (1 - fe) * (1 - fν) * corr_e * rec(ε, q - ε)
        end
        return pos + cap + dec
    else
        cap = zero(ε)
        if ε > q
            Eν = (ε - q) * me
            fν = 1 / (exp(Eν / T_nu) + 1)
            cap = pe_e * ε * (ε - q)^2 * fe * (1 - fν) * rec(ε, ε - q)
        end
        Eν = (ε + q) * me
        fν = 1 / (exp(Eν / T_nu) + 1)
        anu = pe_p * ε * (ε + q)^2 * fν * (1 - fe) * rec(ε, ε + q)
        return cap + anu
    end
end

function _simpson_ε(f, a, b, n)
    n = iseven(n) ? n : n + 1
    h = (b - a) / n
    acc = f(a) + f(b)
    @inbounds for i in 1:n-1
        x = a + i * h
        acc += (iseven(i) ? 2 : 4) * f(x)
    end
    return acc * h / 3
end

"""Log-T interpolant of the weak n↔p rates, built once per run."""
struct WeakRateTable{T}
    logT::Vector{T}
    λn::Vector{T}
    λp::Vector{T}
end

function WeakRateTable(cosmo::AbstractCosmology, Tmin, Tmax; n=64,
                       coulomb::Bool=true, radiative::Bool=true)
    Tmin = max(Tmin, 1e-4)
    Tmax = max(Tmax, Tmin * 1.01)
    logT = range(log(Tmin), log(Tmax); length=n)
    λn = zeros(n)
    λp = zeros(n)
    τ = neutron_lifetime(cosmo)
    c = constants(cosmo)
    for (i, lt) in enumerate(logT)
        T = exp(lt)
        Tν = neutrino_temperature(cosmo, T)
        λn[i] = lambda_n_to_p(T, Tν, τ, c; coulomb=coulomb, radiative=radiative)
        λp[i] = lambda_p_to_n(T, Tν, τ, c; coulomb=coulomb, radiative=radiative)
    end
    return WeakRateTable(collect(logT), λn, λp)
end

function _lininterp(x, xs, ys)
    if x <= xs[1]
        return ys[1]
    elseif x >= xs[end]
        return ys[end]
    end
    i = searchsortedlast(xs, x)
    i = clamp(i, 1, length(xs) - 1)
    t = (x - xs[i]) / (xs[i+1] - xs[i])
    return ys[i] + t * (ys[i+1] - ys[i])
end

function weak_rates(tab::WeakRateTable, T)
    x = log(T)
    return _lininterp(x, tab.logT, tab.λn), _lininterp(x, tab.logT, tab.λp)
end

# ---------------------------------------------------------------------------
# Analytic weak substep (the n↔p system is linear and stiff at high T)
# ---------------------------------------------------------------------------

"""
    weak_step!(Y, Δt, T, cosmo, net)

Evolve n and p over `Δt` seconds at fixed T with the exact solution of

    Ẏ_n = -λ_n Y_n + λ_p Y_p ,   Y_n + Y_p = const.
"""
function weak_step!(Y::AbstractVector, Δt, T, cosmo::AbstractCosmology, net::Network)
    net.include_weak || return Y
    in_ = net["n"]
    ip = net["p"]
    λn = lambda_n_to_p(T, neutrino_temperature(cosmo, T),
                       neutron_lifetime(cosmo), constants(cosmo);
                       coulomb=net.weak_coulomb, radiative=net.weak_radiative)
    λp = lambda_p_to_n(T, neutrino_temperature(cosmo, T),
                       neutron_lifetime(cosmo), constants(cosmo);
                       coulomb=net.weak_coulomb, radiative=net.weak_radiative)
    λtot = λn + λp
    Ynp = Y[in_] + Y[ip]
    Yeq = λtot > 0 ? (λp / λtot) * Ynp : Ynp / 2
    if λtot * Δt < 1e-14
        Yn = Y[in_] + Δt * (-λn * Y[in_] + λp * Y[ip])
    else
        Yn = Yeq + (Y[in_] - Yeq) * exp(-λtot * Δt)
    end
    Yn = clamp(Yn, zero(Yn), Ynp)
    Y[in_] = Yn
    Y[ip] = Ynp - Yn
    return Y
end

# ---------------------------------------------------------------------------
# Strong-rate hook (stub)
# ---------------------------------------------------------------------------

"""
    strong_rhs!(dY, Y, T, cosmo, net)

Add dY_i/dt from strong (and EM) reactions to `dY`. The `stub` rate set
writes nothing. A later rate library replaces this function's body, not the
integrator.
"""
function strong_rhs!(dY, Y, T, cosmo::AbstractCosmology, net::Network)
    return strong_rates_rhs!(dY, Y, T, cosmo, net)
end

function Base.show(io::IO, ::MIME"text/plain", net::Network)
    print(io, "Network(", length(net), " isotopes: ",
          join(getfield.(net.isotopes, :name), ", "),
          "; rates=", net.rate_set, ")")
end
