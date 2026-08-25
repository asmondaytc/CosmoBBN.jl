# Expansion-history interface.
#
# The nuclear network talks only to these functions. It never assumes H ∝ T².
# Add a new cosmology by subtyping AbstractCosmology and implementing
# `hubble`. Everything else has a default that can be overridden.

"""
    AbstractCosmology

Expansion history seen by the nuclear network and the integrator.

Required:
- [`hubble`](@ref) `(cosmo, T)` → H in s⁻¹, T in MeV

Optional (defaults are provided):
- [`neutrino_temperature`](@ref)
- [`dTdt`](@ref)
- [`time_of_T`](@ref)
- [`gstar`](@ref) / [`gstar_s`](@ref)
- [`baryon_density`](@ref)
- [`eta`](@ref) / [`neutron_lifetime`](@ref)
"""
abstract type AbstractCosmology end

# ---- required / commonly overridden ---------------------------------------

"""Hubble rate H(T) in s⁻¹. `T` in MeV."""
function hubble end

"""Neutrino temperature in MeV at photon temperature `T`."""
neutrino_temperature(cosmo::AbstractCosmology, T) = T

"""η = n_b / n_γ. Default 0 if a cosmology does not carry one."""
eta(::AbstractCosmology) = 0.0

"""Neutron lifetime in seconds."""
neutron_lifetime(::AbstractCosmology) = 878.4

"""Physical constants used by this cosmology."""
constants(::AbstractCosmology) = PhysicalConstants{Float64}()

"""N_eff used by this cosmology (informational; custom H(T) may ignore it)."""
effective_neutrinos(::AbstractCosmology) = 3.044

# ---- derived defaults ------------------------------------------------------

"""Energy-density g_*(T). Default: SM plasma."""
gstar(cosmo::AbstractCosmology, T) =
    gstar(T, effective_neutrinos(cosmo), constants(cosmo))

"""Entropy g_{*s}(T). Default: SM plasma."""
gstar_s(cosmo::AbstractCosmology, T) =
    gstar_s(T, effective_neutrinos(cosmo), constants(cosmo))

"""
    dTdt(cosmo, T)

dT/dt in MeV/s. Default assumes comoving entropy conservation:

    Ṫ = [d ln T / d ln a] H T
"""
function dTdt(cosmo::AbstractCosmology, T)
    N = effective_neutrinos(cosmo)
    c = constants(cosmo)
    return temperature_log_derivative(T, N, c) * hubble(cosmo, T) * T
end

"""Baryon number density in cm⁻³."""
function baryon_density(cosmo::AbstractCosmology, T)
    return eta(cosmo) * photon_number_density(T, constants(cosmo))
end

"""
    time_of_T(cosmo, T; T_high=50.0)

Cosmic time in seconds at photon temperature `T`, integrating dt = dT / Ṫ
from `T_high` down to `T`. Override if you have a closed form.

`T_high` defaults to 50 MeV, above the integrator's `T_start` (10 MeV).
A stretch `S(T)` is therefore evaluated on `[T_end/2, T_high]`, not only
on the abundance-stepping window. `S ≤ 0` anywhere on that range is
unphysical; [`run_bbn`](@ref) reports it as `success = false`.
"""
function time_of_T(cosmo::AbstractCosmology, T; T_high=50.0, n=256)
    T >= T_high && return 1 / (2 * hubble(cosmo, T_high))
    return _integrate_time(cosmo, T_high, T, n)
end

function _integrate_time(cosmo, T_hi, T_lo, n)
    # Geometric grid: T(u) = T_hi * exp(-u), u: 0 → ln(T_hi/T_lo)
    umax = log(T_hi / T_lo)
    n = iseven(n) ? n : n + 1
    h = umax / n
    acc = _dt_du(cosmo, T_hi, 0) + _dt_du(cosmo, T_lo, umax)
    @inbounds for i in 1:n-1
        u = i * h
        T = T_hi * exp(-u)
        w = iseven(i) ? 2 : 4
        acc += w * _dt_du(cosmo, T, u)
    end
    return acc * h / 3
end

_dt_du(cosmo, T, _u) = -T / dTdt(cosmo, T)   # dt/du = (dT/du) / (dT/dt), dT/du = -T

# ===========================================================================
# Standard radiation-dominated cosmology
# ===========================================================================

"""
    StandardCosmology

Friedmann expansion of the SM plasma (γ + e± + N_eff neutrinos) plus a
trace baryon density that does not source H. This is the built-in default.
"""
struct StandardCosmology{T} <: AbstractCosmology
    constants::PhysicalConstants{T}
    eta::T
    N_eff::T
    tau_n::T
    T_cmb::T
end

function StandardCosmology(p::Parameters{T}) where {T}
    return StandardCosmology{T}(
        p.constants,
        p.cosmology.eta,
        p.cosmology.N_eff,
        p.cosmology.tau_n,
        p.cosmology.T_cmb,
    )
end

StandardCosmology() = StandardCosmology(default_parameters())

constants(c::StandardCosmology) = c.constants
eta(c::StandardCosmology) = c.eta
neutron_lifetime(c::StandardCosmology) = c.tau_n
effective_neutrinos(c::StandardCosmology) = c.N_eff

function neutrino_temperature(c::StandardCosmology, T)
    return neutrino_temperature(T, c.N_eff, c.constants)
end

function hubble(c::StandardCosmology, T)
    ρ_mev4 = plasma_rho(T, c.N_eff, c.constants)
    ρ = ρ_mev4 * mev4_to_g_cm3(c.constants)
    return sqrt(8 * π * c.constants.G * ρ / 3)
end

# ===========================================================================
# Stretch: H = H_base / S(T)   or   t = S(T) * t_base
# ===========================================================================

"""
    StretchLaw

S(T) ≥ 0 stretch factor. Built-in laws are constructed from
[`CosmologySettings`](@ref); pass any `T -> S` callable for a custom law.
"""
struct PowerStretch{T}
    S0::T
    A::T
    n::T
    T_ref::T
    kind::Symbol   # :constant | :power | :log
end

function (s::PowerStretch)(T)
    x = T / s.T_ref
    if s.kind === :constant
        return s.S0
    elseif s.kind === :log
        return s.S0 + s.A * log(max(x, floatmin(typeof(x))))
    else
        return s.S0 + s.A * x^s.n
    end
end

function make_stretch_law(c::CosmologySettings{T}) where {T}
    return PowerStretch{T}(c.stretch_S0, c.stretch_A, c.stretch_n, c.stretch_T_ref, c.stretch_law)
end

"""
    StretchedCosmology(base, stretch; mode=:hubble)

First-class stretch timeline on top of any [`AbstractCosmology`](@ref).

- `mode = :hubble` (default): `H(T) = H_base(T) / S(T)`. Temperature evolution
  uses the stretched H and the same entropy relation as the backbone.
- `mode = :time`: `t(T) = S(T) * t_base(T)`, and H is recovered from Ṫ so the
  network still only sees the abstract interface.

`S(T) = 1` reproduces `base` exactly. `S(T)` must stay positive on
`[T_end/2, 50 MeV]` (`time_of_T`'s default `T_high`, and the weak-rate
table). Unphysical `S` is a failed run, not an exception.
"""
struct StretchedCosmology{B,S} <: AbstractCosmology
    base::B
    stretch::S
    mode::Symbol
end

StretchedCosmology(base, stretch; mode::Symbol=:hubble) =
    StretchedCosmology(base, stretch, mode)

constants(c::StretchedCosmology) = constants(c.base)
eta(c::StretchedCosmology) = eta(c.base)
neutron_lifetime(c::StretchedCosmology) = neutron_lifetime(c.base)
effective_neutrinos(c::StretchedCosmology) = effective_neutrinos(c.base)
neutrino_temperature(c::StretchedCosmology, T) = neutrino_temperature(c.base, T)
gstar(c::StretchedCosmology, T) = gstar(c.base, T)
gstar_s(c::StretchedCosmology, T) = gstar_s(c.base, T)
baryon_density(c::StretchedCosmology, T) = baryon_density(c.base, T)

function hubble(c::StretchedCosmology, T)
    S = c.stretch(T)
    S > 0 || throw(DomainError(S, "stretch factor S(T) must be positive"))
    if c.mode === :hubble
        return hubble(c.base, T) / S
    elseif c.mode === :time
        return _hubble_from_time_stretch(c, T)
    else
        throw(ArgumentError("unknown stretch mode $(c.mode)"))
    end
end

function time_of_T(c::StretchedCosmology, T; kwargs...)
    if c.mode === :time
        return c.stretch(T) * time_of_T(c.base, T; kwargs...)
    end
    return invoke(time_of_T, Tuple{AbstractCosmology,Any}, c, T; kwargs...)
end

function _hubble_from_time_stretch(c::StretchedCosmology, T)
    # t = S(T) t_base(T)  →  dt/dT = S dt_base/dT + t_base S'(T)
    # Ṫ = 1/(dt/dT), then invert the entropy relation for H.
    δ = 1e-4 * T
    tp = time_of_T(c, T + δ)
    tm = time_of_T(c, T - δ)
    dtdT = (tp - tm) / (2δ)
    Tdot = 1 / dtdT
    N = effective_neutrinos(c)
    cst = constants(c)
    dlnT_dlna = temperature_log_derivative(T, N, cst)
    return Tdot / (dlnT_dlna * T)
end

# ===========================================================================
# Fossil extra energy density
# ===========================================================================

"""
    FossilCosmology(base, rho_extra)

`rho_extra(T)` returns an extra energy density in **MeV⁴** which is added to
the backbone plasma density before the Friedmann equation is evaluated.

The built-in TOML law (`fossil_law = "fraction"`) is

    ρ_extra(T) = A * ρ_base(T) * (T / T_ref)^n
"""
struct FossilCosmology{B,F} <: AbstractCosmology
    base::B
    rho_extra::F
end

constants(c::FossilCosmology) = constants(c.base)
eta(c::FossilCosmology) = eta(c.base)
neutron_lifetime(c::FossilCosmology) = neutron_lifetime(c.base)
effective_neutrinos(c::FossilCosmology) = effective_neutrinos(c.base)
neutrino_temperature(c::FossilCosmology, T) = neutrino_temperature(c.base, T)
gstar_s(c::FossilCosmology, T) = gstar_s(c.base, T)
baryon_density(c::FossilCosmology, T) = baryon_density(c.base, T)

function hubble(c::FossilCosmology, T)
    # Invert Friedmann on the backbone so this composes with any cosmology,
    # then add ρ_extra (MeV⁴) and take the square root again.
    H0 = hubble(c.base, T)
    G = constants(c).G
    conv = mev4_to_g_cm3(constants(c))
    ρ = 3 * H0^2 / (8 * π * G) + c.rho_extra(T) * conv
    ρ > 0 || throw(DomainError(ρ, "total energy density must be positive"))
    return sqrt(8 * π * G * ρ / 3)
end

function make_fossil_fn(c::CosmologySettings, base::StandardCosmology)
    A, n, Tref = c.fossil_A, c.fossil_n, c.fossil_T_ref
    if c.fossil_law === :fraction
        return T -> A * plasma_rho(T, base.N_eff, base.constants) * (T / Tref)^n
    elseif c.fossil_law === :absolute
        # A is ρ_extra at T_ref, in MeV⁴, scaled by (T/T_ref)^n
        return T -> A * (T / Tref)^n
    else
        throw(ArgumentError("unknown fossil_law $(c.fossil_law)"))
    end
end

# ===========================================================================
# User-supplied H(T) and tabulated histories
# ===========================================================================

"""
    FunctionCosmology(hubble_fn; kwargs...)

Wrap a callable `hubble_fn(T)` (T in MeV → H in s⁻¹). Optional callables
`dTdt_fn`, `time_fn`, `Tnu_fn` override the defaults. `eta`, `tau_n`,
`N_eff`, and `constants` are stored so the network can still see them.
"""
struct FunctionCosmology{H,D,TT,TN,T} <: AbstractCosmology
    hubble_fn::H
    dTdt_fn::D
    time_fn::TT
    Tnu_fn::TN
    constants::PhysicalConstants{T}
    eta::T
    N_eff::T
    tau_n::T
end

function FunctionCosmology(
    hubble_fn;
    dTdt_fn=nothing,
    time_fn=nothing,
    Tnu_fn=nothing,
    constants::PhysicalConstants{T}=PhysicalConstants{Float64}(),
    eta=6.137e-10,
    N_eff=3.044,
    tau_n=878.4,
) where {T}
    return FunctionCosmology(
        hubble_fn, dTdt_fn, time_fn, Tnu_fn,
        constants, T(eta), T(N_eff), T(tau_n),
    )
end

hubble(c::FunctionCosmology, T) = c.hubble_fn(T)
constants(c::FunctionCosmology) = c.constants
eta(c::FunctionCosmology) = c.eta
neutron_lifetime(c::FunctionCosmology) = c.tau_n
effective_neutrinos(c::FunctionCosmology) = c.N_eff

function neutrino_temperature(c::FunctionCosmology, T)
    c.Tnu_fn === nothing && return neutrino_temperature(T, c.N_eff, c.constants)
    return c.Tnu_fn(T)
end

function dTdt(c::FunctionCosmology, T)
    c.dTdt_fn === nothing && return invoke(dTdt, Tuple{AbstractCosmology,Any}, c, T)
    return c.dTdt_fn(T)
end

function time_of_T(c::FunctionCosmology, T; kwargs...)
    c.time_fn === nothing && return invoke(time_of_T, Tuple{AbstractCosmology,Any}, c, T; kwargs...)
    return c.time_fn(T)
end

"""Linear or log-log interpolant for a tabulated expansion history."""
struct LinearInterp{T}
    x::Vector{T}
    y::Vector{T}
    logx::Bool
    logy::Bool
end

function (ip::LinearInterp)(x)
    xs = ip.logx ? log.(ip.x) : ip.x
    ys = ip.logy ? log.(ip.y) : ip.y
    xq = ip.logx ? log(x) : x
    if xq <= xs[1]
        y = ys[1]
    elseif xq >= xs[end]
        y = ys[end]
    else
        i = searchsortedlast(xs, xq)
        i = clamp(i, 1, length(xs) - 1)
        t = (xq - xs[i]) / (xs[i+1] - xs[i])
        y = ys[i] + t * (ys[i+1] - ys[i])
    end
    return ip.logy ? exp(y) : y
end

"""
    TabulatedCosmology

H(T) or t(T) from a two-column text file (comments start with `#`).
`table_columns = :T_H` (default) or `:T_t`. T is MeV; H is s⁻¹; t is s.
"""
struct TabulatedCosmology{T} <: AbstractCosmology
    interp::LinearInterp{T}
    columns::Symbol
    constants::PhysicalConstants{T}
    eta::T
    N_eff::T
    tau_n::T
end

hubble(c::TabulatedCosmology, T) = c.columns === :T_H ? c.interp(T) : _H_from_t_table(c, T)
constants(c::TabulatedCosmology) = c.constants
eta(c::TabulatedCosmology) = c.eta
neutron_lifetime(c::TabulatedCosmology) = c.tau_n
effective_neutrinos(c::TabulatedCosmology) = c.N_eff

function time_of_T(c::TabulatedCosmology, T; kwargs...)
    c.columns === :T_t && return c.interp(T)
    return invoke(time_of_T, Tuple{AbstractCosmology,Any}, c, T; kwargs...)
end

function _H_from_t_table(c::TabulatedCosmology, T)
    δ = 1e-4 * T
    dtdT = (c.interp(T + δ) - c.interp(T - δ)) / (2δ)
    Tdot = 1 / dtdT
    dlnT_dlna = temperature_log_derivative(T, c.N_eff, c.constants)
    return Tdot / (dlnT_dlna * T)
end

function load_table(path::AbstractString)
    Ts = Float64[]
    Ys = Float64[]
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s, '#')) && continue
        parts = split(s)
        length(parts) >= 2 || continue
        push!(Ts, parse(Float64, parts[1]))
        push!(Ys, parse(Float64, parts[2]))
    end
    isempty(Ts) && throw(ArgumentError("no data rows in $path"))
    perm = sortperm(Ts)
    return Ts[perm], Ys[perm]
end

# ===========================================================================
# Factory
# ===========================================================================

"""
    build_cosmology(params) -> AbstractCosmology

Construct the expansion history named by `params.cosmology.type`.
"""
function build_cosmology(p::Parameters)
    base = StandardCosmology(p)
    t = p.cosmology.type
    t === :standard && return base
    t === :stretch && return StretchedCosmology(base, make_stretch_law(p.cosmology);
                                               mode=p.cosmology.stretch_mode)
    t === :fossil && return FossilCosmology(base, make_fossil_fn(p.cosmology, base))
    t === :custom && return load_custom_cosmology(p, base)
    t === :tabulated && return load_tabulated_cosmology(p)
    throw(ArgumentError("unknown cosmology type $t"))
end

function load_tabulated_cosmology(p::Parameters)
    T, Y = load_table(p.cosmology.file)
    cols = p.cosmology.table_columns
    ip = LinearInterp(T, Y, true, true)
    return TabulatedCosmology(ip, cols, p.constants, p.cosmology.eta,
                              p.cosmology.N_eff, p.cosmology.tau_n)
end

"""
    load_custom_cosmology(params, base)

Evaluate a user Julia file. The file may define any one of:

- `build_cosmology(params)` → an `AbstractCosmology`
- `hubble(T)` → H in s⁻¹
- `stretch(T)` → S(T) wrapping `base`

The file is evaluated in a sandbox that can see CosmoBBN types. `build_cosmology`
is deliberately *not* imported, so a user definition does not recurse into the
factory. Two-arg `hubble(cosmo, T)` is provided; a user may add `hubble(T)`.
"""
function load_custom_cosmology(p::Parameters, base::AbstractCosmology)
    path = p.cosmology.file
    mod = Module(gensym(:CustomCosmology))
    Core.eval(mod, quote
        import CosmoBBN
        using CosmoBBN:
            AbstractCosmology,
            StandardCosmology,
            StretchedCosmology,
            FossilCosmology,
            FunctionCosmology,
            TabulatedCosmology,
            Parameters,
            PhysicalConstants,
            dTdt,
            time_of_T,
            neutrino_temperature,
            gstar,
            gstar_s,
            baryon_density
        hubble(c::AbstractCosmology, T) = CosmoBBN.hubble(c, T)
    end)
    Base.include(mod, path)
    return Base.invokelatest() do
        if isdefined(mod, :build_cosmology)
            return getfield(mod, :build_cosmology)(p)
        end
        h = getfield(mod, :hubble)
        if hasmethod(h, Tuple{Real})
            return FunctionCosmology(
                T -> Base.invokelatest(h, T);
                constants=p.constants, eta=p.cosmology.eta,
                N_eff=p.cosmology.N_eff, tau_n=p.cosmology.tau_n,
            )
        end
        if isdefined(mod, :stretch)
            S = getfield(mod, :stretch)
            return StretchedCosmology(base, T -> Base.invokelatest(S, T);
                                      mode=p.cosmology.stretch_mode)
        end
        throw(ArgumentError(
            "custom cosmology file $path must define build_cosmology, hubble, or stretch",
        ))
    end
end

function Base.show(io::IO, ::MIME"text/plain", c::StandardCosmology)
    print(io, "StandardCosmology(η=", c.eta, ", N_eff=", c.N_eff, ", τ_n=", c.tau_n, " s)")
end

function Base.show(io::IO, ::MIME"text/plain", c::StretchedCosmology)
    print(io, "StretchedCosmology(mode=:", c.mode, ", base=", typeof(c.base).name.name, ")")
end

function Base.show(io::IO, ::MIME"text/plain", c::FossilCosmology)
    print(io, "FossilCosmology(base=", typeof(c.base).name.name, ")")
end

function Base.show(io::IO, ::MIME"text/plain", c::FunctionCosmology)
    print(io, "FunctionCosmology(user H(T))")
end

function Base.show(io::IO, ::MIME"text/plain", c::TabulatedCosmology)
    print(io, "TabulatedCosmology(columns=:", c.columns, ")")
end
