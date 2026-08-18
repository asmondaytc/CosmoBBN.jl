# Default BBN parameters and TOML overlay loading.
#
# A config file only needs the keys it wants to change. Missing keys keep the
# values in `default_parameters()`.

"""
    CosmologySettings{T}

Cosmological inputs and the switch that selects an expansion history.

`type` is one of `:standard`, `:stretch`, `:fossil`, `:custom`, `:tabulated`.

If `omega_b_h2` is set (not `nothing`), it defines `eta` via
[`eta_from_ombh2`](@ref). An explicit `eta` in the same file is ignored in
that case and a warning is printed.
"""
Base.@kwdef struct CosmologySettings{T}
    type::Symbol = :standard
    eta::T = T(6.137e-10)            # Planck-era baryon density; see omega_b_h2
    omega_b_h2::Union{T,Nothing} = nothing
    N_eff::T = T(3.044)              # SM value incl. non-inst. decoupling
    tau_n::T = T(878.4)              # s; PDG 2024 bottle/trap average
    T_cmb::T = T(2.7255)             # K
    # Hubble- or time-stretch of a StandardCosmology backbone
    stretch_mode::Symbol = :hubble   # :hubble | :time
    stretch_law::Symbol = :constant  # :constant | :power | :log
    stretch_S0::T = T(1.0)
    stretch_A::T = T(0.0)
    stretch_n::T = T(0.0)
    stretch_T_ref::T = T(1.0)        # MeV
    # Extra energy density on top of the standard plasma
    fossil_law::Symbol = :fraction   # :fraction | :absolute
    fossil_A::T = T(0.0)
    fossil_n::T = T(0.0)
    fossil_T_ref::T = T(1.0)         # MeV
    # Custom Julia source or a numeric table
    file::String = ""
    table_columns::Symbol = :T_H     # :T_H | :T_t
end

"""Integrator and temperature-window controls."""
Base.@kwdef struct NumericalSettings{T}
    T_start::T = T(10.0)             # MeV
    T_end::T = T(0.001)              # MeV; T9 ≈ 0.012, past the D bottleneck
    reltol::T = T(1e-8)
    abstol::T = T(1e-14)
    dt_max::T = T(1.0)               # s; cap on a single weak-rate substep
    dlogT::T = T(0.01)               # |Δ ln T| per geometric step
    max_steps::Int = 100_000
    # Temperature (MeV) at which n/p is snapshotted for the helium estimate
    T_nucleosynthesis::T = T(0.08)
end

"""Which nuclei are tracked and which computational pack is active.

`methods` is the named pack:

- `"both"` (default) — `run_bbn` integrates traditional and latest on the
  same cosmology and prints two comparison tables.
- `"latest"` — current formulas: Descouvemont 2004 + LUNA/Leonard
  D-burning, Fermi + Sirlin + recoil weak rates.
- `"traditional"` — AlterBBN-era stack: SKM92 rates, Kawano Fermi weak
  rates (no Sirlin/recoil).

An explicit `rate_set`, `weak_coulomb`, or `weak_radiative` still wins
over the pack. Leave them unset (`""` / `nothing`) to take the pack.
"""
Base.@kwdef struct NetworkSettings
    methods::String = "both"
    isotopes::Vector{String} = String["n", "p", "D", "T", "He3", "He4", "Li6", "Li7", "Be7"]
    rate_set::String = ""
    include_weak::Bool = true
    include_strong::Bool = true
    weak_coulomb::Union{Bool,Nothing} = nothing
    weak_radiative::Union{Bool,Nothing} = nothing
end

function _method_pack(methods::AbstractString)
    m = lowercase(strip(methods))
    # Kawano / AlterBBN-era: Fermi Coulomb, no Sirlin/recoil.
    m == "traditional" && return (rate_set="skm92", weak_coulomb=true, weak_radiative=false)
    m == "latest" && return (rate_set="modern", weak_coulomb=true, weak_radiative=true)
    m == "both" && return (rate_set="", weak_coulomb=nothing, weak_radiative=nothing)
    throw(ArgumentError("unknown network.methods '$methods' (use \"both\", \"latest\", or \"traditional\")"))
end

"""Fill `rate_set` / weak flags from `methods` unless the user set them."""
function apply_method_pack(net::NetworkSettings)
    pack = _method_pack(net.methods)
    rate_set = isempty(strip(net.rate_set)) ? pack.rate_set : net.rate_set
    weak_coulomb = net.weak_coulomb === nothing ? pack.weak_coulomb : net.weak_coulomb
    weak_radiative = net.weak_radiative === nothing ? pack.weak_radiative : net.weak_radiative
    return NetworkSettings(
        methods = lowercase(strip(net.methods)),
        isotopes = net.isotopes,
        rate_set = rate_set,
        include_weak = net.include_weak,
        include_strong = net.include_strong,
        weak_coulomb = weak_coulomb,
        weak_radiative = weak_radiative,
    )
end

"""
    Parameters{T}

Full run configuration. Construct with [`default_parameters`](@ref) or
[`load_parameters`](@ref).
"""
struct Parameters{T}
    constants::PhysicalConstants{T}
    cosmology::CosmologySettings{T}
    numerical::NumericalSettings{T}
    network::NetworkSettings
end

function default_parameters(::Type{T} = Float64) where {T}
    cst = PhysicalConstants{T}()
    cosmo = CosmologySettings{T}()
    eta = _resolved_eta(cosmo, cst)
    cosmo = CosmologySettings{T}(
        type = cosmo.type,
        eta = eta,
        omega_b_h2 = ombh2_from_eta(eta, cosmo.T_cmb, cst),
        N_eff = cosmo.N_eff,
        tau_n = cosmo.tau_n,
        T_cmb = cosmo.T_cmb,
        stretch_mode = cosmo.stretch_mode,
        stretch_law = cosmo.stretch_law,
        stretch_S0 = cosmo.stretch_S0,
        stretch_A = cosmo.stretch_A,
        stretch_n = cosmo.stretch_n,
        stretch_T_ref = cosmo.stretch_T_ref,
        fossil_law = cosmo.fossil_law,
        fossil_A = cosmo.fossil_A,
        fossil_n = cosmo.fossil_n,
        fossil_T_ref = cosmo.fossil_T_ref,
        file = cosmo.file,
        table_columns = cosmo.table_columns,
    )
    return Parameters{T}(cst, cosmo, NumericalSettings{T}(), apply_method_pack(NetworkSettings()))
end

function _resolved_eta(cosmo::CosmologySettings{T}, cst::PhysicalConstants{T}) where {T}
    if cosmo.omega_b_h2 !== nothing
        return T(eta_from_ombh2(cosmo.omega_b_h2, cosmo.T_cmb, cst))
    end
    return cosmo.eta
end

# ---------------------------------------------------------------------------
# TOML overlay
# ---------------------------------------------------------------------------

const _TOML_SECTIONS = (:constants, :cosmology, :numerical, :network)

"""
    load_parameters(path; kwargs...)
    load_parameters(dict; kwargs...)
    load_parameters(nothing; kwargs...)

Build a [`Parameters`](@ref) by deep-merging a TOML file (or a nested
`Dict`) onto the built-in defaults. Keyword arguments override the result
and may use either dotted names (`eta=...`) or section-qualified names
(`N_eff=3.2`).

`path=nothing` (or no argument) returns defaults plus any kwargs.
"""
load_parameters(; kwargs...) = load_parameters(nothing; kwargs...)

function load_parameters(path::AbstractString; kwargs...)
    dict = TOML.parsefile(path)
    return load_parameters(dict; config_dir=dirname(abspath(path)), kwargs...)
end

function load_parameters(dict::AbstractDict; config_dir::AbstractString="", kwargs...)
    merged = deep_merge(_defaults_dict(), _normalize_toml(dict))
    kwargs_dict = _kwargs_to_dict(kwargs)
    if !isempty(kwargs_dict)
        merged = deep_merge(merged, kwargs_dict)
    end
    p = _parameters_from_dict(merged)
    return _finalize_parameters(p, config_dir)
end

function load_parameters(::Nothing; kwargs...)
    if isempty(kwargs)
        return default_parameters()
    end
    return load_parameters(Dict{String,Any}(); kwargs...)
end

"""Recursive dict merge. Values in `over` win; nested dicts are merged."""
function deep_merge(base::AbstractDict, over::AbstractDict)
    result = Dict{String,Any}(String(k) => _copy_val(v) for (k, v) in base)
    for (k, v) in over
        key = String(k)
        if v isa AbstractDict && haskey(result, key) && result[key] isa AbstractDict
            result[key] = deep_merge(result[key], v)
        else
            result[key] = _copy_val(v)
        end
    end
    return result
end

_copy_val(v::AbstractDict) = Dict{String,Any}(String(k) => _copy_val(x) for (k, x) in v)
_copy_val(v::AbstractVector) = [_copy_val(x) for x in v]
_copy_val(v) = v

function _defaults_dict()
    # Use the raw kwdef defaults so derived fields such as omega_b_h2 stay
    # `nothing` until finalize. Otherwise a user-supplied `eta` would be
    # overwritten by the derived default omega_b_h2.
    return Dict{String,Any}(
        "constants" => _struct_to_dict(PhysicalConstants{Float64}()),
        "cosmology" => _struct_to_dict(CosmologySettings{Float64}()),
        "numerical" => _struct_to_dict(NumericalSettings{Float64}()),
        "network" => _struct_to_dict(NetworkSettings()),
    )
end

function _struct_to_dict(s)
    d = Dict{String,Any}()
    for name in fieldnames(typeof(s))
        v = getfield(s, name)
        d[String(name)] = v === nothing ? nothing : v
    end
    return d
end

function _normalize_toml(dict::AbstractDict)
    out = Dict{String,Any}()
    for (k, v) in dict
        key = String(k)
        if v isa AbstractDict
            out[key] = _normalize_toml(v)
        else
            out[key] = v
        end
    end
    return out
end

# Flatten kwargs such as eta=..., cosmology_type="stretch", or
# stretch_S0=1.2 into the nested default layout.
const _FIELD_HOME = let
    homes = Dict{String,String}()
    for (section, type) in (
        "constants" => PhysicalConstants{Float64},
        "cosmology" => CosmologySettings{Float64},
        "numerical" => NumericalSettings{Float64},
        "network" => NetworkSettings,
    )
        for f in fieldnames(type)
            homes[String(f)] = section
        end
    end
    homes
end

function _kwargs_to_dict(kwargs)
    nested = Dict{String,Any}()
    for (k, v) in pairs(kwargs)
        name = String(k)
        if haskey(_FIELD_HOME, name)
            section = _FIELD_HOME[name]
            get!(Dict{String,Any}, nested, section)[name] = v
        elseif occursin("_", name)
            # allow cosmology_type = :stretch
            sec, rest = split(name, '_'; limit=2)
            if sec in ("constants", "cosmology", "numerical", "network")
                get!(Dict{String,Any}, nested, sec)[rest] = v
            else
                throw(ArgumentError("Unknown parameter keyword :$k"))
            end
        else
            throw(ArgumentError("Unknown parameter keyword :$k"))
        end
    end
    return nested
end

function _parameters_from_dict(d::AbstractDict)
    cst = _build_struct(PhysicalConstants{Float64}, d["constants"])
    cos = _build_struct(CosmologySettings{Float64}, d["cosmology"])
    num = _build_struct(NumericalSettings{Float64}, d["numerical"])
    net = _build_struct(NetworkSettings, d["network"])
    return Parameters{Float64}(cst, cos, num, net)
end

function _build_struct(::Type{S}, d::AbstractDict) where {S}
    pairs_nt = Pair{Symbol,Any}[]
    for name in fieldnames(S)
        key = String(name)
        haskey(d, key) || continue
        push!(pairs_nt, name => _coerce(fieldtype(S, name), d[key]))
    end
    return S(; pairs_nt...)
end

function _coerce(::Type{T}, v) where {T}
    v isa T && return v
    return _convert_to(T, v)
end

_convert_to(::Type{Any}, v) = v
_convert_to(::Type{String}, v) = string(v)
_convert_to(::Type{Symbol}, v::Symbol) = v
function _convert_to(::Type{Symbol}, v::AbstractString)
    s = replace(replace(v, "-" => "_"), "," => "_")
    sl = lowercase(s)
    sl in ("t_h", "th") && return :T_H
    sl in ("t_t", "tt", "t_time") && return :T_t
    return Symbol(s)
end
_convert_to(::Type{Int}, v::Integer) = Int(v)
_convert_to(::Type{Vector{String}}, v::AbstractVector) = String[string(x) for x in v]
_convert_to(::Type{T}, v::Real) where {T<:Real} = T(v)
_convert_to(::Type{Union{T,Nothing}}, ::Nothing) where {T} = nothing
_convert_to(::Type{Union{T,Nothing}}, v) where {T} = _coerce(T, v)
_convert_to(::Type{T}, v) where {T} = convert(T, v)

function _finalize_parameters(p::Parameters{T}, config_dir::AbstractString) where {T}
    cst = p.constants
    cos = p.cosmology

    eta = cos.eta
    ombh2 = cos.omega_b_h2
    if ombh2 !== nothing
        eta_from_om = T(eta_from_ombh2(ombh2, cos.T_cmb, cst))
        if !isapprox(eta, eta_from_om; rtol=1e-3, atol=0) &&
           !isapprox(eta, CosmologySettings{T}().eta; rtol=0, atol=0)
            @warn "both eta and omega_b_h2 were set; using omega_b_h2 = $ombh2 → η = $eta_from_om"
        end
        eta = eta_from_om
    else
        ombh2 = T(ombh2_from_eta(eta, cos.T_cmb, cst))
    end

    file = cos.file
    if !isempty(file) && !isabspath(file) && !isempty(config_dir)
        candidate = joinpath(config_dir, file)
        if isfile(candidate)
            file = candidate
        end
    end

    cos = CosmologySettings{T}(
        type = cos.type,
        eta = eta,
        omega_b_h2 = ombh2,
        N_eff = cos.N_eff,
        tau_n = cos.tau_n,
        T_cmb = cos.T_cmb,
        stretch_mode = cos.stretch_mode,
        stretch_law = cos.stretch_law,
        stretch_S0 = cos.stretch_S0,
        stretch_A = cos.stretch_A,
        stretch_n = cos.stretch_n,
        stretch_T_ref = cos.stretch_T_ref,
        fossil_law = cos.fossil_law,
        fossil_A = cos.fossil_A,
        fossil_n = cos.fossil_n,
        fossil_T_ref = cos.fossil_T_ref,
        file = file,
        table_columns = cos.table_columns,
    )
    p = Parameters{T}(cst, cos, p.numerical, apply_method_pack(p.network))
    validate_parameters(p)
    return p
end

"""Throw if a configuration is internally inconsistent."""
function validate_parameters(p::Parameters)
    c = p.cosmology
    n = p.numerical
    c.eta > 0 || throw(ArgumentError("eta must be positive, got $(c.eta)"))
    c.N_eff >= 0 || throw(ArgumentError("N_eff must be ≥ 0, got $(c.N_eff)"))
    c.tau_n > 0 || throw(ArgumentError("tau_n must be positive, got $(c.tau_n)"))
    c.T_cmb > 0 || throw(ArgumentError("T_cmb must be positive, got $(c.T_cmb)"))
    n.T_start > n.T_end || throw(ArgumentError("T_start must exceed T_end"))
    n.T_end > 0 || throw(ArgumentError("T_end must be positive"))
    n.reltol > 0 && n.abstol >= 0 || throw(ArgumentError("tolerances must be non-negative"))
    n.max_steps > 0 || throw(ArgumentError("max_steps must be positive"))
    n.dlogT > 0 || throw(ArgumentError("dlogT must be positive"))
    c.type in (:standard, :stretch, :fossil, :custom, :tabulated) ||
        throw(ArgumentError("unknown cosmology type $(c.type)"))
    c.stretch_mode in (:hubble, :time) ||
        throw(ArgumentError("stretch_mode must be :hubble or :time"))
    c.stretch_law in (:constant, :power, :log) ||
        throw(ArgumentError("unknown stretch_law $(c.stretch_law)"))
    if c.type in (:custom, :tabulated)
        isempty(c.file) && throw(ArgumentError("cosmology type $(c.type) requires cosmology.file"))
        isfile(c.file) || throw(ArgumentError("cosmology.file not found: $(c.file)"))
    end
    if c.stretch_S0 <= 0
        throw(ArgumentError("stretch_S0 must be positive"))
    end
    isempty(p.network.isotopes) && throw(ArgumentError("network.isotopes is empty"))
    p.network.methods in ("both", "latest", "traditional") ||
        throw(ArgumentError("unknown network.methods $(p.network.methods)"))
    if p.network.methods != "both"
        p.network.rate_set in ("stub", "skm92", "modern") ||
            throw(ArgumentError("unknown rate_set $(p.network.rate_set)"))
        p.network.weak_coulomb isa Bool ||
            throw(ArgumentError("weak_coulomb must be resolved to Bool (got $(p.network.weak_coulomb))"))
        p.network.weak_radiative isa Bool ||
            throw(ArgumentError("weak_radiative must be resolved to Bool (got $(p.network.weak_radiative))"))
    end
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", p::Parameters)
    c = p.cosmology
    println(io, "CosmoBBN parameters")
    println(io, "  cosmology type : ", c.type)
    println(io, "  η              : ", c.eta)
    println(io, "  Ω_b h²         : ", c.omega_b_h2)
    println(io, "  N_eff          : ", c.N_eff)
    println(io, "  τ_n            : ", c.tau_n, " s")
    println(io, "  T_CMB          : ", c.T_cmb, " K")
    println(io, "  T window       : ", p.numerical.T_start, " → ", p.numerical.T_end, " MeV")
    println(io, "  methods        : ", p.network.methods,
            "  (rates=", p.network.rate_set,
            ", coulomb=", p.network.weak_coulomb,
            ", radiative=", p.network.weak_radiative, ")")
    print(io,   "  isotopes       : ", join(p.network.isotopes, ", "))
end
