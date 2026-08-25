# Temperature-stepping driver.
#
# Weak n↔p and the SKM92 strong network are advanced together with
# Kawano's linearized implicit Euler step. The network talks only to the
# AbstractCosmology interface.

"""Result of a [`run_bbn`](@ref) integration."""
struct BBNResult{C,T}
    parameters::Parameters{T}
    cosmology::C
    network::Network
    T::Vector{T}
    t::Vector{T}
    H::Vector{T}
    Y::Matrix{T}                 # size (n_samples, n_isotopes)
    Y_final::Dict{String,T}
    n_over_p::T
    implied_Yp::T                # leftover-n estimate; kept as a diagnostic
    Yp::T                        # ⁴He mass fraction 4 Y_He4
    H2_over_H::T
    He3_over_H::T                # (Y_He3 + Y_T) / Y_p
    Li7_over_H::T                # (Y_Li7 + Y_Be7) / Y_p
    Li6_over_H::T
    Be7_over_H::T
    success::Bool
    message::String
end

function Base.show(io::IO, ::MIME"text/plain", r::BBNResult)
    println(io, "BBNResult (", r.success ? "ok" : "failed",
            "; methods=", r.parameters.network.methods, ")")
    _print_assumptions(io, r.parameters, r.cosmology)
    println(io, "  samples        : ", length(r.T), "  (", r.T[1], " → ", r.T[end], " MeV)")
    _print_headline_row(io, "  value:", r)
    println(io)
    _print_obs_table(io, r)
    println(io, "  n/p @ T_nuc    : ", r.n_over_p)
    println(io, "  implied Y_p    : ", r.implied_Yp, "   (leftover-n estimate)")
    r.success || print(io, "  message        : ", r.message)
end

# Published SM tables used only as comparison columns. Residuals are a
# like-for-like lock only when the run used that paper's cosmology inputs.
const ALTERBBN_SM_TABLE = (
    name = "AlterBBN v2",
    Yp = 0.2472,
    H2_over_H = 2.459e-5,
    He3_over_H = 1.033e-5,
    Li7_over_H = 5.382e-10,
    Li6_over_H = 1.083e-14,
    Be7_over_H = 5.094e-10,
)
const PRIMAT_SM_TABLE = (
    name = "PRIMAT 2021",
    Yp = 0.24721,
    H2_over_H = 2.439e-5,
    He3_over_H = 1.039e-5,
    Li7_over_H = 5.464e-10,
    Li6_over_H = NaN,
    Be7_over_H = NaN,
)

# What the universe had — spectroscopic primordial abundances, not a BBN code.
# PDG 2024 BBN review (Yp, D/H); ³He is a Galactic upper limit (Bania 2002),
# not a clean primordial central value. ⁷Li is the Spite-plateau value
# (Sbordone et al. 2010 / PDG); standard BBN overpredicts it by ~3.
const OBSERVED_PRIMORDIAL = (
    name = "observed",
    Yp = 0.245,
    Yp_err = 0.003,
    H2_over_H = 2.547e-5,
    H2_err = 0.029e-5,
    He3_over_H = 1.1e-5,
    He3_is_upper = true,
    Li7_over_H = 1.6e-10,
    Li7_err = 0.3e-10,
    cite = "PDG 2024 BBN review; ³He Bania 2002 upper limit; ⁷Li Spite plateau",
)

# Method-spread floors, not a Monte Carlo. Combined in quadrature with
# the observational errors inside observation_verdict.
# Yp ~0.2 %: pack/PRIMAT helium residual. D/H ~3 %: Leonard vs Gómez Iñesta.
const THEORY_ERR_YP_REL = 0.002
const THEORY_ERR_DH_REL = 0.03

"""Same cosmology, two method packs. Default `run_bbn()` return type."""
struct BBNCompare{C,T}
    traditional::BBNResult{C,T}
    latest::BBNResult{C,T}
end

function Base.getproperty(c::BBNCompare, s::Symbol)
    s === :traditional && return getfield(c, :traditional)
    s === :latest && return getfield(c, :latest)
    s === :success && return getfield(c, :traditional).success && getfield(c, :latest).success
    return getproperty(getfield(c, :latest), s)
end

Base.propertynames(::BBNCompare, ::Bool=false) =
    (:traditional, :latest, :success, :parameters, :cosmology, :network,
     :Yp, :H2_over_H, :He3_over_H, :Li7_over_H, :Li6_over_H, :Be7_over_H)

function Base.show(io::IO, ::MIME"text/plain", c::BBNCompare)
    p = c.latest.parameters
    ok = c.success ? "ok" : "failed"
    println(io, "BBNCompare (", ok, "; same cosmology, two method packs)")
    _print_assumptions(io, p, c.latest.cosmology; methods_note="both")
    println(io)
    _print_pack_table(io, "traditional  (SKM92, Kawano weak)",
                      c.traditional, ALTERBBN_SM_TABLE,
                      _matches_alterbbn_lock(c.traditional.parameters))
    println(io)
    _print_pack_table(io, "latest  (Descouvemont + LUNA/Leonard, full weak)",
                      c.latest, PRIMAT_SM_TABLE,
                      _matches_primat_lock(p))
    println(io)
    _print_obs_table(io, c.traditional, c.latest)
end

function _print_headline_row(io, label, r)
    @printf(io, "%-10s %.4e  %.4e  %.4e  %.4e  %.4e  %.4e\n",
            label, r.Yp, r.H2_over_H, r.He3_over_H,
            r.Li7_over_H, r.Li6_over_H, r.Be7_over_H)
end

function _print_pack_table(io, title, r, ref, lock_match)
    println(io, "  ", title)
    println(io, "             Yp         H2/H       He3/H      Li7/H      Li6/H      Be7/H")
    _print_headline_row(io, "  value:", r)
    @printf(io, "  %-9s %.4e  %.4e  %.4e  %.4e",
            ref.name * ":", ref.Yp, ref.H2_over_H, ref.He3_over_H, ref.Li7_over_H)
    if isfinite(ref.Li6_over_H)
        @printf(io, "  %.4e  %.4e", ref.Li6_over_H, ref.Be7_over_H)
    end
    println(io)
    @printf(io, "  resid:    %+.1f%%      %+.1f%%      %+.1f%%      %+.1f%%\n",
            100 * (r.Yp / ref.Yp - 1),
            100 * (r.H2_over_H / ref.H2_over_H - 1),
            100 * (r.He3_over_H / ref.He3_over_H - 1),
            100 * (r.Li7_over_H / ref.Li7_over_H - 1))
    if lock_match
        println(io, "  lock:     same inputs as the published SM table")
    else
        println(io, "  note:     published column is that paper's SM table, not this cosmology")
    end
    r.success || println(io, "  message:  ", r.message)
end

function _print_obs_table(io, results::BBNResult...)
    obs = OBSERVED_PRIMORDIAL
    println(io, "  vs observations  (", obs.cite, ")")
    println(io, "             Yp         H2/H       He3/H      Li7/H")
    @printf(io, "  observed: %.4e  %.4e  <%.2e  %.4e\n",
            obs.Yp, obs.H2_over_H, obs.He3_over_H, obs.Li7_over_H)
    @printf(io, "  ±        %.4e  %.4e   (upper)   %.4e\n",
            obs.Yp_err, obs.H2_err, obs.Li7_err)
    labels = length(results) == 2 ? ("trad:", "latest:") : ("  value:",)
    for (lab, r) in zip(labels, results)
        @printf(io, "  %-8s %.4e  %.4e  %.4e  %.4e\n",
                lab, r.Yp, r.H2_over_H, r.He3_over_H, r.Li7_over_H)
        v = observation_verdict(r)
        @printf(io, "  data:    Yp %+.1fσ_obs / %+.1fσ   D/H %+.1fσ_obs / %+.1fσ   ³He %s   ⁷Li ×%.1f\n",
                v.yp_sigma_obs, v.yp_sigma, v.dh_sigma_obs, v.dh_sigma,
                v.he3_ok ? "below limit" : "ABOVE limit", v.li7_factor)
        @printf(io, "  verdict: %-12s  χ²=%.2f (Yp+D/H, obs⊕theory, 2 dof)   ⁷Li not used\n",
                String(v.status), v.chi2)
    end
    println(io, "  lithium:  SM BBN overpredicts the Spite plateau by ~3; that is the")
    println(io, "            cosmological ⁷Li problem, not a solver failure.")
    println(io, "  verdict:  compatible |σ|<2   tension 2–3σ   excluded |σ|≥3")
    println(io, "            on Yp and D/H with obs⊕theory errors.")
    @printf(io, "            theory floor  Yp %.2f%%   D/H %.1f%%  (method spread, not MC).\n",
            100 * THEORY_ERR_YP_REL, 100 * THEORY_ERR_DH_REL)
    println(io, "            ³He above its limit promotes compatible→tension.")
end

"""
    ObservationVerdict

Observational call on one pack. Status uses Yp and D/H only, with
observational errors combined in quadrature with a stated theory floor
(`THEORY_ERR_YP_REL = 0.2 %`, `THEORY_ERR_DH_REL = 3 %`).

`compatible` if both combined |σ|<2, `tension` if the worst is in [2, 3),
`excluded` if any combined |σ|≥3. ⁷Li is reported and never used.
³He above the Bania upper limit promotes `compatible` to `tension`.
"""
struct ObservationVerdict
    status::Symbol
    chi2::Float64
    yp_sigma::Float64
    dh_sigma::Float64
    yp_sigma_obs::Float64
    dh_sigma_obs::Float64
    he3_ok::Bool
    li7_factor::Float64
end

"""
    observation_verdict(result)

Verdict against [`OBSERVED_PRIMORDIAL`](@ref). Combined σ uses
`hypot(obs_err, theory_floor × prediction)`. A [`BBNCompare`](@ref)
returns `(traditional = …, latest = …)`.
"""
function observation_verdict(r::BBNResult; obs=OBSERVED_PRIMORDIAL)
    yp_th = THEORY_ERR_YP_REL * r.Yp
    dh_th = THEORY_ERR_DH_REL * r.H2_over_H
    yp_err = hypot(obs.Yp_err, yp_th)
    dh_err = hypot(obs.H2_err, dh_th)
    yp_s = (r.Yp - obs.Yp) / yp_err
    dh_s = (r.H2_over_H - obs.H2_over_H) / dh_err
    yp_obs = (r.Yp - obs.Yp) / obs.Yp_err
    dh_obs = (r.H2_over_H - obs.H2_over_H) / obs.H2_err
    chi2 = yp_s^2 + dh_s^2
    worst = max(abs(yp_s), abs(dh_s))
    status = worst ≥ 3 ? :excluded : (worst ≥ 2 ? :tension : :compatible)
    he3_ok = r.He3_over_H < obs.He3_over_H
    if !he3_ok && status === :compatible
        status = :tension
    end
    return ObservationVerdict(status, chi2, yp_s, dh_s, yp_obs, dh_obs, he3_ok,
                              r.Li7_over_H / obs.Li7_over_H)
end

function observation_verdict(c::BBNCompare; kwargs...)
    return (traditional = observation_verdict(c.traditional; kwargs...),
            latest = observation_verdict(c.latest; kwargs...))
end

function _print_assumptions(io, p::Parameters, cosmo; methods_note=nothing)
    c = p.cosmology
    n = p.network
    methods = methods_note === nothing ? n.methods : methods_note
    println(io, "  assumptions this run")
    println(io, "    H(T)     : ", _hubble_assumption(cosmo, p))
    @printf(io, "    η        : %.6e\n", c.eta)
    if c.omega_b_h2 !== nothing
        @printf(io, "    Ω_b h²   : %.5f\n", c.omega_b_h2)
    end
    println(io, "    N_eff    : ", c.N_eff)
    println(io, "    τ_n      : ", c.tau_n, " s")
    println(io, "    T_CMB    : ", c.T_cmb, " K")
    println(io, "    methods  : ", methods)
    if methods != "both"
        println(io, "    rates    : ", n.rate_set,
                "   weak: coulomb=", n.weak_coulomb,
                " radiative=", n.weak_radiative)
    else
        println(io, "    packs    : traditional=skm92/Kawano   latest=modern/full weak")
    end
    println(io, "    T window : ", p.numerical.T_start, " → ", p.numerical.T_end, " MeV")
    println(io, "    lock file: ", _lock_file_hint(p))
end

function _hubble_assumption(cosmo, p::Parameters)
    cs = p.cosmology
    cosmo isa StretchedCosmology &&
        return "stretch $(cosmo.mode)  S0=$(cs.stretch_S0) law=$(cs.stretch_law)"
    cs.type === :stretch &&
        return "stretch $(cs.stretch_mode)  S0=$(cs.stretch_S0) law=$(cs.stretch_law)"
    cosmo isa FossilCosmology &&
        return "fossil extra ρ  A=$(cs.fossil_A) n=$(cs.fossil_n) law=$(cs.fossil_law)"
    cs.type === :fossil &&
        return "fossil extra ρ  A=$(cs.fossil_A) n=$(cs.fossil_n) law=$(cs.fossil_law)"
    cosmo isa FunctionCosmology &&
        return isempty(cs.file) ? "custom H(T) (injected function)" : "custom H(T)  file=$(cs.file)"
    cs.type === :custom &&
        return "custom H(T)  file=$(cs.file)"
    cosmo isa TabulatedCosmology &&
        return "tabulated $(cs.table_columns)  file=$(cs.file)"
    cs.type === :tabulated &&
        return "tabulated $(cs.table_columns)  file=$(cs.file)"
    return "standard Friedmann (SM plasma γ+e±+N_eff ν)"
end

function _lock_file_hint(p::Parameters)
    _matches_alterbbn_lock(p) &&
        return "matches configs/alterbbn_sm.toml  (AlterBBN v2 SM inputs)"
    _matches_primat_lock(p) &&
        return "matches configs/latest_sm.toml  (PRIMAT 2021 SM inputs)"
    return "not a published lock file  (AlterBBN SM: η=6.09e-10, τ_n=880.2 s;  PRIMAT 2021: Ω_b h²=0.02242, τ_n=879.4 s)"
end

function _matches_alterbbn_lock(p::Parameters)
    c = p.cosmology
    return c.type === :standard &&
           isapprox(c.eta, 6.09e-10; rtol=2e-3) &&
           isapprox(c.N_eff, 3.046; atol=0.002) &&
           isapprox(c.tau_n, 880.2; atol=0.05)
end

function _matches_primat_lock(p::Parameters)
    c = p.cosmology
    om = c.omega_b_h2
    return c.type === :standard &&
           om !== nothing && isapprox(om, 0.02242; rtol=5e-4) &&
           isapprox(c.N_eff, 3.044; atol=0.002) &&
           isapprox(c.tau_n, 879.4; atol=0.05)
end

"""
    run_bbn()
    run_bbn(config)
    run_bbn(config; eta=..., N_eff=..., cosmology=..., network=...)

Run a BBN integration.

By default (`methods = "both"`) this integrates the traditional and latest
packs on the **same** cosmology and returns a [`BBNCompare`](@ref) with
two theory-lock tables plus a table against measured primordial
abundances (the universe, including the ⁷Li problem). Set
`methods = "traditional"` or `"latest"` — or pass `network=` — for a
single [`BBNResult`](@ref).

`config` may be `nothing` (defaults), a path to a TOML file, a `Dict`,
or a ready [`Parameters`](@ref). Keyword arguments overlay the parameters.
Pass `cosmology=` or `network=` to inject already-built objects and skip
the factory.
"""
run_bbn(; kwargs...) = run_bbn(nothing; kwargs...)

function run_bbn(config; cosmology=nothing, network=nothing, kwargs...)
    p = config isa Parameters ? config : load_parameters(config; kwargs...)
    if !isempty(kwargs) && config isa Parameters
        p = load_parameters(_defaults_from(p); kwargs...)
    end
    cosmo = cosmology === nothing ? build_cosmology(p) : cosmology
    network !== nothing && return _integrate(p, cosmo, network)
    p.network.methods == "both" && return _run_both(p, cosmo)
    return _integrate(p, cosmo, Network(p))
end

function _parameters_with_methods(p::Parameters, methods::AbstractString)
    net = apply_method_pack(NetworkSettings(
        methods = methods,
        isotopes = p.network.isotopes,
        include_weak = p.network.include_weak,
        include_strong = p.network.include_strong,
    ))
    return Parameters(p.constants, p.cosmology, p.numerical, net)
end

function _run_both(p::Parameters, cosmo::AbstractCosmology)
    pt = _parameters_with_methods(p, "traditional")
    pl = _parameters_with_methods(p, "latest")
    trad = _integrate(pt, cosmo, Network(pt))
    late = _integrate(pl, cosmo, Network(pl))
    return BBNCompare(trad, late)
end

function _defaults_from(p::Parameters)
    return Dict{String,Any}(
        "constants" => _struct_to_dict(p.constants),
        "cosmology" => _struct_to_dict(p.cosmology),
        "numerical" => _struct_to_dict(p.numerical),
        "network" => _struct_to_dict(p.network),
    )
end

# Overlay pathologies CosmoBBN used to throw out of `run_bbn`. Other numeric
# failures (max_steps, dT/dt, non-finite Y) already return success=false.
# DomainError: S(T)≤0 or ρ<0 (often at time_of_T's T_high = 50 MeV).
# SingularException(9): implicit Euler (I + Δt A) \ Y on the 9-isotope net
# when S is huge (high n, low T_ref) and Δt blows up.
_is_unphysical_overlay(e::DomainError) = true
_is_unphysical_overlay(e::LinearAlgebra.SingularException) = true
_is_unphysical_overlay(_) = false

function _integrate(p::Parameters{S}, cosmo::AbstractCosmology, net::Network) where {S}
    nset = p.numerical
    T = S(nset.T_start)
    Tend = S(nset.T_end)
    dlogT = S(nset.dlogT)
    Tnuc = S(nset.T_nucleosynthesis)
    rhob0 = baryon_mass_density(cosmo, T)
    state = initial_abundances(net, T, constants(cosmo); rhob=rhob0)
    Y = state.Y
    weak = WeakRateTable(cosmo, Tend * 0.5, T * 1.05;
                        coulomb=net.weak_coulomb, radiative=net.weak_radiative)
    Awork = zeros(S, length(net), length(net))

    Ts = S[T]
    t = zero(S)
    ts = S[zero(S)]
    Hs = S[S(NaN)]
    Yhist = S[Y[i] for i in 1:length(net), _ in 1:1]

    n_over_p = Y[net["n"]] / max(Y[net["p"]], eps(S))
    captured_np = false

    success = true
    message = ""
    steps = 0

    try
        t = S(time_of_T(cosmo, T))
        ts[1] = t
        Hs[1] = S(hubble(cosmo, T))

        # Implicit Euler is stable on a geometric T grid. Adaptive refinement
        # of Δln T is unnecessary and was collapsing to million-step crawls.
        while T > Tend
            steps += 1
            if steps > nset.max_steps
                success = false
                message = "hit max_steps=$(nset.max_steps) at T=$T MeV"
                break
            end

            T_next = max(T * exp(-dlogT), Tend)
            T_mid = sqrt(T * T_next)
            Tdot = dTdt(cosmo, T_mid)
            if !(Tdot < 0)
                success = false
                message = "dT/dt is not negative at T=$T_mid MeV (got $Tdot)"
                break
            end
            Δt = (T_next - T) / Tdot
            if Δt <= 0
                success = false
                message = "non-positive Δt=$Δt at T=$T"
                break
            end

            implicit_step!(Y, Δt, T_mid, cosmo, net; weak=weak, A=Awork)
            if any(!isfinite, Y)
                success = false
                message = "non-finite abundance at T=$T_mid MeV"
                break
            end

            T = T_next
            t += Δt
            push!(Ts, T)
            push!(ts, t)
            push!(Hs, hubble(cosmo, T))
            Yhist = hcat(Yhist, Y)

            if !captured_np && T <= Tnuc
                n_over_p = Y[net["n"]] / max(Y[net["p"]], eps(T))
                captured_np = true
            end
        end
    catch e
        e isa InterruptException && rethrow()
        if _is_unphysical_overlay(e)
            success = false
            message = sprint(showerror, e)
        else
            rethrow()
        end
    end

    if !captured_np
        n_over_p = Y[net["n"]] / max(Y[net["p"]], eps(T))
    end
    implied_Yp = 2 * n_over_p / (1 + n_over_p)
    obs = _alterbbn_observables(Y, net)

    Y_final = Dict{String,S}(iso.name => Y[i] for (i, iso) in enumerate(net.isotopes))
    return BBNResult{typeof(cosmo),S}(
        p, cosmo, net, Ts, ts, Hs, Matrix(Yhist'), Y_final,
        n_over_p, implied_Yp,
        obs.Yp, obs.H2_over_H, obs.He3_over_H,
        obs.Li7_over_H, obs.Li6_over_H, obs.Be7_over_H,
        success, message,
    )
end

"""
    alterbbn_observables(Y, net)

AlterBBN `stand_cosmo` headline numbers from a number-per-baryon vector:

- `Yp`      = 4 Y_He4
- `H2/H`    = Y_D / Y_p
- `He3/H`   = (Y_He3 + Y_T) / Y_p     (T has decayed)
- `Li7/H`   = (Y_Li7 + Y_Be7) / Y_p   (⁷Be has decayed)
- `Li6/H`   = Y_Li6 / Y_p
- `Be7/H`   = Y_Be7 / Y_p             (still reported pre-decay)
"""
function _alterbbn_observables(Y, net::Network)
    gety(name) = haskey(net.index, name) ? Y[net[name]] : zero(eltype(Y))
    Yp_h = gety("p")
    Yp_h = Yp_h > 0 ? Yp_h : eps(eltype(Y))
    Yd = gety("D")
    Yt = gety("T")
    Yhe3 = gety("He3")
    Yhe4 = gety("He4")
    Yli6 = gety("Li6")
    Yli7 = gety("Li7")
    Ybe7 = gety("Be7")
    return (
        Yp = 4 * Yhe4,
        H2_over_H = Yd / Yp_h,
        He3_over_H = (Yhe3 + Yt) / Yp_h,
        Li7_over_H = (Yli7 + Ybe7) / Yp_h,
        Li6_over_H = Yli6 / Yp_h,
        Be7_over_H = Ybe7 / Yp_h,
    )
end

"""
    expansion_snapshot(cosmo, Ts)

Evaluate H, t, g_*, g_{*s}, T_ν on a list of temperatures. Useful for
hello-world prints and for comparing two cosmologies without running the
network.
"""
function expansion_snapshot(cosmo::AbstractCosmology, Ts)
    return [(
        T = T,
        H = hubble(cosmo, T),
        t = time_of_T(cosmo, T),
        gstar = gstar(cosmo, T),
        gstar_s = gstar_s(cosmo, T),
        T_nu = neutrino_temperature(cosmo, T),
        dTdt = dTdt(cosmo, T),
    ) for T in Ts]
end
