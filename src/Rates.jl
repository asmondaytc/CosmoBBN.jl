# Light-element rates: SKM92 / CF88 / Wagoner (traditional pack) plus a
# latest overlay (Descouvemont 2004, LUNA 2020 d(p,γ), Leonard 2006 d+d).
#
# Forward coefficients `f` are N_A ⟨σv⟩ in cm³ s⁻¹ mol⁻¹ (2-body) or s⁻¹
# (1-body). Reverse rates use Wagoner's `rev` and `Q9` factors, exactly as
# in Kawano's `sol`. The nuclear network never sees H(T) here.

"""T9 = T / 10^9 K, with T in MeV."""
t9_from_mev(T, c::PhysicalConstants) = T / (k_B_mev(c) * 1e9)

"""Baryon mass density in g cm⁻³."""
function baryon_mass_density(cosmo::AbstractCosmology, T)
    return baryon_density(cosmo, T) * constants(cosmo).m_H_g
end

_safeexp(x) = x > 80 ? exp(80) : (x < -80 ? zero(x) : exp(x))
_pos(x) = x > 0 ? x : zero(x)

# ---------------------------------------------------------------------------
# Forward rates vs T9. Clamped to T9 ∈ [10^{-3}, 15] where the fits live.
# ---------------------------------------------------------------------------

function _t9fac(T9)
    T9c = clamp(T9, 1e-3, 15.0)
    t913 = T9c^(1 / 3)
    t923 = t913 * t913
    t943 = t923 * t923
    t953 = T9c * t923
    t912 = sqrt(T9c)
    t932 = T9c * t912
    return (T9c, t913, t923, t943, t953, t912, t932)
end

# p(n,γ)D — Smith–Kawano–Malaney 1992
function rate_pn_d(T9)
    T9c, _, _, _, _, t912, t932 = _t9fac(T9)
    return _pos(4.742e4 * (1 - 0.8504 * t912 + 0.4895 * T9c - 0.09623 * t932
                           + 8.471e-3 * T9c^2 - 2.80e-4 * T9c * t932))
end

# D(n,γ)T — Wagoner 1969
rate_dn_t(T9) = 66.2 * (1 + 18.9 * first(_t9fac(T9)))

# ³He(n,γ)⁴He — Wagoner 1969
rate_he3n_he4(T9) = 6.62 * (1 + 905 * first(_t9fac(T9)))

# ³He(n,p)T — SKM 1992
function rate_he3n_tp(T9)
    T9c, _, _, _, _, t912, _ = _t9fac(T9)
    return _pos(7.21e8 * (1 - 0.508 * t912 + 0.228 * T9c))
end

# ⁷Be(n,p)⁷Li — SKM 1992
function rate_be7n_li7p(T9)
    T9c, _, _, _, _, t912, t932 = _t9fac(T9)
    t9a = T9c / (1 + 13.076 * T9c)
    t9a32 = t9a^1.5
    t9m32 = 1 / t932
    return _pos(2.675e9 * (1 - 0.560 * t912 + 0.179 * T9c - 0.0283 * t932
                           + 2.214e-3 * T9c^2 - 6.851e-5 * T9c * t932)
                + 9.391e8 * t9a32 * t9m32
                + 4.467e7 * t9m32 * _safeexp(-0.07486 / T9c))
end

# ⁶Li(n,α)T — CF88
function rate_li6n_ta(T9)
    T9c, _, _, _, _, _, t932 = _t9fac(T9)
    t9b = T9c / (1 + 49.18 * T9c)
    t9b32 = t9b^1.5
    t9m32 = 1 / t932
    return _pos(2.54e9 * t9m32 * _safeexp(-2.39 / T9c)
                + 1.68e8 * (1 - 0.261 * t9b32 / t932))
end

# ⁷Be(n,α)⁴He — Wagoner 1969
rate_be7n_aa(T9) = 2.05e4 * (1 + 3760 * first(_t9fac(T9)))

# D(p,γ)³He — SKM 1992
function rate_dp_he3(T9)
    T9c, t913, t923, t943, t953, _, _ = _t9fac(T9)
    t9m23 = 1 / t923
    return _pos(2.65e3 * t9m23 * _safeexp(-3.720 / t913)
                * (1 + 0.112 * t913 + 1.99 * t923 + 1.56 * T9c
                   + 0.162 * t943 + 0.324 * t953))
end

# T(p,γ)⁴He — CF88
function rate_tp_he4(T9)
    T9c, t913, t923, t943, t953, _, _ = _t9fac(T9)
    t9m23 = 1 / t923
    return _pos(2.20e4 * t9m23 * _safeexp(-3.869 / t913)
                * (1 + 0.108 * t913 + 1.68 * t923 + 1.26 * T9c
                   + 0.551 * t943 + 1.06 * t953))
end

# ⁶Li(p,α)³He — CF88
function rate_li6p_he3a(T9)
    T9c, t913, t923, t943, t953, _, t932 = _t9fac(T9)
    t9m23 = 1 / t923
    t9m32 = 1 / t932
    t9m1 = 1 / T9c
    return _pos(3.73e10 * t9m23 * _safeexp(-8.413 / t913 - (T9c / 5.50)^2)
                * (1 + 0.050 * t913 - 0.061 * t923 - 0.021 * T9c
                   + 0.006 * t943 + 0.005 * t953)
                + 1.33e10 * t9m32 * _safeexp(-17.763 / T9c)
                + 1.29e9 * t9m1 * _safeexp(-21.820 / T9c))
end

# ⁷Li(p,α)⁴He — SKM 1992
function rate_li7p_aa(T9)
    T9c, t913, t923, t943, t953, _, t932 = _t9fac(T9)
    t9m23 = 1 / t923
    t9m32 = 1 / t932
    t9d = T9c / (1 + 0.759 * T9c)
    t9d13 = t9d^(1 / 3)
    t9d56 = t9d^(5 / 6)
    return _pos(1.096e9 * t9m23 * _safeexp(-8.472 / t913)
                - 4.830e8 * t9d56 * t9m32 * _safeexp(-8.472 / t9d13)
                + 1.06e10 * t9m32 * _safeexp(-30.442 / T9c)
                + 1.56e5 * t9m23 * _safeexp(-8.472 / t913 - (T9c / 1.696)^2)
                  * (1 + 0.049 * t913 - 2.498 * t923 + 0.860 * T9c
                     + 3.518 * t943 + 3.08 * t953)
                + 1.55e6 * t9m32 * _safeexp(-4.478 / T9c))
end

# D(α,γ)⁶Li — CF88
function rate_da_li6(T9)
    T9c, t913, t923, t943, t953, _, t932 = _t9fac(T9)
    t9m23 = 1 / t923
    t9m32 = 1 / t932
    return _pos(30.1 * t9m23 * _safeexp(-7.423 / t913)
                * (1 + 0.056 * t913 - 4.85 * t923 + 8.85 * T9c
                   - 0.585 * t943 - 0.584 * t953)
                + 85.5 * t9m32 * _safeexp(-8.228 / T9c))
end

# T(α,γ)⁷Li — SKM 1992
function rate_ta_li7(T9)
    T9c, t913, t923, t943, t953, _, t932 = _t9fac(T9)
    t9m23 = 1 / t923
    t9m32 = 1 / t932
    t9e = T9c / (1 + 0.1378 * T9c)
    t9e13 = t9e^(1 / 3)
    t9e56 = t9e^(5 / 6)
    return _pos(3.032e5 * t9m23 * _safeexp(-8.090 / t913)
                * (1 + 0.0516 * t913 + 0.0229 * t923 + 8.28e-3 * T9c
                   - 3.28e-4 * t943 - 3.01e-4 * t953)
                + 5.109e5 * t9e56 * t9m32 * _safeexp(-8.068 / t9e13))
end

# ³He(α,γ)⁷Be — SKM 1992
function rate_he3a_be7(T9)
    T9c, t913, t923, t943, t953, _, t932 = _t9fac(T9)
    t9m23 = 1 / t923
    t9m32 = 1 / t932
    t9f = T9c / (1 + 0.1071 * T9c)
    t9f13 = t9f^(1 / 3)
    t9f56 = t9f^(5 / 6)
    return _pos(4.817e6 * t9m23 * _safeexp(-14.964 / t913)
                * (1 + 0.0325 * t913 - 1.04e-3 * t923 - 2.37e-4 * T9c
                   - 8.11e-5 * t943 - 4.69e-5 * t953)
                + 5.938e6 * t9f56 * t9m32 * _safeexp(-12.859 / t9f13))
end

# D(d,n)³He — SKM 1992
function rate_dd_nhe3(T9)
    T9c, t913, t923, t943, t953, _, _ = _t9fac(T9)
    t9m23 = 1 / t923
    return _pos(3.95e8 * t9m23 * _safeexp(-4.259 / t913)
                * (1 + 0.098 * t913 + 0.765 * t923 + 0.525 * T9c
                   + 9.61e-3 * t943 + 0.0167 * t953))
end

# D(d,p)T — SKM 1992
function rate_dd_pt(T9)
    T9c, t913, t923, t943, t953, _, _ = _t9fac(T9)
    t9m23 = 1 / t923
    return _pos(4.17e8 * t9m23 * _safeexp(-4.258 / t913)
                * (1 + 0.098 * t913 + 0.518 * t923 + 0.355 * T9c
                   - 0.010 * t943 - 0.018 * t953))
end

# T(d,n)⁴He — SKM 1992
function rate_td_nhe4(T9)
    T9c, t913, t923, t943, t953, _, _ = _t9fac(T9)
    t9m23 = 1 / t923
    return _pos(1.063e11 * t9m23 * _safeexp(-4.559 / t913 - (T9c / 0.0754)^2)
                * (1 + 0.092 * t913 - 0.375 * t923 - 0.242 * T9c
                   + 33.82 * t943 + 55.42 * t953)
                + 8.047e8 * t9m23 * _safeexp(-0.4857 / T9c))
end

# ³He(d,p)⁴He — SKM 1992
function rate_he3d_phe4(T9)
    T9c, t913, t923, t943, t953, t912, _ = _t9fac(T9)
    t9m23 = 1 / t923
    return _pos(5.021e10 * t9m23 * _safeexp(-7.144 / t913 - (T9c / 0.270)^2)
                * (1 + 0.058 * t913 + 0.603 * t923 + 0.245 * T9c
                   + 6.97 * t943 + 7.19 * t953)
                + 5.212e8 / t912 * _safeexp(-1.762 / T9c))
end

# ---------------------------------------------------------------------------
# Descouvemont et al., ADNDT 88, 203 (2004) [astro-ph/0407101]
#
# R-matrix evaluation of the 10 BBN charged-particle / transfer rates.
# Table V analytic fits (better than 5 % up to T9max):
#
#   charged:  N_A⟨σv⟩ = d0 T9^{-2/3} exp(−C0 / T9^{1/3}) (1 + Σ_{i=1}^3 d_i T9^i)
#   neutron:  N_A⟨σv⟩ = d0 (1 + Σ_{i=1}^3 d_i T9^i)
#
# Above T9max the cubic in T9 is untrustworthy, so the SKM92 shape is
# kept and renormalized to the Descouvemont value at T9max. p(n,γ)D is
# not in that evaluation (they use Chen & Savage); we keep Ando 2006.
# This is a 9-isotope NACRE-style evaluation, not a JINA REACLIB dump.
# ---------------------------------------------------------------------------

function _nacre_charged(T9, C0, d0, d1, d2, d3)
    T9c = clamp(T9, 1e-3, 15.0)
    t913 = T9c^(1 / 3)
    t923 = t913 * t913
    poly = 1 + T9c * (d1 + T9c * (d2 + T9c * d3))
    return _pos(d0 / t923 * _safeexp(-C0 / t913) * poly)
end

function _nacre_neutron(T9, d0, d1, d2, d3)
    T9c = clamp(T9, 1e-3, 15.0)
    poly = 1 + T9c * (d1 + T9c * (d2 + T9c * d3))
    return _pos(d0 * poly)
end

function _desc_or_skm(T9, T9max, desc, skm)
    T9c = clamp(T9, 1e-3, 15.0)
    T9c <= T9max && return desc(T9c)
    rmax = desc(T9max)
    smax = skm(T9max)
    return skm(T9c) * (smax > 0 ? rmax / smax : 1.0)
end

# p(n,γ)D — Ando et al. PRC 74, 025809 (2006): 1–2 % vs SKM in the BBN window
_bbn_scale(T9, s0) = 1 + (s0 - 1) / (1 + first(_t9fac(T9)))
rate_pn_d_ando(T9) = rate_pn_d(T9) * _bbn_scale(T9, 1.015)

# ²H(p,γ)³He — Descouvemont Table V, then LUNA 2020 / Yeh et al. 2020
# (+6 % in the BBN window vs the NACRE/Descouvemont family).
rate_dp_he3_desc(T9) = _desc_or_skm(T9, 0.8,
    t -> _nacre_charged(t, 3.7208, 2.173e3, 6.899, -4.442, 3.134),
    rate_dp_he3)
rate_dp_he3_modern(T9) = rate_dp_he3_desc(T9) * _bbn_scale(T9, 1.06)

# ²H(d,n)³He, ²H(d,p)³H — Leonard et al. PRC 73, 045801 (2006): +8 % vs SKM
rate_dd_nhe3_desc(T9) = _desc_or_skm(T9, 3.0,
    t -> _nacre_charged(t, 4.2586, 4.371e8, 1.737, -0.633, 0.109),
    rate_dd_nhe3)
rate_dd_pt_desc(T9) = _desc_or_skm(T9, 3.0,
    t -> _nacre_charged(t, 4.2586, 4.682e8, 0.745, -0.065, 0.003),
    rate_dd_pt)
rate_dd_nhe3_modern(T9) = rate_dd_nhe3(T9) * _bbn_scale(T9, 1.08)
rate_dd_pt_modern(T9)   = rate_dd_pt(T9)   * _bbn_scale(T9, 1.08)

# ³H(d,n)⁴He — Table V; T9max = 0.5 (resonant; cubic blows up above that)
rate_td_nhe4_modern(T9) = _desc_or_skm(T9, 0.5,
    t -> _nacre_charged(t, 4.5244, 8.656e10, 14.002, -59.683, 64.236),
    rate_td_nhe4)

# ³H(α,γ)⁷Li — Table V; T9max = 8
rate_ta_li7_modern(T9) = _desc_or_skm(T9, 8.0,
    t -> _nacre_charged(t, 8.0805, 7.717e5, -0.268, 0.068, -0.004),
    rate_ta_li7)

# ³He(n,p)³H — Table V neutron fit; T9max = 3
rate_he3n_tp_modern(T9) = _desc_or_skm(T9, 3.0,
    t -> _nacre_neutron(t, 6.505e8, -0.655, 0.445, -0.082),
    rate_he3n_tp)

# ³He(d,p)⁴He — Table V; T9max = 2
rate_he3d_phe4_modern(T9) = _desc_or_skm(T9, 2.0,
    t -> _nacre_charged(t, 7.1820, 5.477e10, 4.367, -4.329, 1.115),
    rate_he3d_phe4)

# ³He(α,γ)⁷Be — Table V; T9max = 8
rate_he3a_be7_modern(T9) = _desc_or_skm(T9, 8.0,
    t -> _nacre_charged(t, 12.827, 5.216e6, -0.235, 0.041, -0.002),
    rate_he3a_be7)

# ⁷Li(p,α)α — Table V; T9max = 7
rate_li7p_aa_modern(T9) = _desc_or_skm(T9, 7.0,
    t -> _nacre_charged(t, 8.4727, 8.309e8, 0.278, -0.018, 0.005),
    rate_li7p_aa)

# ⁷Be(n,p)⁷Li — Table V neutron fit; T9max = 0.2
rate_be7n_li7p_modern(T9) = _desc_or_skm(T9, 0.2,
    t -> _nacre_neutron(t, 4.609e9, -7.518, 53.093, -135.953),
    rate_be7n_li7p)

# ³He(³He,2p)⁴He — CF88 / NACRE. Destroys leftover ³He.
function rate_he3he3_2phe4(T9)
    T9c, t913, t923, t943, t953, _, _ = _t9fac(T9)
    t9m23 = 1 / t923
    return _pos(6.04e10 * t9m23 * _safeexp(-12.276 / t913)
                * (1 + 0.034 * t913 - 0.522 * t923 - 0.124 * T9c
                   + 0.353 * t943 + 0.213 * t953))
end

# ⁷Li(d,nα)⁴He, ⁷Be(d,pα)⁴He — CF88
function rate_li7d_naa(T9)
    _, t913, t923, _, _, _, _ = _t9fac(T9)
    return _pos(2.92e11 / t923 * _safeexp(-10.259 / t913))
end
function rate_be7d_paa(T9)
    _, t913, t923, _, _, _, _ = _t9fac(T9)
    return _pos(1.07e12 / t923 * _safeexp(-12.428 / t913))
end

# T → ³He + e + ν  (half-life 12.3 yr; negligible during BBN, used at freeze)
const TRITIUM_DECAY = 1.79e-9   # s^-1 (Kawano / Tilley et al. 1987)

# ---------------------------------------------------------------------------
# Reaction table
# ---------------------------------------------------------------------------

"""
Reaction kinds follow Kawano `iform`:

- `:decay`     type 1  i → l
- `:capture`   type 2  i + j → l + γ
- `:transfer`  type 3  i + j → k + l
- `:two_out`   type 5  i + j → l + l
- `:two_in`    type 6  i + i → k + l

`rev` and `Q9` are the Wagoner reverse-rate coefficients.
"""
struct Reaction
    kind::Symbol
    i::String
    j::String
    k::String
    l::String
    rev::Float64
    Q9::Float64
    forward::Function
end

const SKM92_REACTIONS = Reaction[
    # radiative captures
    Reaction(:capture,  "p",   "n",   "",    "D",   0.471,  25.82,   rate_pn_d),
    Reaction(:capture,  "D",   "n",   "",    "T",   1.63,   72.62,   rate_dn_t),
    Reaction(:capture,  "He3", "n",   "",    "He4", 2.61,  238.81,   rate_he3n_he4),
    Reaction(:capture,  "D",   "p",   "",    "He3", 1.63,   63.750,  rate_dp_he3),
    Reaction(:capture,  "T",   "p",   "",    "He4", 2.61,  229.932,  rate_tp_he4),
    Reaction(:capture,  "He4", "D",   "",    "Li6", 1.53,   17.118,  rate_da_li6),
    Reaction(:capture,  "He4", "T",   "",    "Li7", 1.11,   28.640,  rate_ta_li7),
    Reaction(:capture,  "He4", "He3", "",    "Be7", 1.11,   18.423,  rate_he3a_be7),
    # transfers
    Reaction(:transfer, "He3", "n",   "p",   "T",   1.002,   8.863,  rate_he3n_tp),
    Reaction(:transfer, "Be7", "n",   "p",   "Li7", 0.998,  19.081,  rate_be7n_li7p),
    Reaction(:transfer, "Li6", "n",   "T",   "He4", 1.070,  55.494,  rate_li6n_ta),
    Reaction(:transfer, "Li6", "p",   "He3", "He4", 1.07,   46.631,  rate_li6p_he3a),
    Reaction(:transfer, "T",   "D",   "n",   "He4", 5.54,  204.117,  rate_td_nhe4),
    Reaction(:transfer, "He3", "D",   "p",   "He4", 5.55,  212.980,  rate_he3d_phe4),
    # two identical products
    Reaction(:two_out,  "Li7", "p",   "",    "He4", 4.69,  201.291,  rate_li7p_aa),
    Reaction(:two_out,  "Be7", "n",   "",    "He4", 4.70,  220.39,   rate_be7n_aa),
    # two identical reactants
    Reaction(:two_in,   "D",   "",    "n",   "He3", 1.73,   37.935,  rate_dd_nhe3),
    Reaction(:two_in,   "D",   "",    "p",   "T",   1.73,   46.798,  rate_dd_pt),
    # ³He destruction and late Li/Be burning
    Reaction(:two_in_pp, "He3", "",   "p",   "He4", 3.39,  149.230,  rate_he3he3_2phe4),
    Reaction(:three_out, "Li7", "D",  "n",   "He4", 9.95,  175.476,  rate_li7d_naa),
    Reaction(:three_out, "Be7", "D",  "p",   "He4", 9.97,  194.557,  rate_be7d_paa),
    # late-time T decay (contributes after BBN; tiny during the run)
    Reaction(:decay,    "T",   "",    "",    "He3", 0.0,     0.0,    _ -> TRITIUM_DECAY),
]

const MODERN_REACTIONS = Reaction[
    Reaction(:capture,  "p",   "n",   "",    "D",   0.471,  25.82,   rate_pn_d_ando),
    Reaction(:capture,  "D",   "n",   "",    "T",   1.63,   72.62,   rate_dn_t),
    Reaction(:capture,  "He3", "n",   "",    "He4", 2.61,  238.81,   rate_he3n_he4),
    Reaction(:capture,  "D",   "p",   "",    "He3", 1.63,   63.750,  rate_dp_he3_modern),
    Reaction(:capture,  "T",   "p",   "",    "He4", 2.61,  229.932,  rate_tp_he4),
    Reaction(:capture,  "He4", "D",   "",    "Li6", 1.53,   17.118,  rate_da_li6),
    Reaction(:capture,  "He4", "T",   "",    "Li7", 1.11,   28.640,  rate_ta_li7_modern),
    Reaction(:capture,  "He4", "He3", "",    "Be7", 1.11,   18.423,  rate_he3a_be7_modern),
    Reaction(:transfer, "He3", "n",   "p",   "T",   1.002,   8.863,  rate_he3n_tp_modern),
    Reaction(:transfer, "Be7", "n",   "p",   "Li7", 0.998,  19.081,  rate_be7n_li7p_modern),
    Reaction(:transfer, "Li6", "n",   "T",   "He4", 1.070,  55.494,  rate_li6n_ta),
    Reaction(:transfer, "Li6", "p",   "He3", "He4", 1.07,   46.631,  rate_li6p_he3a),
    Reaction(:transfer, "T",   "D",   "n",   "He4", 5.54,  204.117,  rate_td_nhe4_modern),
    Reaction(:transfer, "He3", "D",   "p",   "He4", 5.55,  212.980,  rate_he3d_phe4_modern),
    Reaction(:two_out,  "Li7", "p",   "",    "He4", 4.69,  201.291,  rate_li7p_aa_modern),
    Reaction(:two_out,  "Be7", "n",   "",    "He4", 4.70,  220.39,   rate_be7n_aa),
    Reaction(:two_in,   "D",   "",    "n",   "He3", 1.73,   37.935,  rate_dd_nhe3_modern),
    Reaction(:two_in,   "D",   "",    "p",   "T",   1.73,   46.798,  rate_dd_pt_modern),
    Reaction(:two_in_pp, "He3", "",   "p",   "He4", 3.39,  149.230,  rate_he3he3_2phe4),
    Reaction(:three_out, "Li7", "D",  "n",   "He4", 9.95,  175.476,  rate_li7d_naa),
    Reaction(:three_out, "Be7", "D",  "p",   "He4", 9.97,  194.557,  rate_be7d_paa),
    Reaction(:decay,    "T",   "",    "",    "He3", 0.0,     0.0,    _ -> TRITIUM_DECAY),
]

function reactions_for(rate_set::AbstractString)
    rate_set == "modern" && return MODERN_REACTIONS
    rate_set == "skm92"  && return SKM92_REACTIONS
    rate_set == "stub"   && return Reaction[]
    throw(ArgumentError("unknown rate set '$rate_set'"))
end

function _idx(net::Network, name::AbstractString)
    isempty(name) && return 0
    return get(net.index, name, 0)
end

function _all_present(net::Network, rx::Reaction)
    for s in (rx.i, rx.j, rx.k, rx.l)
        isempty(s) && continue
        haskey(net.index, s) || return false
    end
    return true
end

"""Nuclear statistical equilibrium deuterium (Kawano start, Ref. 7)."""
function nse_deuterium(Yn, Yp, T, rhob, c::PhysicalConstants)
    T9 = t9_from_mev(T, c)
    T9 = max(T9, 1e-6)
    return Yn * Yp * rhob * _safeexp(25.82 / T9) / (0.471e10 * T9^1.5)
end

# ---------------------------------------------------------------------------
# Linearized implicit Euler (Kawano `sol`)
# ---------------------------------------------------------------------------

"""
    fill_rate_matrix!(A, Y, T, rhob, net, cosmo)

Add linearized weak + strong contributions so that `dY/dt = -A*Y`.
`A` is zeroed first.
"""
function fill_rate_matrix!(A::AbstractMatrix, Y, T, rhob, net::Network,
                           cosmo::AbstractCosmology; weak=nothing)
    fill!(A, 0)
    n = length(net)
    size(A) == (n, n) || throw(DimensionMismatch("rate matrix size"))

    if net.include_weak
        in_ = net["n"]
        ip = net["p"]
        if weak === nothing
            λn = lambda_n_to_p(T, neutrino_temperature(cosmo, T),
                               neutron_lifetime(cosmo), constants(cosmo);
                               coulomb=net.weak_coulomb,
                               radiative=net.weak_radiative)
            λp = lambda_p_to_n(T, neutrino_temperature(cosmo, T),
                               neutron_lifetime(cosmo), constants(cosmo);
                               coulomb=net.weak_coulomb,
                               radiative=net.weak_radiative)
        else
            λn, λp = weak_rates(weak, T)
        end
        A[in_, in_] += λn
        A[in_, ip]  -= λp
        A[ip,  in_] -= λn
        A[ip,  ip]  += λp
    end

    (net.include_strong && net.rate_set != "stub") || return A

    T9 = t9_from_mev(T, constants(cosmo))
    t932 = T9^1.5
    t9m32 = 1 / t932

    for rx in reactions_for(net.rate_set)
        _all_present(net, rx) || continue
        fraw = rx.forward(T9)
        fraw > 0 || (rx.kind === :decay) || continue
        i = _idx(net, rx.i)
        j = _idx(net, rx.j)
        k = _idx(net, rx.k)
        l = _idx(net, rx.l)
        _accumulate_reaction!(A, Y, rhob, T9, t932, t9m32, rx, fraw, i, j, k, l)
    end
    return A
end

function _stoich(kind)
    kind === :decay     && return (1, 0, 0, 1)
    kind === :capture   && return (1, 1, 0, 1)
    kind === :transfer  && return (1, 1, 1, 1)
    kind === :two_out   && return (1, 1, 0, 2)
    kind === :two_in    && return (2, 0, 1, 1)
    kind === :three_out && return (1, 1, 1, 2)   # Kawano type 9: i+j → k+2l
    kind === :two_in_pp && return (2, 0, 2, 1)   # Kawano type 11: 2i → 2k+l
    return (0, 0, 0, 0)
end

function _accumulate_reaction!(A, Y, rhob, T9, t932, t9m32, rx, fraw, i, j, k, l)
    ri, rj, rk, rl = _stoich(rx.kind)
    ci = 0.0; cj = 0.0; ck = 0.0; cl = 0.0
    if rx.kind === :decay
        ci = fraw
    elseif rx.kind === :capture
        r = rx.rev * 1e10 * t932 * _safeexp(-rx.Q9 / T9) * fraw
        f = rhob * fraw
        ci = Y[j] * f / 2
        cj = Y[i] * f / 2
        cl = r
    elseif rx.kind === :transfer
        f = rhob * fraw
        r = rx.rev * _safeexp(-rx.Q9 / T9) * f
        ci = Y[j] * f / 2
        cj = Y[i] * f / 2
        ck = Y[l] * r / 2
        cl = Y[k] * r / 2
    elseif rx.kind === :two_out
        f = rhob * fraw
        r = rx.rev * _safeexp(-rx.Q9 / T9) * f
        ci = Y[j] * f / 2
        cj = Y[i] * f / 2
        cl = Y[l] * r / 2
    elseif rx.kind === :two_in
        f = rhob * fraw
        r = rx.rev * _safeexp(-rx.Q9 / T9) * f
        ci = Y[i] * f / 2
        ck = Y[l] * r / 2
        cl = Y[k] * r / 2
    elseif rx.kind === :three_out
        # i + j → k + 2l ; reverse is 3-body
        f = rhob * fraw
        r = rx.rev * 1e-10 * t9m32 * rhob * _safeexp(-rx.Q9 / T9) * f
        ci = Y[j] * f / 2
        cj = Y[i] * f / 2
        ck = Y[l] * Y[l] * r / 6
        cl = Y[k] * Y[l] * r / 3
    elseif rx.kind === :two_in_pp
        # 2i → 2k + l ; reverse is 3-body
        f = rhob * fraw
        r = rx.rev * 1e-10 * t9m32 * rhob * _safeexp(-rx.Q9 / T9) * f
        ci = Y[i] * f / 2
        ck = Y[l] * Y[k] * r / 3
        cl = Y[k] * Y[k] * r / 6
    else
        return
    end
    # Incoming columns destroy i,j and create k,l.
    _col!(A, i, ci, i, j, k, l, +ri, +rj, -rk, -rl)
    j > 0 && _col!(A, j, cj, i, j, k, l, +ri, +rj, -rk, -rl)
    # Outgoing columns do the reverse.
    k > 0 && _col!(A, k, ck, i, j, k, l, -ri, -rj, +rk, +rl)
    l > 0 && _col!(A, l, cl, i, j, k, l, -ri, -rj, +rk, +rl)
    return
end

function _col!(A, col, c, i, j, k, l, si, sj, sk, sl)
    c == 0 && return
    i > 0 && (A[i, col] += si * c)
    j > 0 && (A[j, col] += sj * c)
    k > 0 && (A[k, col] += sk * c)
    l > 0 && (A[l, col] += sl * c)
    return
end

"""
    implicit_step!(Y, Δt, T, cosmo, net) -> Y

One linearized implicit-Euler step of the coupled weak+strong system.
"""
function implicit_step!(Y::AbstractVector, Δt, T, cosmo::AbstractCosmology, net::Network;
                        weak=nothing, A=nothing)
    n = length(net)
    rhob = baryon_mass_density(cosmo, T)
    if A === nothing
        A = zeros(eltype(Y), n, n)
    else
        fill!(A, 0)
    end
    fill_rate_matrix!(A, Y, T, rhob, net, cosmo; weak=weak)
    # (I + Δt A) Ynew = Y
    @inbounds for i in 1:n
        for j in 1:n
            A[i, j] *= Δt
        end
        A[i, i] += 1
    end
    Ynew = A \ Y
    floor = eltype(Y)(1e-40)
    @inbounds for i in eachindex(Y)
        Y[i] = Ynew[i] > floor ? Ynew[i] : floor
    end
    # Enforce baryon conservation (round-off only).
    s = zero(eltype(Y))
    @inbounds for (i, iso) in enumerate(net.isotopes)
        s += iso.A * Y[i]
    end
    if s > 0
        @inbounds for i in eachindex(Y)
            Y[i] /= s
        end
    end
    return Y
end

"""Explicit strong RHS (for tests / diagnostics)."""
function strong_rates_rhs!(dY, Y, T, cosmo::AbstractCosmology, net::Network)
    net.include_strong || return dY
    net.rate_set == "stub" && return dY
    n = length(net)
    A = zeros(eltype(Y), n, n)
    rhob = baryon_mass_density(cosmo, T)
    T9 = t9_from_mev(T, constants(cosmo))
    t932 = T9^1.5
    t9m32 = 1 / t932
    for rx in reactions_for(net.rate_set)
        _all_present(net, rx) || continue
        fraw = rx.forward(T9)
        fraw > 0 || (rx.kind === :decay) || continue
        i = _idx(net, rx.i); j = _idx(net, rx.j)
        k = _idx(net, rx.k); l = _idx(net, rx.l)
        _accumulate_reaction!(A, Y, rhob, T9, t932, t9m32, rx, fraw, i, j, k, l)
    end
    dY .-= A * Y
    return dY
end
