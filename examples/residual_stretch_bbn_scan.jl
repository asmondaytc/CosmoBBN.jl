# Worked example: test a geometric theory from TOML / S(T) only.
# No edits to the integrator or the nuclear network.
#
# Residual spatial stretch maps to H = H_SM / S. This scan varies
# constant S and a late-time S(T). The output is the point of JuliaBBN:
# change the assumption, read Yp/D/H vs the measured early universe.
# (A uniform or late Hubble stretch does not fix ⁷Li without moving D/H;
# that is a result of the test, not the reason for the example.)
#
#   julia --project=. examples/residual_stretch_bbn_scan.jl

using JuliaBBN
using Printf

const OBS = OBSERVED_PRIMORDIAL

function row(label, r)
    v = observation_verdict(r)
    @printf("  %-22s  Yp=%.4f (%+.1fσ)  D/H=%.3e (%+.1fσ)  He3=%.3e  Li7=%.2e (×%.2f)  %s\n",
            label, r.Yp, v.yp_sigma, r.H2_over_H, v.dh_sigma,
            r.He3_over_H, r.Li7_over_H, v.li7_factor, v.status)
end

println("Observed: Yp=$(OBS.Yp)±$(OBS.Yp_err)  D/H=$(OBS.H2_over_H)±$(OBS.H2_err)  Li7=$(OBS.Li7_over_H) (Spite)")
println("H = H_SM / S.  S>1 slower (more time).  S<1 faster (less time).")
println()

println("=== Constant S (whole BBN window) ===")
for S0 in (0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30)
    r = run_bbn(; methods="latest",
                cosmology_type="stretch",
                stretch_mode="hubble",
                stretch_law="constant",
                stretch_S0=S0)
    row("S=$(S0)", r)
end

# S = 1 above T_cut, falls toward Smin at low T (faster expansion after ⁴He).
function late_S(Tcut, Smin)
    return T -> T >= Tcut ? 1.0 : Smin + (1 - Smin) * (T / Tcut)^2
end

println()
println("=== Late speedup: S=1 for T≥T_cut, S→Smin below (after ⁴He lock) ===")
p0 = default_parameters()
base = StandardCosmology(p0)
for Tcut in (0.10, 0.08, 0.06)
    for Smin in (0.30, 0.50, 0.70)
        cosmo = StretchedCosmology(base, late_S(Tcut, Smin); mode=:hubble)
        r = run_bbn(; methods="latest", cosmology=cosmo)
        row("Tcut=$(Tcut) Smin=$(Smin)", r)
    end
end
