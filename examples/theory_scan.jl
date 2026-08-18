# One-page theory-test figure: Yp and D/H vs stretch S, with PDG bands.
# H = H_SM / S.  S = 1 is standard expansion.
#
#   julia --project=. examples/theory_scan.jl
#
# Writes examples/theory_scan.csv and examples/theory_scan.svg

using JuliaBBN
using Printf

const OUT = joinpath(@__DIR__)
const S_GRID = 0.75:0.05:1.25

rows = NamedTuple[]
for S0 in S_GRID
    r = run_bbn(; methods="latest",
                cosmology_type="stretch",
                stretch_mode="hubble",
                stretch_law="constant",
                stretch_S0=Float64(S0))
    v = observation_verdict(r)
    push!(rows, (; S=Float64(S0), Yp=r.Yp, DH=r.H2_over_H, Li7=r.Li7_over_H,
                   status=String(v.status), yp_s=v.yp_sigma, dh_s=v.dh_sigma))
    @printf("  S=%.2f  Yp=%.4f  D/H=%.3e  %s\n", S0, r.Yp, r.H2_over_H, v.status)
end

open(joinpath(OUT, "theory_scan.csv"), "w") do io
    println(io, "S,Yp,D_over_H,Li7_over_H,status,yp_sigma,dh_sigma")
    for r in rows
        @printf(io, "%.4f,%.6f,%.6e,%.6e,%s,%.3f,%.3f\n",
                r.S, r.Yp, r.DH, r.Li7, r.status, r.yp_s, r.dh_s)
    end
end

# --- SVG: two panels, PDG 1σ/2σ bands, S=1 marker ---
obs = OBSERVED_PRIMORDIAL
W, H = 720, 520
ml, mr, mt, mb = 72.0, 24.0, 36.0, 48.0
gap = 28.0
pw = W - ml - mr
ph = (H - mt - mb - gap) / 2

function xmap(S)
    return ml + (S - 0.75) / (1.25 - 0.75) * pw
end
function ymap(panel, y, ymin, ymax)
    top = panel == 1 ? mt : mt + ph + gap
    return top + ph - (y - ymin) / (ymax - ymin) * ph
end
function color(status)
    status == "compatible" && return "#2a7a3a"
    status == "tension" && return "#c47b00"
    return "#b02020"
end

yp_lo, yp_hi = 0.20, 0.32
dh_lo, dh_hi = 1.2e-5, 4.2e-5

function band(io, panel, y0, dy, ymin, ymax, fill)
    y1 = clamp(y0 - dy, ymin, ymax)
    y2 = clamp(y0 + dy, ymin, ymax)
    ya, yb = ymap(panel, y2, ymin, ymax), ymap(panel, y1, ymin, ymax)
    println(io, """<rect x="$(ml)" y="$(ya)" width="$(pw)" height="$(yb-ya)" fill="$(fill)" />""")
end

open(joinpath(OUT, "theory_scan.svg"), "w") do io
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$W" height="$H" viewBox="0 0 $W $H">""")
    println(io, """<rect width="$W" height="$H" fill="#fffaf3"/>""")
    println(io, """<text x="$(W/2)" y="22" text-anchor="middle" font-family="ui-sans-serif,sans-serif" font-size="15" font-weight="600" fill="#1a1a1a">Testing an expansion-history theory — stretch S, no solver edit</text>""")
    println(io, """<text x="$(W/2)" y="38" text-anchor="middle" font-family="ui-sans-serif,sans-serif" font-size="11" fill="#555">H = H_SM / S · green = compatible · amber = tension · red = excluded (Yp + D/H, obs⊕theory) · ⁷Li not used</text>""")

    # PDG bands
    band(io, 1, obs.Yp, 2*obs.Yp_err, yp_lo, yp_hi, "#c8d8ee")
    band(io, 1, obs.Yp, obs.Yp_err, yp_lo, yp_hi, "#9bb8dc")
    band(io, 2, obs.H2_over_H, 2*obs.H2_err, dh_lo, dh_hi, "#c8d8ee")
    band(io, 2, obs.H2_over_H, obs.H2_err, dh_lo, dh_hi, "#9bb8dc")

    # S=1
    x1 = xmap(1.0)
    for p in (1, 2)
        ytop = p == 1 ? mt : mt + ph + gap
        println(io, """<line x1="$x1" y1="$ytop" x2="$x1" y2="$(ytop+ph)" stroke="#888" stroke-dasharray="4 3" stroke-width="1"/>""")
    end

    # frames
    for p in (1, 2)
        ytop = p == 1 ? mt : mt + ph + gap
        println(io, """<rect x="$ml" y="$ytop" width="$pw" height="$ph" fill="none" stroke="#222" stroke-width="1.2"/>""")
    end

    # polylines + points
    function series(io, panel, ys, ymin, ymax)
        pts = join(("$(round(xmap(r.S); digits=1)),$(round(ymap(panel, y, ymin, ymax); digits=1))"
                    for (r, y) in zip(rows, ys)), " ")
        println(io, """<polyline fill="none" stroke="#333" stroke-width="1.4" points="$pts"/>""")
        for (r, y) in zip(rows, ys)
            cx, cy = xmap(r.S), ymap(panel, y, ymin, ymax)
            println(io, """<circle cx="$(round(cx; digits=1))" cy="$(round(cy; digits=1))" r="4" fill="$(color(r.status))" stroke="#111" stroke-width="0.6"/>""")
        end
    end
    series(io, 1, getfield.(rows, :Yp), yp_lo, yp_hi)
    series(io, 2, getfield.(rows, :DH), dh_lo, dh_hi)

    # axis labels
    println(io, """<text x="18" y="$(mt+ph/2)" transform="rotate(-90 18 $(mt+ph/2))" text-anchor="middle" font-family="ui-sans-serif,sans-serif" font-size="12" fill="#222">Yp</text>""")
    println(io, """<text x="18" y="$(mt+ph+gap+ph/2)" transform="rotate(-90 18 $(mt+ph+gap+ph/2))" text-anchor="middle" font-family="ui-sans-serif,sans-serif" font-size="12" fill="#222">D/H</text>""")
    println(io, """<text x="$(ml+pw/2)" y="$(H-14)" text-anchor="middle" font-family="ui-sans-serif,sans-serif" font-size="12" fill="#222">S  (H = H_SM / S;  S = 1 is standard BBN)</text>""")

    for S in 0.75:0.1:1.25
        x = xmap(S)
        println(io, """<text x="$x" y="$(H-28)" text-anchor="middle" font-family="ui-sans-serif,sans-serif" font-size="10" fill="#333">$(S)</text>""")
    end
    # y ticks
    for (yp, lab) in ((0.22, "0.22"), (0.245, "0.245"), (0.28, "0.28"))
        y = ymap(1, yp, yp_lo, yp_hi)
        println(io, """<text x="$(ml-6)" y="$(y+3)" text-anchor="end" font-family="ui-sans-serif,sans-serif" font-size="10" fill="#333">$lab</text>""")
    end
    for (dh, lab) in ((1.5e-5, "1.5e-5"), (2.55e-5, "2.55e-5"), (3.5e-5, "3.5e-5"))
        y = ymap(2, dh, dh_lo, dh_hi)
        println(io, """<text x="$(ml-6)" y="$(y+3)" text-anchor="end" font-family="ui-sans-serif,sans-serif" font-size="10" fill="#333">$lab</text>""")
    end
    println(io, """<text x="$(x1)" y="$(mt-2)" text-anchor="middle" font-family="ui-sans-serif,sans-serif" font-size="9" fill="#555">SM</text>""")
    println(io, """<text x="$(ml+8)" y="$(mt+14)" font-family="ui-sans-serif,sans-serif" font-size="9" fill="#345">shaded: PDG 1σ / 2σ</text>""")
    println(io, "</svg>")
end

println("wrote ", joinpath(OUT, "theory_scan.csv"))
println("wrote ", joinpath(OUT, "theory_scan.svg"))
