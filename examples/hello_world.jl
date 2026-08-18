# Standard-case hello world, then the same run with a stretched expansion.
#
# From the package root:
#   julia --project=. examples/hello_world.jl

using JuliaBBN
using Printf

function print_snapshot(cosmo, Ts)
    println("      T [MeV]        H [s⁻¹]         t [s]         g_*        Tν/T")
    for row in expansion_snapshot(cosmo, Ts)
        @printf("    %10.4g  %12.4e  %12.4e  %8.3f  %8.4f\n",
                row.T, row.H, row.t, row.gstar, row.T_nu / row.T)
    end
end

println("=== JuliaBBN hello world ===\n")

println("1. Standard radiation-dominated BBN (all defaults)\n")
std = run_bbn()
display(std.parameters)
println()
print_snapshot(std.cosmology, (10.0, 1.0, 0.1, 0.08, 0.01))
println()
display(std)

println("\n2. Same parameters, Hubble stretch S = 1.2 (20% slower expansion)\n")
root = joinpath(@__DIR__, "..")
stretch = run_bbn(joinpath(root, "configs", "stretch_example.toml"))
display(stretch.parameters)
println()
print_snapshot(stretch.cosmology, (10.0, 1.0, 0.1, 0.08, 0.01))
println()
display(stretch)

@printf("\nYp:  standard = %.4f    stretch = %.4f\n", std.Yp, stretch.Yp)
@printf("D/H: standard = %.3e  stretch = %.3e\n", std.H2_over_H, stretch.H2_over_H)
