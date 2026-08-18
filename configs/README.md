# Config examples

A TOML file only overrides the keys you write. Everything else stays at
the package default (standard-model expansion, `methods = "both"`).
Run any of these with:

```julia
using JuliaBBN
run_bbn("configs/extra_neutrino.toml")
```

Look at the printed **assumptions this run** block first. That is how you
tell whether you loaded the file you meant. Then the **verdict** is Yp and
D/H against the measured early universe.

| File | What it is | Knob |
|---|---|---|
| `standard.toml` | Ordinary SM BBN (same as `run_bbn()`) | defaults |
| `alterbbn_sm.toml` | AlterBBN v2 2018 lock | their η, N_eff, τ_n + `traditional` |
| `latest_sm.toml` | PRIMAT 2021 lock | their Ω_b h², τ_n + `latest` |
| `extra_neutrino.toml` | One extra SM-like neutrino | `N_eff = 4.044` |
| `neutron_beam_lifetime.toml` | Beam-method neutron lifetime | `τ_n = 887.7 s` |
| `expansion_speedup.toml` | Steigman 10% faster expansion | stretch `S = 1/1.1` |
| `stretch_example.toml` | 20% *slower* expansion | stretch `S = 1.2` |
| `fossil_example.toml` | 10% extra energy density | fossil `A = 0.1` |
| `custom_H_example.toml` | User `H(T)` from a `.jl` file | `type = custom` |
| `residual_stretch.toml` | Bring-your-theory example (residual spatial stretch) | frozen `S`; note does not yet fix `S ≠ 1` |

The first three are *locks and defaults*. The next files are theories
written as the smallest possible overlay so you can see that a “theory”
here is a named change of assumption, not a fork of the solver.
`residual_stretch.toml` plus `examples/residual_stretch_bbn_scan.jl` is
the full loop: encode the idea, run, read the verdict.
