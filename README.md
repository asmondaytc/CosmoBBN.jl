# CosmoBBN

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Native Julia Big Bang nucleosynthesis. A theory is a change of assumption
in a TOML file. The solver does not move.

Standard-model defaults are built in. You overlay only the keys your
model changes — `N_eff`, `η`, `τ_n`, a stretch `S(T)`, extra `ρ(T)`, or
a tabulated `H(T)`. The nuclear network never hears the theory’s name.
It only sees `hubble(cosmo, T)`, `dTdt`, and `T_ν`.

That is the first check in a large fraction of BSM+BBN papers, and the
whole check for expansion-history / extra-\(N_{\rm eff}\) / varying-\(G\)
work. It is not a decaying-relic or lepton-asymmetry code.

## Quick start

```julia
using CosmoBBN

r = run_bbn()                                      # SM, both method packs
r = run_bbn("configs/extra_neutrino.toml")         # N_eff = 4.044
r = run_bbn("configs/residual_stretch.toml")       # geometric stretch, S = 1
r = run_bbn(; eta=6.1e-10, N_eff=3.5)              # REPL overlays
```

From a clone of this tree:

```sh
git clone https://github.com/asmondaytc/CosmoBBN.jl.git CosmoBBN
cd CosmoBBN
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. examples/hello_world.jl
julia --project=. examples/theory_scan.jl    # writes examples/theory_scan.svg
```

```julia
# in another project, after General registration
using Pkg
Pkg.add("CosmoBBN")
using CosmoBBN
```

MIT licensed (`LICENSE`). Version 0.1.1 — see `CHANGELOG.md`.

![Yp and D/H versus stretch S, with PDG bands](examples/theory_scan.svg)

A stretch (or fossil, or `N_eff`) scan is the figure an expansion-history
paper needs. `examples/theory_scan.jl` produces it without editing the
solver. Shaded bands are the PDG Yp and D/H windows; point colour is the
observational verdict.

Default SM: \(\eta = 6.137\times 10^{-10}\), \(N_{\rm eff} = 3.044\),
\(\tau_n = 878.4\,\mathrm{s}\) (PDG 2024), radiation-dominated Friedmann
expansion. Output lists the assumptions this run actually used, two
theory locks (AlterBBN v2 and PRIMAT 2021), measured primordial
abundances, and a verdict on Yp and D/H.

## What you can test (TOML only)

If the model’s BBN effect is “the universe expands differently” or
“\(\eta\) or \(\tau_n\) is different,” use CosmoBBN. Do not edit the
solver.

| Theory class | Typical paper | How |
|---|---|---|
| Extra radiation / sterile \(\nu\) / \(\Delta N_{\rm eff}\) | Fourth neutrino, Hubble-tension \(\Delta N_{\rm eff}\) | `N_eff` |
| Faster/slower expansion, varying \(G\), Steigman \(\xi\) | Speed-up factor | stretch `S` |
| Extra energy density (radiation- or matter-like) | AlterBBN dark density, early matter domination | fossil `A`, `n` |
| CMB vs BBN baryon density | A different \(\eta\) than Planck | `eta` / `omega_b_h2` |
| Neutron lifetime | Beam 888 s vs bottle 878 s | `tau_n` |
| Frozen geometric stretch | Residual spatial stretch at MeV | stretch `S` |
| Arbitrary \(H(T)\) from another code | Tabulate the Hubble history | TOML + `T H` table or a short `H(T)` file |

Worked overlays live in `configs/` (see `configs/README.md`):
`extra_neutrino.toml`, `neutron_beam_lifetime.toml`,
`expansion_speedup.toml`, `fossil_example.toml`,
`residual_stretch.toml`.

## What you cannot test here

These need a specialist network (AlterBBN, PRyMordial, or a dedicated
injection code). Mapping them to extra \(\rho(T)\) only gets the Hubble
part and misses the abundances the paper is about.

| Theory class | Why TOML is not enough |
|---|---|
| Neutrino degeneracy \(\xi_\nu\) / lepton asymmetry | Changes \(n/p\), not only \(H\) |
| Light EM- or \(\nu\)-coupled WIMP | Changes \(g_*\), \(T_\nu\), entropy |
| Decaying relics, photodisintegration, hadronic showers | Injects \(n\), \(p\), \(\gamma\); sets \(^6\)Li, late D |
| Catalyzed BBN / charged relics | New bound-state reactions |
| Varying \(\alpha\), deuteron binding, quark mass | Rates and \(Q\) values change |
| Inhomogeneous / clumpy baryons | Multi-zone |

**Rule:** if you can write the theory as numbers in `N_eff`, `eta`,
`tau_n`, stretch `S(T)`, or fossil `A,n` (or a \(T\)–\(H\) table), use
this package. If the abstract says “decays into pions, photons, or
neutrons during BBN” or “neutrino chemical potential,” this is the
wrong tool.

## Injecting an expansion history

The network never hard-codes \(H \propto T^2\).

| `cosmology.type` | What it does |
|---|---|
| `standard` | SM plasma + Friedmann (default) |
| `stretch` | `H = H_std / S(T)` or `t = S(T) t_std` |
| `fossil` | extra `ρ(T)` inside the Friedmann equation |
| `custom` | user `.jl` file (still not a solver edit) |
| `tabulated` | two-column `T H` or `T t` file |

A file overlays **only the keys you write**.

```toml
[cosmology]
type = "stretch"
stretch_mode = "hubble"    # or "time"
stretch_law = "constant"   # or "power", "log"
stretch_S0 = 1.2           # H = H_std / 1.2
```

Power-law: `S(T) = S0 + A (T / T_ref)^n`. `S(T)` must stay positive on
`[T_end/2, 50 MeV]` — `time_of_T` integrates from 50 MeV, above the
abundance stepper's 10 MeV start. Unphysical `S` or a singular network
step returns `success = false` rather than throwing. Custom `H(T)`:

```toml
[cosmology]
type = "custom"
file = "my_expansion.jl"
```

The file defines one of `build_cosmology(params)`, `hubble(T)`, or `stretch(T)`.
From the REPL you can skip the file and pass `cosmology=`.

## Methods, observations, verdict

`network.methods` is independent of the cosmology inputs.

| `methods` | What it is |
|---|---|
| `both` (default) | Same cosmology, both packs. Two code tables plus observations. |
| `latest` | Current formulas (Descouvemont + LUNA/Leonard, full weak). PRIMAT lock: `configs/latest_sm.toml`. |
| `traditional` | AlterBBN-era stack (SKM92, Kawano weak). AlterBBN lock: `configs/alterbbn_sm.toml`. |

An explicit `rate_set` or `weak_coulomb` still overrides the pack.

Every run prints:

- **Assumptions this run** — `H(T)`, \(\eta\), \(N_{\rm eff}\), \(\tau_n\), pack, and whether the inputs match a published lock file (so a wrong TOML is obvious).
- **Theory locks** — traditional vs AlterBBN v2, latest vs PRIMAT 2021. Residuals are a like-for-like lock only when \(\eta\), \(N_{\rm eff}\), \(\tau_n\) match that paper.
- **Measured abundances** — PDG 2024 Yp and D/H; Bania 2002 \(^3\)He upper limit; Spite-plateau \(^7\)Li.
- **Verdict** on Yp and D/H only: `compatible` (\(\lvert\sigma\rvert<2\)), `tension` (2–3\(\sigma\)), `excluded` (\(\lvert\sigma\rvert\ge 3\)), with observational errors combined in quadrature with a theory floor (Yp 0.2 %, D/H 3 %). \(^7\)Li is reported (\(\times\sim 3\) vs the plateau) and **never** used to fail a run — that is the cosmological lithium problem, not a solver failure.

`observation_verdict(r)` returns the same call for scripts.

Locked comparisons (same inputs as the published table):

| Pack | Config | Target | Yp | D/H | \(^3\)He/H | \(^7\)Li/H |
|---|---|---|---|---|---|---|
| `traditional` | `configs/alterbbn_sm.toml` | AlterBBN v2 `stand_cosmo.x` | 0.4 % | 6 % | 1.5 % | SKM vs REACLIB |
| `latest` | `configs/latest_sm.toml` | PRIMAT 2021 Table 2 | 1.0 % | 2.7 % | 3.3 % | 5 % |

Yp on `latest` is the remaining weak/thermo gap versus PRIMAT (finite nucleon mass and neutrino spectral distortions). D/H is Leonard versus PRIMAT’s Gómez Iñesta \(d+d\). Named method differences, not a retune.

A 9-isotope network (n, p, D, T, \(^3\)He, \(^4\)He, \(^6\)Li, \(^7\)Li, \(^7\)Be) is enough for those six headlines. Extra CNO nuclei are out of scope.

## Layout

```
src/Constants.jl      CODATA / PDG constants
src/Parameters.jl     defaults + TOML / kwargs merge
src/Thermodynamics.jl g_*(T), T_ν(T)
src/Cosmology.jl      AbstractCosmology + built-in histories
src/Network.jl        abundances, weak rates
src/Rates.jl          SKM92 + modern set, implicit Euler
src/Integrate.jl      stepper, verdict, run_bbn
configs/              SM locks + theory overlays
examples/             hello_world + residual-stretch scan
```
