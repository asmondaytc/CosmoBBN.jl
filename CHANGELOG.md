# Changelog

## 0.1.1 — 2026-08-25

- `run_bbn` no longer throws on unphysical stretch overlays. `S(T) ≤ 0`
  (`DomainError`, often at `time_of_T`'s `T_high = 50 MeV`) and a singular
  9-isotope implicit-Euler step (`LinearAlgebra.SingularException(9)`,
  huge `S` from high `n` / low `T_ref`) return `success = false` with the
  exception text in `message`, matching max_steps / non-finite-Y failures.
- Document that stretch `S(T)` is evaluated on `[T_end/2, 50 MeV]`, not
  only the 10 → 0.001 MeV abundance window.

## 0.1.0 — 2026-08-18

First public snapshot. Package name **CosmoBBN** (General-registry AutoMerge cannot accept a `Julia…` name).

- 9-isotope BBN; TOML overlays; replaceable `H(T)` (standard, stretch, fossil, custom, tabulated).
- `methods = both | latest | traditional` with locks against AlterBBN v2 and PRIMAT 2021.
- Observational verdict on Yp and D/H (theory floor included); ⁷Li reported, not used to fail.
- Printed assumption list so a wrong config is obvious.
- Example overlays for extra \(N_{\rm eff}\), beam \(\tau_n\), Steigman speed-up, and residual stretch.
