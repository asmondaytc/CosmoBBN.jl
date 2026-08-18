# Examples

| Script | What it shows |
|---|---|
| `hello_world.jl` | SM run, then a stretch, same six headlines |
| `custom_expansion.jl` | Inject `H(T)` from Julia |
| `residual_stretch_bbn_scan.jl` | Encode a geometric theory; vary `S` and `S(T)` |
| `theory_scan.jl` | Paper-style figure: Yp and D/H vs `S` with PDG bands |

```sh
julia --project=. examples/hello_world.jl
julia --project=. examples/theory_scan.jl
```
