# Example custom expansion loaded by configs/custom_H_example.toml.
#
# 10% faster Hubble rate than the standard backbone, at every T.
# `params` is the fully merged Parameters object, so eta / N_eff / etc.
# from the TOML still apply to the StandardCosmology underneath.

function build_cosmology(params)
    base = StandardCosmology(params)
    return FunctionCosmology(
        T -> 1.1 * hubble(base, T);
        constants = params.constants,
        eta = params.cosmology.eta,
        N_eff = params.cosmology.N_eff,
        tau_n = params.cosmology.tau_n,
    )
end
