"""
    process!(run::Vector{Sample}, method::KJmethod; setGroup=true, reject_outliers=true, verbose=false, seed=0)

Process a complete run of LA-ICP-MS data.

This function performs the full data reduction workflow:
1. Assign group labels to samples based on the method (if setGroup=true)
2. Detect and flag outliers in reference-material groups (if reject_outliers=true)
3. Initialize a `KJfit` object
4. Fit blank corrections
5. Fit bias corrections (for `Gmethod`)
6. Fit drift and downhole fractionation corrections

# Arguments
- `run`: Vector of samples to process
- `method`: Geochronology or concentration method definition
- `setGroup`: Whether to assign group labels before fitting (default: true)
- `reject_outliers`: Whether to automatically detect and flag outliers in
    reference-material groups (default: true; samples in the `"sample"` group are
    excluded)
- `verbose`: Print detailed diagnostic information (default: false)
- `seed`: Random seed for the MCD-based outlier detector (default: 0)

# Returns
- Fitted `KJfit` object containing all correction parameters
"""
function process!(run::Vector{Sample},
                  method::KJmethod;
                  setGroup::Bool=true,
                  reject_outliers::Bool=true,
                  verbose::Bool=false,
                  seed::Number=0)
    Random.seed!(seed)
    if setGroup
        setGroup!(run,method)
    end
    if reject_outliers
        detect_outliers!(run,method)
    else # clear any flags left by an earlier call
        for samp in run
            samp.dat.outlier = falses(size(samp.dat,1))
        end
    end
    fit = KJfit(method)
    blank!(fit,method,run)
    if method isa Gmethod
        fit.bias = fit_bias(run,method,fit.blank)
    end
    fractionation!(fit,method,run;verbose=verbose)
    return fit
end
export process!