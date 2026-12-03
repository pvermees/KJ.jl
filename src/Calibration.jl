"""
    Calibration!(method::Gmethod; standards=Set{String}(), mass_shift=0)

Initialize the calibration (bias correction) for a geochronology method.

This sets up the bias calibration structure using the sister/daughter isotope
ratio, which will later be fitted using reference materials.

# Arguments
- `method`: Geochronology method to set up calibration for
- `standards`: Set of standard names to use for calibration (default: empty set)
- `mass_shift`: Offset between the measured and atomic masses (default: 0)
"""
function Calibration!(method::Gmethod;
                      standards::Set=Set{String}(),
                      mass_shift::Int=0)
    method.bias = Calibration(num=(ion=method.d.proxy,channel=method.d.channel),
                              den=(ion=method.D.proxy,channel=method.D.channel),
                              standards=standards,
                              mass_shift=mass_shift)
end
export Calibration!