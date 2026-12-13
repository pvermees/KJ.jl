"""
    getP(a::IsochronAnchor, ft::AbstractVector, hT::AbstractVector; cruncher...)

Calculate the parent isotope abundances for an isochron anchor.

This is a low-level function used internally for geochronological calculations.

# Arguments
- `a`: Isochron anchor point
- `ft`: Time-dependent fractionation factor
- `hT`: Downhole fractionation factor
- `cruncher...`: Named tuple containing measured data and covariances

# Returns
- Vector of parent isotope abundances
"""
function getP(a::IsochronAnchor,
              ft::AbstractVector,
              hT::AbstractVector;
              pmb::AbstractVector,
              Dmb::AbstractVector,
              bmb::AbstractVector,
              vp::Union{AbstractFloat,AbstractVector},
              vD::Union{AbstractFloat,AbstractVector},
              vb::Union{AbstractFloat,AbstractVector},
              spD::Union{AbstractFloat,AbstractVector},
              spb::Union{AbstractFloat,AbstractVector},
              sDb::Union{AbstractFloat,AbstractVector},
              mf::AbstractVector,
              bd::AbstractFloat,
              Ip::AbstractVector,
              ID::AbstractVector,
              Ib::AbstractVector,
              other...)
    x0,y0,y1 = unpack(a)
    return @. ((((ID-Dmb)*bd^2*mf^2*vp+(bd^2*mf^2*pmb-Ip*bd^2*mf^2)*spD)*x0*y0+((bd*bmb-Ib*bd)*mf*vp+(Ip*bd*mf-bd*mf*pmb)*spb)*x0)*y1+(((bd^2*ft*hT*mf^2*pmb-Ip*bd^2*ft*hT*mf^2)*vD+(ID-Dmb)*bd^2*ft*hT*mf^2*spD)*x0^2+((Dmb-ID)*bd^2*mf^2*vp+(Ip*bd^2*mf^2-bd^2*mf^2*pmb)*spD)*x0)*y0^2+(((Dmb-ID)*bd*ft*hT*mf*spb+(bd*bmb-Ib*bd)*ft*hT*mf*spD+(2*Ip*bd*ft*hT*mf-2*bd*ft*hT*mf*pmb)*sDb)*x0^2+((Ib*bd-bd*bmb)*mf*vp+(bd*mf*pmb-Ip*bd*mf)*spb)*x0)*y0+((ft*hT*pmb-Ip*ft*hT)*vb+(Ib-bmb)*ft*hT*spb)*x0^2)/(bd^2*mf^2*vp*y1^2+((2*bd^2*ft*hT*mf^2*spD*x0-2*bd^2*mf^2*vp)*y0-2*bd*ft*hT*mf*spb*x0)*y1+(bd^2*ft^2*hT^2*mf^2*vD*x0^2-2*bd^2*ft*hT*mf^2*spD*x0+bd^2*mf^2*vp)*y0^2+(2*bd*ft*hT*mf*spb*x0-2*bd*ft^2*hT^2*mf*sDb*x0^2)*y0+ft^2*hT^2*vb*x0^2)
end
function getP(x0::Real,
              y0::Real;
              Phat::Vector{Float64},
              Dhat::Vector{Float64},
              dhat::Vector{Float64},
              vP::Union{Real,AbstractVector},
              vD::Union{Real,AbstractVector},
              vd::Union{Real,AbstractVector},
              sPD::Union{Real,AbstractVector},
              sPd::Union{Real,AbstractVector},
              sDd::Union{Real,AbstractVector},
              other...)
    return @. (((Phat*vD-Dhat*sPD)*x0^2+(Dhat*vP-Phat*sPD)*x0)*y0^2+((Dhat*sPd+dhat*sPD-2*Phat*sDd)*x0^2+(Phat*sPd-dhat*vP)*x0)*y0+(Phat*vd-dhat*sPd)*x0^2)/((vD*x0^2-2*sPD*x0+vP)*y0^2+(2*sPd*x0-2*sDd*x0^2)*y0+vd*x0^2)
end
export getP

function getD(a::IsochronAnchor,
              ft::AbstractVector,
              hT::AbstractVector;
              pmb::AbstractVector,
              Dmb::AbstractVector,
              bmb::AbstractVector,
              vp::Union{AbstractFloat,AbstractVector},
              vD::Union{AbstractFloat,AbstractVector},
              vb::Union{AbstractFloat,AbstractVector},
              spD::Union{AbstractFloat,AbstractVector},
              spb::Union{AbstractFloat,AbstractVector},
              sDb::Union{AbstractFloat,AbstractVector},
              mf::AbstractVector,
              bd::AbstractFloat,
              Ip::AbstractVector,
              ID::AbstractVector,
              Ib::AbstractVector,
              other...)
    x0,y0,y1 = unpack(a)
    return @. -((((ID-Dmb)*bd^2*mf^2*vp+(bd^2*mf^2*pmb-Ip*bd^2*mf^2)*spD)*y1^2+((((bd^2*ft*hT*mf^2*pmb-Ip*bd^2*ft*hT*mf^2)*vD+(ID-Dmb)*bd^2*ft*hT*mf^2*spD)*x0+(2*Dmb-2*ID)*bd^2*mf^2*vp+(2*Ip*bd^2*mf^2-2*bd^2*mf^2*pmb)*spD)*y0+((2*Dmb-2*ID)*bd*ft*hT*mf*spb+(Ib*bd-bd*bmb)*ft*hT*mf*spD+(Ip*bd*ft*hT*mf-bd*ft*hT*mf*pmb)*sDb)*x0)*y1+(((Ip*bd^2*ft*hT*mf^2-bd^2*ft*hT*mf^2*pmb)*vD+(Dmb-ID)*bd^2*ft*hT*mf^2*spD)*x0+(ID-Dmb)*bd^2*mf^2*vp+(bd^2*mf^2*pmb-Ip*bd^2*mf^2)*spD)*y0^2+(((Ib*bd-bd*bmb)*ft^2*hT^2*mf*vD+(Dmb-ID)*bd*ft^2*hT^2*mf*sDb)*x0^2+((2*ID-2*Dmb)*bd*ft*hT*mf*spb+(bd*bmb-Ib*bd)*ft*hT*mf*spD+(bd*ft*hT*mf*pmb-Ip*bd*ft*hT*mf)*sDb)*x0)*y0+((ID-Dmb)*ft^2*hT^2*vb+(bmb-Ib)*ft^2*hT^2*sDb)*x0^2)/(bd^2*mf^2*vp*y1^2+((2*bd^2*ft*hT*mf^2*spD*x0-2*bd^2*mf^2*vp)*y0-2*bd*ft*hT*mf*spb*x0)*y1+(bd^2*ft^2*hT^2*mf^2*vD*x0^2-2*bd^2*ft*hT*mf^2*spD*x0+bd^2*mf^2*vp)*y0^2+(2*bd*ft*hT*mf*spb*x0-2*bd*ft^2*hT^2*mf*sDb*x0^2)*y0+ft^2*hT^2*vb*x0^2))
end
function getD(a::PointAnchor,
              ft::AbstractVector,
              hT::AbstractVector;
              pmb::AbstractVector,
              Dmb::AbstractVector,
              bmb::AbstractVector,
              vp::Union{AbstractFloat,AbstractVector},
              vD::Union{AbstractFloat,AbstractVector},
              vb::Union{AbstractFloat,AbstractVector},
              spD::Union{AbstractFloat,AbstractVector},
              spb::Union{AbstractFloat,AbstractVector},
              sDb::Union{AbstractFloat,AbstractVector},
              mf::AbstractVector,
              bd::AbstractFloat,
              Ip::AbstractVector,
              ID::AbstractVector,
              Ib::AbstractVector,
              other...)
    x,y = unpack(a)
    return @. ((((bd*bmb-Ib*bd)*mf*vD+(ID-Dmb)*bd*mf*sDb)*vp+(Ip*bd*mf-bd*mf*pmb)*spb*vD+(Dmb-ID)*bd*mf*spD*spb+(Ib*bd-bd*bmb)*mf*spD^2+(bd*mf*pmb-Ip*bd*mf)*sDb*spD)*y+(((ft*hT*pmb-Ip*ft*hT)*vD+(ID-Dmb)*ft*hT*spD)*vb+(Ib-bmb)*ft*hT*spb*vD+(Dmb-ID)*ft*hT*sDb*spb+(bmb-Ib)*ft*hT*sDb*spD+(Ip*ft*hT-ft*hT*pmb)*sDb^2)*x+((Dmb-ID)*vb+(Ib-bmb)*sDb)*vp+(Ip-pmb)*spD*vb+(ID-Dmb)*spb^2+((bmb-Ib)*spD+(pmb-Ip)*sDb)*spb)/((bd^2*mf^2*vD*vp-bd^2*mf^2*spD^2)*y^2+((2*bd*ft*hT*mf*sDb*spD-2*bd*ft*hT*mf*spb*vD)*x-2*bd*mf*sDb*vp+2*bd*mf*spD*spb)*y+(ft^2*hT^2*vD*vb-ft^2*hT^2*sDb^2)*x^2+(2*ft*hT*sDb*spb-2*ft*hT*spD*vb)*x+vb*vp-spb^2)
end
function getD(mf::AbstractVector,
              y::AbstractFloat,
              bd::AbstractFloat;
              Dmb::AbstractVector,
              bmb::AbstractVector,
              vD::Union{AbstractFloat,AbstractVector},
              vb::Union{AbstractFloat,AbstractVector},
              sDb::Union{AbstractFloat,AbstractVector},
              other...)
    return @. ((bd*bmb*mf*vD-Dmb*bd*mf*sDb)*y+Dmb*vb-bmb*sDb)/(bd^2*mf^2*vD*y^2-2*bd*mf*sDb*y+vb)
end
function getD(x::Real,
              y::Real;
              Phat::Vector{Float64},
              Dhat::Vector{Float64},
              dhat::Vector{Float64},
              vP::Union{Real,AbstractVector},
              vD::Union{Real,AbstractVector},
              vd::Union{Real,AbstractVector},
              sPD::Union{Real,AbstractVector},
              sPd::Union{Real,AbstractVector},
              sDd::Union{Real,AbstractVector},
              other...)
    return @. (((dhat*vD-Dhat*sDd)*vP-Phat*sPd*vD+Dhat*sPD*sPd-dhat*sPD^2+Phat*sDd*sPD)*y+((Phat*vD-Dhat*sPD)*vd-dhat*sPd*vD+Dhat*sDd*sPd+dhat*sDd*sPD-Phat*sDd^2)*x+(Dhat*vP-Phat*sPD)*vd-dhat*sDd*vP-Dhat*sPd^2+(dhat*sPD+Phat*sDd)*sPd)/((vD*vP-sPD^2)*y^2+((2*sDd*sPD-2*sPd*vD)*x-2*sDd*vP+2*sPD*sPd)*y+(vD*vd-sDd^2)*x^2+(2*sDd*sPd-2*sPD*vd)*x+vP*vd-sPd^2)
end
export getD

function getd(x0::Real,
              y0::Real;
              Phat::Vector{Float64},
              Dhat::Vector{Float64},
              dhat::Vector{Float64},
              vP::Union{Real,AbstractVector},
              vD::Union{Real,AbstractVector},
              vd::Union{Real,AbstractVector},
              sPD::Union{Real,AbstractVector},
              sPd::Union{Real,AbstractVector},
              sDd::Union{Real,AbstractVector},
              other...)
    return @. (((dhat*vD-Dhat*sDd)*x0^2+(Dhat*sPd-2*dhat*sPD+Phat*sDd)*x0+dhat*vP-Phat*sPd)*y0^2+((Dhat*vd-dhat*sDd)*x0^2+(dhat*sPd-Phat*vd)*x0)*y0)/((vD*x0^2-2*sPD*x0+vP)*y0^2+(2*sPd*x0-2*sDd*x0^2)*y0+vd*x0^2)
end
export getd

function mahalanobis(a::IsochronAnchor,
                     ft::AbstractVector,
                     hT::AbstractVector,
                     P::AbstractVector,
                     D::AbstractVector;
                     pmb::AbstractVector,
                     Dmb::AbstractVector,
                     bmb::AbstractVector,
                     vp::Union{AbstractFloat,AbstractVector},
                     vD::Union{AbstractFloat,AbstractVector},
                     vb::Union{AbstractFloat,AbstractVector},
                     spD::Union{AbstractFloat,AbstractVector},
                     spb::Union{AbstractFloat,AbstractVector},
                     sDb::Union{AbstractFloat,AbstractVector},
                     mf::AbstractVector,
                     bd::AbstractFloat,
                     Ip::AbstractVector,
                     ID::AbstractVector,
                     Ib::AbstractVector,
                     other...)
    x0,y0,y1 = unpack(a)
    return @. (-(bd*mf*((P*(y1-y0))/x0+D*y0))+bmb-Ib)*(((vD*vp-spD^2)*(-(bd*mf*((P*(y1-y0))/x0+D*y0))+bmb-Ib))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((-ID+Dmb-D)*(spD*spb-sDb*vp))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((pmb-P*ft*hT-Ip)*(sDb*spD-spb*vD))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD)))+(-ID+Dmb-D)*(((spD*spb-sDb*vp)*(-(bd*mf*((P*(y1-y0))/x0+D*y0))+bmb-Ib))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((-ID+Dmb-D)*(vb*vp-spb^2))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((pmb-P*ft*hT-Ip)*(sDb*spb-spD*vb))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD)))+(pmb-P*ft*hT-Ip)*(((sDb*spD-spb*vD)*(-(bd*mf*((P*(y1-y0))/x0+D*y0))+bmb-Ib))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((pmb-P*ft*hT-Ip)*(vD*vb-sDb^2))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((-ID+Dmb-D)*(sDb*spb-spD*vb))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD)))
end

function mahalanobis(a::PointAnchor,
                     ft::AbstractVector,
                     hT::AbstractVector,
                     D::AbstractVector;
                     pmb::AbstractVector,
                     Dmb::AbstractVector,
                     bmb::AbstractVector,
                     vp::Union{AbstractFloat,AbstractVector},
                     vD::Union{AbstractFloat,AbstractVector},
                     vb::Union{AbstractFloat,AbstractVector},
                     spD::Union{AbstractFloat,AbstractVector},
                     spb::Union{AbstractFloat,AbstractVector},
                     sDb::Union{AbstractFloat,AbstractVector},
                     mf::AbstractVector,
                     bd::AbstractFloat,
                     Ip::AbstractVector,
                     ID::AbstractVector,
                     Ib::AbstractVector,
                     other...)
    x,y= unpack(a)
    return @. (-(D*bd*mf*y)+bmb-Ib)*(((vD*vp-spD^2)*(-(D*bd*mf*y)+bmb-Ib))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((sDb*spD-spb*vD)*(-(D*ft*hT*x)+pmb-Ip))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((-ID+Dmb-D)*(spD*spb-sDb*vp))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD)))+(-ID+Dmb-D)*(((spD*spb-sDb*vp)*(-(D*bd*mf*y)+bmb-Ib))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((sDb*spb-spD*vb)*(-(D*ft*hT*x)+pmb-Ip))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((-ID+Dmb-D)*(vb*vp-spb^2))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD)))+(-(D*ft*hT*x)+pmb-Ip)*(((sDb*spD-spb*vD)*(-(D*bd*mf*y)+bmb-Ib))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((vD*vb-sDb^2)*(-(D*ft*hT*x)+pmb-Ip))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD))+((-ID+Dmb-D)*(sDb*spb-spD*vb))/((vD*vb-sDb^2)*vp+spD*(sDb*spb-spD*vb)+spb*(sDb*spD-spb*vD)))
end

function mahalanobis(mf::AbstractVector,
                     y::AbstractFloat,
                     bd::AbstractFloat,
                     D::AbstractVector;
                     Dmb::AbstractVector,
                     bmb::AbstractVector,
                     vD::Union{AbstractFloat,AbstractVector},
                     vb::Union{AbstractFloat,AbstractVector},
                     sDb::Union{AbstractFloat,AbstractVector},
                     other...)
    return @. (bmb-D*bd*mf*y)*((vD*(bmb-D*bd*mf*y))/(vD*vb-sDb^2)-((Dmb-D)*sDb)/(vD*vb-sDb^2))+(Dmb-D)*(((Dmb-D)*vb)/(vD*vb-sDb^2)-(sDb*(bmb-D*bd*mf*y))/(vD*vb-sDb^2))
end

# Squared Mahalanobis distances of the sweeps of a reference material
# to its anchor, given the fractionation factors ft and hT, after
# optimising the nuisance parameters P and D (isochron anchors) or D
# (point anchors)
function mahalanobis(a::IsochronAnchor,
                     ft::AbstractVector,
                     hT::AbstractVector;
                     cruncher...)
    P = getP(a,ft,hT;cruncher...)
    D = getD(a,ft,hT;cruncher...)
    return mahalanobis(a,ft,hT,P,D;cruncher...)
end
function mahalanobis(a::PointAnchor,
                     ft::AbstractVector,
                     hT::AbstractVector;
                     cruncher...)
    D = getD(a,ft,hT;cruncher...)
    return mahalanobis(a,ft,hT,D;cruncher...)
end

"""
    SS(a::Union{IsochronAnchor,PointAnchor}, ft::AbstractVector, hT::AbstractVector; cruncher...)
    SS(par::AbstractVector, method::Gmethod, cruncher_groups::AbstractDict; y0names=String[], y0priors=[], verbose=false)
    SS(bias::Bias, y::AbstractFloat, bd::AbstractFloat; cruncher...)
    SS(bias::MonoBias; cruncher...)
    SS(par::AbstractVector, mass_num::Int, mass_den::Int, mass_shift::Int, bd::AbstractFloat, cruncher_groups::AbstractDict; verbose=false)

Calculate the sum of squares objective function for optimization.

This function computes the weighted sum of squared residuals between
measured and predicted values, used for fitting fractionation corrections
and bias terms.

# Arguments
- `a`/`par`/`bias`: Anchor, parameter vector, or bias model, depending on the overload
- `ft`, `hT`: Fractionation factors (for anchor-based calls)
- `method`: Geochronology method (for parameter-based calls)
- `mass_num`, `mass_den`, `mass_shift`, `bd`: Atomic masses, offset of the
  measured masses, and reference ratio (for bias fitting)
- `cruncher`/`cruncher_groups`: Data and covariances
- `y0names`, `y0priors`: Standards whose isochron intercept is fitted (as
  `log(y0)` at the end of `par`), and their reference values `(y0,sy0)`,
  which add a Gaussian penalty when `sy0` is finite and positive
- `verbose`: Print diagnostic information

# Returns
- Sum of squared Mahalanobis distances
"""
function SS(a::Union{IsochronAnchor,PointAnchor},
            ft::AbstractVector,
            hT::AbstractVector;
            cruncher...)
    return sum(mahalanobis(a,ft,hT;cruncher...))
end
function SS(par::AbstractVector,
            method::Gmethod,
            cruncher_groups::AbstractDict;
            y0names::AbstractVector=String[],
            y0priors::AbstractVector=NamedTuple[],
            verbose::Bool=false)
    fit = par2fit(par,method;y0names=y0names)
    out = 0.0
    for (refmat,crunchers) in cruncher_groups
        a = crunchers.anchor
        if haskey(fit.y0,refmat)
            a = IsochronAnchor(a.x0,fit.y0[refmat],a.y1)
        end
        for cruncher in crunchers.crunchers
            ft, hT = ft_hT(fit,method.PAcutoff;cruncher...)
            out += SS(a,ft,hT;cruncher...)
        end
    end
    for (i,refmat) in enumerate(y0names)
        out += y0penalty(fit.y0[refmat],y0priors[i])
    end
    if verbose
        println(par,": ",out)
    end
    return out
end

# Squared Mahalanobis distances of the sweeps of a mass bias
# standard to its reference ratio y, after optimising the nuisance
# parameter D
function mahalanobis(bias::Bias,
                     y::AbstractFloat,
                     bd::AbstractFloat;
                     cruncher...)
    mf = bias_correction(bias,bias.mass_num,bias.mass_den;cruncher...)
    D = getD(mf,y,bd;cruncher...)
    return mahalanobis(mf,y,bd,D;cruncher...)
end
function mahalanobis(bias::MonoBias;
                     cruncher...)
    mf = bias_correction(bias;cruncher...)
    D = getD(mf,1.0,1.0;cruncher...)
    return mahalanobis(mf,1.0,1.0,D;cruncher...)
end

function SS(bias::Bias,
            y::AbstractFloat,
            bd::AbstractFloat;
            cruncher...)
    return sum(mahalanobis(bias,y,bd;cruncher...))
end
function SS(bias::MonoBias;
            cruncher...)
    return sum(mahalanobis(bias;cruncher...))
end
function SS(par::AbstractVector,
            mass_num::Int,
            mass_den::Int,
            mass_shift::Int,
            bd::AbstractFloat,
            cruncher_groups::AbstractDict;
            verbose::Bool=false)
    out = 0.0
    bias = Bias(mass_num,mass_den,mass_shift,par)
    for cg in values(cruncher_groups)
        for cruncher in cg.crunchers
            out += SS(bias,cg.y,bd;cruncher...)
        end
    end
    if verbose
        println(par,": ",out)
    end
    return out
end
function SS(par::AbstractVector,
            crunchers::AbstractVector;
            verbose::Bool=false)
    out = 0.0
    bias = MonoBias(par)
    for cruncher in crunchers
        out += SS(bias;cruncher...)
    end
    if verbose
        println(par,": ",out)
    end
    return out
end
function SS(P::AbstractVector,
            d::AbstractVector,
            x0::Real,
            y0::Real;
            Phat::Vector{Float64},
            Dhat::Vector{Float64},
            dhat::Vector{Float64},
            vP::Union{Real,AbstractVector},
            vD::Union{Real,AbstractVector},
            vd::Union{Real,AbstractVector},
            sPD::Union{Real,AbstractVector},
            sPd::Union{Real,AbstractVector},
            sDd::Union{Real,AbstractVector},
            other...)
    @. (-(d/y0)-P/x0+Dhat)*(((vP*vd-sPd^2)*(-(d/y0)-P/x0+Dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((Phat-P)*(sDd*sPd-sPD*vd))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((dhat-d)*(sPD*sPd-sDd*vP))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(Phat-P)*(((sDd*sPd-sPD*vd)*(-(d/y0)-P/x0+Dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((Phat-P)*(vD*vd-sDd^2))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((dhat-d)*(sDd*sPD-sPd*vD))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(dhat-d)*(((sPD*sPd-sDd*vP)*(-(d/y0)-P/x0+Dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((dhat-d)*(vD*vP-sPD^2))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((Phat-P)*(sDd*sPD-sPd*vD))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))    
end
function SS(x::Real,
            y::Real,
            D::AbstractVector;
            Phat::Vector{Float64},
            Dhat::Vector{Float64},
            dhat::Vector{Float64},
            vP::Union{Real,AbstractVector},
            vD::Union{Real,AbstractVector},
            vd::Union{Real,AbstractVector},
            sPD::Union{Real,AbstractVector},
            sPd::Union{Real,AbstractVector},
            sDd::Union{Real,AbstractVector},
            other...)
    return @. (D*y-dhat)*(((vD*vP-sPD^2)*(D*y-dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((sDd*sPD-sPd*vD)*(D*x-Phat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((D-Dhat)*(sPD*sPd-sDd*vP))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(D-Dhat)*(((sPD*sPd-sDd*vP)*(D*y-dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((sDd*sPd-sPD*vd)*(D*x-Phat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((D-Dhat)*(vP*vd-sPd^2))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(D*x-Phat)*(((sDd*sPD-sPd*vD)*(D*y-dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((vD*vd-sDd^2)*(D*x-Phat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((D-Dhat)*(sDd*sPd-sPD*vd))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))
end
export SS