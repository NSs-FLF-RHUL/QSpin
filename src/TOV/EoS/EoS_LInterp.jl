using DocStringExtensions: TYPEDSIGNATURES
using CSV: File
using DataFrames: DataFrame, select!
using DataInterpolations: ExtrapolationType, PCHIPInterpolation

"""
$(TYPEDSIGNATURES)
Loading the data from a pre-computed equation of state (EoS) and using quadraticspline interpolation to get the function of equation of state for TOV equation computations.

# Arguments
- `file_input::`: the file directory and file name of the pre-computed equation of state in dat format or lading them in an N-by-x array with a correct EoS_indices.
- `EoS_indices::tuple`: the indices in the dat for density, rho, and pressure, press.

# Returns
- `EoS_P_from_rho`: The interpolation for the equation of state.
- `EoS_rho_from_P`: The interpolation for the inverse equation of state.
"""
function EoS_LInterp(
    input::Union{DataFrame,AbstractMatrix{Float64}},
    EoS_indices::Tuple{Int64,Int64},
)

    if maximum(EoS_indices) > size(input, 2)
        error("EoS_indices must be within the number of columns in the input data.")
    end
    i_rho, i_press = EoS_indices
    input = Array(input)
    input = sortslices(input, dims = 1, by = x -> x[i_rho])
    rho = input[:, i_rho]
    press = input[:, i_press]

    if allunique(rho)

        if all(>(0), diff(press))

            EoS_P_from_rho =
                PCHIPInterpolation(press, rho; extrapolation = ExtrapolationType.Extension)
            EoS_rho_from_P =
                PCHIPInterpolation(rho, press; extrapolation = ExtrapolationType.Extension)
        else
            error(
                "The pressure in the input file is not a monotonically increasing with density.",
            )
        end
    else
        error("The density in the input file must be unique.")
    end

    return (
        EoS = EoS_P_from_rho,
        EoS_inv = EoS_rho_from_P,#, rho, press
    )
end

function EoS_LInterp(file_input::String, EoS_indices::Tuple{Int64,Int64})
    df = DataFrame(File(file_input, delim = " "))
    select!(df, [k for (k, v) in pairs(eachcol(df)) if !all(ismissing, v)])
    return EoS_LInterp(df, EoS_indices)
end
