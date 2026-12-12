using JSON
using SpecialFunctions

function high_prec_gamma(values::Vector{String}, bits::Int = 256)
    bits >= 2 || throw(ArgumentError("precision must be at least 2 bits"))

    setprecision(BigFloat, bits + 32) do
        results = Dict{String, Dict{String, String}}()
        for val in values
            z = parse(Complex{BigFloat}, val)
            isfinite(z) || throw(ArgumentError("input must be finite: $val"))

            # SpecialFunctions' complex gamma uses loggamma, which rejects
            # negative real arguments even when they are not poles.
            result = iszero(imag(z)) ? complex(gamma(real(z))) : gamma(z)
            isfinite(result) || throw(DomainError(val, "gamma is not finite"))
            results[val] = Dict(
                "re" => string(BigFloat(real(result); precision=bits)),
                "im" => string(BigFloat(imag(result); precision=bits)),
            )
        end
        return results
    end
end

function write_high_prec_gamma_to_json(values::Vector{String}, filename::String, bits::Int = 256)
    results = high_prec_gamma(values, bits)
    open(filename, "w") do io
        JSON.print(io, results, 2)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 2 || error("Usage: julia --project=<project> high_prec_gamma.jl [output.json] [bits]")
    filename = length(ARGS) >= 1 ? ARGS[1] : "high_prec_gamma.json"
    bits = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 256
    values = ["-5.5 + 1im", "3.5 - 2im", "1.5 + 1im", "2.5 - 3im",
              "0.5 + 0im", "1.5 + 0im", "2.5 + 0im", "4.0 + 0im",
              "10.0 + 0im", "15.5 + 0im"]
    write_high_prec_gamma_to_json(values, filename, bits)
end
