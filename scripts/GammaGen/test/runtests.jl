using Test
using JSON

include("../src/high_prec_gamma.jl")
include("../verify_tests.jl")

@testset "high precision gamma" begin
    values = ["3.5 - 2im", "-5.5 + 1im", "0.5", "-0.5", "4.0 + 0im"]
    results = high_prec_gamma(values)
    setprecision(BigFloat, 256) do
        tolerance = big"1e-75"
        @test abs(parse(BigFloat, results["3.5 - 2im"]["re"]) -
                  big"-1.237186563366103637825559105702265834054550795780098206949602716739499511633531") < tolerance
        @test abs(parse(BigFloat, results["3.5 - 2im"]["im"]) -
                  big"-1.289955003195322767086121176292293439371301047212900210330936092146999035104971") < tolerance
        @test abs(parse(BigFloat, results["-5.5 + 1im"]["re"]) -
                  big"-0.0002298254116392782954489020431610278039383471379384163387696563286690807632789694") < tolerance
        @test abs(parse(BigFloat, results["-5.5 + 1im"]["im"]) -
                  big"0.0009964699410045249208418910675052010538059698409122103057628281510745402249290378") < tolerance
        @test abs(parse(BigFloat, results["0.5"]["re"]) - sqrt(big(pi))) < tolerance
        @test abs(parse(BigFloat, results["-0.5"]["re"]) + 2sqrt(big(pi))) < tolerance
    end

    @testset "test data verification" begin
        mktempdir() do dir
            input = joinpath(dir, "input.json")
            output = joinpath(dir, "output.json")
            open(input, "w") do io
                JSON.print(io, Dict(
                    "metadata" => Dict("function" => "gamma256", "precision_bits" => 256),
                    "tests" => [Dict("input_real_decimal" => "1", "input_imag_decimal" => "0")],
                ))
            end

            result = verify_gamma256_tests(input, output, 256)
            @test JSON.parsefile(output) == result
            @test result["metadata"]["result_count"] == 1
            @test parse(BigFloat, result["results"][1]["output_real_string"]) == 1
            @test parse(BigFloat, result["results"][1]["output_imag_string"]) == 0
            @test_throws ArgumentError load_test_cases(joinpath(dir, "missing.json"))
        end
    end
    @test parse(BigFloat, results["4.0 + 0im"]["re"]) == 6
    @test parse(BigFloat, results["4.0 + 0im"]["im"]) == 0
    @test high_prec_gamma(["0.5"], 128)["0.5"]["re"] != results["0.5"]["re"]
    @test_throws ArgumentError high_prec_gamma(["1"], 1)
    @test_throws ArgumentError high_prec_gamma(["NaN"])
    @test_throws DomainError high_prec_gamma(["0"])
    @test_throws ArgumentError high_prec_gamma(["not a number"])

    mktempdir() do dir
        path = joinpath(dir, "gamma.json")
        write_high_prec_gamma_to_json(values, path)
        @test JSON.parsefile(path) == results
        @test_throws DomainError write_high_prec_gamma_to_json(["0"], path)
        @test JSON.parsefile(path) == results
    end
end
