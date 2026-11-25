@testset "Command Line Parsing" begin
    old_args = copy(ARGS)
    try
        empty!(ARGS)
        parsed = parse_CL()
        @test parsed[:dims] == 2
        @test parsed[:ramp_mode] == "EXP_INCREASE"
        @test parsed[:backend] == "CPU"
        @test parsed[:precision] == "fp64"
        @test parsed[:cycle] == "v"
        @test parsed[:presmooth] == 2
        @test parsed[:postsmooth] == 2

        empty!(ARGS)
        append!(ARGS, ["--precision", "fp32", "--cycle", "w", "--presmooth", "3", "--postsmooth", "1"])
        parsed_custom = parse_CL()
        @test parsed_custom[:precision] == "fp32"
        @test parsed_custom[:cycle] == "w"
        @test parsed_custom[:presmooth] == 3
        @test parsed_custom[:postsmooth] == 1
    finally
        empty!(ARGS)
        append!(ARGS, old_args)
    end
end