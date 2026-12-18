using ODEInterfaceDiffEq, DiffEqBase, SciMLBase, Test
import ODEProblemLibrary: prob_ode_linear,
    prob_ode_2Dlinear, prob_ode_vanderpol

prob = prob_ode_linear
sol = solve(prob, dopri5(), dt = 1 // 2^(4))

sol = solve(prob, dop853(); dt = 1 // 2^(4))

sol = solve(prob, odex(); dt = 1 // 2^(4))

sol = solve(prob, seulex(); dt = 1 // 2^(4))

sol = solve(prob, radau(); dt = 1 // 2^(4))

sol = solve(prob, radau5(); dt = 1 // 2^(4))

sol = solve(prob, rodas(); dt = 1 // 2^(4))

sol = solve(prob, ddeabm(); dt = 1 // 2^(4))

sol = solve(prob, ddebdf(); dt = 1 // 2^(4))

prob = prob_ode_2Dlinear

sol = solve(prob, dopri5(), dt = 1 // 2^4)

sol = solve(prob, dop853(); dt = 1 // 2^(4))

sol = solve(prob, odex(); dt = 1 // 2^(4))

sol = solve(prob, seulex(); dt = 1 // 2^(4))

sol = solve(prob, radau(); dt = 1 // 2^(4))

sol = solve(prob, radau5(); dt = 1 // 2^(4))

sol = solve(prob, rodas(); dt = 1 // 2^(4))

sol = solve(prob, ddeabm(); dt = 1 // 2^(4))

sol = solve(prob, ddebdf(); dt = 1 // 2^(4))

prob = prob_ode_vanderpol

sol = solve(prob, dopri5(), dt = 1 // 2^4)

sol = solve(prob, dop853(); dt = 1 // 2^(4))

sol = solve(prob, odex(); dt = 1 // 2^(4))

sol = solve(prob, seulex(); dt = 1 // 2^(4))

sol = solve(prob, radau(); dt = 1 // 2^(4))

sol = solve(prob, radau5(); dt = 1 // 2^(4))

sol = solve(prob, rodas(); dt = 1 // 2^(4))

sol = solve(prob, ddeabm(); dt = 1 // 2^(4))

sol = solve(prob, ddebdf(); dt = 1 // 2^(4))

if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
    @testset "SciMLBase.alg_spec metadata" begin
        for (alg_type, expected_id, expected_mm, expected_dense) in (
                (dopri5, :dopri5, false, true),
                (dop853, :dop853, false, true),
                (odex, :odex, false, false),
                (ddeabm, :ddeabm, false, false),
                (radau, :radau, true, true),
                (rodas, :rodas, true, false),
                (seulex, :seulex, true, false),
            )
            spec = SciMLBase.alg_spec(alg_type)
            @test spec isa SciMLBase.ODEAlgSpec
            @test spec.id === expected_id
            @test spec.provider === :odeinterface
            @test spec.mass_matrix === expected_mm
            @test spec.dense === expected_dense
            @test SciMLBase.alg_spec(alg_type()) === spec
        end
    end
end
