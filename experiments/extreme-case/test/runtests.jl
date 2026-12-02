using Test

include(joinpath(@__DIR__, "..", "normal_vs_pareto_case118.jl"))

@testset "Teacher's one-load quantile inputs" begin
    mu = 2.77
    @test isapprox(normal_z(0.975), 1.9599639845; atol=1e-7)
    @test isapprox(normal_z(0.025), -1.9599639845; atol=1e-7)
    @test isapprox(normal_quantile(mu, sqrt(0.1mu), 0.5), mu; atol=1e-12)

    for alpha in (2.5, 3.0, 5.0, 10.0, 20.0)
        xm = mu * (alpha - 1) / alpha
        @test 0 < xm < mu
        @test isapprox(alpha * xm / (alpha - 1), mu; atol=1e-12)
        @test xm < pareto_quantile(xm, alpha, 0.025) <
              pareto_quantile(xm, alpha, 0.975)
    end

    @test_throws ErrorException normal_z(0)
end
