using Test
using Statistics

include(joinpath(@__DIR__, "..", "normal_vs_pareto_case118.jl"))

@testset "Moment-matched Type-I Pareto parameters" begin
    mu, sigma = 12.0, 1.2
    p = pareto_parameters(mu, sigma)
    moments = pareto_mean_variance(p.xm, p.alpha)
    @test p.alpha > 2
    @test p.xm > 0
    @test isapprox(moments.mean, mu; rtol=1e-12)
    @test isapprox(moments.variance, sigma^2; rtol=1e-12)
    @test pareto_quantile(p.xm, p.alpha, 0.0) == p.xm
    @test_throws ArgumentError pareto_parameters(-1.0, sigma)
    @test_throws ArgumentError pareto_parameters(mu, 0.0)
end

@testset "Demand sampling reproducibility and moments" begin
    normal = truncated_normal_moments(10.0, 1.0)
    target_mu, target_sigma = normal.mean, normal.std
    params = pareto_parameters(target_mu, target_sigma)
    profile = (bus_id=7, normal=(mu=10.0, sigma=1.0), xm=params.xm, alpha=params.alpha)
    uniforms_a = demand_uniforms([profile], 100_000, 1234)
    uniforms_b = demand_uniforms([profile], 100_000, 1234)
    @test uniforms_a == uniforms_b
    n_a, p_a = draw_demand_samples([profile], uniforms_a)
    @test all(>=(0.0), n_a[7])
    @test all(>=(params.xm), p_a[7])
    @test isapprox(mean(n_a[7]), target_mu; rtol=0.005)
    @test isapprox(std(n_a[7]; corrected=false), target_sigma; rtol=0.01)
    @test isapprox(mean(p_a[7]), target_mu; rtol=0.02)
    @test isapprox(std(p_a[7]; corrected=false), target_sigma; rtol=0.06)
    reserve_profile = (normal_mean=target_mu, normal_sigma=target_sigma, xm=params.xm, alpha=params.alpha)
    bounds_n = aggregate_reserve_bounds([reserve_profile], :normal, 0.05, 0, 1)
    bounds_p = aggregate_reserve_bounds([reserve_profile], :pareto, 0.05, 50_000, 2)
    @test bounds_n.lower_delta < 0 < bounds_n.upper_delta
    @test bounds_p.lower_delta < 0 < bounds_p.upper_delta
    @test bounds_p.upper_delta > bounds_n.upper_delta
end

@testset "Operational limit indicators" begin
    ok = limit_flags([0.8, 1.0], [0.95, 1.04], [0.9, 0.9], [1.1, 1.1],
                     [0.5], [0.0], [1.0], [0.1], [-0.5], [0.5])
    @test !ok.line && !ok.voltage && !ok.pgen && !ok.qgen && !ok.generator && !ok.any

    line = limit_flags([1.02], [1.0], [0.9], [1.1], [0.5], [0.0], [1.0], [0.1], [-0.5], [0.5])
    @test line.line && line.any
    voltage = limit_flags([0.8], [0.89], [0.9], [1.1], [0.5], [0.0], [1.0], [0.1], [-0.5], [0.5])
    @test voltage.voltage && voltage.any
    generator = limit_flags([0.8], [1.0], [0.9], [1.1], [1.1], [0.0], [1.0], [0.1], [-0.5], [0.5])
    @test generator.generator && generator.any
    @test generator.pgen && !generator.qgen
    qgen = limit_flags([0.8], [1.0], [0.9], [1.1], [0.5], [0.0], [1.0], [0.6], [-0.5], [0.5])
    @test qgen.qgen && qgen.generator && qgen.any
end

@testset "Negative demand is handled by truncation" begin
    cv = 0.10
    @test standard_normal_cdf(-1 / cv) < 1e-20
    truncated_demand = truncated_normal_quantile.(4.0, 0.4, range(0.001, 0.999; length=100))
    @test minimum(truncated_demand) >= 0
end
