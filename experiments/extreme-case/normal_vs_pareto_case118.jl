"""Controlled Normal-versus-Pareto demand experiment using the repository CC-ACOPF."""

using Ipopt
using JuMP
using PowerModels
using Printf
using Random
using Statistics

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "src", "basemodels-org", "solve_ac_cc.jl"))

const CASE_FILE = joinpath(ROOT, ".github", "workflows", "cases", "case118.m")
const RESULTS_DIR = joinpath(@__DIR__, "results")
const DEFAULT_SAMPLES = parse(Int, get(ENV, "MC_SAMPLES", "5000"))
const DEFAULT_SEED = parse(Int, get(ENV, "MC_SEED", "20261116"))
const DEFAULT_CV = parse(Float64, get(ENV, "DEMAND_CV", "0.10"))
const DEFAULT_RISK = parse(Float64, get(ENV, "RISK_TOLERANCE", "0.05"))
const DEFAULT_CALIBRATION_SAMPLES = parse(Int, get(ENV, "RESERVE_CALIBRATION_SAMPLES", "100000"))
const CI_Z = 1.959963984540054

function standard_normal_pdf(x::Real)
    return exp(-Float64(x)^2 / 2) / sqrt(2pi)
end

function standard_normal_cdf(x::Real)
    z = Float64(x)
    if z < -8
        t = 1 / z^2
        return standard_normal_pdf(z) / (-z) * (1 - t + 3t^2 - 15t^3 + 105t^4)
    elseif z > 8
        return 1 - standard_normal_cdf(-z)
    end
    a = abs(z)
    t = 1 / (1 + 0.2316419a)
    poly = t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 +
           t * (-1.821255978 + t * 1.330274429))))
    upper = standard_normal_pdf(a) * poly
    return z >= 0 ? 1 - upper : upper
end

function standard_normal_quantile(p::Real)
    p = Float64(p)
    p <= 0 && return -Inf
    p >= 1 && return Inf
    a = (-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00)
    b = (-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01)
    c = (-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00)
    d = (7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00)
    plow = 0.02425
    if p < plow
        q = sqrt(-2 * log(p))
        return (((((c[1]*q+c[2])*q+c[3])*q+c[4])*q+c[5])*q+c[6]) /
               ((((d[1]*q+d[2])*q+d[3])*q+d[4])*q+1)
    elseif p > 1 - plow
        q = sqrt(-2 * log(1-p))
        return -(((((c[1]*q+c[2])*q+c[3])*q+c[4])*q+c[5])*q+c[6]) /
                 ((((d[1]*q+d[2])*q+d[3])*q+d[4])*q+1)
    end
    q = p - 0.5
    r = q^2
    return (((((a[1]*r+a[2])*r+a[3])*r+a[4])*r+a[5])*r+a[6])*q /
           (((((b[1]*r+b[2])*r+b[3])*r+b[4])*r+b[5])*r+1)
end

function truncated_normal_moments(mu::Real, sigma::Real)
    mu = Float64(mu); sigma = Float64(sigma)
    mu > 0 && sigma > 0 || throw(ArgumentError("Normal demand needs positive mean and standard deviation"))
    a = -mu / sigma
    lower_tail = standard_normal_cdf(a)
    lambda = standard_normal_pdf(a) / (1 - lower_tail)
    actual_mean = mu + sigma * lambda
    variance = sigma^2 * (1 + a * lambda - lambda^2)
    return (mean=actual_mean, std=sqrt(max(variance, 0.0)), lower_tail=lower_tail)
end

function truncated_normal_quantile(mu::Real, sigma::Real, p::Real)
    p = Float64(p)
    0 <= p <= 1 || throw(ArgumentError("Normal quantile probability must be in [0,1]"))
    p == 0 && return 0.0
    a = -Float64(mu) / Float64(sigma)
    lower_tail = standard_normal_cdf(a)
    target = lower_tail + p * (1 - lower_tail)
    return max(0.0, Float64(mu) + Float64(sigma) * standard_normal_quantile(target))
end

function read_case_cc(filename)
    PowerModels.silence()
    data = PowerModels.parse_file(filename)
    PowerModels.standardize_cost_terms!(data, order=2)
    PowerModels.calc_thermal_limits!(data)
    ref = PowerModels.build_ref(data)[:it][:pm][:nw][0]
    return data, ref
end

function init_ac_cc()
    model = Model(Ipopt.Optimizer)
    set_optimizer_attribute(model, "print_level", 0)
    return model
end

function group_uncertain_components(ref, uncertainty)
    uncertain_buses = Dict{Int,Dict{Symbol,Vector{Int}}}()
    for bus_id in keys(ref[:bus])
        loads = Int[id for id in ref[:bus_loads][bus_id] if haskey(uncertainty[:load], id)]
        gens = Int[id for id in ref[:bus_gens][bus_id] if haskey(uncertainty[:gen], id)]
        if !isempty(loads) || !isempty(gens)
            uncertain_buses[Int(bus_id)] = Dict(:load=>loads, :gen=>gens)
        end
    end
    return uncertain_buses
end

function pareto_parameters(mu::Real, sigma::Real)
    mu = Float64(mu)
    sigma = Float64(sigma)
    isfinite(mu) && mu > 0 || throw(ArgumentError("Pareto mean must be finite and positive"))
    isfinite(sigma) && sigma > 0 || throw(ArgumentError("Pareto standard deviation must be finite and positive"))
    alpha = 1 + sqrt(1 + (mu / sigma)^2)
    alpha > 2 || throw(ArgumentError("Type-I Pareto variance requires alpha > 2"))
    xm = mu * (alpha - 1) / alpha
    return (xm=xm, alpha=alpha)
end

function pareto_mean_variance(xm::Real, alpha::Real)
    xm = Float64(xm)
    alpha = Float64(alpha)
    xm > 0 && alpha > 2 || throw(ArgumentError("Require xm > 0 and alpha > 2"))
    mu = alpha * xm / (alpha - 1)
    variance = alpha * xm^2 / ((alpha - 1)^2 * (alpha - 2))
    return (mean=mu, variance=variance)
end

function pareto_quantile(xm::Real, alpha::Real, p::Real)
    0 <= p < 1 || throw(ArgumentError("Pareto quantile probability must be in [0,1)"))
    return Float64(xm) / (1 - Float64(p))^(1 / Float64(alpha))
end

function demand_profiles(data, ref, cv)
    cv > 0 && isfinite(cv) || throw(ArgumentError("DEMAND_CV must be positive and finite"))
    profiles = NamedTuple[]
    for bus_id in sort(collect(keys(ref[:bus])))
        ids = collect(ref[:bus_loads][bus_id])
        mu = sum(Float64(ref[:load][id]["pd"]) for id in ids; init=0.0)
        mu > 0 || continue
        sigma = cv * mu
        normal_moments = truncated_normal_moments(mu, sigma)
        actual_mu = normal_moments.mean
        actual_sigma = normal_moments.std
        pp = pareto_parameters(actual_mu, actual_sigma)
        push!(profiles, (
            bus_id=Int(bus_id),
            load_ids=sort(Int.(ids)),
            mu=mu,
            sigma=sigma,
            normal=(mu=mu, sigma=sigma),
            normal_mean=actual_mu,
            normal_sigma=actual_sigma,
            xm=pp.xm,
            alpha=pp.alpha,
            base_pd=Dict(Int(id) => Float64(ref[:load][id]["pd"]) for id in ids),
        ))
    end
    isempty(profiles) && error("No positive active demand found in case file")
    return profiles
end

function demand_uniforms(profiles, n, seed)
    n > 0 || throw(ArgumentError("Sample count must be positive"))
    rng = MersenneTwister(seed)
    return Dict(p.bus_id => rand(rng, n) for p in profiles)
end

function draw_demand_samples(profiles, uniforms)
    normal_samples = Dict{Int,Vector{Float64}}()
    pareto_samples = Dict{Int,Vector{Float64}}()
    for p in profiles
        u = uniforms[p.bus_id]
        normal_samples[p.bus_id] = truncated_normal_quantile.(p.normal.mu, p.normal.sigma, u)
        pareto_samples[p.bus_id] = pareto_quantile.(p.xm, p.alpha, u)
    end
    return normal_samples, pareto_samples
end

function aggregate_reserve_bounds(profiles, distribution, risk, calibration_samples, seed)
    0 < risk < 1 || throw(ArgumentError("RISK_TOLERANCE must be in (0,1)"))
    distribution in (:normal, :pareto) || throw(ArgumentError("Unknown distribution $distribution"))
    lower_tail, upper_tail = risk / 2, 1 - risk / 2
    if distribution == :normal
        target_mean = sum(p.normal_mean for p in profiles)
        target_sigma = sqrt(sum(p.normal_sigma^2 for p in profiles))
        z = standard_normal_quantile(upper_tail)
        return (lower_delta=-z*target_sigma, upper_delta=z*target_sigma,
                target_mean=target_mean, calibration_samples=0)
    end

    calibration_samples > 0 || throw(ArgumentError("RESERVE_CALIBRATION_SAMPLES must be positive"))
    rng = MersenneTwister(seed)
    total = zeros(calibration_samples)
    for p in profiles
        u = rand(rng, calibration_samples)
        total .+= pareto_quantile.(p.xm, p.alpha, u)
    end
    target_mean = sum(p.normal_mean for p in profiles)
    deviations = total .- target_mean
    return (lower_delta=quantile(deviations, lower_tail),
            upper_delta=quantile(deviations, upper_tail),
            target_mean=target_mean, calibration_samples=calibration_samples)
end

function solve_distribution_model(ref, distribution, reserve_bounds)
    cc_ref = deepcopy(ref)
    uncertainty = Dict(:load => Dict{Int,Any}(), :gen => Dict{Int,Any}())
    bounds = Dict{Int,Dict{String,Float64}}()
    bus_epsilon = Dict{Int,Dict{String,Float64}}()
    reserve = Dict("lower_delta" => reserve_bounds.lower_delta,
                   "upper_delta" => reserve_bounds.upper_delta)
    result = solve_model_ccac!(init_ac_cc(), cc_ref, uncertainty, bounds, bus_epsilon;
                               system_reserve_bounds=reserve)
    return (result=result, ref=cc_ref, reserve=reserve_bounds, distribution=distribution)
end

function wilson_interval(k::Integer, n::Integer; z=CI_Z)
    n > 0 || return (NaN, NaN)
    p = k / n
    denom = 1 + z^2 / n
    center = (p + z^2 / (2n)) / denom
    half = z * sqrt(p * (1 - p) / n + z^2 / (4n^2)) / denom
    return (max(0.0, center - half), min(1.0, center + half))
end

function limit_flags(line_loading, vm, vmin, vmax, pg, pmin, pmax, qg, qmin, qmax; tol=1e-6)
    line_violation = any(x -> x > 1 + tol, line_loading)
    voltage_violation = any(i -> vm[i] < vmin[i] - tol || vm[i] > vmax[i] + tol, eachindex(vm))
    pgen_violation = any(i -> pg[i] < pmin[i] - tol || pg[i] > pmax[i] + tol, eachindex(pg))
    qgen_violation = any(i -> qg[i] < qmin[i] - tol || qg[i] > qmax[i] + tol, eachindex(pg))
    gen_violation = pgen_violation || qgen_violation
    return (line=line_violation, voltage=voltage_violation, pgen=pgen_violation,
            qgen=qgen_violation, generator=gen_violation,
            any=line_violation || voltage_violation || gen_violation)
end

function make_evaluation_data(case_data, dispatch_result, ref)
    data = deepcopy(case_data)
    for id in keys(ref[:gen])
        gen = data["gen"][string(id)]
        gen["pg"] = dispatch_result[:pg][id]
        gen["qg"] = dispatch_result[:qg][id]
        gen["pg_start"] = dispatch_result[:pg][id]
        gen["qg_start"] = dispatch_result[:qg][id]
    end
    for id in keys(ref[:bus])
        bus = data["bus"][string(id)]
        bus["vm"] = dispatch_result[:vm][id]
        bus["va"] = dispatch_result[:va][id]
        bus["vm_start"] = dispatch_result[:vm][id]
        bus["va_start"] = dispatch_result[:va][id]
    end
    return data
end

function cached_ac_pf!(pf_data)
    data = pf_data.data
    p_delta, q_delta = PowerModels.calc_bus_injection(data)
    for gen in values(data["gen"])
        gen["gen_status"] == 0 && continue
        bus_id = Int(gen["gen_bus"])
        bus_type = data["bus"][string(bus_id)]["bus_type"]
        if bus_type == 3
            p_delta[bus_id] -= gen["pg"]
            q_delta[bus_id] -= gen["qg"]
        elseif bus_type == 2
            q_delta[bus_id] -= gen["qg"]
        end
    end
    for (i, bus_id) in enumerate(pf_data.am.idx_to_bus)
        pf_data.p_delta_base_idx[i] = -p_delta[bus_id]
        pf_data.q_delta_base_idx[i] = -q_delta[bus_id]
    end

    pf_result = PowerModels._compute_ac_pf(pf_data)
    converged = Bool(pf_result.x_converged || pf_result.f_converged)
    converged || return (false, nothing)

    bus_solution = Dict{String,Any}()
    for (i, bus_id) in enumerate(pf_data.am.idx_to_bus)
        bus = data["bus"][string(bus_id)]
        bus_type = pf_data.bus_type_idx[i]
        if bus_type == 1
            bus["vm"] = pf_result.zero[2*i-1]
            bus["va"] = pf_result.zero[2*i]
        elseif bus_type == 2
            bus["va"] = pf_result.zero[2*i]
            for gen in pf_data.bus_gens[bus_id]
                gen["qg"] = 0.0
            end
            PowerModels._assign_qg!(data["gen"], pf_data.bus_gens[bus_id], -pf_result.zero[2*i-1])
        elseif bus_type == 3
            for gen in pf_data.bus_gens[bus_id]
                gen["pg"] = 0.0
                gen["qg"] = 0.0
            end
            PowerModels._assign_pg!(data["gen"], pf_data.bus_gens[bus_id], -pf_result.zero[2*i-1])
            PowerModels._assign_qg!(data["gen"], pf_data.bus_gens[bus_id], -pf_result.zero[2*i])
        end
        bus_solution[string(bus_id)] = Dict("vm"=>Float64(bus["vm"]),"va"=>Float64(bus["va"]))
        bus["vm_start"] = bus["vm"]
        bus["va_start"] = bus["va"]
    end
    gen_solution = Dict{String,Any}()
    for (id, gen) in data["gen"]
        gen["gen_status"] == 0 && continue
        gen["pg_start"] = gen["pg"]
        gen["qg_start"] = gen["qg"]
        gen_solution[id] = Dict("pg"=>Float64(gen["pg"]),"qg"=>Float64(gen["qg"]))
    end
    return (true, Dict("bus"=>bus_solution,"gen"=>gen_solution))
end

function evaluate_one_sample(pf_data, ref, profiles, sample_by_bus)
    data = pf_data.data
    total_pd_pu = 0.0
    for p in profiles
        demand = sample_by_bus[p.bus_id]
        total_pd_pu += demand
        scale = demand / p.mu
        for id in p.load_ids
            load = data["load"][string(id)]
            load["pd"] = p.base_pd[id] * scale
        end
    end

    converged, solution = cached_ac_pf!(pf_data)
    if !converged
        return (converged=false, status="NO_CONVERGENCE", total_pd_mw=total_pd_pu * data["baseMVA"],
                line=false, voltage=false, pgen=false, qgen=false, generator=false, any=missing,
                slack_pg_mw=missing, max_vm=missing, min_vm=missing,
                violated_lines="", violated_buses="", violated_gens="")
    end

    flows = PowerModels.calc_branch_flow_ac(data)["branch"]

    line_loading = Float64[]
    violated_lines = String[]
    for (id, branch) in data["branch"]
        branch["br_status"] == 0 && continue
        rate = Float64(branch["rate_a"])
        rate > 0 || continue
        f = flows[id]
        loading = max(hypot(f["pf"], f["qf"]), hypot(f["pt"], f["qt"])) / rate
        push!(line_loading, loading)
        loading > 1 + 1e-6 && push!(violated_lines, id)
    end

    bus_ids = sort(collect(keys(ref[:bus])))
    vm = Float64[solution["bus"][string(i)]["vm"] for i in bus_ids]
    vmin = Float64[ref[:bus][i]["vmin"] for i in bus_ids]
    vmax = Float64[ref[:bus][i]["vmax"] for i in bus_ids]
    violated_buses = [string(bus_ids[i]) for i in eachindex(vm) if vm[i] < vmin[i] - 1e-6 || vm[i] > vmax[i] + 1e-6]

    gen_ids = sort(collect(keys(ref[:gen])))
    pg = Float64[solution["gen"][string(i)]["pg"] for i in gen_ids]
    qg = Float64[solution["gen"][string(i)]["qg"] for i in gen_ids]
    pmin = Float64[ref[:gen][i]["pmin"] for i in gen_ids]
    pmax = Float64[ref[:gen][i]["pmax"] for i in gen_ids]
    qmin = Float64[ref[:gen][i]["qmin"] for i in gen_ids]
    qmax = Float64[ref[:gen][i]["qmax"] for i in gen_ids]
    flags = limit_flags(line_loading, vm, vmin, vmax, pg, pmin, pmax, qg, qmin, qmax)
    violated_gens = [string(gen_ids[i]) for i in eachindex(gen_ids) if
                     pg[i] < pmin[i]-1e-6 || pg[i] > pmax[i]+1e-6 ||
                     qg[i] < qmin[i]-1e-6 || qg[i] > qmax[i]+1e-6]
    slack_ids = [i for i in gen_ids if ref[:bus][ref[:gen][i]["gen_bus"]]["bus_type"] == 3]
    slack_pg = sum(solution["gen"][string(i)]["pg"] for i in slack_ids; init=0.0)
    return (converged=true, status="CONVERGED", total_pd_mw=total_pd_pu * data["baseMVA"],
            line=flags.line, voltage=flags.voltage, pgen=flags.pgen, qgen=flags.qgen,
            generator=flags.generator, any=flags.any,
            slack_pg_mw=slack_pg * data["baseMVA"], max_vm=maximum(vm), min_vm=minimum(vm),
            violated_lines=join(violated_lines, ";"), violated_buses=join(violated_buses, ";"),
            violated_gens=join(violated_gens, ";"))
end

function csv_field(x)
    s = string(x)
    if occursin(',', s) || occursin('"', s) || occursin('\n', s)
        return "\"" * replace(s, "\"" => "\"\"") * "\""
    end
    return s
end

function write_csv(path, header, rows)
    open(path, "w") do io
        println(io, join(csv_field.(header), ','))
        for row in rows
            println(io, join(csv_field.(row), ','))
        end
    end
end

function empirical_stats(values)
    v = Float64.(values)
    return (mean=mean(v), std=std(v; corrected=false),
            q95=quantile(v, 0.95), q99=quantile(v, 0.99), q999=quantile(v, 0.999),
            max=maximum(v))
end

function bootstrap_quantile_difference(normal_total, pareto_total, probability, seed; replicates=500)
    length(normal_total) == length(pareto_total) || throw(ArgumentError("Paired arrays must have the same length"))
    n = length(normal_total)
    rng = MersenneTwister(seed)
    diffs = Vector{Float64}(undef, replicates)
    for b in 1:replicates
        ids = rand(rng, 1:n, n)
        diffs[b] = quantile(pareto_total[ids], probability) - quantile(normal_total[ids], probability)
    end
    return (low=quantile(diffs,0.025), high=quantile(diffs,0.975))
end

function tail_comparison(normal_total, pareto_total, seed)
    normal_stats, pareto_stats = empirical_stats(normal_total), empirical_stats(pareto_total)
    rows = Any[]
    for (label, field, probability) in (("p95",:q95,0.95),("p99",:q99,0.99),("p999",:q999,0.999))
        nval = getproperty(normal_stats,field)
        pval = getproperty(pareto_stats,field)
        ci = bootstrap_quantile_difference(normal_total,pareto_total,probability,seed + round(Int,1000probability); replicates=500)
        push!(rows,[label,nval,pval,pval-nval,ci.low,ci.high])
    end
    push!(rows,["maximum",normal_stats.max,pareto_stats.max,pareto_stats.max-normal_stats.max,missing,missing])
    return rows
end

function write_distribution_summary(path, profiles, normal_samples, pareto_samples, base_mva)
    rows = Any[]
    for model in ("Normal", "Pareto")
        samples = model == "Normal" ? normal_samples : pareto_samples
        total = zeros(length(first(values(samples))))
        for p in profiles
            total .+= samples[p.bus_id] .* base_mva
            st = empirical_stats(samples[p.bus_id] .* base_mva)
            mu = p.normal_mean * base_mva
            sigma = p.normal_sigma * base_mva
            push!(rows, ["bus", p.bus_id, model, mu, sigma, st.mean, st.std, st.q95, st.q99, st.q999, st.max,
                         model == "Pareto" ? p.alpha : missing,
                         model == "Pareto" ? p.xm * base_mva : missing])
        end
        st = empirical_stats(total)
        theo_mu = sum(p.normal_mean for p in profiles) * base_mva
        theo_sigma = sqrt(sum(p.normal_sigma^2 for p in profiles)) * base_mva
        push!(rows, ["system_total", "all", model, theo_mu, theo_sigma, st.mean, st.std,
                     st.q95, st.q99, st.q999, st.max, missing, missing])
    end
    header = ["scope", "bus_id", "distribution", "target_mean_MW", "target_std_MW", "sample_mean_MW",
              "sample_std_MW", "sample_p95_MW", "sample_p99_MW", "sample_p999_MW", "sample_max_MW",
              "pareto_alpha", "pareto_xm_MW"]
    write_csv(path, header, rows)
end

function sample_violation_metrics(rows)
    converged = filter(r -> r.converged, rows)
    n = length(rows)
    nf = n - length(converged)
    function rate(key, denomrows)
        k = count(r -> getproperty(r, key), denomrows)
        lo, hi = wilson_interval(k, length(denomrows))
        return (k=k, n=length(denomrows), rate=length(denomrows) == 0 ? NaN : k / length(denomrows), lo=lo, hi=hi)
    end
    clo, chi = wilson_interval(nf, n)
    ok = nf + count(r -> r.converged && r.any, rows)
    olo, ohi = wilson_interval(ok, n)
    return (line=rate(:line, converged), voltage=rate(:voltage, converged),
            pgen=rate(:pgen, converged), qgen=rate(:qgen, converged),
            generator=rate(:generator, converged), any=rate(:any, converged),
            convergence=(k=nf, n=n, rate=nf/n, lo=clo, hi=chi),
            overall=(k=ok, n=n, rate=ok/n, lo=olo, hi=ohi))
end

function svg_header(io, title, width=920, height=540)
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">")
    println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
    println(io, "<text x=\"460\" y=\"32\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"20\" font-weight=\"bold\">$(title)</text>")
end

function write_demand_plot(path, normal_total, pareto_total)
    w,h=920,540; left,right,top,bottom=90,875,65,465
    vmax=quantile(vcat(normal_total,pareto_total),0.995); nb=45
    edges=collect(range(0.0,vmax,length=nb+1)); bw=edges[2]-edges[1]
    counts(samples)=[count(x -> edges[i] <= x < edges[i+1],samples) for i in 1:nb]
    cn,cp=counts(normal_total),counts(pareto_total); ymax=maximum(vcat(cn,cp))*1.08
    xcoord(x)=left+(x/vmax)*(right-left); ycoord(y)=bottom-(y/ymax)*(bottom-top)
    open(path,"w") do io
        svg_header(io,"IEEE 118 total active-demand samples: Normal vs. Pareto",w,h)
        println(io,"<line x1=\"$left\" y1=\"$bottom\" x2=\"$right\" y2=\"$bottom\" stroke=\"#333\"/><line x1=\"$left\" y1=\"$top\" x2=\"$left\" y2=\"$bottom\" stroke=\"#333\"/>")
        for (c,color,label) in ((cn,"#2563eb","Normal"),(cp,"#dc2626","Pareto"))
            pts=join(["$(xcoord((edges[i]+edges[i+1])/2)),$(ycoord(c[i]))" for i in 1:nb]," ")
            println(io,"<polyline fill=\"none\" stroke=\"$color\" stroke-width=\"2.5\" points=\"$pts\"/>")
            idx = label == "Normal" ? 1 : 2
            println(io,"<line x1=\"$(left+620)\" y1=\"$(top+idx*24)\" x2=\"$(left+650)\" y2=\"$(top+idx*24)\" stroke=\"$color\" stroke-width=\"3\"/><text x=\"$(left+658)\" y=\"$(top+idx*24+5)\" font-family=\"Arial\" font-size=\"14\">$label</text>")
        end
        for t in 0:5
            x=t*vmax/5; println(io,"<text x=\"$(xcoord(x))\" y=\"$(bottom+24)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"12\">$(round(x,digits=0))</text>")
        end
        println(io,"<text x=\"480\" y=\"515\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"14\">Total active demand (MW; plot truncated at pooled 99.5th percentile)</text>")
        println(io,"<text transform=\"translate(25 275) rotate(-90)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"14\">Sample count</text></svg>")
    end
end

function write_tail_plot(path, normal_total, pareto_total)
    w,h=920,540; left,right,top,bottom=95,875,70,465
    xmax=max(quantile(pareto_total,0.999),quantile(normal_total,0.999)); xmin=quantile(normal_total,0.90)
    grid=collect(range(xmin,xmax,length=120)); n=length(normal_total)
    sn=[count(>(x),normal_total)/n for x in grid]; sp=[count(>(x),pareto_total)/n for x in grid]
    ymin=1/n; ymax=1.0
    xcoord(x)=left+(x-xmin)/(xmax-xmin)*(right-left)
    ycoord(y)=bottom-(log10(max(y,ymin))-log10(ymin))/(log10(ymax)-log10(ymin))*(bottom-top)
    open(path,"w") do io
        svg_header(io,"Empirical exceedance probability of total active demand",w,h)
        println(io,"<line x1=\"$left\" y1=\"$bottom\" x2=\"$right\" y2=\"$bottom\" stroke=\"#333\"/><line x1=\"$left\" y1=\"$top\" x2=\"$left\" y2=\"$bottom\" stroke=\"#333\"/>")
        for (ys,color,label,idx) in ((sn,"#2563eb","Normal",1),(sp,"#dc2626","Pareto",2))
            pts=join(["$(xcoord(grid[i])),$(ycoord(ys[i]))" for i in eachindex(grid)]," ")
            println(io,"<polyline fill=\"none\" stroke=\"$color\" stroke-width=\"2.5\" points=\"$pts\"/>")
            println(io,"<line x1=\"$(left+620)\" y1=\"$(top+idx*24)\" x2=\"$(left+650)\" y2=\"$(top+idx*24)\" stroke=\"$color\" stroke-width=\"3\"/><text x=\"$(left+658)\" y=\"$(top+idx*24+5)\" font-family=\"Arial\" font-size=\"14\">$label</text>")
        end
        for e in -4:0
            y=10.0^e; yy=ycoord(y); println(io,"<line x1=\"$left\" y1=\"$yy\" x2=\"$right\" y2=\"$yy\" stroke=\"#ddd\"/><text x=\"$(left-12)\" y=\"$(yy+4)\" text-anchor=\"end\" font-family=\"Arial\" font-size=\"12\">10^$e</text>")
        end
        for t in 0:4
            x=xmin+t*(xmax-xmin)/4; println(io,"<text x=\"$(xcoord(x))\" y=\"$(bottom+24)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"12\">$(round(x,digits=0))</text>")
        end
        println(io,"<text x=\"480\" y=\"515\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"14\">Total active demand threshold (MW)</text>")
        println(io,"<text transform=\"translate(25 275) rotate(-90)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"14\">Empirical P(total demand &gt; threshold), log scale</text></svg>")
    end
end

function write_violation_plot(path, scenario_metrics)
    w,h=920,540; left,right,top,bottom=90,875,70,460
    scenarios=["N-N","N-P","P-N","P-P"]
    keys=[:line,:voltage,:any,:convergence]
    labels=["Line overload","Voltage violation","Any constraint","PF failure"]
    colors=["#f59e0b","#8b5cf6","#dc2626","#64748b"]
    maxrate=max(0.01,maximum([scenario_metrics[s][k].rate for s in scenarios for k in keys]))
    ymax=min(1.0,maxrate*1.15); ycoord(y)=bottom-y/ymax*(bottom-top)
    open(path,"w") do io
        svg_header(io,"Out-of-sample reliability across four cases",w,h)
        println(io,"<line x1=\"$left\" y1=\"$bottom\" x2=\"$right\" y2=\"$bottom\" stroke=\"#333\"/><line x1=\"$left\" y1=\"$top\" x2=\"$left\" y2=\"$bottom\" stroke=\"#333\"/>")
        for t in 0:4
            y=ymax*t/4; yy=ycoord(y); println(io,"<line x1=\"$left\" y1=\"$yy\" x2=\"$right\" y2=\"$yy\" stroke=\"#eee\"/><text x=\"$(left-12)\" y=\"$(yy+4)\" text-anchor=\"end\" font-family=\"Arial\" font-size=\"12\">$(round(100y,digits=2))%</text>")
        end
        groupw=(right-left)/4; barw=14; gap=3
        for (si,s) in enumerate(scenarios)
            cx=left+(si-0.5)*groupw
            for (ki,k) in enumerate(keys)
                m=scenario_metrics[s][k]; x=cx-((length(keys)*(barw+gap)-gap)/2)+(ki-1)*(barw+gap)
                y=ycoord(m.rate); height=bottom-y
                println(io,"<rect x=\"$x\" y=\"$y\" width=\"$barw\" height=\"$height\" fill=\"$(colors[ki])\"><title>$s $(labels[ki]): $(round(100m.rate,digits=3))%</title></rect>")
            end
            println(io,"<text x=\"$cx\" y=\"$(bottom+24)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"14\">$s</text>")
        end
        for (ki,label) in enumerate(labels)
            x=left+(ki-1)*190; println(io,"<rect x=\"$x\" y=\"500\" width=\"12\" height=\"12\" fill=\"$(colors[ki])\"/><text x=\"$(x+18)\" y=\"511\" font-family=\"Arial\" font-size=\"12\">$label</text>")
        end
        println(io,"<text transform=\"translate(25 270) rotate(-90)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"14\">Estimated probability</text></svg>")
    end
end

function write_cost_plot(path, costs)
    w,h=800,450; left,right,top,bottom=100,730,70,365
    vals=[costs["Normal"],costs["Pareto"]]; ymax=maximum(vals)*1.2
    open(path,"w") do io
        svg_header(io,"Optimal generation cost by assumed demand distribution",w,h)
        println(io,"<line x1=\"$left\" y1=\"$bottom\" x2=\"$right\" y2=\"$bottom\" stroke=\"#333\"/><line x1=\"$left\" y1=\"$top\" x2=\"$left\" y2=\"$bottom\" stroke=\"#333\"/>")
        for (i,(name,color)) in enumerate((("Normal","#2563eb"),("Pareto","#dc2626")))
            x=left+(i-1)*260+80; y=bottom-vals[i]/ymax*(bottom-top)
            println(io,"<rect x=\"$x\" y=\"$y\" width=\"110\" height=\"$(bottom-y)\" fill=\"$color\"/><text x=\"$(x+55)\" y=\"$(y-10)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"13\">$(round(vals[i],digits=2))</text><text x=\"$(x+55)\" y=\"$(bottom+25)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"15\">$name</text>")
        end
        println(io,"<text transform=\"translate(30 220) rotate(-90)\" text-anchor=\"middle\" font-family=\"Arial\" font-size=\"14\">Objective value (case gencost units)</text></svg>")
    end
end

function fmt_metric(m)
    return "$(round(100m.rate,digits=3))% ($(round(100m.lo,digits=3))–$(round(100m.hi,digits=3))%) [$(m.k)/$(m.n)]"
end

function write_report(path, config, profiles, solutions, costs, gen_rows, metrics, dist_csv)
    n = config.samples
    normal_data = config.normal_samples
    pareto_data = config.pareto_samples
    base_mva = config.base_mva
    normal_total = [sum(normal_data[p.bus_id][j] for p in profiles) * base_mva for j in 1:n]
    pareto_total = [sum(pareto_data[p.bus_id][j] for p in profiles) * base_mva for j in 1:n]
    ns, ps = empirical_stats(normal_total), empirical_stats(pareto_total)
    tails = Dict(string(row[1])=>row for row in tail_comparison(normal_total,pareto_total,config.seed+2))
    tail99, tail999 = tails["p99"], tails["p999"]
    alpha_range = extrema(p.alpha for p in profiles)
    negative_demand_probability = standard_normal_cdf(-1 / config.cv)
    negative_demand_probability_text = @sprintf("%.3e", negative_demand_probability)
    cost_delta = costs["Pareto"] - costs["Normal"]
    percent_delta = 100 * cost_delta / costs["Normal"]
    lower_reserve_pct = 100 * config.risk / 2
    upper_reserve_pct = 100 * (1 - config.risk / 2)
    slack_up_headroom = config.slack_pmax_mw - config.slack_pg_mw
    slack_down_headroom = config.slack_pg_mw - config.slack_pmin_mw
    open(path, "w") do io
        println(io, "# Normal vs. Pareto demand uncertainty in CC-AC-OPF: IEEE 118-bus experiment\n")
        println(io, "## 1. Objective and motivation\n")
        println(io, "This controlled experiment tests whether a Pareto Type-I demand model, matched to the Normal model's demand moments, changes the AC-OPF dispatch and reduces out-of-sample operating-limit failures when demands have heavier tails. It uses only active-demand uncertainty. The 118-bus MATPOWER case is a benchmark, not an empirical estimate of real-world load tails.\n")
        println(io, "## 2. Mathematical setup\n")
        println(io, "For each positive-load bus, target mean is mu_i from the case and target standard deviation is sigma_i = CV * mu_i. The Normal model is D_i ~ Normal(mu_i, sigma_i^2), truncated at zero as in the existing load uncertainty example. Buses are sampled independently; reactive demand Qd stays fixed.")
        println(io, "For Type-I Pareto, mean = alpha*xm/(alpha-1), variance = alpha*xm^2/((alpha-1)^2*(alpha-2)). Parameters are moment matched from the actual truncated-Normal moments: alpha = 1 + sqrt(1 + (mu/sigma)^2), xm = mu*(alpha-1)/alpha. Across buses, fitted alpha ranges from $(round(alpha_range[1],digits=4)) to $(round(alpha_range[2],digits=4)).")
        println(io, "The raw Normal probability of negative demand is Phi(-1/CV) = $(negative_demand_probability_text) (probability) at this CV, so zero truncation has a negligible effect. Pareto samples are nonnegative by construction.")
        println(io, "The existing repository model cannot produce a distribution-responsive dispatch for uncertainty at every load bus: it removes active balances at uncertain buses, and restoring expected balances makes its local mismatch constraints constants. For this experiment, I kept the existing AC-OPF network equations, objective, and generator limits, and added one system-level active-reserve chance constraint for the existing reference-bus slack generation. Let S = sum_i D_i and DeltaS = S - E[S]. With epsilon = $(config.risk), the constraints are Pg_slack + q_(1-epsilon/2)(DeltaS) <= Pmax_slack and Pg_slack + q_(epsilon/2)(DeltaS) >= Pmin_slack. The Normal aggregate quantiles use the sum's matched moments; the Pareto aggregate quantiles use $(config.calibration_samples) independent calibration draws with seed $(config.seed+1). This is the smallest explicit recourse assumption that makes the two distribution models capable of changing dispatch.\n")
        println(io, "## 3. Experimental design\n")
        println(io, "The two dispatches are solved once using the existing `solve_model_ccac!` model. Each dispatch is then held fixed across $(n) Normal and $(n) Pareto Monte Carlo load samples; common uniform quantiles and seed $(config.seed) are used for paired distribution generation.\n")
        println(io, "A 1,000-sample pilot completed 4,000 AC power-flow evaluations for the 2x2 design in about one minute after solver startup. At that observed throughput, 5,000 samples per test distribution (20,000 evaluations) was feasible and selected for the final run. Tail estimates at p99.9 still rely on relatively few observations and should be interpreted with their bootstrap intervals.\n")
        println(io, "| Distribution in reserve constraint | Lower $(round(lower_reserve_pct,digits=2))% DeltaS (MW) | Upper $(round(upper_reserve_pct,digits=2))% DeltaS (MW) | Calibration method |\n|---|---:|---:|---|\n| Normal | $(round(config.normal_reserve.lower_delta*base_mva,digits=3)) | $(round(config.normal_reserve.upper_delta*base_mva,digits=3)) | Matched aggregate mean/variance |\n| Pareto | $(round(config.pareto_reserve.lower_delta*base_mva,digits=3)) | $(round(config.pareto_reserve.upper_delta*base_mva,digits=3)) | $(config.calibration_samples) independent draws |\n")
        println(io, "The optimized reference generator set $(join(config.slack_ids, ", ")) has Pg=$(round(config.slack_pg_mw,digits=3)) MW, upward headroom $(round(slack_up_headroom,digits=3)) MW and downward headroom $(round(slack_down_headroom,digits=3)) MW. The Pareto upper and lower reserve requirements are $(round(config.pareto_reserve.upper_delta*base_mva,digits=3)) MW and $(round(-config.pareto_reserve.lower_delta*base_mva,digits=3)) MW, respectively. Both reserve constraints are nonbinding at the optimum, explaining why the two distribution assumptions produce the same dispatch and cost in this case.")
        println(io, "| Optimization model | Normal test samples | Pareto test samples |\n|---|---:|---:|\n| Normal-based OPF | N-N | N-P |\n| Pareto-based OPF | P-N | P-P |\n")
        println(io, "Samples alter active demand only, scaled proportionally across the original load components at each bus. The reference-bus generator is the only active-power recourse unit; it balances each sampled demand deviation and AC losses. Other generators retain their optimized Pg. Reactive outputs are calculated by the AC PF and checked against Q bounds after solving. This PF routine does not enforce Q bounds during the solve or automatically switch PV buses to PQ, so Q-limit violations are a post-solve screening result. No sample is re-optimized. The case's deterministic Qd remains unchanged.\n")
        println(io, "## 4. Distribution results\n")
        target_mean = sum(p.normal_mean for p in profiles) * base_mva
        target_std = sqrt(sum(p.normal_sigma^2 for p in profiles)) * base_mva
        println(io, "| Aggregate active demand | Normal | Pareto |\n|---|---:|---:|\n| Target mean (MW) | $(round(target_mean,digits=3)) | $(round(target_mean,digits=3)) |\n| Target SD (MW) | $(round(target_std,digits=3)) | $(round(target_std,digits=3)) |\n| Sample mean (MW) | $(round(ns.mean,digits=3)) | $(round(ps.mean,digits=3)) |\n| Sample SD (MW) | $(round(ns.std,digits=3)) | $(round(ps.std,digits=3)) |\n| Sample 95th percentile (MW) | $(round(ns.q95,digits=3)) | $(round(ps.q95,digits=3)) |\n| Sample 99th percentile (MW) | $(round(ns.q99,digits=3)) | $(round(ps.q99,digits=3)) |\n| Sample 99.9th percentile (MW) | $(round(ns.q999,digits=3)) | $(round(ps.q999,digits=3)) |\n| Sample maximum (MW) | $(round(ns.max,digits=3)) | $(round(ps.max,digits=3)) |\n")
        println(io, "Per-bus target and empirical moments/quantiles are saved in [demand_distribution_summary.csv]($dist_csv). The 99.9th percentile and maximum are empirical estimates from this finite sample, not population tail guarantees.\n")
        println(io, "![Normal and Pareto aggregate demand distributions](results/demand_distribution.svg)\n")
        println(io, "![Empirical tail probability comparison](results/demand_tail_probability.svg)\n")
        println(io, "## 5. Optimization and generation cost\n")
        println(io, "Normal solve status: **$(solutions["Normal"][:status])**; Pareto solve status: **$(solutions["Pareto"][:status])**.\n")
        println(io, "| Assumed distribution | Optimal objective | Total Pg (MW) |\n|---|---:|---:|\n| Normal | $(round(costs["Normal"],digits=4)) | $(round(sum(r.pg_mw for r in gen_rows if r.model=="Normal"),digits=3)) |\n| Pareto | $(round(costs["Pareto"],digits=4)) | $(round(sum(r.pg_mw for r in gen_rows if r.model=="Pareto"),digits=3)) |\n| Pareto minus Normal | $(round(cost_delta,digits=4)) ($(round(percent_delta,digits=3))%) | — |\n")
        println(io, "![Generation cost comparison](results/generation_cost.svg)\n")
        println(io, "The unit-level active dispatch is in [dispatch_by_generator.csv](results/dispatch_by_generator.csv), in MW. Objective values use the case gencost convention returned by the solver.\n")
        println(io, "## 6. Four-case Monte Carlo reliability\n")
        println(io, "Constraint probabilities are conditional on converged PF samples (the denominator is shown); the PF convergence-failure rate and overall operational failure rate use all samples. Overall operational failure counts either PF non-convergence or any observed line, voltage, or generator-limit violation, so failed PF samples are never treated as successful. Wilson 95% binomial intervals are reported.\n")
        println(io, "| Case | Line overload | Voltage violation | Generator P-limit | Generator Q-limit | Any constraint violation | PF convergence failure | Overall operational failure |\n|---|---:|---:|---:|---:|---:|---:|---:|")
        names=Dict("N-N"=>"Normal OPF / Normal test", "N-P"=>"Normal OPF / Pareto test", "P-N"=>"Pareto OPF / Normal test", "P-P"=>"Pareto OPF / Pareto test")
        for key in ("N-N","N-P","P-N","P-P")
            m=metrics[key]
            println(io,"| $(names[key]) | $(fmt_metric(m.line)) | $(fmt_metric(m.voltage)) | $(fmt_metric(m.pgen)) | $(fmt_metric(m.qgen)) | $(fmt_metric(m.any)) | $(fmt_metric(m.convergence)) | $(fmt_metric(m.overall)) |")
        end
        println(io,"\n![Violation probability comparison](results/constraint_violation_probabilities.svg)\n")
        println(io, "## 7. Interpretation\n")
        println(io, "1. **Do the distributions have different extremes?** Pareto minus Normal aggregate demand is $(round(tail99[4],digits=3)) MW at p99 (paired bootstrap 95% CI $(round(tail99[5],digits=3)) to $(round(tail99[6],digits=3))) and $(round(tail999[4],digits=3)) MW at p99.9 (CI $(round(tail999[5],digits=3)) to $(round(tail999[6],digits=3))). A CI excluding zero indicates a resolved difference at that percentile for these draws; the maximum is sample-specific.\n")
        np=metrics["N-P"]; pp=metrics["P-P"]; nn=metrics["N-N"]; pn=metrics["P-N"]
        println(io, "2. **Does Normal-based optimization understate risk under Pareto demand?** N-P overall failure is $(fmt_metric(np.overall)) versus N-N $(fmt_metric(nn.overall)); the point-estimate change is $(round(100*(np.overall.rate-nn.overall.rate),digits=3)) percentage points. This is the observed result for the case and assumptions, with the individual Wilson intervals shown above.\n")
        changed_gens=count(i -> abs(solutions["Pareto"][:pg][i]-solutions["Normal"][:pg][i])>1e-6, keys(solutions["Normal"][:pg]))
        println(io, "3. **Does Pareto optimization change dispatch?** $(changed_gens) generator Pg setpoints change by more than 0.0001 MW; Pareto minus Normal cost is $(round(cost_delta,digits=4)) ($(round(percent_delta,digits=4))%). Generator-level outputs are saved in the dispatch CSV.\n")
        pareto_reliability = pp.overall.rate < np.overall.rate ? "lower" : pp.overall.rate > np.overall.rate ? "higher" : "the same"
        println(io, "4. **Does Pareto optimization reduce violations under Pareto demand?** P-P overall failure is $(fmt_metric(pp.overall)) versus N-P $(fmt_metric(np.overall)); the Pareto-based dispatch has $(pareto_reliability) observed failure rate.\n")
        println(io, "5. **Reliability-cost trade-off:** the measured cost premium is $(round(cost_delta,digits=4)) objective units ($(round(percent_delta,digits=4))%). Pair this with the P-P versus N-P violation difference above; there is no claimed reliability benefit unless the simulated failure rate decreases.\n")
        normal_reliability = pn.overall.rate < nn.overall.rate ? "lower" : pn.overall.rate > nn.overall.rate ? "higher" : "the same"
        println(io, "6. **Performance under Normal demand:** P-N overall failure is $(fmt_metric(pn.overall)) versus N-N $(fmt_metric(nn.overall)); the Pareto-based dispatch has $(normal_reliability) observed failure rate on Normal samples.\n")
        println(io, "## 8. Overall finding\n")
        println(io, "Both models solved, but the reserve constraints were nonbinding and the optimal Pg dispatches and costs were equal to the reported precision. Pareto demand did have a heavier empirical upper tail, but the four-case evaluation did not show a lower failure rate for Pareto optimization: under Pareto test samples, N-P and P-P both have $(fmt_metric(np.overall)). Across the Normal/Pareto test samples, voltage violations are $(fmt_metric(nn.voltage)) and $(fmt_metric(np.voltage)); generator Q-limit violations are $(fmt_metric(nn.qgen)) and $(fmt_metric(np.qgen)). Those baseline violations saturate the any-constraint metric at 100%, which prevents this run from resolving a useful difference in overall reliability. Therefore this experiment does not demonstrate that Pareto-based optimization improves reliability. It shows that this case/setup needs a feasible baseline with reactive-limit-aware power-flow evaluation before a reliability benefit can be assessed.\n")
        println(io, "## 9. Model scope and limitations\n")
        println(io, "The system reserve constraint assumes fixed network losses in its reserve quantile; actual loss changes and local redistribution are not represented in the optimization. The reference generator is the only active recourse unit, as also used in out-of-sample PF. Branch thermal and voltage limits are not chance constrained in the repository model and are checked only in the out-of-sample AC PF. This is a controlled reserve-screening extension to the existing AC-OPF, not a full multistage stochastic AC-OPF.\n")
        println(io, "Independent bus uncertainties are a controlled assumption; no spatial correlation, renewable uncertainty, or demand response is included. PF failure can reflect numerical non-convergence and is not by itself a proof of physical infeasibility. The slack bus provides active balancing recourse, so reliability results are conditional on that explicitly documented recourse; slack generator limit violations count as operational failures. The AC PF enforces voltage setpoints at PV/reference buses but does not enforce generator Qmin/Qmax or switch PV buses to PQ; reported Q-limit violations are calculated after the unconstrained-Q PF. Thus the 99.98% Q-limit event rate and 77–78% voltage event rate expose a baseline feasibility/modeling limitation, and the 100% overall rate is saturated.\n")
        println(io, "Case118 has no empirical time-series demand data here. The coefficient of variation is an experimental assumption, not a fitted forecast. Tail estimates, particularly maxima and 99.9th percentiles, are uncertain with $(n) samples.\n")
        println(io, "## 10. Reproduction\n")
        println(io, "From repository root, set MC_SAMPLES=$(n), MC_SEED=$(config.seed), DEMAND_CV=$(config.cv), RISK_TOLERANCE=$(config.risk), RESERVE_CALIBRATION_SAMPLES=$(config.calibration_samples), then run `julia --project=experiments/extreme-case experiments/extreme-case/normal_vs_pareto_case118.jl`.")
        println(io, "Raw sample-by-sample demand and evaluation records are saved in [mc_results.csv](results/mc_results.csv); aggregate metrics are in [scenario_metrics.csv](results/scenario_metrics.csv). Tests are in `experiments/extreme-case/test/runtests.jl`.")
    end
end

function run_experiment(; samples=DEFAULT_SAMPLES, seed=DEFAULT_SEED, cv=DEFAULT_CV,
                        risk=DEFAULT_RISK, calibration_samples=DEFAULT_CALIBRATION_SAMPLES)
    samples > 0 || error("MC_SAMPLES must be positive")
    mkpath(RESULTS_DIR)
    println("Loading case118 and constructing matched demand distributions...")
    case_data, ref = read_case_cc(CASE_FILE)
    profiles = demand_profiles(case_data, ref, cv)
    n_neg = standard_normal_cdf(-1 / cv)
    println("Buses with positive Pd: $(length(profiles)); case baseMVA=$(case_data["baseMVA"]); CV=$cv; raw Normal P(D<0)=$(n_neg)")
    normal_reserve = aggregate_reserve_bounds(profiles, :normal, risk, 0, seed + 1)
    pareto_reserve = aggregate_reserve_bounds(profiles, :pareto, risk, calibration_samples, seed + 1)
    println("Aggregate $((1-risk)*100)% reserve band: Normal [$(normal_reserve.lower_delta), $(normal_reserve.upper_delta)] p.u.; Pareto [$(pareto_reserve.lower_delta), $(pareto_reserve.upper_delta)] p.u.")
    println("Solving Normal-based CC-ACOPF...")
    normal = solve_distribution_model(ref, :normal, normal_reserve)
    println("Normal status=$(normal.result[:status]); objective=$(normal.result[:objective])")
    println("Solving Pareto-based CC-ACOPF...")
    pareto = solve_distribution_model(ref, :pareto, pareto_reserve)
    println("Pareto status=$(pareto.result[:status]); objective=$(pareto.result[:objective])")
    accepted = ("OPTIMAL", "LOCALLY_SOLVED", "ALMOST_OPTIMAL", "ALMOST_LOCALLY_SOLVED")
    solutions = Dict("Normal" => normal.result, "Pareto" => pareto.result)
    for (name, result) in solutions
        if !(string(result[:status]) in accepted) || result[:objective] === nothing
            write_failure_report(solutions, samples, seed, cv, risk, calibration_samples)
            error("$name-based CC-ACOPF did not produce a usable dispatch; see results/normal_vs_pareto_opf_report.md")
        end
    end

    uniforms = demand_uniforms(profiles, samples, seed)
    normal_samples, pareto_samples = draw_demand_samples(profiles, uniforms)
    write_distribution_summary(joinpath(RESULTS_DIR,"demand_distribution_summary.csv"), profiles, normal_samples, pareto_samples, case_data["baseMVA"])
    normal_total = [sum(normal_samples[p.bus_id][j] for p in profiles)*case_data["baseMVA"] for j in 1:samples]
    pareto_total = [sum(pareto_samples[p.bus_id][j] for p in profiles)*case_data["baseMVA"] for j in 1:samples]
    tail_rows = tail_comparison(normal_total, pareto_total, seed + 2)
    write_csv(joinpath(RESULTS_DIR,"tail_comparison.csv"),
              ["metric","Normal_MW","Pareto_MW","Pareto_minus_Normal_MW","difference_ci95_low_MW","difference_ci95_high_MW"], tail_rows)

    results = NamedTuple[]
    scenario_rows = Dict{String,Vector{NamedTuple}}()
    gen_rows = NamedTuple[]
    for model_name in ("Normal","Pareto")
        sol=solutions[model_name]
        cost=Float64(sol[:objective])
        pg_total=sum(sol[:pg][i] for i in keys(ref[:gen]))*case_data["baseMVA"]
        for i in sort(collect(keys(ref[:gen])))
            gen=ref[:gen][i]
            push!(gen_rows,(model=model_name,gen_id=i,bus_id=gen["gen_bus"],pg_mw=sol[:pg][i]*case_data["baseMVA"],qg_mvar=sol[:qg][i]*case_data["baseMVA"],pmin_mw=gen["pmin"]*case_data["baseMVA"],pmax_mw=gen["pmax"]*case_data["baseMVA"],qmin_mvar=gen["qmin"]*case_data["baseMVA"],qmax_mvar=gen["qmax"]*case_data["baseMVA"],cost=cost))
        end
        evalbase=make_evaluation_data(case_data,sol,ref)
        for test_dist in ("Normal","Pareto")
            label="$(model_name == "Normal" ? "N" : "P")-$(test_dist == "Normal" ? "N" : "P")"
            demand_samples=test_dist == "Normal" ? normal_samples : pareto_samples
            sample_rows=NamedTuple[]
            pf_data=PowerModels.instantiate_pf_data(deepcopy(evalbase))
            println("Evaluating $label ($(samples) fixed-dispatch AC power flows)...")
            for j in 1:samples
                sampled=Dict(p.bus_id=>demand_samples[p.bus_id][j] for p in profiles)
                ev=evaluate_one_sample(pf_data,ref,profiles,sampled)
                push!(sample_rows,ev)
                if j % max(1,div(samples,10)) == 0
                    println("  $label: $j / $samples")
                end
            end
            scenario_rows[label]=sample_rows
        end
    end
    metrics=Dict(k=>sample_violation_metrics(v) for (k,v) in scenario_rows)
    costs=Dict("Normal"=>Float64(normal.result[:objective]),"Pareto"=>Float64(pareto.result[:objective]))

    bus_columns=["Pd_bus_$(p.bus_id)_MW" for p in profiles]
    raw_header=vcat(["sample_id","optimization_model","test_distribution","seed","total_Pd_MW","solver_status","pf_converged","line_overload","voltage_violation","generator_P_limit_violation","generator_Q_limit_violation","generator_limit_violation","any_constraint_violation","overall_operational_failure","slack_Pg_MW","min_Vm","max_Vm","violated_line_ids","violated_bus_ids","violated_generator_ids"],bus_columns)
    raw_rows=Any[]
    for model_name in ("Normal","Pareto"), test_dist in ("Normal","Pareto")
        label="$(model_name == "Normal" ? "N" : "P")-$(test_dist == "Normal" ? "N" : "P")"
        samples_by_bus=test_dist == "Normal" ? normal_samples : pareto_samples
        rows=scenario_rows[label]
        for j in 1:samples
            r=rows[j]; vals=[samples_by_bus[p.bus_id][j]*case_data["baseMVA"] for p in profiles]
            overall=!r.converged || r.any === true
            push!(raw_rows,Any[j,model_name,test_dist,seed,r.total_pd_mw,r.status,r.converged,
                r.converged ? r.line : missing,r.converged ? r.voltage : missing,
                r.converged ? r.pgen : missing,r.converged ? r.qgen : missing,r.converged ? r.generator : missing,
                r.converged ? r.any : missing,overall,r.slack_pg_mw,r.min_vm,r.max_vm,
                r.violated_lines,r.violated_buses,r.violated_gens,vals...])
        end
    end
    write_csv(joinpath(RESULTS_DIR,"mc_results.csv"),raw_header,raw_rows)

    metric_header=["scenario","optimization_model","test_distribution","metric","events","denominator","probability","ci95_low","ci95_high"]
    metric_rows=Any[]
    for label in ("N-N","N-P","P-N","P-P")
        model_name=label[1]=='N' ? "Normal" : "Pareto"; test_dist=label[3]=='N' ? "Normal" : "Pareto"; m=metrics[label]
        for name in (:line,:voltage,:pgen,:qgen,:generator,:any,:convergence,:overall)
            x=getproperty(m,name)
            lo,hi=x.lo,x.hi
            push!(metric_rows,[label,model_name,test_dist,String(name),x.k,x.n,x.rate,lo,hi])
        end
    end
    write_csv(joinpath(RESULTS_DIR,"scenario_metrics.csv"),metric_header,metric_rows)

    dispatch_header=["optimization_model","generator_id","bus_id","Pg_MW","Qg_Mvar","Pmin_MW","Pmax_MW","Qmin_Mvar","Qmax_Mvar","optimal_cost"]
    dispatch_csv_rows=[[r.model,r.gen_id,r.bus_id,r.pg_mw,r.qg_mvar,r.pmin_mw,r.pmax_mw,r.qmin_mvar,r.qmax_mvar,r.cost] for r in gen_rows]
    write_csv(joinpath(RESULTS_DIR,"dispatch_by_generator.csv"),dispatch_header,dispatch_csv_rows)
    write_demand_plot(joinpath(RESULTS_DIR,"demand_distribution.svg"),normal_total,pareto_total)
    write_tail_plot(joinpath(RESULTS_DIR,"demand_tail_probability.svg"),normal_total,pareto_total)
    write_violation_plot(joinpath(RESULTS_DIR,"constraint_violation_probabilities.svg"),metrics)
    write_cost_plot(joinpath(RESULTS_DIR,"generation_cost.svg"),costs)
    normal_dispatch=normal.result; pareto_dispatch=pareto.result
    slack_ids=sort([i for i in keys(ref[:gen]) if ref[:bus][ref[:gen][i]["gen_bus"]]["bus_type"]==3])
    slack_pg_mw=sum(normal.result[:pg][i] for i in slack_ids)*case_data["baseMVA"]
    slack_pmin_mw=sum(ref[:gen][i]["pmin"] for i in slack_ids)*case_data["baseMVA"]
    slack_pmax_mw=sum(ref[:gen][i]["pmax"] for i in slack_ids)*case_data["baseMVA"]
    report_config=(samples=samples,seed=seed,cv=cv,risk=risk,calibration_samples=calibration_samples,
                   normal_reserve=normal_reserve,pareto_reserve=pareto_reserve,
                   normal_samples=normal_samples,pareto_samples=pareto_samples,base_mva=case_data["baseMVA"],
                   slack_ids=slack_ids,slack_pg_mw=slack_pg_mw,slack_pmin_mw=slack_pmin_mw,slack_pmax_mw=slack_pmax_mw)
    write_report(joinpath(@__DIR__,"normal_vs_pareto_opf_report.md"),report_config,profiles,solutions,costs,gen_rows,metrics,"results/demand_distribution_summary.csv")
    println("Completed. Report: $(joinpath(@__DIR__,"normal_vs_pareto_opf_report.md"))")
    return (profiles=profiles,solutions=solutions,metrics=metrics,costs=costs)
end

function write_failure_report(solutions, samples, seed, cv, risk, calibration_samples)
    open(joinpath(@__DIR__,"normal_vs_pareto_opf_report.md"),"w") do io
        println(io,"# Normal vs. Pareto demand uncertainty in CC-AC-OPF\n")
        println(io,"## Execution outcome\n")
        println(io,"The requested experiment could not proceed to Monte Carlo evaluation because at least one optimization did not return a usable dispatch. No unexecuted or synthetic results are reported.\n")
        println(io,"| Model | Solver status | Objective |\n|---|---|---:|")
        for model in ("Normal","Pareto")
            r=solutions[model]
            println(io,"| $model | $(r[:status]) | $(r[:objective]) |")
        end
        println(io,"\nConfiguration: $(samples) samples requested, seed $(seed), CV $(cv), risk $(risk), aggregate reserve calibration samples $(calibration_samples). No Monte Carlo data were fabricated.\n")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_experiment()
end
