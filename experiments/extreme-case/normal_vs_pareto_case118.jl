# Case118: one uncertain load, Normal versus Type-I Pareto quantile inputs.
using Ipopt, JuMP, PowerModels, Printf

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "src", "util-org", "read_case.jl"))
include(joinpath(ROOT, "src", "basemodels-org", "solve_ac_cc.jl"))
const CASE_FILE = joinpath(ROOT, ".github", "workflows", "cases", "case118.m")

# The B-updating solver calls this repository helper. Keep the experiment
# self-contained because util_cc.jl also imports optional unused packages.
function group_uncertain_components(ref, uncertainty)
    grouped = Dict{Int,Dict{Symbol,Vector{Int}}}()
    for bus in keys(ref[:bus])
        loads = Int[id for id in ref[:bus_loads][bus] if haskey(uncertainty[:load], id)]
        gens = Int[id for id in ref[:bus_gens][bus] if haskey(uncertainty[:gen], id)]
        if !isempty(loads) || !isempty(gens)
            grouped[Int(bus)] = Dict(:load => loads, :gen => gens)
        end
    end
    return grouped
end

function init_ac_cc()
    model = Model(Ipopt.Optimizer)
    set_optimizer_attribute(model, "print_level", 0)
    return model
end

# Acklam's inverse standard Normal approximation (relative error < 1e-8
# for the fixed 2.5% and 97.5% quantiles used here).
function normal_z(p)
    0 < p < 1 || error("Quantile probability must lie in (0,1)")
    a = (-39.69683028665376, 220.9460984245205, -275.9285104469687,
         138.3577518672690, -30.66479806614716, 2.506628277459239)
    b = (-54.47609879822406, 161.5858368580409, -155.6989798598866,
         66.80131188771972, -13.28068155288572)
    c = (-0.007784894002430293, -0.3223964580411365, -2.400758277161838,
         -2.549732539343734, 4.374664141464968, 2.938163982698783)
    d = (0.007784695709041462, 0.3224671290700398,
         2.445134137142996, 3.754408661907416)
    if p < 0.02425 || p > 0.97575
        q = sqrt(-2log(min(p, 1-p)))
        z = (((((c[1]*q+c[2])*q+c[3])*q+c[4])*q+c[5])*q+c[6]) /
            ((((d[1]*q+d[2])*q+d[3])*q+d[4])*q+1)
        return p < 0.5 ? z : -z
    end
    q = p - 0.5; r = q*q
    return (((((a[1]*r+a[2])*r+a[3])*r+a[4])*r+a[5])*r+a[6])*q /
           (((((b[1]*r+b[2])*r+b[3])*r+b[4])*r+b[5])*r+1)
end

normal_quantile(mu, sigma, p) = mu + sigma * normal_z(p)
pareto_quantile(xm, alpha, p) = xm / (1-p)^(1/alpha)
csvnum(x) = x === nothing ? "" : @sprintf("%.10g", x)

function run_experiment()
    load_id = parse(Int, get(ENV, "STUDY_LOAD_ID", "51"))
    variance_factors = parse.(Float64, split(get(ENV, "NORMAL_VARIANCE_FACTORS", "0.1,0.3"), ","))
    shapes = parse.(Float64, split(get(ENV, "PARETO_SHAPES", "2.5,3,5,10,20"), ","))
    tail_minus = parse(Float64, get(ENV, "TAIL_MINUS", "0.025"))
    tail_plus = parse(Float64, get(ENV, "TAIL_PLUS", "0.025"))
    eps_minus = parse(Float64, get(ENV, "EPS_MINUS", "1.5"))
    eps_plus = parse(Float64, get(ENV, "EPS_PLUS", "1.5"))
    0 < tail_minus < 1 && 0 < tail_plus < 1 && tail_minus+tail_plus < 1 || error("Invalid tails")
    eps_minus >= 0 && eps_plus >= 0 || error("Invalid tolerances")
    ref = read_case(CASE_FILE)
    haskey(ref[:load], load_id) || error("Unknown load_id=$load_id")
    load = ref[:load][load_id]
    mu = Float64(load["pd"]); mu > 0 || error("Selected mean demand must be positive")
    bus = Int(load["load_bus"])
    cases = NamedTuple[]
    for factor in variance_factors
        factor > 0 || error("Variance factor must be positive")
        variance = factor*mu # Teacher's V_N(l) = factor*l, with p.u.^2 units.
        sigma = sqrt(variance)
        push!(cases, (kind="Normal", parameter=factor, xm=NaN,
                      variance=variance,
                      lo=normal_quantile(mu,sigma,tail_minus),
                      hi=normal_quantile(mu,sigma,1-tail_plus)))
    end
    for alpha in shapes
        alpha > 2 || error("Pareto alpha must exceed 2")
        xm = mu*(alpha-1)/alpha # Match means; variances are not matched.
        variance = alpha*xm^2/((alpha-1)^2*(alpha-2))
        push!(cases, (kind="Pareto", parameter=alpha, xm=xm,
                      variance=variance,
                      lo=pareto_quantile(xm,alpha,tail_minus),
                      hi=pareto_quantile(xm,alpha,1-tail_plus)))
    end
    rows = NamedTuple[]
    for c in cases
        uncertainty = Dict(:load => Dict(load_id => Dict("load_bus" => bus,
                "exp_pd" => mu, "sigma_pd" => sqrt(c.variance))),
                :gen => Dict{Int,Any}())
        # The solver bounds F = uncertain generation - uncertain demand = -D.
        bounds = Dict(bus => Dict("a1" => -c.hi, "a2" => -c.lo))
        epsilon = Dict(bus => Dict("p_minus" => eps_minus, "p_plus" => eps_plus))
        result = solve_model_ccac!(init_ac_cc(), deepcopy(ref), uncertainty, bounds, epsilon)
        row = (kind=c.kind, parameter=c.parameter, load_id=load_id, bus=bus,
               mean=mu, variance=c.variance, sigma=sqrt(c.variance), xm=c.xm,
               q_low=c.lo, q_high=c.hi, a1=-c.hi, a2=-c.lo,
               eps_minus=eps_minus, eps_plus=eps_plus,
               status=string(result[:status]), cost=result[:objective],
               pg=result[:pg], vm=result[:vm], va=result[:va])
        push!(rows,row)
        println("$(c.kind) $(c.parameter): $(row.status), cost=$(row.cost)")
    end
    out = joinpath(@__DIR__, "results"); mkpath(out)
    open(joinpath(out,"teacher_one_load_results.csv"),"w") do io
        println(io,"distribution,parameter,load_id,bus_id,mean_pu,variance_pu2,sigma_pu,xm_pu,q_low_pu,q_high_pu,a1_pu,a2_pu,epsilon_minus_pu,epsilon_plus_pu,status,objective")
        for r in rows
            println(io,join((r.kind,csvnum(r.parameter),r.load_id,r.bus,csvnum(r.mean),
                csvnum(r.variance),csvnum(r.sigma),csvnum(r.xm),csvnum(r.q_low),
                csvnum(r.q_high),csvnum(r.a1),csvnum(r.a2),csvnum(r.eps_minus),
                csvnum(r.eps_plus),r.status,csvnum(r.cost)),","))
        end
    end
    open(joinpath(out,"teacher_one_load_dispatch.csv"),"w") do io
        println(io,"distribution,parameter,generator_id,pg_pu")
        for r in rows
            r.pg === nothing && continue
            for id in sort(collect(keys(r.pg)))
                println(io,join((r.kind,csvnum(r.parameter),id,csvnum(r.pg[id])),","))
            end
        end
    end
    open(joinpath(out,"teacher_one_load_bus_states.csv"),"w") do io
        println(io,"distribution,parameter,bus_id,vm_pu,va_rad")
        for r in rows
            r.vm === nothing && continue
            for id in sort(collect(keys(r.vm)))
                println(io,join((r.kind,csvnum(r.parameter),id,
                    csvnum(r.vm[id]),csvnum(r.va[id])),","))
            end
        end
    end
    return rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_experiment()
end
