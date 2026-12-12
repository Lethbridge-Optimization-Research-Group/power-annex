## Bismillah
###############################################################################
# File: util_cc.jl
# Author: Shidratul Muntaha
# Research: Active-Power Uncertainty in AC Chance-Constrained Optimal Power Flow
# Purpose: Reusable helpers for case data nd uncertainty dictionaries.
###############################################################################

using PowerModels
using Ipopt
using JuMP
using Distributions
using QuadGK
###############################################################################
# 1. Read and Process the Case
###############################################################################

# Return both data for the baseline solve and ref for our new model.
function read_case_cc(filename)
    data = PowerModels.parse_file(filename)
    PowerModels.standardize_cost_terms!(data, order = 2)
    PowerModels.calc_thermal_limits!(data)
    ref = PowerModels.build_ref(data)[:it][:pm][:nw][0]
    return data, ref
end

###############################################################################
# 2. Initialize the JuMP Model
###############################################################################

# Variables and constraints are added in the solver file.
function init_ac_cc()
    model = Model(Ipopt.Optimizer)
    set_optimizer_attribute(model, "print_level", 0)
    return model
end

###############################################################################
# 3. Read a Nonnegative Power Value
###############################################################################

# Used for sigma and power tolerances, both in p.u.
function read_sigma(message)
    print(message)
    sigma = parse(Float64, strip(readline()))

    isfinite(sigma) && sigma >= 0 ||
        error("Sigma must be finite and nonnegative.")

    return sigma
end

###############################################################################
# 4. Construct the Uncertainty Dictionary
###############################################################################

# Create dictionaries using sigma values already entered.
function create_uncertainty(ref, baseline_solution,
    uncertain_load_ids, uncertain_gen_ids,
    sigma_pd, sigma_pg)

uncertainty = Dict(:load => Dict(), :gen => Dict())

# Selected load: case demand and supplied sigma.
for id in uncertain_load_ids
load = ref[:load][id]

uncertainty[:load][id] = Dict(
"load_bus" => load["load_bus"],
"exp_pd" => load["pd"],
"sigma_pd" => sigma_pd
)
end

# Selected generator: baseline output and supplied sigma.
for id in uncertain_gen_ids
uncertainty[:gen][id] = Dict(
"gen_bus" => ref[:gen][id]["gen_bus"],
"exp_pg" => baseline_solution["gen"][string(id)]["pg"],
"sigma_pg" => sigma_pg
)
end

return uncertainty
end

###############################################################################
# 5. Combine Independent Standard Deviations
###############################################################################

# Root of the sum of squared sigmas; independence is assumed.
function combined_sigma(sigmas)
    return sqrt(sum(sigma^2 for sigma in sigmas; init = 0.0))
end

###############################################################################
# 6. Calculate Truncated-Normal Quantiles
###############################################################################

# mu and sigma describe the underlying Normal, before truncation.
# low and high are its allowed net-injection range, in p.u.
# The returned values are the active-power bounds a1 and a2.
# This keeps the current bus-level truncated-Normal approximation.
function normal_bounds(mu, sigma, low, high, tail_minus, tail_plus)
    d = truncated(Normal(mu, sigma), low, high)

    return quantile(d, tail_minus),
           quantile(d, 1 - tail_plus)
end

###############################################################################
# 7. Group Selected Components by Bus
###############################################################################

# Bus constraints need the selected load and generator IDs at each bus.
function group_uncertain_components(ref, uncertainty)
    uncertain_buses = Dict()

    for bus_id in keys(ref[:bus])
        # Find selected uncertain loads at this bus.
        load_ids = [
            id for id in ref[:bus_loads][bus_id]
            if haskey(uncertainty[:load], id)
        ]

        # Find selected uncertain generators at this bus.
        gen_ids = [
            id for id in ref[:bus_gens][bus_id]
            if haskey(uncertainty[:gen], id)
        ]

        # Keep buses with at least one uncertain component.
        if !isempty(load_ids) || !isempty(gen_ids)
            uncertain_buses[bus_id] = Dict(
                :load => load_ids,
                :gen => gen_ids
            )
        end
    end
    return uncertain_buses
end

###############################################################################
# 8. Prepare Bus Uncertainty Parameters
###############################################################################

# Aggregate selected load means and independent active-power error sigmas.
function prepare_bus_uncertainty(uncertainty, uncertain_buses)
    bus_uncertainty = Dict()

    for bus_id in keys(uncertain_buses)
        load_ids = uncertain_buses[bus_id][:load]
        gen_ids = uncertain_buses[bus_id][:gen]

        loads = [uncertainty[:load][id] for id in load_ids]
        gens = [uncertainty[:gen][id] for id in gen_ids]

        # Selected uncertain load means.
        mu_pd = sum(l["exp_pd"] for l in loads; init = 0.0)
      

        # Combined sigma: assumes independent uncertainties.
        sigma_p = combined_sigma(vcat(
            [g["sigma_pg"] for g in gens],
            [l["sigma_pd"] for l in loads]
        ))

       

        bus_uncertainty[bus_id] = Dict(
            "gen_ids" => gen_ids,
            "mu_pd" => mu_pd,
            "sigma_p" => sigma_p,
           
        )
    end
    return bus_uncertainty
end

###############################################################################
# 9. Read Truncation Limits and Power Tolerances
###############################################################################

# Limits bound the distribution; tolerances bound the allowed power interval.
function read_limits()
    print("Lower truncation limit (p.u.): ")
    low = parse(Float64, strip(readline()))

    print("Upper truncation limit (p.u.): ")
    high = parse(Float64, strip(readline()))

    low < high || error("Lower limit must be below upper limit.")
    return low, high
end

function read_tolerances(required)
    println("Minimum total tolerance: ", required)

    while true
        minus = read_sigma("Epsilon minus (p.u.): ")
        plus = read_sigma("Epsilon plus (p.u.): ")

        minus + plus >= required && return minus, plus
        println("Total is too small. Enter again.")
    end
end

# Quantile of independent renewable generation minus demand.
# Generation must have finite lower and upper limits.
function net_quantile(generation, demand, probability)
    # Find an interval containing the answer.
    demand_value = quantile(demand, 1 - probability)
    low = minimum(generation) - demand_value
    high = maximum(generation) - demand_value

    for iteration in 1:60
        middle = (low + high) / 2

        # Probability that generation minus demand is below middle.
        chance, _ = quadgk(
            u -> ccdf(demand, quantile(generation, u) - middle),
            0.0, 1.0;
            atol = 1e-9, rtol = 1e-8
        )

        if chance < probability
            low = middle
        else
            high = middle
        end
    end

    return (low + high) / 2
end

# Calculate one generator's cost after solving.
function calculate_generator_cost(gen, pg)
    c2, c1, c0 = gen["cost"]
    return c2 * pg^2 + c1 * pg + c0
end

# Store every conventional generator's changes between two sigma runs.
function compare_generator_costs(ref, before, after, uncertain_gen_ids)
    changes = Dict()

    for (g, gen) in ref[:gen]
        # Skip the selected uncertain renewable generator.
        g in uncertain_gen_ids && continue

        # Use optimized outputs from the two saved runs.
        pg_before = before[:pg][g]
        pg_after = after[:pg][g]

        # Store the changes under this generator's ID.
        changes[g] = (
            bus = gen["gen_bus"],
            change_pg = pg_after - pg_before,
            change_cost =
                calculate_generator_cost(gen, pg_after) -
                calculate_generator_cost(gen, pg_before)
        )
    end
##Returns the dictionary containing all the calculated changes

    return changes
end

# Print generators from largest Pg increase to smallest
##results is results_by_sigma dictionary

function show_generator_changes(ref, results, uncertain_ids, a, b)
    if !haskey(results, a) || !haskey(results, b)
        println("Missing successful result for $a% or $b%.")
        return
    end

    changes = compare_generator_costs(
        ref, results[a], results[b], uncertain_ids
    )

    println("\nSigma: $a% → $b%")

    for g in sort(collect(keys(changes));
                  by = g -> (-changes[g].change_pg, g))
        println("Generator ", g, " => ", changes[g])
    end
end

# Calculate conventional generators' operating cost for a solved schedule.
function operating_cost(data, result, generator_ids)
    return sum(calculate_generator_cost(data["gen"][string(g)], result["solution"]["gen"][string(g)]["pg"]) for g in generator_ids) # Add their costs.
end # Finish the function.result is a dictionary returned by PowerModels after the solve