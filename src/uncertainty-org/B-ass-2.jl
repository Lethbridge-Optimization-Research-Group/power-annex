# Assignment 2: test the generation plans from Assignment 1.
# Assignment 2 goal
# we r Testing  the 10 % sigma plan from  Assignment 1 power plan under different renewable output and demand scenarios.

using Serialization # Load Julia's built-in tool for reading saved results.
using Random # Load random-number tools.
Random.seed!(123) # Make the sampling repeatable.

include(joinpath(@__DIR__, "..", "util-org", "util_cc.jl")) # Load our helper functions.

saved_file = joinpath(@__DIR__, "assignment1_results.jls") # Locate the saved Assignment 1 results.

data, results_by_sigma, pg_star, sigma_pd, uncertain_gen_ids, uncertain_load_ids = deserialize(saved_file) # Load the case, plans, and uncertainty settings.
ref = PowerModels.build_ref(data)[:it][:pm][:nw][0] # Create the reference dictionary from the loaded case.

println("Assignment 1 results loaded.") # Confirm that loading worked.
###step 2
#test_sigma = 50.0 # Select the plan calculated with 10% generator sigma.
print("Enter renewable sigma (10, 20, 30, 40, or 50): ")
test_sigma = tryparse(Float64, strip(readline()))

if test_sigma === nothing || !haskey(results_by_sigma, test_sigma)
 error("Enter a saved sigma value as a number, for example 20.")
end

planned_pg = Dict() # Store the conventional generators' planned outputs.

for (g, pg) in results_by_sigma[test_sigma][:pg] # Read the selected plan's generator outputs.
    g in uncertain_gen_ids && continue # Skip the uncertain renewable generator.
    planned_pg[g] = pg # Save this conventional generator's planned output.
##all the optimized pg values are saved on this planned_pg dictionary except gen 6

end # Finish collecting the plan.

println("Selected plan: ", test_sigma, "% sigma") # Show which plan we selected.



function run_scenarios(n)
    for scenario_id in 1:n


### Step 3: Sample one renewable output and one demand value.

sigma = (test_sigma / 100) * abs(pg_star) # Calculate renewable sigma for the selected plan.
#=
sampled_pg =0.8025386372950571
sampled_pd=0.40122718519222067
=#
sampled_pg = rand(truncated(Normal(pg_star, sigma), 0.0, data["gen"]["6"]["pmax"])) # Pick one renewable output between zero and capacity.

sampled_pd = rand(truncated(Normal(data["load"]["9"]["pd"], sigma_pd), 0.0, Inf)) # Pick one nonnegative demand value.

println("Sampled renewable PG: ", sampled_pg, " p.u.") # Show generator 6's sampled output.

println("Sampled demand PD: ", sampled_pd, " p.u.") # Show load 9's sampled demand.




# Step 4: Use the sampled renewable output and demand to find a low-cost power plan.

load = data["load"]["9"] # Access load 9.
gen = data["gen"]["6"] # Access generator 6.

old_pd = load["pd"] # Remember the original demand.
old_min, old_max = gen["pmin"], gen["pmax"] # Remember the original generation limits.
old_cost = gen["cost"] # Remember the original cost coefficients.

try # Restore the original data after solving.
    load["pd"] = sampled_pd # Set the sampled demand.
    gen["pmin"] = gen["pmax"] = sampled_pg # Fix renewable output to the sampled value.
    gen["cost"] = zeros(length(old_cost)) # Keep renewable operating cost zero.

    global scenario_result = PowerModels.solve_ac_opf(data, Ipopt.Optimizer) # Solve the scenario OPF.With this demand and renewable output, how much power should each of the other generators produce to keep cost low and meet the grid limits!!

finally # Restore the original case.
    load["pd"] = old_pd # Restore demand.
    gen["pmin"], gen["pmax"] = old_min, old_max # Restore generation limits.
    gen["cost"] = old_cost # Restore cost coefficients.
end # Finish the scenario solve.

println("Scenario OPF status: ", scenario_result["termination_status"]) # Show solver status.
# Step 5: Compare the low-cost scenario plan with the Assignment 1 plan.
scenario_generators = scenario_result["solution"]["gen"]
total_change = 0.0

for g in sort(collect(keys(planned_pg)))
    original_pg = planned_pg[g]
    scenario_pg = scenario_generators[string(g)]["pg"]
    change = scenario_pg - original_pg

    # Positive means output went up. Negative means it went down.
    println("Generator ", g, " change: ", round(change; digits=6), " p.u.")

    # Count both increases and decreases toward total movement.
    total_change += abs(change)
end

println("Total generator movement: ", round(total_change; digits=6), " p.u.")

# Calculate the operating cost of the low-cost scenario plan.
low_cost_plan_cost = operating_cost(data, scenario_result, keys(planned_pg))
println("Cost to run the low-cost plan: ", low_cost_plan_cost)

# Step 6: Save each scenario's result.

summary_file = joinpath(@__DIR__, "assignment2_summary.csv") # Choose the output file.

 mode = scenario_id == 1 ? "w" : "a" # Replace the file first, then append later scenarios.

open(summary_file, mode) do file # Open the summary file.
    if scenario_id == 1 # Write headings only once.
        println(file, "scenario,sigma_percent,renewable_pg,demand_pd,low_cost_plan_cost") # Write headings.
    end # Finish the heading check.
    println(file, join((scenario_id, test_sigma, sampled_pg, sampled_pd, low_cost_plan_cost), ",")) # Save this scenario.
end # Close the file.

end # Finish the scenario loop.
end # Finish the function.

run_scenarios(7) # Test seven scenarios using the selected plan.

include(joinpath(homedir(), "power-annex", "src", "uncertainty-org", "B-plot.jl"))