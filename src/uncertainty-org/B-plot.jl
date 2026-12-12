using Plots
using Printf

# Run the Assignment 1 plot when called with its results.
if isdefined(@__MODULE__, :costs) && isdefined(@__MODULE__, :sigma_percentages)
valid = isfinite.(costs)
any(valid) || error("No successful costs to plot.")

x = collect(sigma_percentages)[valid]
y = costs[valid]

# Print results before creating the graph.
for (sigma, cost) in zip(x, y)
    @printf("Sigma: %.0f%% | Cost: %.10f\n", sigma, cost)
end

println("Creating graph...")

p = plot(
    x, y;
    marker = :circle,
    linewidth = 2,
    ylabel = "Operating cost (case cost units)",
    xlabel = "Generation sigma (%)",
    title = "Cost versus generation uncertainty",
    label = "Model cost",
    size = (1000, 600),
    left_margin = 15Plots.mm,
    bottom_margin = 10Plots.mm
)

println("Saving graph...")
savefig(p, joinpath(@__DIR__, "sigma_cost.png"))
println("Graph saved.")

display(p)
end

# Assignment 2 plot
using Plots
using Printf

function plot_assignment2()
    # Read the latest Assignment 2 results, or use the seven samples from the report.
    summary_path = joinpath(@__DIR__, "assignment2_summary.csv")
    if !isfile(summary_path)
        summary_path = "/Users/shidratulmuntaha/Documents/ChatGPT/B-RESEARCH/outputs/assignment2/assignment2_report_scenarios.csv"
    end

    lines = readlines(summary_path)
    header = split(first(lines), ',')
    scenario_column = findfirst(==("scenario"), header)
    cost_column = findfirst(==("low_cost_plan_cost"), header)
    (scenario_column !== nothing && cost_column !== nothing) ||
        error("The CSV must contain scenario and low_cost_plan_cost columns.")

    scenarios = Int[]
    costs = Float64[]
    for line in Iterators.drop(lines, 1)
        isempty(strip(line)) && continue
        fields = split(line, ',')
        scenario = parse(Int, fields[scenario_column])
        cost = parse(Float64, fields[cost_column])
        push!(scenarios, scenario)
        push!(costs, cost)
        @printf("Scenario %d | Cost: %.2f\n", scenario, cost)
    end
    isempty(scenarios) && error("The CSV contains no scenarios to plot.")

    p = plot(
        scenarios, costs;
        marker = :circle,
        linewidth = 2,
        xticks = scenarios,
        xlabel = "Scenario",
        ylabel = "Operating cost (case cost units)",
        title = "Operating cost versus scenario",
        label = "Model cost",
        legend = :topright,
        size = (1000, 600),
        left_margin = 15Plots.mm,
        bottom_margin = 10Plots.mm
    )
    assignment1_cost = 125969.2899693663

    hline!(
        p, [assignment1_cost];
        color = :red,
        linestyle = :dash,
        linewidth = 2,
        label = "Assignment 1 (50% renewable sigma, 10% load sigma)"
    )
    
    graph_path = joinpath(@__DIR__, "assignment2_cost.png")
    savefig(p, graph_path)
    println("Graph saved to ", graph_path)
    display(p)
    return p
end

plot_assignment2()
