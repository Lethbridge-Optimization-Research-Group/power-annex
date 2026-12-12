# Objectives

This folder contains Julia code based on the PowerModels Annex GitHub
repository to explore and test ideas that deal with uncertainty for OPF.

# Contents

- `main_epsilon.jl`: Explores the ability of a grid network to supply
  power to a bus from nearby buses and generators. It uses the AC-OPF
  model from the basemodels-org folder.

- `test1.jl`: Runs the uncertainty experiment. Reads user inputs,
  solves the baseline AC-OPF, constructs uncertainty dictionaries,
  and calls the proposed AC-CC solver.

- `B-ass-2.jl`: Reads the saved Assignment 1 plans and runs seven
  AC-OPF scenarios with sampled renewable output and active demand.

- `B-plot.jl`: Plots the Assignment 1 sigma sweep when its results are
  loaded and plots Assignment 2 operating cost by scenario from the CSV.

## Reproduce the Assignment 2 report

Use Julia with PowerModels, JuMP, Ipopt, Distributions, QuadGK, and Plots
installed in the active environment. The report run used Julia 1.12.6.

1. Run `test1.jl` with the IEEE 118-bus case. Choose study Bus 12,
   nearby buses `6,15`, distant buses `90,112`, Load 9, and Generator 6.
   Use 10% load sigma, 95% confidence, and 50% of the violation
   probability in the lower tail. The script sweeps renewable sigma
   from 10% to 50% and writes `assignment1_results.jls` and
   `generator_changes.csv` beside the scripts. To reproduce the first
   report table, filter the CSV to 40% through 50% and rank by
   `change_cost` in descending order.
2. Run `B-ass-2.jl` and choose `50` at the renewable sigma prompt.
   The script uses seed 123 and draws seven renewable output and demand
   pairs from truncated Normal distributions. For each pair it solves a
   low-cost dispatch with the sampled values fixed. It prints the
   total absolute change in conventional generator output from the
   saved plan and writes the sampled values and operating costs to
   `assignment2_summary.csv`.
3. Run `B-plot.jl` after generating the CSV. It saves
   `assignment2_cost.png`. The dashed line is the Assignment 1 cost
   of 125,969.29 at 50% renewable sigma and 10% load sigma.

The saved Assignment 1 plan serves as the comparison for generator
movement. The scenario AC OPF can choose new conventional generator
outputs to meet power balance and grid limits.

### Paths in the current scripts

The scripts still contain local paths from the report run. On another
machine, point `file_name` in `test1.jl` to the checked-in
`.github/workflows/cases/case118.m`, and make the `B-plot.jl` includes
in `test1.jl` and `B-ass-2.jl` point to the copy beside those scripts.
For a fresh run, generate `assignment2_summary.csv` before plotting
Assignment 2. The plotting script also has a machine-specific CSV
fallback, which only works where that copy exists. If the plot runs at
the end of Assignment 1 before the scenario CSV exists, the two
Assignment 1 data files have already been written, so proceed to step 2.

# Uncertainty Dictionary

Author: Shidratul Muntaha

The `uncertainty` dictionary stores information about selected uncertain
loads and generators. Only active power is modeled as uncertain.
Reactive demand is deterministic, and reactive generation is chosen
by the optimizer through the AC equations.

## Structure

    uncertainty[:load][load_id]
    uncertainty[:gen][gen_id]

The IDs are component IDs from the PowerModels reference dictionary,
not bus IDs. Components not selected for uncertainty use the ordinary
deterministic formulation.

## Load Fields

| Field | Meaning |
|---|---|
| `"load_bus"` | Bus containing the load |
| `"exp_pd"` | Mean active demand, taken from the case |
| `"sigma_pd"` | Standard deviation of active demand |

## Generator Fields

| Field | Meaning |
|---|---|
| `"gen_bus"` | Bus containing the generator |
| `"exp_pg"` | Fixed active-generation mean, taken from the baseline AC-OPF solution |
| `"sigma_pg"` | Standard deviation of active generation |

All power values and standard deviations are in per unit (p.u.).
The `"exp_"` prefix means expected value.

If retained, `"exp_qd"` and `"exp_qg"` store case reactive demand and
baseline reactive generation. They are unused by the active-power
uncertainty calculations.

## Example

    uncertainty = Dict(
        :load => Dict(
            1 => Dict(
                "load_bus" => 1,
                "exp_pd" => 0.51,
                "sigma_pd" => 0.05
            )
        ),
        :gen => Dict(
            1 => Dict(
                "gen_bus" => 1,
                "exp_pg" => 0.265,
                "sigma_pg" => 0.02
            )
        )
    )

These numbers illustrate the structure; they are not prescribed inputs.

## Related Dictionaries

- `uncertain_buses[bus_id]`: Lists selected load and generator IDs
  at each affected bus under `:load` and `:gen`.

- `bus_uncertainty[bus_id]`: Stores `"gen_ids"`, total selected
  mean demand `"mu_pd"`, and combined standard deviation `"sigma_p"`.
  Errors are assumed independent, so combined sigma is the square
  root of the sum of squared component sigmas.

- `bus_bounds[bus_id]`: Stores active net-injection quantiles
  `"a1"` and `"a2"` from the proposed bus-level truncated-Normal model.
  Its underlying Normal uses baseline generation minus mean demand;
  the user supplies lower and upper truncation limits.

- `bus_epsilon[bus_id]`: Stores power tolerances `"p_minus"` and
  `"p_plus"` in p.u. For the current experiment, both are fixed at 1.0.

## Probabilities and Results

`alpha` is the total violation probability. Confidence is `1 - alpha`.
The lower and upper tail probabilities sum to `alpha`.
These probabilities are separate from the power tolerances.

The solver returns a `result` dictionary:

- `result[:status]`: Solver termination status.
- `result[:objective]`: Objective value after a successful solve;
  otherwise `nothing`.

This documents the current proposed formulation. Refactoring the code
does not establish its physical validity or chance-constraint guarantees.