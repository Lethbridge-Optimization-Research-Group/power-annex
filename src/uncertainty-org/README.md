# AC Optimal Power Flow with Uncertainty

Shidratul Muntaha

## Assignment 1 — How uncertainty affects operating cost

I started with a baseline AC optimal power flow (AC OPF) on the IEEE
118-bus case. I chose Bus 12 and treated Generator 6 as the renewable
generator and Load 9 as the uncertain load. I used the baseline AC OPF
output as the center for renewable active power (PG) and the case
demand as the center for active demand (PD).

I modeled PG and PD with independent truncated Normal distributions.
I tested renewable standard deviations (sigma) of 10%, 20%, 30%, 40%,
and 50% of the baseline PG. I kept load sigma at 10% of the case PD,
or 0.0470 p.u. At Bus 12, the model used a chance constraint for
active-power balance with 95% confidence, equally split violation
tails, and a tolerance of 1 p.u. in each direction. Reactive demand
stayed fixed.

I compared costs across the five plans and checked active generation,
voltage magnitude, and voltage angle at nearby Buses 6 and 15 and
distant Buses 90 and 112. The modeled cost rose from 123,859.91 at
10% renewable sigma to 125,969.29 at 50%. I also compared generator
outputs and costs between successive sigma levels. The Assignment 2
report uses the five largest generator cost increases from 40% to 50%.

### Run Assignment 1

Run [test1.jl](test1.jl) with the IEEE 118-bus case. At the prompts,
enter Bus 12, nearby buses `6,15`, distant buses `90,112`, Load 9,
Generator 6, load sigma `10`, confidence `95`, and lower-tail share
`50`. The script saves the plans in `assignment1_results.jls` and
the generator comparisons in `generator_changes.csv`. The Assignment 1
plot is saved as `sigma_cost.png`.

<details>
<summary>Uncertainty data used by the Assignment 1 code</summary>

The [helpers](../util-org/util_cc.jl) store selected components under
`uncertainty[:load][id]` and `uncertainty[:gen][id]`. IDs come from
the PowerModels case data.

| Component | Bus field | Normal mean field | Standard deviation field |
| --- | --- | --- | --- |
| Load | `load_bus` | `exp_pd` | `sigma_pd` |
| Generator | `gen_bus` | `exp_pg` | `sigma_pg` |

`net_quantile` calculates the bounds `a1` and `a2` for renewable
generation minus demand using the two truncated distributions.
`bus_epsilon` stores the allowed power mismatch. The
[AC chance-constrained solver](../basemodels-org/solve_ac_cc.jl)
returns the status and the objective value of a successful solve.

</details>

## Assignment 2 — Testing seven scenarios

I used the Assignment 1 plan at 50% renewable sigma and 10% load
sigma as my reference. With random seed 123, I drew seven pairs of
renewable PG and active PD at Bus 12. PG was limited to between zero
and the generator’s maximum output. PD was limited to zero or higher.

For each scenario, I fixed its sampled PG and PD and ran one AC OPF
to find a low-cost dispatch that met power balance and grid limits.
The solver could choose new conventional generator outputs. I
compared those outputs with the saved plan and added up the absolute
differences to get the total output change. All seven scenarios
returned `LOCALLY_SOLVED`.

The cost graph shows the seven Assignment 2 costs and a dashed line
at the matching Assignment 1 cost of 125,969.29. Six scenario costs
were above the line. Scenario 6 was below it by 54.37 cost units.

### Run Assignment 2

1. Run [B-ass-2.jl](B-ass-2.jl) after saving the Assignment 1 plans.
   Enter `50` at the renewable sigma prompt. The script prints the
   total output change and writes the sampled values and costs to
   `assignment2_summary.csv`.
2. [B-plot.jl](B-plot.jl) reads the CSV and saves the graph as
   `assignment2_cost.png`. The current Assignment 2 script calls it
   after finishing the scenarios. You can also run the plot separately
   once the CSV exists.

## Julia setup and file paths

The report run used Julia 1.12.6 with PowerModels, JuMP, Ipopt,
Distributions, QuadGK, and Plots.

On another machine, point `file_name` in `test1.jl` to the checked-in
`.github/workflows/cases/case118.m`, and point the plot includes in
`test1.jl` and `B-ass-2.jl` to the local copy of `B-plot.jl`.
If the Assignment 2 plot tries to run at the end of Assignment 1
before the scenario CSV exists, the two Assignment 1 data files
have already been saved. Run Assignment 2 next to generate the CSV
locally.
