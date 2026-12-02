# Test Report: Normal and Type-I Pareto Demand Inputs in IEEE 118-Bus CC-AC-OPF

## 1. Objective

This experiment follows the proposed one-load case study. It tests how the existing chance-constrained AC optimal power flow (CC-AC-OPF) implementation responds when the quantiles of **one uncertain active-power demand** are calculated from either a Normal or a Type-I Pareto distribution. The study compares solver status, objective value, generator dispatch, and bus voltage states. It does not estimate out-of-sample operating reliability.

## 2. Case and model setup

The network is `case118.m` (100 MVA base), read with `read_case(filename)`. The only uncertain component is load ID 51 at bus 59, whose nominal active demand and specified mean are `μ = 2.77 p.u.` (277 MW). All other loads and all generators are deterministic. Reactive demand is deterministic throughout. Generator limits and costs, branch limits, voltage limits, and the other case data are unchanged across runs.

The experiment calls `solve_model_ccac!()` from `src/basemodels-org/solve_ac_cc.jl`, matching the `B-updating` branch formulation. The same solver and network are used for every distribution setting. Quantiles are computed **outside** the solver and passed through its `bus_bounds` dictionary. The `uncertainty` dictionary contains load ID 51 only and has an empty generator dictionary.

Both tail probabilities are fixed at 0.025, so the demand interval runs from the 2.5th to the 97.5th percentile. The model's power tolerances are fixed at `p_minus = p_plus = 1.5 p.u.` for all runs. These tolerances are measured in power, not probability. The value 1.5 p.u. is an experimental choice for obtaining a solvable Normal reference case; it was not specified in the handwritten guidance.

### Distribution inputs

For the Normal cases, `D ~ N(μ, σ²)`, with variance `σ² = cμ` and `c ∈ {0.1, 0.3}`. This interprets the handwritten `V_N(l)` examples as **variance**, rather than standard deviation. Its quantile is

```text
q_N(p) = μ + σ Φ⁻¹(p).
```

For the Type-I Pareto cases, the shape values are `α ∈ {2.5, 3, 5, 10, 20}`. The scale parameter is calculated separately for each shape:

```text
x_m = μ(α − 1)/α,       E[D] = αx_m/(α − 1) = μ,
q_P(p) = x_m/(1 − p)^(1/α),       α > 2.
```

Thus **the mean is matched**, as requested, but the variance is not. The Pareto variance is `αx_m²/[(α − 1)²(α − 2)]` and changes considerably with `α`.

Because the selected random net injection is `−D`, the inputs to the solver at bus 59 are `a1 = −q_D(0.975)` and `a2 = −q_D(0.025)`. The load's `sigma_pd` field is populated for the required dictionary structure, but this solver consumes the externally supplied `a1/a2` rather than recomputing them from `sigma_pd`.

## 3. Results

Seven configurations were executed. Ipopt returned `LOCALLY_SOLVED` for four and `LOCALLY_INFEASIBLE` for three. A successful status denotes a local solution; it is not a global optimality certificate. Objective values are reported in the scale of the case's original cost function, without assuming a currency or time unit.

| Demand model | Parameter | Variance (p.u.²) | `x_m` (p.u.) | 2.5th percentile (p.u.) | 97.5th percentile (p.u.) | Interval width (p.u.) | Solver status | Objective |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| Normal | `c = 0.1` | 0.2770 | — | 1.7385 | 3.8015 | 2.0631 | LOCALLY_SOLVED | 127825.77 |
| Normal | `c = 0.3` | 0.8310 | — | 0.9833 | 4.5567 | 3.5734 | LOCALLY_INFEASIBLE | — |
| Pareto | `α = 2.5` | 6.1383 | 1.6620 | 1.6789 | 7.2687 | 5.5898 | LOCALLY_INFEASIBLE | — |
| Pareto | `α = 3` | 2.5576 | 1.8467 | 1.8623 | 6.3155 | 4.4532 | LOCALLY_INFEASIBLE | — |
| Pareto | `α = 5` | 0.5115 | 2.2160 | 2.2272 | 4.6343 | 2.4070 | LOCALLY_SOLVED | 131097.10 |
| Pareto | `α = 10` | 0.0959 | 2.4930 | 2.4993 | 3.6052 | 1.1059 | LOCALLY_SOLVED | 127060.74 |
| Pareto | `α = 20` | 0.0213 | 2.6315 | 2.6348 | 3.1645 | 0.5297 | LOCALLY_SOLVED | 125352.43 |

The solver imposes `F − p_minus ≤ a1` and `F + p_plus ≥ a2` at the uncertain bus. These two inequalities can admit a common value of `F` only if

```text
q_D(0.975) − q_D(0.025) = a2 − a1 ≤ p_minus + p_plus = 3.0 p.u.
```

The Normal `c = 0.3` case and the Pareto `α = 2.5` and `α = 3` cases violate this necessary condition. Their two quantile inequalities are therefore mutually inconsistent before the network constraints are considered. Meeting the width condition alone does not guarantee network feasibility.

### Comparison of the returned solutions

Using the solved Normal `c = 0.1` case as the reference, the Pareto `α = 5` objective is higher by 3271.33 (+2.56%); the `α = 10` objective is lower by 765.03 (−0.60%); and the `α = 20` objective is lower by 2473.35 (−1.93%). The corresponding total generator active-power outputs are 42.73, 43.56, 42.54, and 42.10 p.u. for Normal `c = 0.1` and Pareto `α = 5, 10, 20`, respectively.

The solution dictionaries also contain the output of each of the 54 generators and the voltage magnitude and angle at each of the 118 buses. Relative to the solved Normal case, the maximum absolute bus voltage-magnitude differences are 0.00354, 0.00094, and 0.00318 p.u. for Pareto `α = 5, 10, 20`; the corresponding maximum angle differences are 0.03121, 0.00731, and 0.02364 rad. Full outputs are saved in the CSV files listed below. No objective, dispatch, or bus-state values are reported for failed solves; intermediate solver iterates are not treated as solutions.

## 4. Interpretation and limitations

Switching to Pareto **did not systematically turn an infeasible Normal case into a feasible one**. In this setting, the Pareto cases with heavier tails (`α = 2.5` and `3`) had quantile intervals wider than the allowed 3.0 p.u. and were infeasible. Pareto cases with `α = 5, 10, 20` returned local solutions.

Changing Pareto shape while keeping only the mean fixed also changes variance. In particular, the `α = 10` and `20` cases have much lower variances than the solved Normal case. Their lower objective values therefore cannot be attributed to the use of a Pareto distribution alone. The experiment compares the **specified quantile inputs and resulting model solutions**; it is not a matched-variance comparison or a causal test of tail shape.

The existing solver replaces the conventional deterministic active-power balance at the uncertain bus with quantile inequalities. Consequently, differences in total generator output should not be interpreted simply as changes in physical network losses or proof that all realized demand is served. No Monte Carlo or AC power-flow evaluation under realized demands was performed, so these results do **not** establish an improvement in operational reliability. The Normal distributions also assign small probabilities to negative demand (approximately `7.08 × 10⁻⁸` for `c = 0.1` and `0.001188` for `c = 0.3`); no samples were drawn or clipped in this quantile-input experiment.

## 5. Reproducibility and output files

From the repository root, with Julia and the experiment's project dependencies available:

```powershell
julia --project=experiments/extreme-case experiments/extreme-case/normal_vs_pareto_case118.jl *> experiments/extreme-case/results/teacher_one_load_solver.log
julia --project=experiments/extreme-case experiments/extreme-case/test/runtests.jl
```

If `julia` is not on the system path, replace it with the local Julia executable. The input settings can be changed with `STUDY_LOAD_ID`, `NORMAL_VARIANCE_FACTORS`, `PARETO_SHAPES`, `TAIL_MINUS`, `TAIL_PLUS`, `EPS_MINUS`, and `EPS_PLUS`; results must then be regenerated.

| File | Contents |
|---|---|
| `normal_vs_pareto_case118.jl` | Distribution construction, solver inputs, and export routine |
| `results/teacher_one_load_results.csv` | Parameters, quantiles, solver bounds, status, and objective for all seven runs |
| `results/teacher_one_load_dispatch.csv` | Generator active-power outputs for the four solved runs |
| `results/teacher_one_load_bus_states.csv` | Bus voltage magnitudes and angles for the four solved runs |
| `results/teacher_one_load_solver.log` | Ipopt diagnostic output |
| `test/runtests.jl` | Quantile and Pareto mean checks |

The experiment completed, the CSV files were checked against the reported cases and output counts, and all 19 basic tests passed.

## 6. Questions for discussion

1. Should `V_N(l)` be interpreted as variance, as done here, and which variance factors should be used in the main comparison?
2. What values should be assigned to the power tolerances `p_minus` and `p_plus`? Their values directly determine whether a given quantile interval can fit the model.
3. Is a mean-only match between Normal and Pareto the intended comparison, or should a later experiment match variance as well?
4. How should the missing deterministic active-power balance at the uncertain bus be interpreted when comparing dispatch cost and delivered demand?
