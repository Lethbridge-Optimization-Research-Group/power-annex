# Normal vs. Pareto demand uncertainty in CC-AC-OPF: IEEE 118-bus experiment

## 1. Objective and motivation

This controlled experiment tests whether a Pareto Type-I demand model, matched to the Normal model's demand moments, changes the AC-OPF dispatch and reduces out-of-sample operating-limit failures when demands have heavier tails. It uses only active-demand uncertainty. The 118-bus MATPOWER case is a benchmark, not an empirical estimate of real-world load tails.

## 2. Mathematical setup

For each positive-load bus, target mean is mu_i from the case and target standard deviation is sigma_i = CV * mu_i. The Normal model is D_i ~ Normal(mu_i, sigma_i^2), truncated at zero as in the existing load uncertainty example. Buses are sampled independently; reactive demand Qd stays fixed.
For Type-I Pareto, mean = alpha*xm/(alpha-1), variance = alpha*xm^2/((alpha-1)^2*(alpha-2)). Parameters are moment matched from the actual truncated-Normal moments: alpha = 1 + sqrt(1 + (mu/sigma)^2), xm = mu*(alpha-1)/alpha. Across buses, fitted alpha ranges from 11.0499 to 11.0499.
The raw Normal probability of negative demand is Phi(-1/CV) = 7.620e-24 (probability) at this CV, so zero truncation has a negligible effect. Pareto samples are nonnegative by construction.
The existing repository model cannot produce a distribution-responsive dispatch for uncertainty at every load bus: it removes active balances at uncertain buses, and restoring expected balances makes its local mismatch constraints constants. For this experiment, I kept the existing AC-OPF network equations, objective, and generator limits, and added one system-level active-reserve chance constraint for the existing reference-bus slack generation. Let S = sum_i D_i and DeltaS = S - E[S]. With epsilon = 0.05, the constraints are Pg_slack + q_(1-epsilon/2)(DeltaS) <= Pmax_slack and Pg_slack + q_(epsilon/2)(DeltaS) >= Pmin_slack. The Normal aggregate quantiles use the sum's matched moments; the Pareto aggregate quantiles use 100000 independent calibration draws with seed 20261117. This is the smallest explicit recourse assumption that makes the two distribution models capable of changing dispatch.

## 3. Experimental design

The two dispatches are solved once using the existing `solve_model_ccac!` model. Each dispatch is then held fixed across 5000 Normal and 5000 Pareto Monte Carlo load samples; common uniform quantiles and seed 20261116 are used for paired distribution generation.

A 1,000-sample pilot completed 4,000 AC power-flow evaluations for the 2x2 design in about one minute after solver startup. At that observed throughput, 5,000 samples per test distribution (20,000 evaluations) was feasible and selected for the final run. Tail estimates at p99.9 still rely on relatively few observations and should be interpreted with their bootstrap intervals.

| Distribution in reserve constraint | Lower 2.5% DeltaS (MW) | Upper 97.5% DeltaS (MW) | Calibration method |
|---|---:|---:|---|
| Normal | -113.613 | 113.613 | Matched aggregate mean/variance |
| Pareto | -98.443 | 127.453 | 100000 independent draws |

The optimized reference generator set 30 has Pg=453.666 MW, upward headroom 351.534 MW and downward headroom 453.666 MW. The Pareto upper and lower reserve requirements are 127.453 MW and 98.443 MW, respectively. Both reserve constraints are nonbinding at the optimum, explaining why the two distribution assumptions produce the same dispatch and cost in this case.
| Optimization model | Normal test samples | Pareto test samples |
|---|---:|---:|
| Normal-based OPF | N-N | N-P |
| Pareto-based OPF | P-N | P-P |

Samples alter active demand only, scaled proportionally across the original load components at each bus. The reference-bus generator is the only active-power recourse unit; it balances each sampled demand deviation and AC losses. Other generators retain their optimized Pg. Reactive outputs are calculated by the AC PF and checked against Q bounds after solving. This PF routine does not enforce Q bounds during the solve or automatically switch PV buses to PQ, so Q-limit violations are a post-solve screening result. No sample is re-optimized. The case's deterministic Qd remains unchanged.

## 4. Distribution results

| Aggregate active demand | Normal | Pareto |
|---|---:|---:|
| Target mean (MW) | 4242.0 | 4242.0 |
| Target SD (MW) | 57.967 | 57.967 |
| Sample mean (MW) | 4241.422 | 4241.406 |
| Sample SD (MW) | 58.066 | 57.771 |
| Sample 95th percentile (MW) | 4336.216 | 4343.411 |
| Sample 99th percentile (MW) | 4377.305 | 4411.776 |
| Sample 99.9th percentile (MW) | 4423.048 | 4497.486 |
| Sample maximum (MW) | 4450.159 | 4657.235 |

Per-bus target and empirical moments/quantiles are saved in [demand_distribution_summary.csv](results/demand_distribution_summary.csv). The 99.9th percentile and maximum are empirical estimates from this finite sample, not population tail guarantees.

![Normal and Pareto aggregate demand distributions](results/demand_distribution.svg)

![Empirical tail probability comparison](results/demand_tail_probability.svg)

## 5. Optimization and generation cost

Normal solve status: **LOCALLY_SOLVED**; Pareto solve status: **LOCALLY_SOLVED**.

| Assumed distribution | Optimal objective | Total Pg (MW) |
|---|---:|---:|
| Normal | 129660.694 | 4319.401 |
| Pareto | 129660.694 | 4319.401 |
| Pareto minus Normal | 0.0 (0.0%) | — |

![Generation cost comparison](results/generation_cost.svg)

The unit-level active dispatch is in [dispatch_by_generator.csv](results/dispatch_by_generator.csv), in MW. Objective values use the case gencost convention returned by the solver.

## 6. Four-case Monte Carlo reliability

Constraint probabilities are conditional on converged PF samples (the denominator is shown); the PF convergence-failure rate and overall operational failure rate use all samples. Overall operational failure counts either PF non-convergence or any observed line, voltage, or generator-limit violation, so failed PF samples are never treated as successful. Wilson 95% binomial intervals are reported.

| Case | Line overload | Voltage violation | Generator P-limit | Generator Q-limit | Any constraint violation | PF convergence failure | Overall operational failure |
|---|---:|---:|---:|---:|---:|---:|---:|
| Normal OPF / Normal test | 0.0% (0.0–0.077%) [0/5000] | 77.64% (76.464–78.773%) [3882/5000] | 0.0% (0.0–0.077%) [0/5000] | 99.98% (99.887–99.996%) [4999/5000] | 100.0% (99.923–100.0%) [5000/5000] | 0.0% (0.0–0.077%) [0/5000] | 100.0% (99.923–100.0%) [5000/5000] |
| Normal OPF / Pareto test | 0.0% (0.0–0.077%) [0/5000] | 77.98% (76.81–79.107%) [3899/5000] | 0.02% (0.004–0.113%) [1/5000] | 99.98% (99.887–99.996%) [4999/5000] | 100.0% (99.923–100.0%) [5000/5000] | 0.0% (0.0–0.077%) [0/5000] | 100.0% (99.923–100.0%) [5000/5000] |
| Pareto OPF / Normal test | 0.0% (0.0–0.077%) [0/5000] | 77.64% (76.464–78.773%) [3882/5000] | 0.0% (0.0–0.077%) [0/5000] | 99.98% (99.887–99.996%) [4999/5000] | 100.0% (99.923–100.0%) [5000/5000] | 0.0% (0.0–0.077%) [0/5000] | 100.0% (99.923–100.0%) [5000/5000] |
| Pareto OPF / Pareto test | 0.0% (0.0–0.077%) [0/5000] | 77.98% (76.81–79.107%) [3899/5000] | 0.02% (0.004–0.113%) [1/5000] | 99.98% (99.887–99.996%) [4999/5000] | 100.0% (99.923–100.0%) [5000/5000] | 0.0% (0.0–0.077%) [0/5000] | 100.0% (99.923–100.0%) [5000/5000] |

![Violation probability comparison](results/constraint_violation_probabilities.svg)

## 7. Interpretation

1. **Do the distributions have different extremes?** Pareto minus Normal aggregate demand is 34.471 MW at p99 (paired bootstrap 95% CI 19.086 to 41.43) and 74.438 MW at p99.9 (CI 59.358 to 92.742). A CI excluding zero indicates a resolved difference at that percentile for these draws; the maximum is sample-specific.

2. **Does Normal-based optimization understate risk under Pareto demand?** N-P overall failure is 100.0% (99.923–100.0%) [5000/5000] versus N-N 100.0% (99.923–100.0%) [5000/5000]; the point-estimate change is 0.0 percentage points. This is the observed result for the case and assumptions, with the individual Wilson intervals shown above.

3. **Does Pareto optimization change dispatch?** 0 generator Pg setpoints change by more than 0.0001 MW; Pareto minus Normal cost is 0.0 (0.0%). Generator-level outputs are saved in the dispatch CSV.

4. **Does Pareto optimization reduce violations under Pareto demand?** P-P overall failure is 100.0% (99.923–100.0%) [5000/5000] versus N-P 100.0% (99.923–100.0%) [5000/5000]; the Pareto-based dispatch has the same observed failure rate.

5. **Reliability-cost trade-off:** the measured cost premium is 0.0 objective units (0.0%). Pair this with the P-P versus N-P violation difference above; there is no claimed reliability benefit unless the simulated failure rate decreases.

6. **Performance under Normal demand:** P-N overall failure is 100.0% (99.923–100.0%) [5000/5000] versus N-N 100.0% (99.923–100.0%) [5000/5000]; the Pareto-based dispatch has the same observed failure rate on Normal samples.

## 8. Overall finding

Both models solved, but the reserve constraints were nonbinding and the optimal Pg dispatches and costs were equal to the reported precision. Pareto demand did have a heavier empirical upper tail, but the four-case evaluation did not show a lower failure rate for Pareto optimization: under Pareto test samples, N-P and P-P both have 100.0% (99.923–100.0%) [5000/5000]. Across the Normal/Pareto test samples, voltage violations are 77.64% (76.464–78.773%) [3882/5000] and 77.98% (76.81–79.107%) [3899/5000]; generator Q-limit violations are 99.98% (99.887–99.996%) [4999/5000] and 99.98% (99.887–99.996%) [4999/5000]. Those baseline violations saturate the any-constraint metric at 100%, which prevents this run from resolving a useful difference in overall reliability. Therefore this experiment does not demonstrate that Pareto-based optimization improves reliability. It shows that this case/setup needs a feasible baseline with reactive-limit-aware power-flow evaluation before a reliability benefit can be assessed.

## 9. Model scope and limitations

The system reserve constraint assumes fixed network losses in its reserve quantile; actual loss changes and local redistribution are not represented in the optimization. The reference generator is the only active recourse unit, as also used in out-of-sample PF. Branch thermal and voltage limits are not chance constrained in the repository model and are checked only in the out-of-sample AC PF. This is a controlled reserve-screening extension to the existing AC-OPF, not a full multistage stochastic AC-OPF.

Independent bus uncertainties are a controlled assumption; no spatial correlation, renewable uncertainty, or demand response is included. PF failure can reflect numerical non-convergence and is not by itself a proof of physical infeasibility. The slack bus provides active balancing recourse, so reliability results are conditional on that explicitly documented recourse; slack generator limit violations count as operational failures. The AC PF enforces voltage setpoints at PV/reference buses but does not enforce generator Qmin/Qmax or switch PV buses to PQ; reported Q-limit violations are calculated after the unconstrained-Q PF. Thus the 99.98% Q-limit event rate and 77–78% voltage event rate expose a baseline feasibility/modeling limitation, and the 100% overall rate is saturated.

Case118 has no empirical time-series demand data here. The coefficient of variation is an experimental assumption, not a fitted forecast. Tail estimates, particularly maxima and 99.9th percentiles, are uncertain with 5000 samples.

## 10. Reproduction

From repository root, set MC_SAMPLES=5000, MC_SEED=20261116, DEMAND_CV=0.1, RISK_TOLERANCE=0.05, RESERVE_CALIBRATION_SAMPLES=100000, then run `julia --project=experiments/extreme-case experiments/extreme-case/normal_vs_pareto_case118.jl`.
Raw sample-by-sample demand and evaluation records are saved in [mc_results.csv](results/mc_results.csv); aggregate metrics are in [scenario_metrics.csv](results/scenario_metrics.csv). Tests are in `experiments/extreme-case/test/runtests.jl`.
