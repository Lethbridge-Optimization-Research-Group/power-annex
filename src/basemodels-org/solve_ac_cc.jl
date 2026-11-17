## Bismillah
###############################################################################
# File: solve_ac_cc.jl
# Author: Shidratul Muntaha
# Research: Active-Power Uncertainty in AC Chance-Constrained OPF
# Purpose: Build and solve the current proposed model; return status and cost.
###############################################################################

using PowerModels
using Ipopt
using JuMP
using Printf
# Include util_cc.jl before calling this function.
# The caller supplies a fresh model and the prepared bounds and tolerances.
# Baseline comparison and user inputs belong in the test file.
function solve_model_ccac!(model, ref, uncertainty, bus_bounds, bus_epsilon; system_reserve_bounds=nothing)
    uncertain_buses = group_uncertain_components(ref, uncertainty)

    # Bus voltage angles and magnitudes.
    @variable(model, va[i in keys(ref[:bus])])

    @variable(model,
        ref[:bus][i]["vmin"] <= vm[i in keys(ref[:bus])] <=
        ref[:bus][i]["vmax"], start = 1.0
    )

    # Generator active and reactive power.
    @variable(model,
        ref[:gen][i]["pmin"] <= pg[i in keys(ref[:gen])] <=
        ref[:gen][i]["pmax"]
    )

    @variable(model,
        ref[:gen][i]["qmin"] <= qg[i in keys(ref[:gen])] <=
        ref[:gen][i]["qmax"]
    )

    # Active and reactive power flows at both ends of AC branches.
    @variable(model,
        -ref[:branch][l]["rate_a"] <= p[(l,i,j) in ref[:arcs]] <=
        ref[:branch][l]["rate_a"]
    )

    @variable(model,
        -ref[:branch][l]["rate_a"] <= q[(l,i,j) in ref[:arcs]] <=
        ref[:branch][l]["rate_a"]
    )

    # HVDC terminal power flows.
    @variable(model, p_dc[a in ref[:arcs_dc]])
    @variable(model, q_dc[a in ref[:arcs_dc]])

    ###############################################################################
    # 12. Add HVDC and Reference-Bus Constraints
    ###############################################################################

    for (id, line) in ref[:dcline]
        f_idx = (id, line["f_bus"], line["t_bus"])
        t_idx = (id, line["t_bus"], line["f_bus"])

        # From-terminal limits.
        set_lower_bound(p_dc[f_idx], line["pminf"])
        set_upper_bound(p_dc[f_idx], line["pmaxf"])
        set_lower_bound(q_dc[f_idx], line["qminf"])
        set_upper_bound(q_dc[f_idx], line["qmaxf"])

        # To-terminal limits.
        set_lower_bound(p_dc[t_idx], line["pmint"])
        set_upper_bound(p_dc[t_idx], line["pmaxt"])
        set_lower_bound(q_dc[t_idx], line["qmint"])
        set_upper_bound(q_dc[t_idx], line["qmaxt"])

        # Active-power losses.
        @constraint(model,
            (1 - line["loss1"]) * p_dc[f_idx] +
            p_dc[t_idx] - line["loss0"] == 0
        )
    end

    # Reference-bus voltage angles.
    for bus_id in keys(ref[:ref_buses])
        @constraint(model, va[bus_id] == 0)
    end
    ###############################################################################
###############################################################################
# 13. Add the Objective Function
###############################################################################

# Identify the from-terminal arc of each HVDC line.
from_idx = Dict(arc[1] => arc for arc in ref[:arcs_from_dc])

# Selected renewable generators have zero assumed operating cost.
# Keep the costs of the other generators and HVDC lines.
@objective(model, Min,
    sum(
        gen["cost"][1] * pg[id]^2 +
        gen["cost"][2] * pg[id] +
        gen["cost"][3]
        for (id, gen) in ref[:gen]
        if !haskey(uncertainty[:gen], id)
    ) +
    sum(
        line["cost"][1] * p_dc[from_idx[id]]^2 +
        line["cost"][2] * p_dc[from_idx[id]] +
        line["cost"][3]
        for (id, line) in ref[:dcline]
    )
)
    ###############################################################################
    # 14. Add AC Branch Equations and Limits
    ###############################################################################

    for (id, branch) in ref[:branch]
        i = branch["f_bus"]
        j = branch["t_bus"]

        f_idx = (id, i, j)
        t_idx = (id, j, i)

        # Branch and transformer parameters.
        g, b = PowerModels.calc_branch_y(branch)
        tr, ti = PowerModels.calc_branch_t(branch)
        tm = branch["tap"]^2

        g_fr = branch["g_fr"]
        b_fr = branch["b_fr"]
        g_to = branch["g_to"]
        b_to = branch["b_to"]

        # From-terminal active and reactive flows.
        @constraint(model,
            p[f_idx] == (g + g_fr)/tm * vm[i]^2 +
            (-g*tr + b*ti)/tm * vm[i]*vm[j]*cos(va[i] - va[j]) +
            (-b*tr - g*ti)/tm * vm[i]*vm[j]*sin(va[i] - va[j])
        )

        @constraint(model,
            q[f_idx] == -(b + b_fr)/tm * vm[i]^2 -
            (-b*tr - g*ti)/tm * vm[i]*vm[j]*cos(va[i] - va[j]) +
            (-g*tr + b*ti)/tm * vm[i]*vm[j]*sin(va[i] - va[j])
        )

        # To-terminal active and reactive flows.
        @constraint(model,
            p[t_idx] == (g + g_to) * vm[j]^2 +
            (-g*tr - b*ti)/tm * vm[j]*vm[i]*cos(va[j] - va[i]) +
            (-b*tr + g*ti)/tm * vm[j]*vm[i]*sin(va[j] - va[i])
        )

        @constraint(model,
        q[t_idx] == -(b + b_to) * vm[j]^2 -
        (-b*tr + g*ti)/tm * vm[j]*vm[i]*cos(va[j] - va[i]) +
        (-g*tr - b*ti)/tm * vm[j]*vm[i]*sin(va[j] - va[i])
    )

        # Voltage-angle difference limits.
        @constraint(model, va[i] - va[j] <= branch["angmax"])
        @constraint(model, va[i] - va[j] >= branch["angmin"])

        # Apparent-power limits at both terminals.
        @constraint(model,
            p[f_idx]^2 + q[f_idx]^2 <= branch["rate_a"]^2
        )

        @constraint(model,
            p[t_idx]^2 + q[t_idx]^2 <= branch["rate_a"]^2
        )
    end

    ###############################################################################
    # 15. Add Deterministic Bus Power Balances
    ###############################################################################

    for i in keys(ref[:bus])
        loads = [ref[:load][id] for id in ref[:bus_loads][i]]
        shunts = [ref[:shunt][id] for id in ref[:bus_shunts][i]]

        # Keep the AC active-power balance at the expected demand for every
        # bus. The quantile constraints below then bound the allowed mismatch
        # around this physically balanced operating point. Omitting this
        # equality at all uncertain buses makes the model degenerate when the
        # experiment marks demand at every load bus as uncertain.
        @constraint(model,
            sum(p[a] for a in ref[:bus_arcs][i]; init = 0.0) +
            sum(p_dc[a] for a in ref[:bus_arcs_dc][i]; init = 0.0) ==
            sum(pg[g] for g in ref[:bus_gens][i]; init = 0.0) -
            sum(l["pd"] for l in loads; init = 0.0) -
            sum(s["gs"] for s in shunts; init = 0.0) * vm[i]^2
        )

        # Deterministic reactive balance at every bus; shunts remain included.
        @constraint(model,
            sum(q[a] for a in ref[:bus_arcs][i]; init = 0.0) +
            sum(q_dc[a] for a in ref[:bus_arcs_dc][i]; init = 0.0) ==
            sum(qg[g] for g in ref[:bus_gens][i]; init = 0.0) -
            sum(l["qd"] for l in loads; init = 0.0) +
            sum(s["bs"] for s in shunts; init = 0.0) * vm[i]^2
        )
    end

    ###############################################################################
    # 18. Add the Proposed Active-Power Inequalities and Solve
    ###############################################################################

    for i in keys(uncertain_buses)
        bounds = bus_bounds[i]
        eps = bus_epsilon[i]
       
##old constraints
#         Pg = @expression(model,
#             sum(pg[g] for g in ref[:bus_gens][i]; init = 0.0)
#         )

       
# ###33change

#         @constraint(model, Pg - eps["p_minus"] <= bounds["a1"])
#         @constraint(model, Pg + eps["p_plus"] >= bounds["a2"])


        
#     end

##new constraints

##suppose the study bus generates 8 units and uses 5 units locally. That leaves 3 units for the network.Is uncertain generation minus uncertain demand close enough to those 3 units at least 95% of the time?
##F = net outgoing AC flows + net outgoing DC flows + shunt consumption + deterministic demand − deterministic generation


# # Network injection that must be supplied by uncertain generation
# # # minus uncertain demand.
F = @expression(model,
    sum(p[a] for a in ref[:bus_arcs][i]; init = 0.0) +
    sum(p_dc[a] for a in ref[:bus_arcs_dc][i]; init = 0.0) +
    sum(
        ref[:shunt][s]["gs"]
        for s in ref[:bus_shunts][i]; init = 0.0
    ) * vm[i]^2 +
    sum(
        ref[:load][d]["pd"]
        for d in ref[:bus_loads][i]
        if !haskey(uncertainty[:load], d); init = 0.0
    ) -
    sum(
        pg[g]
        for g in ref[:bus_gens][i]
        if !haskey(uncertainty[:gen], g); init = 0.0
    )
)

@constraint(model, F - eps["p_minus"] <= bounds["a1"])
@constraint(model, F + eps["p_plus"] >= bounds["a2"])

        end
        

    # Optional system-level demand reserve chance constraint. Under the
    # experiment's documented single-slack recourse policy, the reference-bus
    # generators absorb the aggregate active-demand deviation. The caller
    # supplies the lower/upper quantiles of that deviation in p.u.
    if system_reserve_bounds !== nothing
        for bus_id in keys(ref[:ref_buses])
            slack_gens = ref[:bus_gens][bus_id]
            isempty(slack_gens) && error("Reference bus $bus_id has no active generator")
            pg_slack = sum(pg[g] for g in slack_gens; init=0.0)
            pmin_slack = sum(ref[:gen][g]["pmin"] for g in slack_gens; init=0.0)
            pmax_slack = sum(ref[:gen][g]["pmax"] for g in slack_gens; init=0.0)
            @constraint(model,
                pg_slack + system_reserve_bounds["upper_delta"] <= pmax_slack
            )
            @constraint(model,
                pg_slack + system_reserve_bounds["lower_delta"] >= pmin_slack
            )
        end
    end


   # Set OPF_PRINT_LEVEL=5 for Ipopt diagnostics; default to quiet experiment runs.
   set_optimizer_attribute(model, "print_level", parse(Int, get(ENV, "OPF_PRINT_LEVEL", "0")))

   optimize!(model)

    ###############################################################################
  ###############################################################################
# 19. Return the Solution Dictionary
###############################################################################

result = Dict{Symbol, Any}(
    :status => termination_status(model),
    :objective => nothing,
    :pg => nothing,
    :qg => nothing,
    :vm => nothing,
    :va => nothing
)

# Save values only after a successful solve.
if result[:status] in (JuMP.MOI.OPTIMAL, JuMP.MOI.LOCALLY_SOLVED)
    result[:objective] = objective_value(model)

    # Active power for each generator.
    result[:pg] = Dict(id => value(pg[id]) for id in keys(ref[:gen]))
    result[:qg] = Dict(id => value(qg[id]) for id in keys(ref[:gen]))

    # Voltage magnitude and angle for each bus.
    result[:vm] = Dict(i => value(vm[i]) for i in keys(ref[:bus]))
    result[:va] = Dict(i => value(va[i]) for i in keys(ref[:bus]))
end

return result
end
