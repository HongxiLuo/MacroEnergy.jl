Base.@kwdef mutable struct AggregatedDemandConstraint <: PolicyConstraint
    value::Union{Missing,Vector{Float64}} = missing
    constraint_dual::Union{Missing,Vector{Float64}} = missing
    constraint_ref::Union{Missing,JuMPConstraint} = missing
    relative_tolerance::Float64 = 0.01
end

function aggregated_demand_tolerance(ct::AggregatedDemandConstraint)
    tolerance = ct.relative_tolerance
    isfinite(tolerance) && 0.0 <= tolerance < 1.0 ||
        throw(ArgumentError("AggregatedDemandConstraint relative_tolerance must be finite and in [0, 1)"))
    return tolerance
end

function configure_constraint!(ct::AggregatedDemandConstraint, cfg)
    unknown_keys = setdiff(keys(cfg), (:relative_tolerance,))
    isempty(unknown_keys) ||
        throw(ArgumentError("Unknown AggregatedDemandConstraint setting(s): $(join(unknown_keys, ", "))"))
    ct.relative_tolerance = Float64(get(cfg, :relative_tolerance, ct.relative_tolerance))
    aggregated_demand_tolerance(ct)
    return nothing
end

@doc raw"""
    add_model_constraint!(ct::AggregatedDemandConstraint, n::Node{T}, model::Model) where {T}

Constrain the weighted total net commodity flow into `n` to match the
`rhs_policy` target within `relative_tolerance` (default 0.01, or 1%).
Set `relative_tolerance` to zero for exact equality.

The functional form of the constraint is:

```math
\begin{aligned}
    D - \epsilon |D| \leq
    \sum_{t \in \text{time\_interval(n)}} w_t\,\text{demand_flow(n, t)}
    \leq D + \epsilon |D|
\end{aligned}
```
Here `D` is the target, `epsilon` is `relative_tolerance`, and `w_t` is the
representative-subperiod weight. "Demand Flow" is the net commodity flow into
the demand node. A zero target requires exactly zero total net flow.

Each subperiod's weighted flow equals its allocated policy budget. The
tolerance applies to the sum of those budgets in `planning_model!`, preserving
flexibility to allocate production and transport across subperiods.
"""
function add_model_constraint!(ct::AggregatedDemandConstraint, n::Node{T}, model::Model) where {T}
    ct_type = typeof(ct)

    subperiod_balance = @expression(model, [w in subperiod_indices(n)], 0 * model[:vREF])

    for t in time_interval(n)
        w = current_subperiod(n,t)
        add_to_expression!(
            subperiod_balance[w],
            subperiod_weight(n, w),
            get_balance(n, :demand_flow, t),
        )
    end

    ct.constraint_ref = @constraint(
        model,
        [w in subperiod_indices(n)],
        subperiod_balance[w] ==
        n.policy_budgeting_vars[Symbol(string(ct_type) * "_Budget")][w]
    )
    return nothing
end

