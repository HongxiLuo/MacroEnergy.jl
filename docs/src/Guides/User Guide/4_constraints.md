# [Macro Constraint Library](@id macro_constraint_library)

Currently, Macro includes the following constraints:

## [Balance constraint](@id balance_constraint_ref)
`BalanceConstraint` enforces the balance definitions attached to a `Node`, `Transformation`, or `Storage`.

Balances are usually created in asset code with `@add_balance` or `@add_stoichiometric_balance`. A balance can now:

- use `flow(...)` terms with algebraic coefficients
- use `==`, `<=`, or `>=`
- use scalar or time-varying coefficients

`@add_balance` expects linear terms: write each variable as a coefficient
multiplied by `flow(...)`. For example, use `(1 / efficiency) * flow(edge)`;
`c / flow(edge)` is nonlinear because it divides by a decision variable.

For example, a modeler can define:

```julia
@add_balance(transform, :energy, flow(fuel_edge) == heat_rate * flow(elec_edge))
@add_balance(
    transform,
    :energy_lb,
    flow(fuel_edge) >= min_heat_rate * flow(elec_edge),
)
@add_stoichiometric_balance(
    transform,
    :conversion,
    fuel_rate * flow(fuel_edge) --> flow(elec_edge) + emission_rate * flow(co2_edge),
    flow(fuel_edge),
)
```

When the `BalanceConstraint` is active on that component, Macro converts each named balance into the corresponding equality or inequality at every time step.

```@docs
MacroEnergy.add_model_constraint!(ct::BalanceConstraint, v::MacroEnergy.AbstractVertex, model::Model)
```
## [Capacity constraint](@id capacity_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::CapacityConstraint, e::MacroEnergy.UnidirectionalEdge, model::Model)
MacroEnergy.add_model_constraint!(ct::CapacityConstraint, e::MacroEnergy.BidirectionalEdge, model::Model)
MacroEnergy.add_model_constraint!(ct::CapacityConstraint, e::MacroEnergy.EdgeWithUC, model::Model)
```
## [CO2 capacity constraint](@id co2_capacity_constraint_ref)
The CO2 capacity constraint is used to limit the amount of CO2 that can be emitted by a single CO2 node.
```@docs
MacroEnergy.add_model_constraint!(ct::CO2CapConstraint, n::Node{CO2}, model::Model)
```
## [Aggregated demand constraint](@id aggregated_demand_constraint_ref)
The aggregated demand constraint bounds the weighted net inflow at a node over the
entire optimization period. By default, net inflow must be between 99% and 101%
of the `rhs_policy.AggregatedDemandConstraint` target. This is a hard tolerance
band, not an unbounded or penalized slack. A zero target requires exactly zero
total net inflow. Production and transport can still vary across subperiods.

Use `"AggregatedDemandConstraint": true` for the default 1% relative tolerance,
or specify an inline setting for exact equality:

```json
"constraints": {
    "AggregatedDemandConstraint": {"relative_tolerance": 0.0}
}
```

`relative_tolerance` must be finite and in `[0, 1)`. The tolerance is a modeling
allowance; it is separate from the solver's numerical feasibility tolerance and
does not guarantee a faster solve.

```@docs
MacroEnergy.add_model_constraint!(ct::AggregatedDemandConstraint, n::Node{T}, model::Model) where {T}
```
## [Long-duration storage constraints](@id long_duration_storage_constraints_ref)
These additional constraints (and variables) can be used to ensure that storage levels of long-duration storage systems do not exceed installed capacity over non-representative subperiods. 

For a complete description of the constraints, see the paper: "Improved formulation for long-duration storage in capacity expansion models using representative periods", Federico Parolin, Paolo Colbertaldo, Ruaridh Macdonald, 2024, [https://doi.org/10.48550/arXiv.2409.19079](https://doi.org/10.48550/arXiv.2409.19079).

```@docs
MacroEnergy.add_model_constraint!(ct::LongDurationStorageImplicitMinMaxConstraint, g::LongDurationStorage, model::Model)
```

## [Maximum capacity constraint](@id max_capacity_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MaxCapacityConstraint, y::Union{AbstractEdge,AbstractStorage}, model::Model)
```
## [Maximum non-served demand constraint](@id max_non_served_demand_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MaxNonServedDemandConstraint, n::Node, model::Model)
```
## [Maximum non-served demand per segment constraint](@id max_non_served_demand_per_segment_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MaxNonServedDemandPerSegmentConstraint, n::Node, model::Model)
```
## [Maximum storage level constraint](@id max_storage_level_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MaxStorageLevelConstraint, g::AbstractStorage, model::Model)
```
## [Maximum initial storage level constraint](@id max_init_storage_level_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MaxInitStorageLevelConstraint, g::LongDurationStorage, model::Model)
```
## [Minimum capacity constraint](@id min_capacity_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MinCapacityConstraint, y::Union{AbstractEdge,AbstractStorage}, model::Model)
```
## [Minimum flow constraint](@id min_flow_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MinFlowConstraint, e::Edge, model::Model)
MacroEnergy.add_model_constraint!(ct::MinFlowConstraint, e::EdgeWithUC, model::Model)
```
## [Minimum storage level constraint](@id min_storage_level_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MinStorageLevelConstraint, g::AbstractStorage, model::Model)
```
## [Minimum initial storage level constraint](@id min_init_storage_level_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MinInitStorageLevelConstraint, g::LongDurationStorage, model::Model)
```
## [Minimum storage outflow constraint](@id min_storage_outflow_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MinStorageOutflowConstraint, g::AbstractStorage, model::Model)
```

## [Minimum up and down time constraint](@id min_up_and_down_time_constraint_ref)

```@docs
MacroEnergy.add_model_constraint!(ct::MinUpTimeConstraint, e::EdgeWithUC, model::Model)
MacroEnergy.add_model_constraint!(ct::MinDownTimeConstraint, e::EdgeWithUC, model::Model)
```

## [Must-run constraint](@id must_run_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::MustRunConstraint, e::AbstractEdge, model::Model)
```
## [Ramping limits constraint](@id ramping_limits_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::RampingLimitConstraint, e::EdgeWithoutUC, model::Model)
MacroEnergy.add_model_constraint!(ct::RampingLimitConstraint, e::EdgeWithUC, model::Model)
```
## [Storage capacity constraint](@id storage_capacity_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::StorageCapacityConstraint, g::AbstractStorage, model::Model)
```
## [Storage discharge limit constraint](@id storage_discharge_limit_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::StorageDischargeLimitConstraint, e::AbstractEdge, model::Model)
```
## [Storage charge limit constraint](@id storage_charge_limit_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::StorageChargeLimitConstraint, e::AbstractEdge, model::Model)
```
## [Storage symmetric capacity constraint](@id storage_symmetric_capacity_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::StorageSymmetricCapacityConstraint, g::AbstractStorage, model::Model)
```
## [Storage charge discharge ratio constraint](@id storage_charge_discharge_ratio_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(
        ct::StorageChargeDischargeRatioConstraint,
        g::AbstractStorage,
        model::Model,
)
```
## [Storage max duration constraint](@id storage_max_duration_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::StorageMaxDurationConstraint, g::AbstractStorage, model::Model)
```
## [Storage min duration constraint](@id storage_min_duration_constraint_ref)
```@docs
MacroEnergy.add_model_constraint!(ct::StorageMinDurationConstraint, g::AbstractStorage, model::Model)
```
## [Retrofitting constraint](@id retrofitting_constraint_ref)
```@docs
MacroEnergy.add_retrofit_constraints!(system::MacroEnergy.System, model::Model)
```
