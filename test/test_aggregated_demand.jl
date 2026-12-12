module TestAggregatedDemand

using Test
using JuMP
using HiGHS
using MacroEnergy
using MacroEnergyScaling

const ME = MacroEnergy
const MOI = JuMP.MOI

function demand_model(target; tolerance = 0.01, signed_flow = false)
    timedata = ME.TimeData{ME.Methanol}(;
        time_interval = 1:4,
        hours_per_timestep = 1,
        period_index = 1,
        subperiods = [1:2, 3:4],
        subperiod_indices = [1, 2],
        subperiod_weights = Dict(1 => 2.0, 2 => 3.0),
        subperiod_map = Dict(1 => 1, 2 => 2),
    )
    constraint = ME.AggregatedDemandConstraint(relative_tolerance = tolerance)
    node = ME.Node{ME.Methanol}(;
        id = :methanol_demand,
        timedata,
        constraints = [constraint],
        rhs_policy = Dict{DataType,Float64}(ME.AggregatedDemandConstraint => target),
    )
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, vREF == 1.0)
    @variable(model, net_flow[1:4])
    if !signed_flow
        set_lower_bound.(net_flow, 0.0)
    end
    node.operation_expr[:demand_flow] = @expression(model, [t in 1:4], net_flow[t])
    ME.add_linking_variables!(node, model)
    ME.planning_model!(node, model)
    ME.add_model_constraint!(constraint, node, model)
    annual = @expression(model, 2 * sum(net_flow[1:2]) + 3 * sum(net_flow[3:4]))
    return (; model, node, constraint, net_flow, annual)
end

@testset "Aggregated demand annual equality with tolerance" begin
    @testset "Bounded demand with representative-period weights" begin
        for target in (0.1, 100.0, 100_000.0), (sense, factor) in ((MOI.MIN_SENSE, 0.99), (MOI.MAX_SENSE, 1.01))
            (; model, annual, net_flow) = demand_model(target)
            # All production may occur in the second representative period.
            fix(net_flow[1], 0.0; force = true)
            fix(net_flow[2], 0.0; force = true)
            set_objective_sense(model, sense)
            set_objective_function(model, annual)
            optimize!(model)
            @test termination_status(model) == MOI.OPTIMAL
            @test value(annual) ≈ factor * target
        end
    end

    @testset "Surplus and shortfall outside the band are infeasible" begin
        for delivery in (98.9, 101.1)
            (; model, annual) = demand_model(100.0)
            @constraint(model, annual == delivery)
            optimize!(model)
            @test termination_status(model) == MOI.INFEASIBLE
        end
    end

    @testset "Exact equality and zero demand" begin
        for (target, tolerance) in ((100.0, 0.0), (0.0, 0.01))
            (; model, annual) = demand_model(target; tolerance)
            @objective(model, Max, annual)
            optimize!(model)
            @test termination_status(model) == MOI.OPTIMAL
            @test value(annual) ≈ target atol = 1e-8
        end
    end

    @testset "Net exports can offset imports across subperiods" begin
        (; model, net_flow, annual) = demand_model(0.0; signed_flow = true)
        for (variable, delivery) in zip(net_flow, (-3.0, 0.0, 2.0, 0.0))
            fix(variable, delivery; force = true)
        end
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        @test value(annual) ≈ 0.0 atol = 1e-8
    end

    @testset "Input configuration" begin
        for (setting, expected) in ((true, 0.01), (Dict(:relative_tolerance => 0.0), 0.0))
            data = Dict{Symbol,Any}(:constraints => Dict(:AggregatedDemandConstraint => setting))
            ME.check_and_convert_constraints!(data)
            @test only(data[:constraints]).relative_tolerance == expected
        end
        for tolerance in (-0.01, 1.0, Inf, NaN)
            @test_throws ArgumentError demand_model(100.0; tolerance)
        end
        @test_throws ArgumentError ME.configure_constraint!(
            ME.AggregatedDemandConstraint(), Dict(:tolerance_typo => 0.0)
        )
    end

    @testset "Other policy budgets retain exact targets" begin
        (; node) = demand_model(100.0)
        node.constraints = [ME.CO2StorageConstraint()]
        node.rhs_policy = Dict{DataType,Float64}(ME.CO2StorageConstraint => 42.0)
        empty!(node.policy_budgeting_vars)
        empty!(node.policy_budgeting_constraints)
        model = Model(HiGHS.Optimizer)
        ME.add_linking_variables!(node, model)
        ME.planning_model!(node, model)
        budget = node.policy_budgeting_constraints[ME.CO2StorageConstraint]
        @test constraint_object(budget).set == MOI.EqualTo(42.0)
    end

    @testset "Tolerance band survives constraint scaling" begin
        (; model, annual) = demand_model(1e9)
        @objective(model, Max, annual)
        settings = MacroEnergyScaling.ScalingSettings()
        ME.scale_constraints!(model, settings)
        ME.remove_proxy_bounds!(settings)
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        @test value(annual) ≈ 1.01e9
    end
end

end
