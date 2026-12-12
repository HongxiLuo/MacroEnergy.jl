module TestAssetCementPlantMaterials

using Test
using JuMP
using MacroEnergy

include("asset_test_utilities.jl")
using .AssetTestUtilities

const ME = MacroEnergy
const MATERIAL_PRICE = 36.49 / 7.2

function material_case(; price = MATERIAL_PRICE, consumption = 1.0,
                       vom = 6.4 - MATERIAL_PRICE, capture = 0.0)
    system = make_test_system([ME.Electricity, ME.NaturalGas, ME.Cement,
                              ME.CementMaterials, ME.CO2, ME.CO2Captured])
    electricity = make_supply_node(ME.Electricity, :electricity, system.time_data[:Electricity], fill(1.0, 3))
    fuel = make_supply_node(ME.NaturalGas, :fuel, system.time_data[:NaturalGas], fill(2.0, 3))
    materials = make_supply_node(ME.CementMaterials, :materials, system.time_data[:CementMaterials], fill(price, 3))
    cement = make_demand_node(ME.Cement, :cement, system.time_data[:Cement], [1.0, 2.0, 3.0])
    emissions = make_free_node(ME.CO2, :emissions, system.time_data[:CO2])
    captured = make_free_node(ME.CO2Captured, :captured, system.time_data[:CO2Captured])
    push_locations!(system, electricity, fuel, materials, cement, emissions, captured)
    asset = ME.make(ME.CementPlant, Dict{Symbol,Any}(
        :id => :cement_with_materials,
        :can_expand => false, :can_retire => false, :existing_capacity => 10.0,
        :fuel_commodity => "NaturalGas",
        :elec_consumption_rate => 0.5, :fuel_consumption_rate => 1.0,
        :cement_materials_consumption_rate => consumption,
        :fuel_emission_rate => 0.1, :process_emission_rate => 0.2,
        :co2_capture_rate => capture,
        :elec_start_vertex => :electricity, :fuel_start_vertex => :fuel,
        :cement_materials_start_vertex => :materials,
        :cement_end_vertex => :cement, :co2_sink => :emissions,
        :co2_captured_end_vertex => :captured,
        :cement_variable_om_cost => vom,
    ), system)
    push!(system.assets, asset)
    return (; system, asset, materials)
end

@testset "Cement material balance and procurement costs" begin
    for capture in (0.0, 0.95)
        case = material_case(; capture)
        model = build_test_model(case.system)
        @test objective_value(model) ≈ 6 * (0.5 + 2.0 + 6.4)
        @test ME.get_type(case.asset) == "CementPlant{NaturalGas}"
        @test length(ME.get_component_ids(case.asset)) == 7
        @test case.asset.cement_materials_edge isa ME.UnidirectionalEdge{ME.CementMaterials}
        @test !case.asset.cement_materials_edge.has_capacity
        @test ME.compute_supply_cost(case.materials) ≈ 6 * MATERIAL_PRICE
        @test ME.unit(ME.CementMaterials, ME.flow) == :t
        for t in 1:3
            @test value(ME.flow(case.asset.cement_materials_edge, t)) ≈ t
            @test value(ME.supply_flow(case.materials, 1, t)) ≈ t
            @test value(ME.flow(case.asset.co2_emissions_edge, t)) ≈ (1 - capture) * 0.3 * t
            @test value(ME.flow(case.asset.co2_captured_edge, t)) ≈ capture * 0.3 * t
        end
    end
    case = material_case(price = MATERIAL_PRICE + 2.0)
    model = build_test_model(case.system)
    @test objective_value(model) ≈ 6 * (0.5 + 2.0 + 6.4) + 12.0

    case = material_case(consumption = 1.5, vom = 0.0)
    model = build_test_model(case.system)
    @test objective_value(model) ≈ 15.0 + 9.0 * MATERIAL_PRICE
    @test [value(ME.flow(case.asset.cement_materials_edge, t)) for t in 1:3] ≈ [1.5, 3.0, 4.5]
    for invalid_rate in (-1.0, Inf, NaN)
        @test_throws ArgumentError material_case(consumption = invalid_rate)
    end
end

@testset "Live CSV material prices and exact selectors" begin
    mktempdir() do dir
        path = joinpath(dir, "prices.csv")
        function write_prices(price)
            write(path, "input_set,commodity,node,segment,price\n" *
                "nodes_1,CementMaterials,materials,seg1,$price\n" *
                "nodes_3,CementMaterials,materials,seg1,99.0\n" *
                "nodes_1,OtherMaterial,other,seg1,88.0\n")
        end
        selector = Dict(:input_set => "nodes_1", :commodity => "CementMaterials",
                        :node => "materials", :segment => "seg1")
        write_prices(MATERIAL_PRICE)
        @test ME.load_time_series_data(path, "price"; row_filter = selector) == [MATERIAL_PRICE]
        case = material_case()
        data = Dict{Symbol,Any}(:supply => Dict{Symbol,Any}(:seg1 => Dict{Symbol,Any}(:price => Dict{Symbol,Any}(:timeseries => Dict{Symbol,Any}(
            :path => path, :header => "price", :row_filter => selector,
        )))))
        ME.load_time_series_data!(case.system, data)
        @test data[:supply][:seg1][:price] == [MATERIAL_PRICE]
        write_prices(MATERIAL_PRICE + 1.0)
        @test ME.load_time_series_data(path, "price"; row_filter = selector) == [MATERIAL_PRICE + 1.0]
        @test_throws ArgumentError ME.load_time_series_data(path, "price"; row_filter = Dict(:node => "missing"))
        @test_throws ArgumentError ME.load_time_series_data(path, "price"; row_filter = Dict(:node => "materials"))
        @test_throws ArgumentError ME.load_time_series_data(path, "price"; row_filter = Dict())
        timeseries = joinpath(dir, "timeseries.csv")
        write(timeseries, "price\n1.0\n2.0\n3.0\n")
        @test ME.load_time_series_data(timeseries, "price") == [1.0, 2.0, 3.0]
    end
end

end # module
