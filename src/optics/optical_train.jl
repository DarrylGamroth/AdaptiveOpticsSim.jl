"""
    OpticalTrainPlan(input, stages...)

Plan a coherent train from an `ElectricField` or its `OpticalPlaneMetadata`.
Each stage is a propagation plan, a nested train plan, or a function of
the preceding plane's metadata that returns a plan. Only coefficients are
materialized. Call `prepare_optical_train(field, plan)` or prepare a graph to
allocate the intermediate fields, FFT handles and scratch.
"""
struct OpticalTrainPlan{P<:Tuple} <: AbstractPropagationPlan
    stages::P

    function OpticalTrainPlan(input::OpticalPlaneMetadata, stages...)
        isempty(stages) && throw(InvalidConfiguration("an optical train requires at least one stage"))
        plans = _plan_train_stages(input, stages...)
        return new{typeof(plans)}(plans)
    end
end

OpticalTrainPlan(input::ElectricField, stages...) = OpticalTrainPlan(input.metadata, stages...)
propagation_input_metadata(plan::OpticalTrainPlan) = propagation_input_metadata(first(plan.stages))
propagation_output_metadata(plan::OpticalTrainPlan) = propagation_output_metadata(last(plan.stages))

_terminal_plan(plan::AbstractPropagationPlan) = plan
_terminal_plan(plan::OpticalTrainPlan) = last(plan.stages)

_plan_stage(input, plan::AbstractPropagationPlan) = plan
_plan_stage(input, builder) = builder(input)::AbstractPropagationPlan
_stage_plans(plan::AbstractPropagationPlan) = (plan,)
_stage_plans(plan::OpticalTrainPlan) = plan.stages

function _plan_train_stages(input, stage, rest...)
    plan = _require_plan_match(input, _plan_stage(input, stage))
    stages = _stage_plans(plan)
    isempty(rest) && return stages
    return (stages..., _plan_train_stages(propagation_output_metadata(plan), rest...)...)
end

struct _PreparedOpticalTrain{P<:OpticalTrainPlan,S<:Tuple,W<:Tuple} <: AbstractPropagationModel
    plan::P
    stages::S
    workspace::W  # ElectricField at each junction, in propagation order
end

_prepare_optical_stage(field, model::AbstractPropagationModel) = model
_prepare_optical_stage(field, builder) = builder(field)::AbstractPropagationModel

# A plan can be shared between graph preparations. Each use owns its FFT
# resources and all writable intermediate fields.
_prepare_optical_stage(field, plan::FresnelPropagationPlan) =
    FresnelPropagation(plan, FresnelPropagationWorkspace(plan, field.values))
_prepare_optical_stage(field, plan::FraunhoferPropagationPlan) =
    FraunhoferPropagation(plan, FraunhoferPropagationWorkspace(plan, field.values))
_prepare_optical_stage(field, plan::OpticalTrainPlan) = prepare_optical_train(field, plan)

_train_parts(model::AbstractPropagationModel) = ((model,), ())
_train_parts(train::_PreparedOpticalTrain) = (train.stages, train.workspace)

function _prepare_train_stage(field, stage, output, terminal)
    model = _prepare_optical_stage(field, stage)
    _require_model_match(field, model)
    destination = terminal ? output :
        _allocate_propagation_output(field, propagation_output_metadata(model))
    return model, destination
end

# Only the graph supplies a fixed final product. Its private junctions and
# final field can both serve as in-place Fresnel destinations.
function _prepare_train_stage(field, plan::FresnelPropagationPlan,
        output::AbstractOpticalProduct, terminal)
    destination = terminal ? output :
        _allocate_propagation_output(field, propagation_output_metadata(plan))
    return _bind_fresnel(field, plan, destination), destination
end

function _prepare_train_parts(field::ElectricField, output, stage, rest...)
    model, junction = _prepare_train_stage(field, stage, output, isempty(rest))
    stages, fields = _train_parts(model)
    isempty(rest) && return stages, fields
    next_stages, next_fields = _prepare_train_parts(junction, output, rest...)
    return (stages..., next_stages...), (fields..., junction, next_fields...)
end

"""
    prepare_optical_train(field::ElectricField, stages...)

Prepare a nonempty sequence of coherent propagation stages. Each stage can be
a prepared propagation model (including a train), a Fresnel, Fraunhofer or
train plan, or a callable that prepares a model from its input field's metadata
and storage. Field values need only be populated at execution.

The train shares the supplied models' single-writer FFT workspaces and nested
trains' intermediate fields. Execute these owners serially. Pass
`propagation_plan(model)` for independent workspaces with shared coefficients. Use
`propagation_output(field, train)` to allocate the final complex field.
A terminal Fraunhofer stage also accepts an intensity destination directly.
"""
function prepare_optical_train(field::ElectricField, stages...)
    isempty(stages) && throw(InvalidConfiguration("an optical train requires at least one stage"))
    models, fields = _prepare_train_parts(field, nothing, stages...)
    plan = OpticalTrainPlan(field, map(propagation_plan, models)...)
    return _PreparedOpticalTrain(plan, models, fields)
end

function prepare_optical_train(field::ElectricField, plan::OpticalTrainPlan)
    return _prepare_optical_train(field, nothing, plan)
end

_prepare_optical_train(field, output, plan::AbstractPropagationPlan) =
    _prepare_optical_train(field, output, OpticalTrainPlan(field, plan))

function _prepare_optical_train(field, output, plan::OpticalTrainPlan)
    _require_plan_match(field, plan)
    models, fields = _prepare_train_parts(field, output, plan.stages...)
    return _PreparedOpticalTrain(plan, models, fields)
end

_train_terminal_input(field, ::Tuple{}) = field
_train_terminal_input(field, fields::Tuple) = last(fields)

function IntensityMap(field::ElectricField, train::_PreparedOpticalTrain)
    _require_model_match(field, train)
    return IntensityMap(_train_terminal_input(field, train.workspace), last(train.stages))
end

_propagate_train_prefix!(apply!, field, stages, ::Tuple{}) = field
function _propagate_train_prefix!(apply!, field, stages, fields::Tuple)
    next = first(fields)
    apply!(next, field, first(stages))
    return _propagate_train_prefix!(apply!, next, Base.tail(stages), Base.tail(fields))
end

function _propagate_train!(out, field, train, apply! = propagate!)
    _require_model_match(field, train)
    terminal_input = _propagate_train_prefix!(apply!, field, train.stages, train.workspace)
    return apply!(out, terminal_input, last(train.stages))
end

# Only these stages have a stream-ordered implementation. The graph has
# already validated and bound every plane, including the terminal product.
const _EnqueueableTrain = _PreparedOpticalTrain{<:Any,
    <:Tuple{Vararg{Union{_BoundFresnel,FraunhoferPropagation}}}}

function _enqueue_optical_stage!(out, field, model::_BoundFresnel)
    _enqueue_bound_fresnel!(out.values, field, model)
    return out
end

function _enqueue_optical_stage!(out, field, model)
    _enqueue_propagation!(out.values, field, propagation_plan(model), propagation_workspace(model))
    return out
end

function _enqueue_optical_train!(out, field, train::_EnqueueableTrain)
    return _propagate_train!(out, field, train, _enqueue_optical_stage!)
end

function propagate!(out::ElectricField, field::ElectricField, train::_PreparedOpticalTrain)
    _require_propagation_output(out, train)
    return _propagate_train!(out, field, train)
end

propagate!(out::AbstractMatrix{Complex{T}}, field::ElectricField,
    train::_PreparedOpticalTrain) where {T<:AbstractFloat} = _propagate_train!(out, field, train)

propagate!(out::Union{IntensityMap,AbstractMatrix{<:AbstractFloat}}, field::ElectricField,
    train::_PreparedOpticalTrain) = _propagate_train!(out, field, train)
