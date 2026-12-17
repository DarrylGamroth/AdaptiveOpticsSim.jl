@inline function _copy_atmosphere_state!(out::AbstractArray, data::AbstractArray)
    copyto!(out, data)
    return out
end

@inline function _copy_atmosphere_state(ref::AbstractArray, data::AbstractArray)
    out = similar(ref, eltype(data), size(data)...)
    return _copy_atmosphere_state!(out, data)
end

@kernel function gather_stencil_data_kernel!(dest, screen, coords, n::Int)
    k = @index(Global, Linear)
    if k <= n
        @inbounds dest[k] = screen[coords[k, 1], coords[k, 2]]
    end
end

@kernel function inject_column_positive_kernel!(dest, src, boundary, m::Int)
    i, j = @index(Global, NTuple)
    if i <= m && j <= m
        @inbounds dest[i, j] = i == 1 ? boundary[j] : src[i - 1, j]
    end
end

@kernel function inject_column_negative_kernel!(dest, src, boundary, m::Int)
    i, j = @index(Global, NTuple)
    if i <= m && j <= m
        @inbounds dest[i, j] = i == m ? boundary[j] : src[i + 1, j]
    end
end

@kernel function inject_row_positive_kernel!(dest, src, boundary, m::Int)
    i, j = @index(Global, NTuple)
    if i <= m && j <= m
        @inbounds dest[i, j] = j == 1 ? boundary[i] : src[i, j - 1]
    end
end

@kernel function inject_row_negative_kernel!(dest, src, boundary, m::Int)
    i, j = @index(Global, NTuple)
    if i <= m && j <= m
        @inbounds dest[i, j] = j == m ? boundary[i] : src[i, j + 1]
    end
end

"""
Builder-time parameters for a single infinite phase screen.

The maintained screen extracted under the pupil has resolution
`screen_resolution`, while the persistent internal screen buffer and injected
boundary length both use `stencil_size`.
"""
struct InfinitePhaseScreenParams{T<:AbstractFloat}
    r0::T
    L0::T
    reference_wavelength_m::T
    pixel_scale::T
    screen_resolution::Int
    stencil_size::Int
end

"""
Mutable runtime state for a single infinite phase screen.

- `phase_rad` is the persistent full-screen phase buffer in radians with size
  `stencil_size`.
- `extract_phase_rad` is the pupil-sized phase sampling workspace.
- `column_positive` / `column_negative` / `row_positive` / `row_negative`
  hold the precomputed boundary-injection models for each screen edge.
"""
mutable struct InfinitePhaseScreenState{
    T<:AbstractFloat,
    A<:AbstractMatrix{T},
    V<:AbstractVector{T},
    I<:AbstractMatrix{Int},
    B,
}
    phase_rad::A
    phase_scratch_rad::A
    extract_phase_rad::A
    stencil_buffer::V
    boundary_buffer::V
    noise_buffer::V
    column_positive_coords::I
    column_negative_coords::I
    row_positive_coords::I
    row_negative_coords::I
    column_positive::B
    column_negative::B
    row_positive::B
    row_negative::B
    initialized::Bool
end

"""
Container for a single infinite phase screen and its state.
"""
struct InfinitePhaseScreen{
    P<:InfinitePhaseScreenParams,
    S<:InfinitePhaseScreenState,
    G<:KolmogorovAtmosphere,
    TT<:Telescope,
}
    params::P
    state::S
    generator::G
    generator_telescope::TT
end

"""
Per-layer metadata for the infinite multilayer atmosphere backend.
"""
struct InfiniteLayerParams{T<:AbstractFloat}
    cn2_amplitude_scale::T
    wind_velocity_x::T
    wind_velocity_y::T
    altitude::T
end

"""
Per-layer transport state for the infinite multilayer atmosphere backend.
"""
mutable struct InfiniteLayerState{T<:AbstractFloat}
    offset_x::T
    offset_y::T
    integer_shift_x::Int
    integer_shift_y::Int
end

"""
One atmospheric layer in the planned infinite boundary-injection model.

The future runtime will reuse the existing pupil extraction helper from
`multilayer.jl` after updating the persistent screen buffer through boundary
injection instead of periodic wraparound.
"""
struct InfiniteAtmosphereLayer{
    P<:InfiniteLayerParams,
    S<:InfiniteLayerState,
    Screen<:InfinitePhaseScreen,
} <: AbstractAtmosphereLayer
    params::P
    screen::Screen
    state::S
end

"""
Parameters for the planned infinite multilayer atmosphere backend.
"""
struct InfiniteMultiLayerParams{T<:AbstractFloat,
    V1<:AbstractVector{T},
    V2<:AbstractVector{T},
    V3<:AbstractVector{T},
    V4<:AbstractVector{T},
    V5<:AbstractVector{T},
    V6<:AbstractVector{T},
    I<:Tuple}
    cn2_fractions::V1
    wind_speed::V2
    wind_direction_deg::V3
    altitude::V4
    wind_velocity_x::V5
    wind_velocity_y::V6
    layer_ids::I
    r0::T
    reference_wavelength_m::T
    L0::T
end

"""
Runtime state for the planned infinite multilayer atmosphere backend.
"""
mutable struct InfiniteMultiLayerState{T<:AbstractFloat}
    timeline::AtmosphereTimelineState{T}
end

"""
Infinite boundary-injection atmosphere backend.

This backend supports both CPU and GPU runtime stepping. Builder-side
factorization remains separate from the steady-state transport path so the hot
loop stays backend-generic.
"""
struct InfiniteMultiLayerAtmosphere{
    P<:InfiniteMultiLayerParams,
    S<:InfiniteMultiLayerState,
    L<:AbstractVector{<:InfiniteAtmosphereLayer},
    I<:AtmosphereIdentity,
    B<:AbstractArrayBackend,
} <: AbstractTimedAtmosphere
    params::P
    layers::L
    state::S
    identity::I
end

@inline backend(::InfiniteMultiLayerAtmosphere{<:Any,<:Any,<:Any,<:Any,B}) where {B} = B()
@inline atmosphere_numeric_type(atm::InfiniteMultiLayerAtmosphere) =
    typeof(atm.params.r0)

@inline default_infinite_screen_resolution(n::Int) = 3 * n

@inline default_infinite_stencil_size(n::Int) = max(257, 2 * default_infinite_screen_resolution(n) + 1)

function infinite_screen_telescope(
    tel::Telescope;
    resolution::Int,
    T::Type{<:AbstractFloat}=Float64,
    backend::AbstractArrayBackend=backend(tel),
)
    selector = require_same_backend(tel, backend)
    delta = tel.params.diameter / tel.params.resolution
    return Telescope(
        resolution=resolution,
        diameter=delta * resolution,
        central_obstruction=0.0,
        fov_arcsec=tel.params.fov_arcsec,
        T=T,
        backend=selector,
    )
end

function _fill_stencil_data!(dest::AbstractVector{T}, screen::AbstractMatrix{T},
    model::InfiniteBoundaryModel) where {T<:AbstractFloat}
    coords = model.stencil.stencil_coords
    length(dest) == size(coords, 1) ||
        throw(DimensionMismatchError("stencil buffer length must match the boundary-model stencil length"))
    @inbounds for k in eachindex(dest)
        dest[k] = screen[coords[k, 1], coords[k, 2]]
    end
    return dest
end

function _fill_stencil_data!(style::AcceleratorStyle, dest::AbstractVector{T}, screen::AbstractMatrix{T},
    coords::AbstractMatrix{Int}) where {T<:AbstractFloat}
    launch_kernel!(style, gather_stencil_data_kernel!, dest, screen, coords, length(dest); ndrange=length(dest))
    return dest
end

@inline function _swap_phase_buffers!(state::InfinitePhaseScreenState)
    phase_rad = state.phase_rad
    state.phase_rad = state.phase_scratch_rad
    state.phase_scratch_rad = phase_rad
    return state
end

function _inject_column_positive!(screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    model = state.column_positive
    _fill_stencil_data!(state.stencil_buffer, screen, model)
    sample_boundary_line!(state.boundary_buffer, model.operator, state.stencil_buffer, state.noise_buffer, rng)
    @inbounds for row in 1:m
        for col in m:-1:2
            screen[col, row] = screen[col - 1, row]
        end
        screen[1, row] = state.boundary_buffer[row]
    end
    return screen
end

@inline _inject_column_positive!(::ScalarCPUStyle, screen::AbstractMatrix{T},
    state::InfinitePhaseScreenState{T}, rng::AbstractRNG) where {T<:AbstractFloat} =
    _inject_column_positive!(screen, state, rng)

function _inject_column_positive!(style::AcceleratorStyle, screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    _fill_stencil_data!(style, state.stencil_buffer, screen, state.column_positive_coords)
    sample_boundary_line!(state.boundary_buffer, state.column_positive.operator, state.stencil_buffer, state.noise_buffer, rng)
    launch_kernel!(style, inject_column_positive_kernel!,
        state.phase_scratch_rad, screen, state.boundary_buffer, m;
        ndrange=size(screen))
    _swap_phase_buffers!(state)
    return state.phase_rad
end

function _inject_column_negative!(screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    model = state.column_negative
    _fill_stencil_data!(state.stencil_buffer, screen, model)
    sample_boundary_line!(state.boundary_buffer, model.operator, state.stencil_buffer, state.noise_buffer, rng)
    @inbounds for row in 1:m
        for col in 1:(m - 1)
            screen[col, row] = screen[col + 1, row]
        end
        screen[m, row] = state.boundary_buffer[row]
    end
    return screen
end

@inline _inject_column_negative!(::ScalarCPUStyle, screen::AbstractMatrix{T},
    state::InfinitePhaseScreenState{T}, rng::AbstractRNG) where {T<:AbstractFloat} =
    _inject_column_negative!(screen, state, rng)

function _inject_column_negative!(style::AcceleratorStyle, screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    _fill_stencil_data!(style, state.stencil_buffer, screen, state.column_negative_coords)
    sample_boundary_line!(state.boundary_buffer, state.column_negative.operator, state.stencil_buffer, state.noise_buffer, rng)
    launch_kernel!(style, inject_column_negative_kernel!,
        state.phase_scratch_rad, screen, state.boundary_buffer, m;
        ndrange=size(screen))
    _swap_phase_buffers!(state)
    return state.phase_rad
end

function _inject_row_positive!(screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    model = state.row_positive
    _fill_stencil_data!(state.stencil_buffer, screen, model)
    sample_boundary_line!(state.boundary_buffer, model.operator, state.stencil_buffer, state.noise_buffer, rng)
    @inbounds begin
        for row in m:-1:2
            for col in 1:m
                screen[col, row] = screen[col, row - 1]
            end
        end
        for col in 1:m
            screen[col, 1] = state.boundary_buffer[col]
        end
    end
    return screen
end

@inline _inject_row_positive!(::ScalarCPUStyle, screen::AbstractMatrix{T},
    state::InfinitePhaseScreenState{T}, rng::AbstractRNG) where {T<:AbstractFloat} =
    _inject_row_positive!(screen, state, rng)

function _inject_row_positive!(style::AcceleratorStyle, screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    _fill_stencil_data!(style, state.stencil_buffer, screen, state.row_positive_coords)
    sample_boundary_line!(state.boundary_buffer, state.row_positive.operator, state.stencil_buffer, state.noise_buffer, rng)
    launch_kernel!(style, inject_row_positive_kernel!,
        state.phase_scratch_rad, screen, state.boundary_buffer, m;
        ndrange=size(screen))
    _swap_phase_buffers!(state)
    return state.phase_rad
end

function _inject_row_negative!(screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    model = state.row_negative
    _fill_stencil_data!(state.stencil_buffer, screen, model)
    sample_boundary_line!(state.boundary_buffer, model.operator, state.stencil_buffer, state.noise_buffer, rng)
    @inbounds begin
        for row in 1:(m - 1)
            for col in 1:m
                screen[col, row] = screen[col, row + 1]
            end
        end
        for col in 1:m
            screen[col, m] = state.boundary_buffer[col]
        end
    end
    return screen
end

@inline _inject_row_negative!(::ScalarCPUStyle, screen::AbstractMatrix{T},
    state::InfinitePhaseScreenState{T}, rng::AbstractRNG) where {T<:AbstractFloat} =
    _inject_row_negative!(screen, state, rng)

function _inject_row_negative!(style::AcceleratorStyle, screen::AbstractMatrix{T}, state::InfinitePhaseScreenState{T},
    rng::AbstractRNG) where {T<:AbstractFloat}
    m = size(screen, 1)
    _fill_stencil_data!(style, state.stencil_buffer, screen, state.row_negative_coords)
    sample_boundary_line!(state.boundary_buffer, state.row_negative.operator, state.stencil_buffer, state.noise_buffer, rng)
    launch_kernel!(style, inject_row_negative_kernel!,
        state.phase_scratch_rad, screen, state.boundary_buffer, m;
        ndrange=size(screen))
    _swap_phase_buffers!(state)
    return state.phase_rad
end

function ensure_initialized!(screen::InfinitePhaseScreen, rng::AbstractRNG)
    if !screen.state.initialized
        regenerate_phase_screen!(screen.generator, rng)
        copyto!(screen.state.phase_rad, screen.generator.state.phase_rad)
        screen.state.initialized = true
    end
    return screen
end

function _apply_integer_shift_x!(screen::InfinitePhaseScreen, shift::Int, rng::AbstractRNG)
    style = execution_style(screen.state.phase_rad)
    if shift > 0
        for _ in 1:shift
            _inject_column_positive!(style, screen.state.phase_rad,
                screen.state, rng)
        end
    elseif shift < 0
        for _ in 1:(-shift)
            _inject_column_negative!(style, screen.state.phase_rad,
                screen.state, rng)
        end
    end
    return screen
end

function _apply_integer_shift_y!(screen::InfinitePhaseScreen, shift::Int, rng::AbstractRNG)
    style = execution_style(screen.state.phase_rad)
    if shift > 0
        for _ in 1:shift
            _inject_row_positive!(style, screen.state.phase_rad,
                screen.state, rng)
        end
    elseif shift < 0
        for _ in 1:(-shift)
            _inject_row_negative!(style, screen.state.phase_rad,
                screen.state, rng)
        end
    end
    return screen
end

function evolve_layer!(layer::InfiniteAtmosphereLayer, duration::Real,
    rng::AbstractRNG)
    T = typeof(layer.state.offset_x)
    delta = T(layer.screen.params.pixel_scale)
    dt = T(duration)
    next_offset_x = layer.state.offset_x + T(layer.params.wind_velocity_x) * dt / delta
    next_offset_y = layer.state.offset_y + T(layer.params.wind_velocity_y) * dt / delta
    shift_x = trunc(Int, next_offset_x)
    shift_y = trunc(Int, next_offset_y)
    residual_x = next_offset_x - T(shift_x)
    residual_y = next_offset_y - T(shift_y)
    _apply_integer_shift_x!(layer.screen, shift_x, rng)
    _apply_integer_shift_y!(layer.screen, shift_y, rng)
    layer.state.offset_x = residual_x
    layer.state.offset_y = residual_y
    layer.state.integer_shift_x += shift_x
    layer.state.integer_shift_y += shift_y
    return layer
end

@inline _layer_opd_scale(layer::InfiniteAtmosphereLayer, ::Type{T}) where {T} =
    T(layer.params.cn2_amplitude_scale) * T(layer.screen.generator.params.opd_per_radian)

@inline function _layer_screen_bands(layer::InfiniteAtmosphereLayer)
    screen = layer.screen.state.phase_rad
    return ((screen, one(eltype(screen))),)
end

function render_layer!(out::AbstractMatrix{T}, layer::InfiniteAtmosphereLayer, tel::Telescope,
    src::Union{AbstractSource,Nothing}=nothing) where {T<:AbstractFloat}
    return render_layer!(out, layer, layer_render_context(src, layer, tel, T))
end

function render_layer!(out::AbstractMatrix{T}, layer::InfiniteAtmosphereLayer,
    shift_x::T, shift_y::T, footprint_scale::T) where {T<:AbstractFloat}
    _render_layer_async!(out, layer, LayerRenderContext(shift_x, shift_y, footprint_scale))
    synchronize_backend!(execution_style(out))
    return out
end

function _render_layer_async!(out::AbstractMatrix{T}, layer::InfiniteAtmosphereLayer,
    ctx::LayerRenderContext{T}) where {T<:AbstractFloat}
    return extract_shifted_screen_async!(out, layer.screen.state.phase_rad,
        layer.state.offset_x - ctx.shift_x, layer.state.offset_y - ctx.shift_y,
        _layer_opd_scale(layer, T), ctx.footprint_scale; allow_repetition=false)
end

function render_layer_accumulate!(out::AbstractMatrix{T}, layer::InfiniteAtmosphereLayer, tel::Telescope,
    src::Union{AbstractSource,Nothing}=nothing) where {T<:AbstractFloat}
    return render_layer_accumulate!(out, layer, layer_render_context(src, layer, tel, T))
end

function render_layer_accumulate!(out::AbstractMatrix{T}, layer::InfiniteAtmosphereLayer,
    shift_x::T, shift_y::T, footprint_scale::T) where {T<:AbstractFloat}
    opd_scale = _layer_opd_scale(layer, T)
    accumulate_shifted_screen!(out, layer.screen.state.phase_rad,
        layer.state.offset_x - shift_x,
        layer.state.offset_y - shift_y,
        opd_scale,
        footprint_scale)
    return out
end

function _warmup_gpu_infinite_screen!(style::AcceleratorStyle, screen::InfinitePhaseScreen, rng::AbstractRNG)
    state = screen.state
    fill!(state.phase_rad, zero(eltype(state.phase_rad)))
    fill!(state.phase_scratch_rad, zero(eltype(state.phase_scratch_rad)))
    fill!(state.extract_phase_rad, zero(eltype(state.extract_phase_rad)))
    fill!(state.stencil_buffer, zero(eltype(state.stencil_buffer)))
    fill!(state.boundary_buffer, zero(eltype(state.boundary_buffer)))
    fill!(state.noise_buffer, zero(eltype(state.noise_buffer)))
    _inject_column_positive!(style, state.phase_rad, state, rng)
    _inject_column_negative!(style, state.phase_rad, state, rng)
    _inject_row_positive!(style, state.phase_rad, state, rng)
    _inject_row_negative!(style, state.phase_rad, state, rng)
    fill!(state.phase_rad, zero(eltype(state.phase_rad)))
    fill!(state.phase_scratch_rad, zero(eltype(state.phase_scratch_rad)))
    fill!(state.extract_phase_rad, zero(eltype(state.extract_phase_rad)))
    fill!(state.stencil_buffer, zero(eltype(state.stencil_buffer)))
    fill!(state.boundary_buffer, zero(eltype(state.boundary_buffer)))
    fill!(state.noise_buffer, zero(eltype(state.noise_buffer)))
    synchronize_backend!(style)
    return screen
end

@inline _warmup_gpu_infinite_screen!(::ScalarCPUStyle, screen::InfinitePhaseScreen, rng::AbstractRNG) = screen

function InfinitePhaseScreen(tel::Telescope;
    r0::Real,
    reference_wavelength_m::Real,
    L0::Real=25.0,
    screen_resolution::Int=default_infinite_screen_resolution(tel.params.resolution),
    stencil_size::Int=default_infinite_stencil_size(tel.params.resolution),
    T::Type{<:AbstractFloat}=Float64,
    backend::AbstractArrayBackend=backend(tel))
    selector = require_same_backend(tel, backend)
    backend_array = _resolve_array_backend(selector)
    screen_resolution >= tel.params.resolution ||
        throw(InvalidConfiguration("screen_resolution must be >= telescope resolution"))
    pixel_scale = T(tel.params.diameter / tel.params.resolution)
    validate_infinite_stencil(stencil_size, screen_resolution, :column, :positive, screen_resolution)
    r0_t = _converted_positive_finite(r0, T,
        "atmosphere Fried parameter r0")
    L0_t = _converted_positive_finite(L0, T,
        "atmosphere outer scale L0")
    reference_wavelength_t = _converted_positive_finite(
        reference_wavelength_m,
        T,
        "atmosphere reference wavelength in metres",
    )
    params = InfinitePhaseScreenParams(
        r0_t,
        L0_t,
        reference_wavelength_t,
        pixel_scale,
        screen_resolution,
        stencil_size,
    )
    column_positive = boundary_injection_model(screen_resolution, pixel_scale, params.r0, params.L0;
        stencil_size=stencil_size,
        orientation=:column,
        side=:positive,
        tail_stride=screen_resolution,
        T=T)
    column_negative = boundary_injection_model(screen_resolution, pixel_scale, params.r0, params.L0;
        stencil_size=stencil_size,
        orientation=:column,
        side=:negative,
        tail_stride=screen_resolution,
        T=T)
    row_positive = boundary_injection_model(screen_resolution, pixel_scale, params.r0, params.L0;
        stencil_size=stencil_size,
        orientation=:row,
        side=:positive,
        tail_stride=screen_resolution,
        T=T)
    row_negative = boundary_injection_model(screen_resolution, pixel_scale, params.r0, params.L0;
        stencil_size=stencil_size,
        orientation=:row,
        side=:negative,
        tail_stride=screen_resolution,
        T=T)
    screen_telescope = infinite_screen_telescope(tel; resolution=stencil_size, T=T, backend=selector)
    generator = KolmogorovAtmosphere(screen_telescope;
        r0=params.r0,
        reference_wavelength_m=params.reference_wavelength_m,
        L0=params.L0,
        T,
        backend=selector,
    )
    phase_rad = backend_array{T}(undef, stencil_size, stencil_size)
    phase_scratch_rad = backend_array{T}(undef, stencil_size, stencil_size)
    extract_phase_rad = backend_array{T}(undef, tel.params.resolution,
        tel.params.resolution)
    fill!(phase_rad, zero(T))
    fill!(phase_scratch_rad, zero(T))
    fill!(extract_phase_rad, zero(T))
    state = InfinitePhaseScreenState(
        phase_rad,
        phase_scratch_rad,
        extract_phase_rad,
        _copy_atmosphere_state!(backend_array{T}(undef, size(column_positive.operator.predictor, 2)),
            Vector{T}(undef, size(column_positive.operator.predictor, 2))),
        _copy_atmosphere_state!(backend_array{T}(undef, size(column_positive.operator.predictor, 1)),
            Vector{T}(undef, size(column_positive.operator.predictor, 1))),
        _copy_atmosphere_state!(backend_array{T}(undef, size(column_positive.operator.residual_factor, 2)),
            Vector{T}(undef, size(column_positive.operator.residual_factor, 2))),
        _copy_atmosphere_state!(backend_array{Int}(undef, size(column_positive.stencil.stencil_coords)...),
            column_positive.stencil.stencil_coords),
        _copy_atmosphere_state!(backend_array{Int}(undef, size(column_negative.stencil.stencil_coords)...),
            column_negative.stencil.stencil_coords),
        _copy_atmosphere_state!(backend_array{Int}(undef, size(row_positive.stencil.stencil_coords)...),
            row_positive.stencil.stencil_coords),
        _copy_atmosphere_state!(backend_array{Int}(undef, size(row_negative.stencil.stencil_coords)...),
            row_negative.stencil.stencil_coords),
        InfiniteBoundaryModel(
            InfiniteBoundaryStencil(
                column_positive.stencil.stencil_coords,
                column_positive.stencil.boundary_coords,
                column_positive.stencil.stencil_positions,
                column_positive.stencil.boundary_positions,
                column_positive.stencil.orientation,
                column_positive.stencil.side,
            ),
            InfiniteBoundaryOperator(
                _copy_atmosphere_state(phase_rad, column_positive.operator.predictor),
                _copy_atmosphere_state(phase_rad, column_positive.operator.residual_factor),
                _copy_atmosphere_state(phase_rad, column_positive.operator.cov_zz),
                _copy_atmosphere_state(phase_rad, column_positive.operator.cov_xx),
                _copy_atmosphere_state(phase_rad, column_positive.operator.cov_xz),
                _copy_atmosphere_state(phase_rad, column_positive.operator.cov_zx),
                _copy_atmosphere_state(phase_rad, column_positive.operator.residual_covariance),
                _copy_atmosphere_state(phase_rad, column_positive.operator.singular_values),
                T(column_positive.operator.condition_ratio),
                column_positive.operator.orientation,
                column_positive.operator.side,
            ),
        ),
        InfiniteBoundaryModel(
            InfiniteBoundaryStencil(
                column_negative.stencil.stencil_coords,
                column_negative.stencil.boundary_coords,
                column_negative.stencil.stencil_positions,
                column_negative.stencil.boundary_positions,
                column_negative.stencil.orientation,
                column_negative.stencil.side,
            ),
            InfiniteBoundaryOperator(
                _copy_atmosphere_state(phase_rad, column_negative.operator.predictor),
                _copy_atmosphere_state(phase_rad, column_negative.operator.residual_factor),
                _copy_atmosphere_state(phase_rad, column_negative.operator.cov_zz),
                _copy_atmosphere_state(phase_rad, column_negative.operator.cov_xx),
                _copy_atmosphere_state(phase_rad, column_negative.operator.cov_xz),
                _copy_atmosphere_state(phase_rad, column_negative.operator.cov_zx),
                _copy_atmosphere_state(phase_rad, column_negative.operator.residual_covariance),
                _copy_atmosphere_state(phase_rad, column_negative.operator.singular_values),
                T(column_negative.operator.condition_ratio),
                column_negative.operator.orientation,
                column_negative.operator.side,
            ),
        ),
        InfiniteBoundaryModel(
            InfiniteBoundaryStencil(
                row_positive.stencil.stencil_coords,
                row_positive.stencil.boundary_coords,
                row_positive.stencil.stencil_positions,
                row_positive.stencil.boundary_positions,
                row_positive.stencil.orientation,
                row_positive.stencil.side,
            ),
            InfiniteBoundaryOperator(
                _copy_atmosphere_state(phase_rad, row_positive.operator.predictor),
                _copy_atmosphere_state(phase_rad, row_positive.operator.residual_factor),
                _copy_atmosphere_state(phase_rad, row_positive.operator.cov_zz),
                _copy_atmosphere_state(phase_rad, row_positive.operator.cov_xx),
                _copy_atmosphere_state(phase_rad, row_positive.operator.cov_xz),
                _copy_atmosphere_state(phase_rad, row_positive.operator.cov_zx),
                _copy_atmosphere_state(phase_rad, row_positive.operator.residual_covariance),
                _copy_atmosphere_state(phase_rad, row_positive.operator.singular_values),
                T(row_positive.operator.condition_ratio),
                row_positive.operator.orientation,
                row_positive.operator.side,
            ),
        ),
        InfiniteBoundaryModel(
            InfiniteBoundaryStencil(
                row_negative.stencil.stencil_coords,
                row_negative.stencil.boundary_coords,
                row_negative.stencil.stencil_positions,
                row_negative.stencil.boundary_positions,
                row_negative.stencil.orientation,
                row_negative.stencil.side,
            ),
            InfiniteBoundaryOperator(
                _copy_atmosphere_state(phase_rad, row_negative.operator.predictor),
                _copy_atmosphere_state(phase_rad, row_negative.operator.residual_factor),
                _copy_atmosphere_state(phase_rad, row_negative.operator.cov_zz),
                _copy_atmosphere_state(phase_rad, row_negative.operator.cov_xx),
                _copy_atmosphere_state(phase_rad, row_negative.operator.cov_xz),
                _copy_atmosphere_state(phase_rad, row_negative.operator.cov_zx),
                _copy_atmosphere_state(phase_rad, row_negative.operator.residual_covariance),
                _copy_atmosphere_state(phase_rad, row_negative.operator.singular_values),
                T(row_negative.operator.condition_ratio),
                row_negative.operator.orientation,
                row_negative.operator.side,
            ),
        ),
        false,
    )
    screen_model = InfinitePhaseScreen(params, state, generator, screen_telescope)
    _warmup_gpu_infinite_screen!(execution_style(state.phase_rad),
        screen_model, runtime_rng(0))
    return screen_model
end

function InfiniteMultiLayerAtmosphere(tel::Telescope;
    r0::Real,
    reference_wavelength_m::Real,
    L0::Real=25.0,
    fractional_cn2::AbstractVector,
    wind_speed::AbstractVector,
    wind_direction_deg::AbstractVector,
    altitude::AbstractVector,
    layer_ids=nothing,
    screen_resolution::Int=default_infinite_screen_resolution(tel.params.resolution),
    stencil_size::Int=default_infinite_stencil_size(tel.params.resolution),
    T::Type{<:AbstractFloat}=Float64,
    backend::AbstractArrayBackend=backend(tel))
    selector = require_same_backend(tel, backend)
    n_layers = length(fractional_cn2)
    n_layers > 0 || throw(InvalidConfiguration("fractional_cn2 cannot be empty"))
    if length(wind_speed) != n_layers || length(wind_direction_deg) != n_layers || length(altitude) != n_layers
        throw(InvalidConfiguration("layer parameter lengths must match fractional_cn2"))
    end
    all(>=(0), fractional_cn2) || throw(InvalidConfiguration("fractional_cn2 must be non-negative"))
    isapprox(sum(fractional_cn2), 1; atol=1e-6, rtol=1e-6) ||
        throw(InvalidConfiguration("fractional_cn2 must sum to 1"))
    prepared_layer_ids = _prepare_atmosphere_layer_ids(layer_ids, n_layers)
    r0_t = _converted_positive_finite(r0, T,
        "atmosphere Fried parameter r0")
    reference_wavelength_t = _converted_positive_finite(
        reference_wavelength_m,
        T,
        "atmosphere reference wavelength in metres",
    )
    L0_t = _converted_positive_finite(L0, T,
        "atmosphere outer scale L0")

    params = InfiniteMultiLayerParams(
        T.(fractional_cn2),
        T.(wind_speed),
        T.(wind_direction_deg),
        T.(altitude),
        T[T(wind_speed[i]) * cosd(T(wind_direction_deg[i])) for i in 1:n_layers],
        T[T(wind_speed[i]) * sind(T(wind_direction_deg[i])) for i in 1:n_layers],
        prepared_layer_ids,
        r0_t,
        reference_wavelength_t,
        L0_t,
    )
    layers = [
        InfiniteAtmosphereLayer(
            InfiniteLayerParams(
                T(sqrt(params.cn2_fractions[i])),
                params.wind_velocity_x[i],
                params.wind_velocity_y[i],
                params.altitude[i],
            ),
            InfinitePhaseScreen(tel;
                r0=params.r0,
                reference_wavelength_m=params.reference_wavelength_m,
                L0=params.L0,
                screen_resolution=screen_resolution,
                stencil_size=stencil_size,
                T=T,
                backend=selector,
            ),
            InfiniteLayerState(zero(T), zero(T), 0, 0),
        ) for i in 1:n_layers
    ]
    state = InfiniteMultiLayerState{T}(new_atmosphere_timeline(T))
    identity = AtmosphereIdentity()
    return InfiniteMultiLayerAtmosphere{typeof(params), typeof(state),
        typeof(layers), typeof(identity), typeof(selector)}(
        params, layers, state, identity)
end

function initialize_atmosphere!(atm::InfiniteMultiLayerAtmosphere,
    rng::AbstractRNG)
    @inbounds for layer in atm.layers
        ensure_initialized!(layer.screen, rng)
    end
    return atm
end

function evolve_atmosphere!(atm::InfiniteMultiLayerAtmosphere,
    duration::Real, rng::AbstractRNG)
    @inbounds for layer in atm.layers
        evolve_layer!(layer, duration, rng)
    end
    return atm
end
