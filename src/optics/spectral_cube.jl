"""
    RectangularWavenumberChannel(width_per_m)

Uniform channel response with full wavenumber width in inverse metres.
The visibility of a pair with group path difference Δ is `sinc(width_per_m * Δ)`.
"""
struct RectangularWavenumberChannel
    width_per_m::Float64

    function RectangularWavenumberChannel(width_per_m::Real)
        width = Float64(width_per_m)
        isfinite(width) && width > 0 || throw(InvalidConfiguration(
            "channel width must be finite and positive in inverse metres"))
        return new(width)
    end
end

"""
    FiniteOPDScan(limit_m)

Ideal rectangular interferogram window for a Fourier transform spectrometer.
Include pairs whose absolute group path difference is strictly below the
positive scan limit in metres. Reconstruction can produce signed samples.
"""
struct FiniteOPDScan
    limit_m::Float64

    function FiniteOPDScan(limit_m::Real)
        limit = Float64(limit_m)
        isfinite(limit) && limit > 0 || throw(InvalidConfiguration(
            "scan limit must be finite and positive in metres"))
        return new(limit)
    end
end

"""
    HannOPDScan(limit_m)

Symmetric raised cosine in group OPD with unit response at zero and
zero response at and beyond the positive scan limit in metres.
"""
struct HannOPDScan
    limit_m::Float64
    HannOPDScan(limit_m::Real) = new(FiniteOPDScan(limit_m).limit_m)
end

struct _SpectralCubePlan{L,G}
    wavelengths_m::FixedSizeVectorDefault{Float64}
    basis::FixedSizeMatrixDefault{Float64}
    phasors::FixedSizeMatrixDefault{ComplexF64}
    group_opd_m::G
    line_shape::L
end

struct _SpectralCubeWorkspace
    fields::FixedSizeMatrixDefault{ComplexF64}
    image::FixedSizeVectorDefault{Float64}
end

"""
    PreparedSpectralCube

Single-writer binding of live path envelopes, fixed calibration, reusable
one-channel scratch and the output cube. Construct with [`prepare_spectral_cube`](@ref).
"""
struct PreparedSpectralCube{I,P,O}
    envelopes::I
    plan::P
    workspace::_SpectralCubeWorkspace
    output::O

    function PreparedSpectralCube(::_SpectralSynthesisPreparationToken, envelopes::I,
            plan::P, workspace::_SpectralCubeWorkspace, output::O) where {I,P,O}
        return new{I,P,O}(envelopes, plan, workspace, output)
    end
end

function _cube_host(array)
    backend(array) == CPUBackend() || throw(InvalidConfiguration(
        "spectral cube preparation requires host storage"))
    Base.require_one_based_indexing(array)
    return array
end

_cube_wavelengths(values::AbstractRange{<:Real}) = _cube_wavelengths(collect(values))

function _cube_wavelengths(values::AbstractVector{<:Real})
    wavelengths = Vector{Float64}(_cube_host(values))
    !isempty(wavelengths) && all(x -> isfinite(x) && x > 0 && isfinite(inv(x)), wavelengths) ||
        throw(InvalidConfiguration("wavelengths must be finite and positive in metres"))
    return wavelengths
end

# Barycentric interpolation in wavenumber. A common scale cancels between
# numerator and denominator. Exact anchor hits avoid a singular quotient.
function _cube_basis(anchors, wavelengths)
    nodes = inv.(anchors)
    n = length(nodes)
    allunique(nodes) || throw(InvalidConfiguration("spectral anchors must be distinct"))
    n == 1 && return FixedSizeMatrixDefault{Float64}(ones(1, length(wavelengths)))
    span = maximum(nodes) - minimum(nodes)
    weights = ones(n)
    for i in eachindex(nodes), j in eachindex(nodes)
        i == j || (weights[i] *= span / (nodes[i] - nodes[j]))
    end
    basis = zeros(n, length(wavelengths))
    for c in eachindex(wavelengths)
        sigma = inv(wavelengths[c])
        hit = findfirst(==(sigma), nodes)
        if !isnothing(hit)
            basis[hit, c] = 1
            continue
        end
        column = view(basis, :, c)
        @. column = weights / (sigma - nodes)
        scale = sum(column)
        isfinite(scale) && abs(scale) > eps(Float64) * sum(abs, column) ||
            throw(NumericalConditionError("ill-conditioned spectral interpolation"))
        column ./= scale
    end
    return FixedSizeMatrixDefault{Float64}(basis)
end

function _cube_delays(values, shape)
    values isa AbstractMatrix{<:Real} || throw(InvalidConfiguration(
        "supply optical path differences as real channel-by-path matrices in metres"))
    _cube_host(values)
    size(values) == shape || throw(DimensionMismatchError(
        "optical path differences must have one row per wavelength and one column per path"))
    return _spectral_synthesis_calibration(values, Float64, "optical path differences")
end

function _cube_phasor(delta, wavelength)
    half_cycles = 2 * (delta / wavelength)
    isfinite(half_cycles) || throw(InvalidConfiguration("nonfinite spectral phase"))
    return cispi(half_cycles)
end

function _cube_group_delays(::Nothing, group, shape)
    isnothing(group) || throw(InvalidConfiguration("group OPD requires a line shape"))
    return nothing
end

function _cube_group_delays(line_shape::Union{RectangularWavenumberChannel,FiniteOPDScan,HannOPDScan},
        group, shape)
    delays = _cube_delays(group, shape)
    for row in eachrow(delays)
        span = maximum(row) - minimum(row)
        isfinite(span) && _cube_finite_argument(line_shape, span) ||
            throw(InvalidConfiguration("group path difference exceeds Float64 range"))
    end
    return FixedSizeMatrixDefault{Float64}(delays)
end

_cube_finite_argument(shape::RectangularWavenumberChannel, span) = isfinite(shape.width_per_m * span)
_cube_finite_argument(::Union{FiniteOPDScan,HannOPDScan}, span) = true

@inline _cube_visibility(shape::RectangularWavenumberChannel, delta) =
    sinc(shape.width_per_m * delta)
@inline _cube_visibility(shape::FiniteOPDScan, delta) = abs(delta) < shape.limit_m

@inline function _cube_visibility(shape::HannOPDScan, delta)
    return abs(delta) < shape.limit_m ? cospi(0.5 * (delta / shape.limit_m))^2 : 0.0
end

"""
    prepare_spectral_cube(envelopes, anchor_wavelengths_m, wavelengths_m, phase_opd_m;
                          line_shape=nothing, group_opd_m=nothing, output=nothing)

Prepare a CPU diagnostic on a common detector grid. Supply one complex matrix
per path and anchor, path-major then anchor-minor. Use the same concrete
ComplexF32 or ComplexF64 storage throughout. Include gains in the envelopes
and supply phase OPDs separately. Values may change between calls while
bindings and calibration stay fixed. Keep all matrices disjoint.

Interpolate the complex envelopes polynomially in inverse wavelength. Use
distinct positive anchors covering the band of interest. One anchor denotes
a constant envelope. Values outside the anchor range use extrapolation.
For each requested wavelength λ, path k receives the relative phase
`2π * (phase_opd_m[c,k] - phase_opd_m[c,1]) / λ`. All wavelengths and OPDs
are in metres. OPD matrices have shape (channels, paths).

The default combines all fields coherently. For a [`RectangularWavenumberChannel`](@ref)
[`FiniteOPDScan`](@ref) or [`HannOPDScan`](@ref), also supply group OPDs, even for nondispersive
paths where the two matrices agree. This model treats the envelope as
constant and phase as linear in wavenumber within each channel.

With `output=:channel` retain a single plane for `synthesize_spectral_channel!`
or tiled `transform_opd!`. Otherwise the output has the spatial axes of each envelope followed by wavelength in
caller order, with the real precision of the inputs. Calibration and summation
use Float64. No channel weights, detector response or photon normalization
are applied. A finite scan returns a signed reconstruction. For physical
band-integrated intensity use [`prepare_spectral_synthesis`](@ref).
"""
function prepare_spectral_cube(envelopes::AbstractVector{<:AbstractMatrix},
        anchor_wavelengths_m, wavelengths_m, phase_opd_m;
        line_shape=nothing, group_opd_m=nothing, output=nothing)
    _cube_host(envelopes)
    anchors = _cube_wavelengths(anchor_wavelengths_m)
    wavelengths = _cube_wavelengths(wavelengths_m)
    paths, remainder = divrem(length(envelopes), length(anchors))
    paths > 0 && iszero(remainder) || throw(DimensionMismatchError(
        "supply a nonempty set of complete path envelopes"))
    first_field = first(envelopes)
    eltype(first_field) in (ComplexF32, ComplexF64) && !isempty(first_field) ||
        throw(InvalidConfiguration("expected nonempty ComplexF32 or ComplexF64 path fields"))
    T = real(eltype(first_field))
    single = output === :channel
    dims = single ? size(first_field) : (size(first_field)..., length(wavelengths))
    out = (single || isnothing(output)) ? zeros(T, dims) : _cube_host(output)
    size(out) == dims && eltype(out) === T || throw(DimensionMismatchError(
        "spectral cube output must match the grid, channel count and real precision"))
    for (i, field) in pairs(envelopes)
        _cube_host(field)
        typeof(field) === typeof(first_field) && size(field) == size(first_field) ||
            throw(DimensionMismatchError("path fields must match in storage and grid"))
        (Base.mightalias(field, out) ||
            any(j -> Base.mightalias(field, envelopes[j]), 1:(i - 1))) &&
            throw(InvalidConfiguration("spectral cube fields and output must not alias"))
    end

    shape = (length(wavelengths), paths)
    phase = _cube_delays(phase_opd_m, shape)
    group = _cube_group_delays(line_shape, group_opd_m, shape)
    phasors = [_cube_phasor(phase[c, k] - phase[c, 1], wavelengths[c])
        for k in 1:paths, c in eachindex(wavelengths)]
    plan = _SpectralCubePlan(FixedSizeVectorDefault{Float64}(wavelengths),
        _cube_basis(anchors, wavelengths), FixedSizeMatrixDefault{ComplexF64}(phasors),
        group, line_shape)
    # Bound the field working set independently of detector area and channel count.
    pixels = min(length(first_field), 1024)
    work = _SpectralCubeWorkspace(FixedSizeMatrixDefault{ComplexF64}(undef, pixels, paths),
        FixedSizeVectorDefault{Float64}(undef, pixels))
    fields = FixedSizeVectorDefault{typeof(first_field)}(envelopes)
    return PreparedSpectralCube(_SPECTRAL_SYNTHESIS_PREPARATION_TOKEN,
        fields, plan, work, out)
end

function _cube_combine!(image, fields, ::Nothing, group, c, count)
    @inbounds for i in 1:count
        total = zero(ComplexF64)
        for k in axes(fields, 2)
            total += fields[i, k]
        end
        image[i] = abs2(total)
    end
    return image
end

# Evaluate one weight per pair and channel without retaining a paths² × channels table.
function _cube_combine!(image, fields, shape, group, c, count)
    fill!(image, 0.0)
    @inbounds for k in axes(fields, 2)
        @simd for i in 1:count
            image[i] += abs2(fields[i, k])
        end
        for j in 1:(k - 1)
            weight = _cube_visibility(shape, group[c, k] - group[c, j])
            iszero(weight) && continue
            @simd for i in 1:count
                image[i] += _spectral_path_term(weight, fields[i, k], fields[i, j])
            end
        end
    end
    return image
end

function _spectral_tile!(prepared, c, start, count)
    plan, work = prepared.plan, prepared.workspace
    fields, image = work.fields, work.image
    anchors = size(plan.basis, 1)
    for k in axes(fields, 2)
        field = view(fields, 1:count, k)
        fill!(field, 0)
        for a in 1:anchors
            b = plan.basis[a, c]
            iszero(b) && continue
            envelope = prepared.envelopes[(k - 1) * anchors + a]
            @inbounds @simd for i in eachindex(field)
                field[i] = _spectral_add_anchor(field[i], b, envelope[start + i])
            end
        end
        field .*= plan.phasors[k, c]
    end
    _cube_combine!(image, fields, plan.line_shape, plan.group_opd_m, c, count)
    return image
end

function _write_spectral_plane!(prepared, c, offset)
    pixels = length(first(prepared.envelopes))
    tile = length(prepared.workspace.image)
    for start in 0:tile:(pixels - 1)
        count = min(pixels - start, tile)
        image = _spectral_tile!(prepared, c, start, count)
        @inbounds @simd for i in 1:count
            prepared.output[offset + start + i] = image[i]
        end
    end
    return prepared.output
end

"""
    synthesize_spectral_channel!(prepared, channel)

Overwrite and return the same signed CPU plane on each call. Prepare with
`output=:channel`. Indices follow the original wavelength order.
"""
function synthesize_spectral_channel!(prepared::PreparedSpectralCube, channel::Int)
    ndims(prepared.output) == 2 || throw(ArgumentError("prepare with output=:channel"))
    channel in eachindex(prepared.plan.wavelengths_m) ||
        throw(BoundsError(prepared.plan.wavelengths_m, channel))
    return _write_spectral_plane!(prepared, channel, 0)
end

"""
    synthesize_spectral_cube!(prepared::PreparedSpectralCube)

Overwrite and return the bound CPU cube. Each plane contains the sum of
path powers and twice the real pairwise field products weighted by the
selected visibility. Values are in squared field units. Preserve signed
samples for spectral analysis. Copy the result before reusing the owner
if the current spectrum must be retained.
"""
function synthesize_spectral_cube!(prepared::PreparedSpectralCube)
    ndims(prepared.output) == 3 || throw(ArgumentError("expected a full cube destination"))
    pixels = length(first(prepared.envelopes))
    for c in eachindex(prepared.plan.wavelengths_m)
        _write_spectral_plane!(prepared, c, (c - 1) * pixels)
    end
    return prepared.output
end
