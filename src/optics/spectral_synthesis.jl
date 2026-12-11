# In exact arithmetic, photon fraction × response = anchor_scale² × residual_power,
# with residual_amplitude = √residual_power. Normally anchor_scale is one.
struct _SpectralChannelWeight{T}
    anchor_scale::T
    residual_power::T
    residual_amplitude::T
    interpolation_limit::T
end

function _spectral_channel_weight(fraction::T, response::T) where {T}
    power = fraction * response
    isfinite(power) || throw(InvalidConfiguration(
        "spectral synthesis weighted response overflows output precision"))
    if !iszero(fraction) && !iszero(response) && power < floatmin(T)
        # Keep both nonzero factors when their product loses precision or rounds to zero.
        residual = max(fraction, response)
        return _SpectralChannelWeight(sqrt(min(fraction, response)), residual, sqrt(residual), zero(T))
    end
    amplitude = sqrt(power)
    # If the interpolation reaches floatmax, a coefficient this small can
    # still bring its weighted power back into range.
    limit = iszero(power) ? zero(T) : inv(sqrt(floatmax(T))) / amplitude
    return _SpectralChannelWeight(one(T), power, amplitude, limit)
end

"""Run-immutable channel quadrature, interpolation, and path-coherence calibration."""
struct SpectralSynthesisPlan{T,B,C,V,M,S,R,W,D,E,K}
    shape::Tuple{Int,Int}
    n_anchor::Int
    n_path::Int
    basis::B
    coefficients::C
    visibility::V
    mode_factors::M
    summation::Symbol
    channels::S
    response::R
    weights::W
    uniform_average::Bool
    channel_count::T
    backend::E
    device::D
    resident_calibration::K
end

"""Replaceable interpolated field and accelerator packing scratch for spectral synthesis."""
struct SpectralSynthesisWorkspace{F,A,S,P,C}
    channel_fields::F
    channel_sum::A
    scaled_sum::S
    packed_envelopes::P
    packed_channel_fields::C
end

# Resident copies are immutable calibration; packed detector fields remain scratch.
struct _SpectralSynthesisResidentCalibration{B,C,V,M,W}
    basis::B
    coefficients::C
    visibility::V
    mode_factors::M
    weights::W
end

_spectral_synthesis_resident_calibration(::ScalarCPUStyle, output, basis,
    coefficients, visibility, mode_factors, weights) = nothing

function _spectral_synthesis_resident_calibration(::AcceleratorStyle, output,
        basis, coefficients, visibility, mode_factors, weights)
    function resident(array)
        # FixedSizeArray concatenation retains fixed-size host storage, which
        # accelerator copy methods do not necessarily upload without scalar access.
        host = Array(array)
        return copyto!(similar(output, eltype(host), size(host)), host)
    end
    return _SpectralSynthesisResidentCalibration(resident(basis),
        resident(coefficients), resident(cat(visibility...; dims=3)),
        resident(cat(mode_factors...; dims=3)), resident(weights))
end

_spectral_synthesis_packed_scratch(::ScalarCPUStyle, envelope, n_path,
    n_anchor, n_channel) = (nothing, nothing)

function _spectral_synthesis_packed_scratch(::AcceleratorStyle, envelope,
        n_path, n_anchor, n_channel)
    return (similar(envelope, length(envelope), n_anchor * n_path),
        similar(envelope, length(envelope), n_path, n_channel))
end

"""Caller-visible intensity output of spectral synthesis."""
struct SpectralSynthesisProducts{O}
    output::O
end

struct _SpectralSynthesisPreparationToken end
const _SPECTRAL_SYNTHESIS_PREPARATION_TOKEN = _SpectralSynthesisPreparationToken()

"""
    PreparedSpectralSynthesis

Single-writer owner of exact path-envelope bindings, frozen spectral calibration,
replaceable field scratch, and a caller-visible intensity output. Construct with
`prepare_spectral_synthesis`; input values may change between completed calls.
"""
struct PreparedSpectralSynthesis{I,P,W,O}
    envelopes::I
    plan::P
    workspace::W
    products::O

    function PreparedSpectralSynthesis(::_SpectralSynthesisPreparationToken,
            envelopes::I, plan::P, workspace::W, products::O) where {I,P,W,O}
        return new{I,P,W,O}(envelopes, plan, workspace, products)
    end
end

function _spectral_synthesis_default_output(envelopes)
    isempty(envelopes) && throw(InvalidConfiguration(
        "spectral synthesis requires at least one path envelope"))
    envelope = first(envelopes)
    return _with_compute_device(compute_device(envelope)) do
        similar(envelope, real(eltype(envelope)))
    end
end

function _spectral_synthesis_calibration(array, ::Type{T}, label) where {T}
    host = T.(Array(array))
    all(isfinite, host) || throw(InvalidConfiguration(
        "$label must remain finite at the output precision"))
    return host
end

function _spectral_synthesis_visibility(matrix, ::Type{T}, n_path) where {T}
    eltype(matrix) <: Complex || throw(InvalidConfiguration(
        "spectral synthesis visibility must have complex elements"))
    Base.require_one_based_indexing(matrix)
    size(matrix) == (n_path, n_path) || throw(DimensionMismatchError(
        "spectral synthesis visibility must have one row and column per path"))
    host = _spectral_synthesis_calibration(matrix, Complex{T},
        "spectral synthesis visibility")
    tolerance = 8eps(T)
    for k in 1:n_path
        abs(host[k, k] - one(T)) <= tolerance || throw(InvalidConfiguration(
            "spectral synthesis visibility must have unit diagonal"))
        for l in (k + 1):n_path
            abs(host[k, l] - conj(host[l, k])) <= tolerance ||
                throw(InvalidConfiguration(
                    "spectral synthesis visibility must be Hermitian"))
        end
    end
    # Cold Float64 factorization avoids output-precision positive eigenvalue
    # error becoming spurious power in a rank-deficient Float32 coherence.
    decomposition = eigen(Hermitian(ComplexF64.(host)))
    all(isfinite, decomposition.values) &&
        minimum(decomposition.values) >= -tolerance * n_path ||
        throw(InvalidConfiguration(
            "spectral synthesis visibility must be positive semidefinite"))
    # Only eigenvalues already admitted within the PSD roundoff tolerance are
    # projected to zero. The resulting factor represents V ≈ F * F'.
    factor = decomposition.vectors *
        Diagonal(sqrt.(max.(decomposition.values, zero(T))))
    return (visibility=FixedSizeMatrixDefault{Complex{T}}(host),
        mode_factor=FixedSizeMatrixDefault{Complex{T}}(factor))
end

"""
    prepare_spectral_synthesis(envelopes, basis, coefficients, visibility, channels;
                              response=ones(length(channels)), output=...,
                              summation=:coherent_modes)

Prepare wavelength-channel synthesis on one caller-declared physical detector
grid. `envelopes` holds `ComplexF32` or `ComplexF64` matrices in path-major,
anchor-minor order. All bound matrices have equal nonempty shape, one-based axes,
one exact compute device and backend, and no aliases. Their concrete storage
types must match. The output has the corresponding real precision; its default
is newly allocated storage similar to the first envelope.

The real interpolation `basis` has shape `(n_channel, n_anchor)` and the complex
path `coefficients` have shape `(n_channel, n_path)`. Each complex
`visibility[channel]` is a unit-diagonal Hermitian positive semidefinite path
coherence matrix of shape `(n_path, n_path)`. Hermitian and diagonal tolerances
are eight machine epsilons; the minimum eigenvalue tolerance is that value times
the path count. Calibration is copied into fixed-size host storage, with resident
accelerator copies when needed, and must remain finite at output precision. It
must not alias any bound matrix.

`summation=:coherent_modes` is the default. Preparation factors each coherence
matrix in Float64 as `V ≈ F * F'`, projects eigenvalues within the negative
roundoff tolerance to zero, and stores the factors at output precision. Summing
squared mode amplitudes gives nonnegative contributions. The effective coherence
matrix can differ from the supplied matrix by the projection and factorization
roundoff. `summation=:path_pairs` uses the supplied diagonal and cross terms
directly. For uniform photon fractions and unit response, it divides each term
by the channel count. Signed terms can cancel at destructive interference and
produce small negative intensities. See [`synthesize_spectrum!`](@ref) for the
field and intensity equations. Both policies return the unclamped intensity.

`channels` is a `SpectralBundle` whose normalized weights are photon-number
fractions. `response` is finite nonnegative multiplicative throughput or quantum
efficiency per channel, and is not renormalized. Channels with zero weight or
zero response contribute exactly zero. Each channel combines path
fields according to its coherence before incoherent addition across channels.
The result has
units of squared input amplitude times channel weights and response. The caller
supplies calibrated coefficients and envelopes already on the same physical
grid; this operation performs no propagation, resampling, or inferred photometry.

Preparation may allocate and observe calibration on the host. Execution queues
backend kernels on the caller's current accelerator stream, with no completion
boundary; the caller owns completion before reading output or changing inputs.
Accelerators pack the live envelopes each call, interpolate all path/channel
fields, then accumulate channels and coherent modes or path pairs in their
original order. Packed scratch adds `length(output) * n_path *
(n_anchor + length(channels))` complex elements. CPU execution broadcasts the
same scalar arithmetic over per-path matrices.
"""
function prepare_spectral_synthesis(envelopes::AbstractVector{<:AbstractMatrix},
        basis::AbstractMatrix, coefficients::AbstractMatrix,
        visibility::AbstractVector{<:AbstractMatrix}, channels::SpectralBundle;
        response=ones(length(channels)),
        output=_spectral_synthesis_default_output(envelopes),
        summation=:coherent_modes)
    (summation === :coherent_modes || summation === :path_pairs) || throw(InvalidConfiguration(
        "spectral synthesis summation must be :coherent_modes or :path_pairs"))
    isempty(envelopes) && throw(InvalidConfiguration(
        "spectral synthesis requires at least one path envelope"))
    output isa AbstractMatrix || throw(InvalidConfiguration(
        "spectral synthesis output must be a matrix"))
    response isa AbstractVector && eltype(response) <: Real ||
        throw(InvalidConfiguration("spectral synthesis response must be a real vector"))
    Base.require_one_based_indexing(envelopes, basis, coefficients, visibility,
        channels.samples, response, output)
    T = eltype(output)
    T in (Float32, Float64) || throw(InvalidConfiguration(
        "spectral synthesis output must have Float32 or Float64 elements"))
    eltype(basis) <: Real || throw(InvalidConfiguration(
        "spectral synthesis basis must have real elements"))
    eltype(coefficients) <: Complex || throw(InvalidConfiguration(
        "spectral synthesis coefficients must have complex elements"))
    n_channel = length(channels)
    n_anchor = size(basis, 2)
    n_path = size(coefficients, 2)
    n_anchor > 0 && n_path > 0 || throw(InvalidConfiguration(
        "spectral synthesis requires at least one anchor and path"))
    n_anchor <= typemax(Int) ÷ n_path || throw(InvalidConfiguration(
        "spectral synthesis envelope count overflows Int"))
    size(basis, 1) == n_channel && size(coefficients, 1) == n_channel &&
        length(visibility) == n_channel && length(response) == n_channel ||
        throw(DimensionMismatchError("spectral synthesis calibration channel counts differ"))
    length(envelopes) == n_anchor * n_path || throw(DimensionMismatchError(
        "spectral synthesis envelope count must equal anchors times paths"))
    shape = size(output)
    all(>(0), shape) || throw(InvalidConfiguration(
        "spectral synthesis detector grid must be nonempty"))
    device = compute_device(output)
    envelope_type = typeof(first(envelopes))
    isconcretetype(envelope_type) || throw(InvalidConfiguration(
        "spectral synthesis envelopes must have concrete storage"))
    for (i, envelope) in pairs(envelopes)
        Base.require_one_based_indexing(envelope)
        typeof(envelope) === envelope_type && eltype(envelope) === Complex{T} ||
            throw(InvalidConfiguration(
                "spectral synthesis envelopes must share concrete storage and output precision"))
        size(envelope) == shape || throw(DimensionMismatchError(
            "spectral synthesis envelopes must share the output shape"))
        require_same_backend(output, envelope)
        compute_device(envelope) == device || _throw_compute_device_error(
            :prepare_spectral_synthesis, :wrong_device, device,
            "spectral synthesis envelope occupies $(compute_device(envelope))")
        Base.mightalias(envelope, output) && throw(InvalidConfiguration(
            "spectral synthesis envelopes and output must not alias"))
        for j in 1:(i - 1)
            Base.mightalias(envelope, envelopes[j]) && throw(InvalidConfiguration(
                "spectral synthesis path envelopes must not alias"))
        end
    end
    for calibration in (basis, coefficients, response, visibility...)
        (Base.mightalias(output, calibration) ||
            any(envelope -> Base.mightalias(envelope, calibration), envelopes)) &&
            throw(InvalidConfiguration(
                "spectral synthesis calibration must not alias bound storage"))
    end
    _validated_spectral_weight_sum(channels.samples)
    host_basis = _spectral_synthesis_calibration(basis, T, "spectral synthesis basis")
    host_coefficients = _spectral_synthesis_calibration(coefficients, Complex{T},
        "spectral synthesis coefficients")
    supplied_response = Array(response)
    all(value -> isfinite(value) && value >= zero(value), supplied_response) ||
        throw(InvalidConfiguration(
            "spectral synthesis response must be finite and nonnegative"))
    host_response = _spectral_synthesis_calibration(supplied_response, T,
        "spectral synthesis response")
    host_channels = [SpectralSample{T}(T(sample.wavelength), T(sample.weight))
        for sample in channels]
    _validated_spectral_weight_sum(host_channels)
    isapprox(sum(sample.weight for sample in host_channels), one(T);
        atol=sqrt(eps(T)), rtol=sqrt(eps(T))) || throw(InvalidConfiguration(
            "spectral synthesis photon-number weights must sum to one"))
    weights = [_spectral_channel_weight(host_channels[c].weight, host_response[c])
        for c in 1:n_channel]
    coherence = [_spectral_synthesis_visibility(v, T, n_path) for v in visibility]
    host_visibility = [value.visibility for value in coherence]
    mode_factors = [value.mode_factor for value in coherence]
    uniform_average = all(sample -> sample.weight == inv(T(n_channel)), host_channels) &&
        all(==(one(T)), host_response)
    style = execution_style(output)
    resident_calibration, packed_envelopes, packed_channel_fields =
        _with_compute_device(device) do
            calibration = _spectral_synthesis_resident_calibration(style, output,
                host_basis, host_coefficients, host_visibility, mode_factors, weights)
            packed = _spectral_synthesis_packed_scratch(style, first(envelopes),
                n_path, n_anchor, n_channel)
            return calibration, packed...
        end
    plan = SpectralSynthesisPlan(shape, n_anchor, n_path,
        FixedSizeMatrixDefault{T}(host_basis),
        FixedSizeMatrixDefault{Complex{T}}(host_coefficients),
        FixedSizeVectorDefault{eltype(host_visibility)}(host_visibility),
        FixedSizeVectorDefault{eltype(mode_factors)}(mode_factors), summation,
        FixedSizeVectorDefault{SpectralSample{T}}(host_channels),
        FixedSizeVectorDefault{T}(host_response), FixedSizeVectorDefault{eltype(weights)}(weights),
        uniform_average, T(n_channel), backend(output), device, resident_calibration)
    scaled = any(_needs_scaled_interpolation(weights[c], host_coefficients[c, k])
        for c in 1:n_channel, k in 1:n_path)
    fields, channel_sum, scaled_sum = _with_compute_device(device) do
        scratch = summation === :coherent_modes ? similar(first(envelopes)) : similar(output)
        # Only the broadcast reference needs a temporary image for extreme
        # calibrations. The fused device kernel keeps its accumulator local.
        sums = scaled ? similar(output, _SpectralSum{T}) : nothing
        return [similar(first(envelopes)) for _ in 1:n_path], scratch, sums
    end
    return PreparedSpectralSynthesis(_SPECTRAL_SYNTHESIS_PREPARATION_TOKEN,
        FixedSizeVectorDefault{envelope_type}(envelopes), plan,
        SpectralSynthesisWorkspace(FixedSizeVectorDefault{eltype(fields)}(fields),
            channel_sum, scaled_sum, packed_envelopes, packed_channel_fields),
        SpectralSynthesisProducts(output))
end

"""
    synthesize_spectrum!(owner::PreparedSpectralSynthesis)

Synthesize the bound path envelopes into `owner.products.output`, returning that
exact matrix. Accelerator work is submitted on the caller's current stream on
the prepared device without synchronization or host observation. Warmed CPU
execution allocates no heap storage. All bindings and calibration stay fixed.

At one detector pixel, let `E[k,a]` be the complex envelope of path `k` at
wavelength anchor `a`. In channel `c`, `B[c,a]` is the real interpolation
basis and `C[c,k]` is the complex path coefficient. The path field and the
channel's intensity weight are

```text
H[c,k] = C[c,k] Σₐ B[c,a] E[k,a]
w[c]   = photon_fraction[c] × response[c]
```

Write `V_c` for the supplied visibility matrix and `F_c` for its prepared
mode factor (`V_c ≈ F_c F_cᴴ`). The two summation policies evaluate

```text
coherent_modes   I = Σ_c w[c] Σ_m |Σ_k H[c,k] F_c[k,m]|²
path_pairs       I = Σ_c w[c] (Σ_k Re(V_c[k,k]) |H[c,k]|²
                            + 2 Σ_{k<l} Re(H[c,k] V_c[k,l] conj(H[c,l])))
```

Both policies apply the path coefficient once and the channel weight once.
The implementation can apply factors earlier to keep intermediate fields and
powers representable.
"""
function synthesize_spectrum!(owner::PreparedSpectralSynthesis)
    return _synthesize_spectrum!(execution_style(owner.products.output), owner)
end

_synthesize_spectrum!(::ScalarCPUStyle, owner) = _synthesize_spectrum_reference!(owner)

# The broadcast reference and the packed GPU kernels share the scalar arithmetic.
# The reference uses per-path matrices and can also run on accelerator arrays.
function _synthesize_spectrum_reference!(owner::PreparedSpectralSynthesis)
    plan = owner.plan
    fields = owner.workspace.channel_fields
    out = owner.products.output
    fill!(out, zero(eltype(out)))
    for c in eachindex(plan.channels)
        weight = plan.weights[c]
        iszero(weight.residual_amplitude) && continue
        attenuation = _spectral_path_attenuation(weight, plan.summation === :coherent_modes)
        for k in 1:plan.n_path
            field = fields[k]
            coefficient = plan.coefficients[c, k]
            scaled = _needs_scaled_interpolation(weight, coefficient)
            acc = scaled ? owner.workspace.scaled_sum : field
            fill!(acc, zero(eltype(acc)))
            for a in 1:plan.n_anchor
                basis = plan.basis[c, a]
                envelope = owner.envelopes[(k - 1) * plan.n_anchor + a]
                @. acc = _spectral_add_anchor(acc, basis, envelope)
            end
            @. field = _spectral_path_field(acc, coefficient, weight.anchor_scale, attenuation)
        end
        if plan.summation === :coherent_modes
            coherent_field = owner.workspace.channel_sum
            factor = plan.mode_factors[c]
            for mode in 1:plan.n_path
                fill!(coherent_field, zero(eltype(coherent_field)))
                for k in 1:plan.n_path
                    field = fields[k]
                    mode_factor = factor[k, mode]
                    @. coherent_field += field * mode_factor
                end
                @. out += _spectral_mode_power(coherent_field, weight.residual_amplitude)
            end
            continue
        end
        # Finish all signed interference terms before adding this wavelength.
        channel = owner.workspace.channel_sum
        fill!(channel, zero(eltype(channel)))
        channel_weight = Ref(weight)
        for k in 1:plan.n_path
            field = fields[k]
            diagonal = real(plan.visibility[c][k, k])
            @. channel += _weighted_path_term(channel_weight, plan.channel_count, plan.uniform_average,
                diagonal, field)
            for l in (k + 1):plan.n_path
                other = fields[l]
                cross = plan.visibility[c][k, l]
                @. channel += _weighted_path_term(channel_weight, plan.channel_count, plan.uniform_average,
                    cross, field, other)
            end
        end
        out .+= channel
    end
    return out
end

# Packing observes the exact bound matrices on every call, including strided views.
@kernel function _spectral_synthesis_pack_kernel!(packed, envelope, envelope_index)
    row, column = @index(Global, NTuple)
    if row <= size(envelope, 1) && column <= size(envelope, 2)
        pixel = row + (column - 1) * size(envelope, 1)
        packed[pixel, envelope_index] = envelope[row, column]
    end
end

# Keep C outside the interpolation. Rounding C × Eₐ separately can erase a
# near-null, and shifting every Eₐ by the exponent of a large gain can overflow
# even when the anchors cancel. Only extreme calibrations need a wider exponent.
@inline function _needs_scaled_interpolation(weight, coefficient::Complex{T}) where {T}
    magnitude = max(abs(real(coefficient)), abs(imag(coefficient)))
    iszero(magnitude) && return false
    return !isone(weight.anchor_scale) || magnitude <= weight.interpolation_limit ||
        magnitude > inv(sqrt(floatmin(T)))
end

# Each component represents mantissa × 2^exponent. A shared exponent could
# erase a small imaginary component before large real components cancel.
struct _SpectralSum{T}
    re::Tuple{T,Int}
    im::Tuple{T,Int}
end

Base.zero(::Type{_SpectralSum{T}}) where {T} = _SpectralSum((zero(T), 0), (zero(T), 0))
@inline _spectral_add_anchor(sum::Complex, basis, field) = sum + basis * field

@inline function _spectral_product(x, y)
    return (x[1] * y[1], x[2] + y[2])
end

@inline function _spectral_add(x, y)
    iszero(x[1]) && return y
    iszero(y[1]) && return x
    e = max(x[2], y[2])
    return (ldexp(x[1], x[2] - e) + ldexp(y[1], y[2] - e), e)
end

@inline function _spectral_add_anchor(sum::_SpectralSum, basis, field)
    b = frexp(basis)
    return _SpectralSum(
        _spectral_add(sum.re, _spectral_product(b, frexp(real(field)))),
        _spectral_add(sum.im, _spectral_product(b, frexp(imag(field)))))
end

@inline function _spectral_path_field(sum::_SpectralSum, coefficient, anchor_scale, attenuation)
    # Apply the complex coefficient after interpolation, then restore the
    # exponent only once the channel's amplitude factors are accounted for.
    a, b = frexp(real(coefficient)), frexp(imag(coefficient))
    re = _spectral_add(_spectral_product(sum.re, a), _spectral_product(sum.im, (-b[1], b[2])))
    im = _spectral_add(_spectral_product(sum.re, b), _spectral_product(sum.im, a))
    scale, e = _spectral_product(frexp(anchor_scale), frexp(attenuation))
    return complex(ldexp(re[1] * scale, re[2] + e), ldexp(im[1] * scale, im[2] + e))
end

# In a coherent mode, attenuate each path before summation and apply any gain
# to the summed field before squaring. Path pairs take the residual weight per term.
@inline _spectral_path_attenuation(weight, coherent_modes) = coherent_modes ?
    min(one(weight.residual_amplitude), weight.residual_amplitude) : one(weight.residual_amplitude)
@inline _spectral_mode_power(field, amplitude) = abs2(field * max(one(amplitude), amplitude))

@inline function _spectral_path_field(field::Complex, coefficient, anchor_scale, attenuation)
    iszero(coefficient) && return zero(field)
    path = field * coefficient
    isone(attenuation) && return path
    return isfinite(path) ? path * attenuation : (field * attenuation) * coefficient
end

@inline function _spectral_interpolate(sum, envelopes, basis, pixel, path, channel,
        n_anchor, coefficient, anchor_scale, attenuation)
    for anchor in 1:n_anchor
        envelope = envelopes[pixel, (path - 1) * n_anchor + anchor]
        sum = _spectral_add_anchor(sum, basis[channel, anchor], envelope)
    end
    return _spectral_path_field(sum, coefficient, anchor_scale, attenuation)
end

@kernel function _spectral_synthesis_fields_kernel!(fields, envelopes, basis,
        coefficients, weights, n_anchor, coherent_modes)
    pixel, path, channel = @index(Global, NTuple)
    if pixel <= size(fields, 1) && path <= size(fields, 2) && channel <= size(fields, 3) &&
            !iszero(weights[channel].residual_amplitude)
        weight = weights[channel]
        coefficient = coefficients[channel, path]
        attenuation = _spectral_path_attenuation(weight, coherent_modes)
        if _needs_scaled_interpolation(weight, coefficient)
            initial = zero(_SpectralSum{eltype(basis)})
            fields[pixel, path, channel] = _spectral_interpolate(initial, envelopes, basis,
                pixel, path, channel, n_anchor, coefficient, weight.anchor_scale, attenuation)
        else
            fields[pixel, path, channel] = _spectral_interpolate(zero(eltype(fields)), envelopes,
                basis, pixel, path, channel, n_anchor, coefficient, weight.anchor_scale, attenuation)
        end
    end
end

@inline _spectral_path_term(diagonal, field) = diagonal * abs2(field)
@inline _spectral_path_term(cross, field, other) = 2 * real(field * cross * conj(other))

@inline function _weighted_path_term(weight::_SpectralChannelWeight{T}, channel_count,
        uniform_average, visibility, fields::Vararg{Complex{T},N}) where {T,N}
    power = _spectral_path_term(visibility, fields...)
    # Uniform photon fractions with unit response use termwise division. If the
    # intermediate power or weight would lose the term, weight the two field factors instead.
    if isfinite(power) && weight.residual_power >= floatmin(T) &&
            (weight.residual_power <= one(T) || abs(power) >= floatmin(T))
        return uniform_average ? power / channel_count : power * weight.residual_power
    end
    scaled = map(field -> field * weight.residual_amplitude, fields)
    return _spectral_path_term(visibility, scaled...)
end

@inline function _spectral_synthesis_accumulate(intensity, fields, factors,
        pixel, channel, weight, divisor, uniform_average, ::Val{:coherent_modes})
    for mode in axes(fields, 2)
        coherent = zero(eltype(fields))
        for path in axes(fields, 2)
            coherent += fields[pixel, path, channel] * factors[path, mode, channel]
        end
        intensity += _spectral_mode_power(coherent, weight.residual_amplitude)
    end
    return intensity
end

@inline function _spectral_synthesis_accumulate(intensity, fields, visibility,
        pixel, channel, weight, divisor, uniform_average, ::Val{:path_pairs})
    channel_power = zero(intensity)
    for path in axes(fields, 2)
        field = fields[pixel, path, channel]
        diagonal = real(visibility[path, path, channel])
        channel_power += _weighted_path_term(weight, divisor, uniform_average, diagonal, field)
        for other_path in (path + 1):size(fields, 2)
            other = fields[pixel, other_path, channel]
            cross = visibility[path, other_path, channel]
            channel_power += _weighted_path_term(weight, divisor, uniform_average,
                cross, field, other)
        end
    end
    return intensity + channel_power
end

@kernel function _spectral_synthesis_accumulate_kernel!(output, fields,
        coherence, weights, divisor, uniform_average, summation)
    pixel = @index(Global, Linear)
    if pixel <= length(output)
        intensity = zero(eltype(output))
        for channel in axes(fields, 3)
            weight = weights[channel]
            iszero(weight.residual_amplitude) && continue
            intensity = _spectral_synthesis_accumulate(intensity, fields, coherence,
                pixel, channel, weight, divisor, uniform_average, summation)
        end
        output[pixel] = intensity
    end
end

function _synthesize_spectrum!(style::AcceleratorStyle, owner)
    return _synthesize_spectrum!(style, owner, owner.plan.resident_calibration,
        owner.workspace.packed_envelopes, owner.workspace.packed_channel_fields)
end

function _synthesize_spectrum!(style::AcceleratorStyle, owner, calibration,
        packed_envelopes, fields)
    plan = owner.plan
    for envelope_index in eachindex(owner.envelopes)
        launch_kernel_async!(style, _spectral_synthesis_pack_kernel!,
            packed_envelopes, owner.envelopes[envelope_index], envelope_index;
            ndrange=plan.shape)
    end
    launch_kernel_async!(style, _spectral_synthesis_fields_kernel!, fields,
        packed_envelopes, calibration.basis, calibration.coefficients,
        calibration.weights, plan.n_anchor, plan.summation === :coherent_modes;
        ndrange=size(fields))
    if plan.summation === :coherent_modes
        _spectral_synthesis_accumulate!(style, owner, fields, calibration.mode_factors,
            calibration, Val(:coherent_modes))
    else
        _spectral_synthesis_accumulate!(style, owner, fields, calibration.visibility,
            calibration, Val(:path_pairs))
    end
    return owner.products.output
end

function _spectral_synthesis_accumulate!(style, owner, fields, coherence, calibration,
        summation)
    plan = owner.plan
    launch_kernel_async!(style, _spectral_synthesis_accumulate_kernel!,
        owner.products.output, fields, coherence, calibration.weights,
        plan.channel_count, plan.uniform_average,
        summation; ndrange=length(owner.products.output))
    return nothing
end
