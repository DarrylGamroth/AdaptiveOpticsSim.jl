using AdaptiveOpticsSim
using AdaptiveOpticsSim.Atmospheres
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Backends
using AdaptiveOpticsSim.WavefrontSensors
using Random
using Statistics

const _backend_arg = isempty(ARGS) ? "cpu" : lowercase(ARGS[1])
const _mode_arg = length(ARGS) >= 2 ? lowercase(ARGS[2]) : "geometric"
const _atmo_arg = length(ARGS) >= 3 ? lowercase(ARGS[3]) : "finite"
const _scale_arg = length(ARGS) >= 4 ? lowercase(ARGS[4]) : "medium"

if _backend_arg == "cuda"
    import CUDA
end

if _backend_arg == "amdgpu"
    import AMDGPU
end

function _resolve_backend(name::AbstractString)
    lowered = lowercase(name)
    if lowered == "cpu"
        return CPUBackend(), nothing, "cpu"
    elseif lowered == "cuda"
        isdefined(Main, :CUDA) || error("profile_atmospheric_field_runtime.jl requires CUDA.jl for backend=cuda")
        CUDA.functional() || error("profile_atmospheric_field_runtime.jl requires a functional CUDA driver/device")
        AdaptiveOpticsSim.Backends.disable_scalar_backend!(AdaptiveOpticsSim.Backends.CUDABackendTag)
        return CUDABackend(), AdaptiveOpticsSim.Backends.CUDABackendTag, "cuda"
    elseif lowered == "amdgpu"
        isdefined(Main, :AMDGPU) || error("profile_atmospheric_field_runtime.jl requires AMDGPU.jl for backend=amdgpu")
        AMDGPU.functional() || error("profile_atmospheric_field_runtime.jl requires a functional ROCm installation and GPU")
        AdaptiveOpticsSim.Backends.disable_scalar_backend!(AdaptiveOpticsSim.Backends.AMDGPUBackendTag)
        return AMDGPUBackend(), AdaptiveOpticsSim.Backends.AMDGPUBackendTag, "amdgpu"
    end
    error("unsupported backend '$name'; use cpu, cuda, or amdgpu")
end

function _resolve_scale(name::AbstractString)
    lowered = lowercase(name)
    lowered in ("compact", "medium", "representative") ||
        error("unsupported scale '$name'; use compact, medium, or representative")
    if lowered == "compact"
        return (
            scale=lowered,
            resolution=32,
            diameter=8.0f0,
            r0=0.2f0,
            L0=25.0f0,
            fractional_cn2=Float32[0.7, 0.3],
            wind_speed=Float32[8.0, 4.0],
            wind_direction_deg=Float32[0.0, 90.0],
            altitude=Float32[0.0, 5000.0],
            screen_resolution=65,
            stencil_size=67,
            warmup=5,
            samples=20,
        )
    elseif lowered == "medium"
        return (
            scale=lowered,
            resolution=64,
            diameter=8.0f0,
            r0=0.2f0,
            L0=25.0f0,
            fractional_cn2=Float32[0.5, 0.3, 0.2],
            wind_speed=Float32[12.0, 8.0, 4.0],
            wind_direction_deg=Float32[0.0, 60.0, 120.0],
            altitude=Float32[0.0, 5000.0, 10_000.0],
            screen_resolution=129,
            stencil_size=131,
            warmup=4,
            samples=12,
        )
    end
    return (
        scale=lowered,
        resolution=96,
        diameter=8.0f0,
        r0=0.2f0,
        L0=25.0f0,
        fractional_cn2=Float32[0.45, 0.3, 0.15, 0.1],
        wind_speed=Float32[14.0, 10.0, 7.0, 4.0],
        wind_direction_deg=Float32[0.0, 45.0, 90.0, 135.0],
        altitude=Float32[0.0, 4000.0, 9000.0, 14_000.0],
        screen_resolution=193,
        stencil_size=257,
        warmup=3,
        samples=8,
    )
end

function _sync_array!(::Nothing, _)
    return nothing
end

function _sync_array!(::Type{B}, A) where {B<:AdaptiveOpticsSim.Backends.AbstractGPUBackendTag}
    AdaptiveOpticsSim.Backends.synchronize_backend!(AdaptiveOpticsSim.Backends.execution_style(A))
    return nothing
end

function _make_atmosphere(kind::Symbol, tel, cfg, T, backend)
    if kind === :finite
        return MultiLayerAtmosphere(tel;
            r0=cfg.r0,
            reference_wavelength_m=T(500e-9),
            L0=cfg.L0,
            fractional_cn2=cfg.fractional_cn2,
            wind_speed=cfg.wind_speed,
            wind_direction_deg=cfg.wind_direction_deg,
            altitude=cfg.altitude,
            T=T,
            backend=backend,
        )
    elseif kind === :infinite
        return InfiniteMultiLayerAtmosphere(tel;
            r0=cfg.r0,
            reference_wavelength_m=T(500e-9),
            L0=cfg.L0,
            fractional_cn2=cfg.fractional_cn2,
            wind_speed=cfg.wind_speed,
            wind_direction_deg=cfg.wind_direction_deg,
            altitude=cfg.altitude,
            screen_resolution=cfg.screen_resolution,
            stencil_size=cfg.stencil_size,
            T=T,
            backend=backend,
        )
    end
    error("unsupported atmosphere kind '$kind'")
end

function _allocated_bytes(f!::F; warmup::Int=2, gc_before::Bool=true) where {F<:Function}
    for _ in 1:warmup
        f!()
    end
    gc_before && GC.gc()
    return @allocated f!()
end

function _profile_field_path(mode::Symbol, atmo_kind::Symbol, backend_name::AbstractString, scale_name::AbstractString)
    backend, backend_tag, backend_label = _resolve_backend(backend_name)
    cfg = _resolve_scale(scale_name)
    T = Float32
    atmosphere_step = T(1e-3)
    tel = Telescope(resolution=cfg.resolution, diameter=cfg.diameter, central_obstruction=0.0f0, T=T, backend=backend)
    src = Source(band=:I, magnitude=0.0, T=T)
    atm = _make_atmosphere(atmo_kind, tel, cfg, T, backend)
    pupil = PupilFunction(tel; T=T, backend=backend)
    rng = runtime_rng(3)
    advance_by!(atm, atmosphere_step; rng=rng)

    prop = AtmosphericFieldPropagation(atm, pupil, src;
        model=mode === :geometric ? GeometricAtmosphericPropagation(T=T) : LayeredFresnelAtmosphericPropagation(T=T),
        zero_padding=2,
        T=T)
    wfs = CurvatureWFS(tel; pupil_samples=8, T=T, backend=backend)
    renderer = prepare_atmosphere_renderer(atm, tel, src)
    curvature_front_end = CurvatureOpticalFrontEnd(wfs, src)
    curvature_rates = photon_rate_maps(curvature_front_end, pupil)
    curvature_optics = prepare_wfs_optics(curvature_front_end, pupil,
        curvature_rates)

    step! = if mode === :curvature
        () -> begin
            epoch = advance_by!(atm, atmosphere_step; rng=rng)
            render_atmosphere!(pupil, renderer, atm, epoch)
            form_wfs_optical_products!(curvature_rates, pupil,
                curvature_optics)
            _sync_array!(backend_tag, curvature_rates[1].values)
            return curvature_rates[1].values
        end
    else
        () -> begin
            epoch = advance_by!(atm, atmosphere_step; rng=rng)
            field = AdaptiveOpticsSim.Atmospheres.propagate_atmosphere_field!(prop, atm,
                epoch)
            _sync_array!(backend_tag, field.values)
            return field.values
        end
    end

    build_t0 = time_ns()
    step!()
    build_time_ns = time_ns() - build_t0
    timing = runtime_timing(step!; warmup=cfg.warmup, samples=cfg.samples, gc_before=false)
    alloc_bytes = _allocated_bytes(step!; warmup=cfg.warmup, gc_before=false)

    println("atmospheric_field_runtime_profile")
    println("  backend: ", backend_label)
    println("  mode: ", String(mode))
    println("  atmosphere: ", String(atmo_kind))
    println("  atmosphere_step_s: ", atmosphere_step)
    println("  scale: ", cfg.scale)
    println("  pupil_resolution: ", cfg.resolution)
    println("  n_layers: ", length(cfg.fractional_cn2))
    println("  build_time_ns: ", build_time_ns)
    println("  step_mean_ns: ", timing.mean_ns)
    println("  step_p95_ns: ", timing.p95_ns)
    println("  frame_rate_hz: ", 1.0e9 / timing.mean_ns)
    println("  alloc_bytes: ", alloc_bytes)
    println("  sync_count_per_sample: ", backend_tag === nothing ? 0 : 1)
end

mode = Symbol(_mode_arg)
atmo_kind = Symbol(_atmo_arg)
mode in (:geometric, :fresnel, :curvature) || error("mode must be geometric, fresnel, or curvature")
atmo_kind in (:finite, :infinite) || error("atmosphere must be finite or infinite")

_profile_field_path(mode, atmo_kind, _backend_arg, _scale_arg)
