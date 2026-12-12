using AdaptiveOpticsSim
using AdaptiveOpticsSim.Atmospheres
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Backends
using Random
using Statistics

const _backend_arg = isempty(ARGS) ? "cpu" : lowercase(ARGS[1])
const _scale_arg = length(ARGS) >= 2 ? lowercase(ARGS[2]) : "medium"
const _source_arg = length(ARGS) >= 3 ? lowercase(ARGS[3]) : "onaxis"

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
        isdefined(Main, :CUDA) || error("profile_atmosphere_runtime.jl requires CUDA.jl for backend=cuda")
        CUDA.functional() || error("profile_atmosphere_runtime.jl requires a functional CUDA driver/device")
        AdaptiveOpticsSim.Backends.disable_scalar_backend!(AdaptiveOpticsSim.Backends.CUDABackendTag)
        return CUDABackend(), AdaptiveOpticsSim.Backends.CUDABackendTag, "cuda"
    elseif lowered == "amdgpu"
        isdefined(Main, :AMDGPU) || error("profile_atmosphere_runtime.jl requires AMDGPU.jl for backend=amdgpu")
        AMDGPU.functional() || error("profile_atmosphere_runtime.jl requires a functional ROCm installation and GPU")
        AdaptiveOpticsSim.Backends.disable_scalar_backend!(AdaptiveOpticsSim.Backends.AMDGPUBackendTag)
        return AMDGPUBackend(), AdaptiveOpticsSim.Backends.AMDGPUBackendTag, "amdgpu"
    end
    error("unsupported backend '$name'; use cpu, cuda, or amdgpu")
end

function _sync_array!(::Nothing, _)
    return nothing
end

function _sync_array!(::Type{B}, A) where {B<:AdaptiveOpticsSim.Backends.AbstractGPUBackendTag}
    AdaptiveOpticsSim.Backends.synchronize_backend!(AdaptiveOpticsSim.Backends.execution_style(A))
    return nothing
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

function _resolve_source(name::AbstractString, T::Type{<:AbstractFloat})
    lowered = lowercase(name)
    if lowered == "onaxis"
        return Source(band=:I, magnitude=0.0, T=T), "onaxis"
    elseif lowered == "offaxis"
        return Source(band=:I, magnitude=0.0, separation_arcsec=45.0, position_angle_deg=30.0, T=T), "offaxis"
    elseif lowered == "lgs"
        return LGSSource(magnitude=0.0, separation_arcsec=45.0, position_angle_deg=30.0, altitude=90_000.0, T=T), "lgs"
    end
    error("unsupported source '$name'; use onaxis, offaxis, or lgs")
end

function _allocated_bytes(f!::F; warmup::Int=2, gc_before::Bool=true) where {F<:Function}
    for _ in 1:warmup
        f!()
    end
    gc_before && GC.gc()
    return @allocated f!()
end

function _step_with_sync!(atm, output, renderer, backend_tag,
    atmosphere_step, rng)
    epoch = advance_by!(atm, atmosphere_step; rng=rng)
    render_atmosphere!(output, renderer, atm, epoch)
    opd = opd_map(output)
    _sync_array!(backend_tag, opd)
    return opd
end

function _benchmark_model(model_name::Symbol, tel, src, backend_tag, backend,
    cfg, atmosphere_step, T)
    rng_build = MersenneTwister(1)
    rng_step = MersenneTwister(2)
    t0 = time_ns()
    atm = if model_name === :finite
        MultiLayerAtmosphere(tel;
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
    elseif model_name === :infinite
        InfiniteMultiLayerAtmosphere(tel;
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
    else
        error("unsupported atmosphere model '$model_name'")
    end
    renderer = prepare_atmosphere_renderer(atm, tel, src)
    output = PupilFunction(tel; T=T)
    _step_with_sync!(atm, output, renderer, backend_tag, atmosphere_step,
        rng_build)
    build_time_ns = time_ns() - t0
    timing = runtime_timing(() -> _step_with_sync!(atm, output, renderer,
            backend_tag, atmosphere_step, rng_step);
        warmup=cfg.warmup, samples=cfg.samples, gc_before=false)
    alloc_bytes = _allocated_bytes(() -> _step_with_sync!(atm, output,
            renderer, backend_tag, atmosphere_step, rng_step);
        warmup=cfg.warmup, gc_before=false)
    return (
        build_time_ns=build_time_ns,
        step_mean_ns=timing.mean_ns,
        step_p95_ns=timing.p95_ns,
        frame_rate_hz=1.0e9 / timing.mean_ns,
        alloc_bytes=alloc_bytes,
        sync_count_per_sample=backend_tag === nothing ? 0 : 1,
        opd_std=std(vec(Array(opd_map(output)))),
        screen_shape=model_name === :finite ?
                     size(atm.layers[1].generator.state.phase_rad) :
                     size(atm.layers[1].screen.state.phase_rad),
    )
end

function run_profile(; backend_name::AbstractString="cpu", scale_name::AbstractString="medium",
    source_name::AbstractString="onaxis")
    backend, backend_tag, backend_label = _resolve_backend(backend_name)
    cfg = _resolve_scale(scale_name)
    T = Float32
    atmosphere_step = T(1e-3)
    tel = Telescope(resolution=cfg.resolution, diameter=cfg.diameter, central_obstruction=0.0f0, T=T, backend=backend)
    src, source_label = _resolve_source(source_name, T)
    finite = _benchmark_model(:finite, tel, src, backend_tag, backend, cfg,
        atmosphere_step, T)
    infinite = _benchmark_model(:infinite, tel, src, backend_tag, backend, cfg,
        atmosphere_step, T)

    println("atmosphere_runtime_profile")
    println("  backend: ", backend_label)
    println("  scale: ", cfg.scale)
    println("  source: ", source_label)
    println("  atmosphere_step_s: ", atmosphere_step)
    println("  pupil_resolution: ", cfg.resolution)
    println("  n_layers: ", length(cfg.fractional_cn2))
    println("  finite_screen_shape: ", finite.screen_shape)
    println("  infinite_screen_shape: ", infinite.screen_shape)
    println("  finite_build_time_ns: ", finite.build_time_ns)
    println("  infinite_build_time_ns: ", infinite.build_time_ns)
    println("  finite_runtime_step_mean_ns: ", finite.step_mean_ns)
    println("  infinite_runtime_step_mean_ns: ", infinite.step_mean_ns)
    println("  finite_runtime_step_p95_ns: ", finite.step_p95_ns)
    println("  infinite_runtime_step_p95_ns: ", infinite.step_p95_ns)
    println("  finite_frame_rate_hz: ", finite.frame_rate_hz)
    println("  infinite_frame_rate_hz: ", infinite.frame_rate_hz)
    println("  finite_runtime_alloc_bytes: ", finite.alloc_bytes)
    println("  infinite_runtime_alloc_bytes: ", infinite.alloc_bytes)
    println("  finite_sync_count_per_sample: ", finite.sync_count_per_sample)
    println("  infinite_sync_count_per_sample: ", infinite.sync_count_per_sample)
    println("  finite_opd_std: ", finite.opd_std)
    println("  infinite_opd_std: ", infinite.opd_std)
    println("  infinite_to_finite_step_ratio: ", infinite.step_mean_ns / finite.step_mean_ns)
end

run_profile(; backend_name=_backend_arg, scale_name=_scale_arg, source_name=_source_arg)
