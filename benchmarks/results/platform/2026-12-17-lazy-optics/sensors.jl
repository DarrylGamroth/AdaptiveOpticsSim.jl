# Run once with the baseline checkout and once with the candidate, using
# the same scratch directory for saved reference images.
using AdaptiveOpticsSim, AdaptiveOpticsSim.Backends, AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
using LinearAlgebra
const B = Backends
const W = WavefrontSensors
const device, trial, directory = ARGS
if device == "cpu"
    const backend = CPUBackend()
elseif device == "cu"
    import CUDA
    CUDA.allowscalar(false)
    const backend = CUDABackend()
    const stats = CUDA.CUDACore.alloc_stats
elseif device == "amd"
    import AMDGPU
    AMDGPU.allowscalar(false)
    const backend = AMDGPUBackend()
    const stats = AMDGPU.alloc_stats
end
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
calls() = device == "cpu" ? 0 : stats.alloc_count

function replay(rate, pupil, plan)
    form_wfs_optical_products!(rate, pupil, plan)
    device == "cpu" && return () -> form_wfs_optical_products!(rate, pupil, plan)
    B.synchronize_backend!(B.execution_style(rate.values))
    context = B._prepare_device_execution_context(rate.values)
    graph = B._with_prepared_device_execution_context(context) do
        W.enqueue_wfs_optical_products!(rate, pupil, plan)
        B._synchronize_context_blocking!(context)
        B._capture_prepared_device_graph(context) do
            W.enqueue_wfs_optical_products!(rate, pupil, plan)
        end
    end
    # Native graphs retain device addresses. Keep the FFT handles and
    # all bound arrays alive through completion, including forced GC.
    return function ()
        GC.@preserve plan B._with_prepared_device_execution_context(context) do
            B._launch_prepared_device_graph!(graph, context)
            B._synchronize_context_blocking!(context)
        end
    end
end

function measure!(run!::F, times) where {F}
    start_calls = calls()
    host = @allocated for i in eachindex(times)
        t = time_ns()
        run!()
        times[i] = time_ns() - t
    end
    return host, calls() - start_calls
end

function check!(run!::F, pupil, rate, input, path) where {F}
    copyto!(pupil.opd, input)
    fill!(rate.values, NaN32)
    B.synchronize_backend!(B.execution_style(rate.values))
    run!()
    actual = copy(Array(rate.values))
    @assert all(isfinite, actual) && sum(actual) > 0
    if trial == "before"
        write(path, actual)
    end
    expected = read!(path, similar(actual))
    delta = Float64.(actual) .- expected
    err = norm(delta) / norm(Float64.(expected))
    flux = abs(sum(delta)) / sum(Float64, expected)
    @assert err < 1e-5 && flux < 1e-6
    return (; actual, err, flux)
end

# For paired runs, start the two revisions in separate processes.
# Both warm completely before either measures a block. Alternate the
# order within a pair and keep the other process asleep during timing.
const paired = get(ENV, "PAIR_REVISIONS", "0") == "1"
function rendezvous(path, stage, first)
    paired || return
    flag = "$path-$stage"
    if first
        touch(flag)
    else
        timedwait(() -> isfile(flag), 240; pollint=0.005) == :ok ||
            error("Timed out at $flag")
    end
end

function bench(io, name, n)
    T = Float32
    tel = Telescope(; resolution=n, diameter=T(8), T, backend)
    pupil = PupilFunction(tel; T, backend)
    src = Source(; band=:custom, wavelength=T(750e-9), photon_irradiance=T(1e6), T)
    kwargs = (; pupil_samples=n÷2, modulation=2, modulation_points=8,
        diffraction_padding=2, T, backend)
    front = if name == "pyramid"
        PyramidOpticalFrontEnd(PyramidWFS(tel; kwargs...), src)
    else
        grey = name == "grey"
        sensor = BiOEdgeWFS(tel; kwargs..., grey_width=grey ? 2 : 0,
            grey_length=grey ? 4 : false)
        BiOEdgeOpticalFrontEnd(sensor, src)
    end
    rate = photon_rate_map(front, pupil)
    plan = prepare_wfs_optics(front, pupil, rate)
    run! = replay(rate, pupil, plan)
    path = joinpath(directory, "$device-$name-$n")
    opd = T[100e-9 * sinpi((i + 3j)/n) for i in 1:n, j in 1:n]
    paired && trial == "after" && rendezvous(path, "images", false)
    a = check!(run!, pupil, rate, opd, path)
    flat = check!(run!, pupil, rate, zero(opd), path * "-flat")
    @assert a.actual != flat.actual
    @assert a.actual == check!(run!, pupil, rate, opd, path).actual
    paired && trial == "before" && rendezvous(path, "images", true)
    times = zeros(Int, device == "cpu" ? 3 : 10)
    GC.gc(true)
    measure!(run!, times)
    if paired
        rendezvous(path, "before", trial == "before")
        rendezvous(path, "after", trial == "after")
    end
    for block in 1:6
        first = isodd(block) == (trial == "before")
        first || rendezvous(path, "start-$block", false)
        host, count = measure!(run!, times)
        println(io, join((trial, device, name, n, block, host, count,
            max(a.err, flat.err), max(a.flux, flat.flux), join(times, " ")), ','))
        flush(io)
        @assert count == 0
        if paired
            first && rendezvous(path, "start-$block", true)
            rendezvous(path, "done-$block", !first)
        end
    end
    @assert Array(rate.values) == a.actual
end

println("Source ", pathof(AdaptiveOpticsSim))
open(joinpath(directory, "$trial-$device.csv"), "w") do io
    println(io, "trial,device,sensor,pupil,block,host_bytes,device_calls,rel_l2,rel_flux,ns")
    for n in (128, 240), name in ("hard", "grey", "pyramid")
        bench(io, name, n)
    end
end
