# Dedicated process with the checkout and ChainRulesCore in the project.
# julia --startup-file=no --threads=1 --project=... benchmarks/ghost_threading.jl
include("ghost_chainrules.jl")

function threaded_ghost_trial(n, count, threads, measured)
    prepare(f) = measured ? Backends.with_measured_ffts(f) : f()
    build() = prepare(() -> ghost_linearization(n, count; fft_threads=threads))
    setup = @elapsed J = build()
    model, u, screens, seed = prepare(() -> ghost_screen_inputs(n; fft_threads=threads))
    record() = rrule(Optics.ghost_field, model, u, screens)
    E, pull = record()
    _, _, du, ds = pull(seed)
    x = cos.((1:count) .* 0.23)
    w = sin.((1:(n * n)) .* 0.013)
    g, v = similar(x), similar(w)
    vjp = action_time!(g, J', w)
    jvp = action_time!(v, J, x)
    @assert dot(g, x) ≈ dot(w, v)
    @assert E ≈ J.plan.reference
    screen = time_optical_rule(() -> pull(seed))
    forward = time_optical_rule(record)
    println((; n, count, threads, measured, setup, vjp, jvp, screen, forward,
        response_bytes=Base.summarysize(J), pullback_bytes=Base.summarysize(pull)))
    return (; v, g, E, du, ds=ds[2])
end

function compare_threads(n, count, candidates)
    reference = threaded_ghost_trial(n, count, 1, false)
    for measured in (false, true), threads in candidates
        result = threaded_ghost_trial(n, count, threads, measured)
        for name in keys(reference)
            @assert isapprox(result[name], reference[name]; rtol=1e-10)
        end
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    Backends.configure_fftw_threading!(:native)
    limit = isempty(ARGS) ? 1 : parse(Int, only(ARGS))
    limit > 0 || throw(ArgumentError("expected a positive FFT thread limit"))
    # Estimates precede measured plans so they cannot inherit their wisdom.
    candidates = unique((1, min(2, limit), min(4, limit), limit))
    compare_threads(256, 8, candidates)
    compare_threads(96, 8, candidates)
end
