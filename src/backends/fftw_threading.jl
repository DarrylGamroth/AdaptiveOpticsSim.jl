# FFTW dispatches threaded work through a process-wide callback, even for
# existing plans. Only select it during startup, before AOS plans anything.
const _fftw_workers = Base.OncePerProcess(() -> Ref(:unset))

# Check the inherited CPU set on Linux without widening it or selecting CPUs.
# Elsewhere the caller supplies the physical limit through the Julia pool.
function _cpu_worker_limit(request)
    limit = min(request, Threads.nthreads(:default))
    Sys.islinux() && limit > 1 || return limit
    status = "/proc/thread-self/status"
    topology = "/sys/devices/system/cpu"
    isfile(status) && isdir(topology) || return limit
    allowed = match(r"Cpus_allowed_list:\s*([0-9,-]+)", read(status, String))
    isnothing(allowed) && return limit
    cores = Set{String}()
    for part in split(allowed[1], ',')
        bounds = parse.(Int, split(part, '-'))
        for cpu in first(bounds):last(bounds)
            siblings = joinpath(topology, "cpu$cpu", "topology", "thread_siblings_list")
            isfile(siblings) || return limit
            push!(cores, readchomp(siblings))
            length(cores) >= limit && return limit
        end
    end
    return length(cores)
end

function _check_cpu_workers(workers)
    workers <= _cpu_worker_limit(workers) ||
        throw(ArgumentError("worker count exceeds the Julia pool or available physical cores"))
    return nothing
end

function _check_serial_libraries()
    FFTW.get_num_threads() == 1 && BLAS.get_num_threads() == 1 ||
        throw(ArgumentError("use one FFTW and BLAS thread for parallel CPU workers"))
    return nothing
end

"""
    Backends.fftw_threading()

Return the CPU FFTW worker policy selected through AOS, `:default` or `:native`.
This reports the process policy, not the number of threads embedded in a plan.
"""
function fftw_threading()
    FFTW.@exclusive begin
        mode = _fftw_workers()[]
        return mode === :unset ? :default : mode
    end
end

"""
    Backends.configure_fftw_threading!(mode::Symbol)

Choose `:native` to run threaded transforms on FFTW's own worker pool in a
dedicated simulation process. The default `:default` leaves FFTW.jl in
control. Call once at startup before creating plans or starting other FFT
users. Repeating the choice is safe. Changing it requires a fresh process.

This affects *all* FFTW users in the process, including Proper, and replaces
any installed thread callback. Only use `:native` with non-Apple native FFTW
and exclusive control of FFTW startup. It avoids Julia task allocation on
each threaded dispatch. Native workers and planning still consume resources.
Set the CPU affinity before startup. This option leaves plan thread counts
and transform normalization unchanged.
"""
function configure_fftw_threading!(mode::Symbol)
    mode in (:default, :native) ||
        throw(ArgumentError("FFTW threading must be :default or :native"))
    FFTW.@exclusive begin
        state = _fftw_workers()
        state[] === mode && return mode
        state[] === :unset ||
            throw(ArgumentError("FFTW threading is already set to $(state[]). Start a new process to change it."))
        if mode === :native
            _native_fftw() || throw(ArgumentError("native FFTW workers require non-Apple FFTW"))
            # FFTW.jl loads each precision lazily. Either first load may
            # register Julia callbacks for BOTH, so finish both loads first.
            ccall((:fftw_planner_nthreads, FFTW.libfftw3), Cint, ())
            ccall((:fftwf_planner_nthreads, FFTW.libfftw3f), Cint, ())
            # FFTW threads/threads.c selects its worker queue for a null
            # callback. Do not run cleanup_threads, which invalidates plans.
            Base.disable_sigint() do
                ccall((:fftw_threads_set_callback, FFTW.libfftw3), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}), C_NULL, C_NULL)
                ccall((:fftwf_threads_set_callback, FFTW.libfftw3f), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}), C_NULL, C_NULL)
                state[] = mode
            end
        else
            state[] = mode
        end
        return mode
    end
end

function _bind_fftw_threading!()
    FFTW.@exclusive begin
        state = _fftw_workers()
        state[] === :unset && (state[] = :default)
    end
    return nothing
end

# FFTW records the requested thread count at planning time. Scope the
# process-wide planner setting to creation of this owner's plans only.
_with_fft_threads(f, ::Nothing) = f()
function _with_fft_threads(f, threads::Int)
    1 <= threads <= typemax(Cint) ||
        throw(ArgumentError("fft_threads must be a positive FFTW thread count"))
    _native_fftw() || throw(ArgumentError("fft_threads requires non-Apple native FFTW"))
    return FFTW.set_num_threads(f, threads)
end
