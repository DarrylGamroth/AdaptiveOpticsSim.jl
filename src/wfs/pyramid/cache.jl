# The key describes the work and available CPU resources. Never read live
# optical arrays, serialize FFT plans or use process-local object identities.
function _pyramid_cpu_affinity()
    Sys.islinux() || return nothing
    try
        return open("/proc/thread-self/status") do io
            for line in eachline(io)
                startswith(line, "Cpus_allowed_list:") && return line
            end
            return nothing
        end
    catch err
        err isa Union{Base.IOError,SystemError} || rethrow()
    end
    return nothing
end

function _pyramid_cache_path(policy, front_end, input, field, points, bytes)
    isnothing(policy.cache_dir) && return nothing
    key = join(("pyramid-workers-v5", fftw_threading(), policy.fft_threads, _measured_ffts_enabled(),
        typeof(pyramid_propagation_workspace(front_end)), pkgversion(@__MODULE__), VERSION,
        Sys.MACHINE, Sys.CPU_NAME, first(Sys.cpu_info()).model, _pyramid_cpu_affinity(),
        Threads.nthreads(:default), Threads.nthreads(:interactive), FFTW.get_provider(),
        pkgversion(FFTW), FFTW.version, FFTW.get_num_threads(), policy.count, policy.bytes,
        typeof(input), input.metadata.dimensions, eltype(field), size(field), points, bytes,
        front_end.propagation.plan, front_end.modulation.policy), '|')
    return joinpath(policy.cache_dir, bytes2hex(sha256(key)) * ".workers")
end

# Bind the count to its key so even a valid record copied to another key
# is a miss. Reject truncated, edited and oversized entries before allocation.
function _pyramid_record(path, count)
    digest = bytes2hex(sha256(string(basename(path), '|', count)))
    return string(count, '\t', digest, '\n')
end

function _read_pyramid_count(path, limit)
    isnothing(path) && return nothing
    try
        !islink(path) && isfile(path) || return nothing
        record = open(io -> String(read(io, 96)), path)
        count = tryparse(Int, first(split(record, '\t'; limit=2)))
        isnothing(count) && return nothing
        1 <= count <= limit || return nothing
        record == _pyramid_record(path, count) && return count
    catch err
        err isa Union{Base.IOError,SystemError} || rethrow()
        @warn "Cannot read Pyramid worker cache" path exception=err
    end
    return nothing
end

function _save_pyramid_count(path, selected)
    isnothing(path) && return
    try
        mkpath(dirname(path); mode=0o700)
        (islink(path) || (ispath(path) && !isfile(path))) && return
        mktemp(dirname(path)) do temp, io
            write(io, _pyramid_record(path, selected))
            close(io)
            Base.rename(temp, path)
        end
    catch err
        err isa Union{Base.IOError,SystemError} || rethrow()
        @warn "Cannot save Pyramid worker cache" path exception=err
    end
    return nothing
end
