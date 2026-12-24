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

function _pyramid_cache_path(policy, front_end, input, field, points, bytes, width)
    isnothing(policy.cache_dir) && return nothing
    key = join(("pyramid-workers-v10", width, fftw_threading(), policy.fft_threads, _measured_ffts_enabled(),
        typeof(pyramid_propagation_workspace(front_end)), pkgversion(@__MODULE__), VERSION,
        Sys.MACHINE, Sys.CPU_NAME, first(Sys.cpu_info()).model, _pyramid_cpu_affinity(),
        Threads.nthreads(:default), Threads.nthreads(:interactive), FFTW.get_provider(),
        pkgversion(FFTW), FFTW.version, FFTW.get_num_threads(), policy.count, policy.bytes,
        typeof(input), input.metadata.dimensions, eltype(field), size(field), points, bytes,
        front_end.propagation.plan, front_end.modulation.policy), '|')
    return joinpath(policy.cache_dir, bytes2hex(sha256(key)) * ".workers")
end

# Bind both choices to their key so a valid record copied to another
# key is a miss. Bound the read before parsing untrusted file contents.
function _pyramid_record(path, count, width=0)
    digest = bytes2hex(sha256(string(basename(path), '|', count, '|', width)))
    return string(count, '\t', width, '\t', digest, '\n')
end

function _read_pyramid_choice(path, limit)
    isnothing(path) && return nothing
    try
        !islink(path) && isfile(path) || return nothing
        record = open(io -> String(read(io, 96)), path)
        parts = split(record, '\t'; limit=3)
        length(parts) == 3 || return nothing
        count = tryparse(Int, parts[1])
        width = tryparse(Int, parts[2])
        (isnothing(count) || isnothing(width)) && return nothing
        1 <= count <= limit || return nothing
        record == _pyramid_record(path, count, width) && return (count, width)
    catch err
        err isa Union{Base.IOError,SystemError} || rethrow()
        @warn "Cannot read Pyramid worker cache" path exception=err
    end
    return nothing
end

function _save_pyramid_choice(path, selected, width=0)
    isnothing(path) && return
    try
        mkpath(dirname(path); mode=0o700)
        (islink(path) || (ispath(path) && !isfile(path))) && return
        mktemp(dirname(path)) do temp, io
            write(io, _pyramid_record(path, selected, width))
            close(io)
            Base.rename(temp, path)
        end
    catch err
        err isa Union{Base.IOError,SystemError} || rethrow()
        @warn "Cannot save Pyramid worker cache" path exception=err
    end
    return nothing
end
