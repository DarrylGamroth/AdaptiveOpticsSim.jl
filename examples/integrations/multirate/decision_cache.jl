# Local, single-writer qualification records. Only data crosses a process
# boundary. Never deserialize a graph, device pointer or Julia object.
using SHA

const DEVICE_LIMIT = 8 * 1024^3
const RECORD_LIMIT = 4096

struct PlacementDecision
    strategy::String
    reference::String
    median_ns::Float64
    p95_ns::Float64
    peak::Int
    search_ns::Int
end

decision_key(parts...) = bytes2hex(sha256(repr(parts; context=:limit => false)))

function source_key(root, files)
    paths = copy(files)
    for sub in ("src", "ext"), (folder, _, names) in walkdir(joinpath(root, sub))
        append!(paths, (joinpath(folder, name) for name in sort(names) if endswith(name, ".jl")))
    end
    return decision_key(map(path -> bytes2hex(open(sha256, path)), paths))
end

# Keep source hashing out of warm lookup. Create a new session after changing
# the application, local package sources or installed dependencies.
function placement_sources(backend, app)
    root = normpath(joinpath(@__DIR__, "../../.."))
    files = [joinpath(@__DIR__, backend, "Manifest.toml"),
        joinpath(@__DIR__, "pyramid.conf")]
    for dir in (".", app, joinpath(app, "src"))
        path = joinpath(@__DIR__, dir)
        isdir(path) || continue
        append!(files, filter(f -> endswith(f, ".jl"), readdir(path; join=true)))
    end
    push!(files, joinpath(@__DIR__, app, "Manifest.toml"))
    return source_key(root, unique(files))
end

function device_identity()
    gpu = CUDA.device()
    affinity = isfile("/proc/self/status") ?
        only(filter(line -> startswith(line, "Cpus_allowed_list:"), readlines("/proc/self/status"))) :
        "unknown"
    return (CUDA.uuid(gpu), CUDA.capability(gpu), CUDA.driver_version(),
        CUDA.has_nvml() ? CUDA.NVML.driver_version() : :unknown,
        CUDA.runtime_version(), CUDA.CUDACore.compiler_version(), CUDA.cuFFT.version(),
        pkgversion(CUDA), CUDA.math_mode(), FFTW.version, FFTW.fftw_provider,
        VERSION, Sys.MACHINE, Sys.CPU_NAME, affinity, Threads.nthreads(),
        BLAS.get_num_threads(), FFTW.get_num_threads(), string(BLAS.get_config()),
        get(ENV, "PIPEWIREAO_PREFIX", "artifact"))
end

# A miss (including malformed data) cannot authorize an optimized replay.
function load_decision(path, key, allowed, limit=DEVICE_LIMIT)
    isfile(path) && !islink(path) || return nothing
    bytes = open(io -> read(io, RECORD_LIMIT + 1), path)
    length(bytes) <= RECORD_LIMIT && all(b -> 0x20 <= b <= 0x7e, bytes) || return nothing
    fields = split(String(bytes), '|')
    length(fields) == 8 || return nothing
    id, strategy, reference, median, tail, peak, elapsed, check = fields
    id == key && strategy in allowed && occursin(r"^[a-f0-9]{64}$", reference) || return nothing
    bytes2hex(sha256(join(fields[1:7], '|'))) == check || return nothing
    m, t = tryparse(Float64, median), tryparse(Float64, tail)
    p, e = tryparse(Int, peak), tryparse(Int, elapsed)
    any(isnothing, (m, t, p, e)) && return nothing
    0 < m <= t && isfinite(t) && 0 < p <= limit && e >= 0 || return nothing
    return PlacementDecision(strategy, reference, m, t, p, e)
end

function save_decision(path, key, decision::PlacementDecision)
    (islink(path) || (ispath(path) && !isfile(path))) &&
        throw(ArgumentError("expected a regular placement record"))
    (; strategy, reference, median_ns, p95_ns, peak, search_ns) = decision
    payload = join((key, strategy, reference, median_ns, p95_ns, peak, search_ns), '|')
    mktemp(dirname(path)) do temp, io
        write(io, payload, "|", bytes2hex(sha256(payload)))
        close(io)
        load_decision(temp, key, (strategy,)) == decision ||
            throw(ArgumentError("invalid placement record"))
        Base.rename(temp, path)
    end
    return decision
end

function invalidate_decision(path)
    if isfile(path) && !islink(path)
        rejected, io = mktemp(dirname(path))
        close(io)
        Base.rename(path, rejected)
    end
end

# Commit only after validating all promised reuse. Never continue from a
# failed reset or an outstanding asynchronous device exception.
function verify_reuse(check!, path, key, pending)
    try
        check!()
    catch
        invalidate_decision(path)
        rethrow()
    end
    isnothing(pending) || save_decision(path, key, pending)
    return nothing
end

function verified_replay(run, path, choice, baseline, digest)
    result = try
        run(choice)
    catch
        invalidate_decision(path)
        rethrow()
    end
    if result.peak <= DEVICE_LIMIT && result.digest == digest
        return result, false
    end
    invalidate_decision(path)
    choice == baseline && error("serial reference or device budget failed")
    retry = run(baseline)
    retry.peak <= DEVICE_LIMIT || error("device pool budget exceeded")
    retry.digest == digest || error("serial retry changed the reference")
    return retry, true
end

# A serial reference has its own identity. Discarding a timing choice or
# changing the requested campaign length must not discard valid science.
function read_reference(path, key)
    isfile(path) && !islink(path) || return nothing
    data = open(io -> read(io, 65), path)
    length(data) == 64 || return nothing
    product = data[33:end]
    sha256([codeunits(key); product]) == data[1:32] || return nothing
    return bytes2hex(product)
end

function write_reference(path, key, digest)
    islink(path) && throw(ArgumentError("unexpected reference symlink"))
    mktemp(dirname(path)) do temp, io
        product = hex2bytes(digest)
        write(io, sha256([codeunits(key); product]), product)
        close(io)
        read_reference(temp, key) == digest || error("invalid reference")
        Base.rename(temp, path)
    end
end
