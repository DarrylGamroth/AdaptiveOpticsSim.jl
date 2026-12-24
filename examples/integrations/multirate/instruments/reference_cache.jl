# Private REVOLT files in a trusted, single-writer directory. The caller owns
# the process-wide planner. Never deserialize an object from this directory.
import AdaptiveOpticsSim

const HASH_BYTES = 32
const MAX_PLAN_BYTES = 1024^2
const PRODUCT_NAMES = (:raw, :command, :feedback, :pupil)

function reference_key(digest, frames)
    # Include the installed dependency trees and local, possibly uncommitted
    # AOS implementation. The pinned instrument bytes include all RNG seeds,
    # camera and mirror geometry, controller, parameters and calibration.
    package = pkgdir(AdaptiveOpticsSim)
    files = [joinpath(@__DIR__, name) for name in
        ("Manifest.toml", "reference_cache.jl", "src/loop.jl", "src/policies.jl",
            "src/staged.jl", "src/session.jl")]
    for subdir in ("src", "ext"), (root, _, names) in walkdir(joinpath(package, subdir))
        append!(files, (joinpath(root, name) for name in sort(names) if endswith(name, ".jl")))
    end
    sources = join(bytes2hex(open(sha256, path)) for path in files)
    contract = (:revolt_v1, digest, frames, PRODUCT_NAMES, :measurement, 2_000_000,
        VERSION, Sys.MACHINE, Sys.CPU_NAME, first(Sys.cpu_info()).model, ENDIAN_BOM,
        FFTW.version, FFTW.fftw_provider, Backends.fftw_threading(),
        Backends._measured_ffts_enabled(), FFTW.get_num_threads(),
        string(BLAS.get_config()), BLAS.get_num_threads(), sources)
    return bytes2hex(sha256(repr(contract; context=:limit => false)))
end

function fingerprint(name, data)
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits(string(name, '|', eltype(data), '|', size(data), '|')))
    SHA.update!(ctx, reinterpret(UInt8, vec(data)))
    return SHA.digest!(ctx)
end

function fingerprints(history)
    hashes = Array{UInt8}(undef, HASH_BYTES, length(PRODUCT_NAMES), length(history))
    for (i, frame) in enumerate(history)
        @assert keys(frame) == PRODUCT_NAMES
        for (k, name) in enumerate(PRODUCT_NAMES)
            @assert all(isfinite, frame[name])
            hashes[:, k, i] .= fingerprint(name, frame[name])
        end
    end
    return hashes
end

function compare_history(history, hashes::Array{UInt8,3}, n)
    @assert length(history) == n && size(hashes) == (HASH_BYTES, length(PRODUCT_NAMES), n)
    for (i, frame) in enumerate(history)
        @assert keys(frame) == PRODUCT_NAMES
        changed = filter(eachindex(PRODUCT_NAMES)) do k
            name = PRODUCT_NAMES[k]
            fingerprint(name, frame[name]) != view(hashes, :, k, i)
        end
        isempty(changed) || return (i, join((PRODUCT_NAMES[k] for k in changed), '+'))
    end
    return (0, "")
end

function write_record(path, key, bytes)
    islink(path) && error("unexpected cache symlink")
    mktemp(dirname(path)) do temp, io
        write(io, sha256([codeunits(key); bytes]), bytes)
        close(io)
        Base.rename(temp, path)
    end
end

function read_record(path, key, limit)
    islink(path) && error("unexpected cache symlink")
    isfile(path) || return nothing
    bytes = open(io -> read(io, HASH_BYTES + limit + 1), path)
    HASH_BYTES < length(bytes) <= HASH_BYTES + limit || return nothing
    payload = bytes[(HASH_BYTES + 1):end]
    sha256([codeunits(key); payload]) == bytes[1:HASH_BYTES] || return nothing
    return payload
end

function export_plans(directory)
    return mktemp(directory) do path, io
        close(io)
        FFTW.export_wisdom(path)
        filesize(path) <= MAX_PLAN_BYTES || error("oversize FFTW file")
        Backends._import_fft_wisdom(path)
        return read(path)
    end
end

function restore_plans!(directory, bytes)
    FFTW.forget_wisdom()
    isnothing(bytes) && return false
    return mktemp(directory) do path, io
        write(io, bytes)
        close(io)
        try
            Backends._import_fft_wisdom(path)
            return true
        catch err
            err isa ArgumentError || rethrow()
            FFTW.forget_wisdom()
            return false
        end
    end
end

# The reference is valid only with its own serial planning data. A separate
# optimized snapshot can be discarded without losing this reference.
function cached_reference(generate, directory, key, frames)
    mkpath(directory; mode=0o700)
    plans = joinpath(directory, "serial.fftw")
    path = joinpath(directory, "reference.bin")
    wisdom = read_record(plans, key, MAX_PLAN_BYTES)
    loaded = restore_plans!(directory, wisdom)
    count = HASH_BYTES * (1 + frames * length(PRODUCT_NAMES))
    bytes = loaded ? read_record(path, key * bytes2hex(sha256(wisdom)), count) : nothing
    hit = !isnothing(bytes) && length(bytes) == count
    if !hit
        expected = generate()
        @assert length(expected) == frames
        bytes = [hex2bytes(history_digest(expected)); vec(fingerprints(expected))]
        wisdom = export_plans(directory)
        write_record(plans, key, wisdom)
        write_record(path, key * bytes2hex(sha256(wisdom)), bytes)
    end
    identity = key * bytes2hex(sha256(wisdom)) * bytes2hex(sha256(bytes))
    hashes = reshape(bytes[(HASH_BYTES + 1):end], HASH_BYTES, length(PRODUCT_NAMES), frames)
    return (; hashes, wisdom, identity, hit, digest=bytes2hex(bytes[1:HASH_BYTES]))
end

function optimized_plans!(directory, baseline)
    path = joinpath(directory, "optimized.fftw")
    bytes = read_record(path, baseline.identity, HASH_BYTES + MAX_PLAN_BYTES)
    # Bind the decision to this particular generation. Its final wisdom is
    # only available after selection and successful trajectory validation.
    if !isnothing(bytes) && length(bytes) > HASH_BYTES
        if restore_plans!(directory, bytes[(HASH_BYTES + 1):end])
            return (; path, generation=bytes[1:HASH_BYTES], hit=true,
                snapshot=bytes2hex(sha256(bytes)))
        end
        restore_plans!(directory, baseline.wisdom) || error("lost serial planning data")
    end
    return (; path, generation=sha256(tempname(directory; cleanup=false)), hit=false,
        snapshot="")
end
