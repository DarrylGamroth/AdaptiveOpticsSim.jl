const SKIES = (87, 88)
const PAIRS = 5                # 40 ms blocks per sky
const STEPS = 80               # GPI2 samples per block
const PROBE_NM = 2.5
const CASES = (:base, :fixed, :drift)

function publish(path, data)
    serialize(path * ".tmp", data)
    mv(path * ".tmp", path)
end

function probe_tracks(reg, root, target, execution, scratch, folder)
    ctrl = controller(root)
    for seed in SKIES
        frames = fast_track(root, reg, ctrl, target, execution, seed, PAIRS * STEPS, folder)
        publish(joinpath(scratch, "frames-$seed.bin"), frames)
        println("track ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, SKIES)
end

# One sign lasts a full exposure (LLOWFS) or a full F/U chop (SCC).
sign_samples(branch) = branch == :low ? 4 : 40
function schedule(branch, t)
    n = sign_samples(branch)
    pair = (t - 1) ÷ (2n)
    mode = mod1(pair + 1, length(probe_ids))
    sign = iseven((t - 1) ÷ n) ? 1 : -1
    arm = branch == :low ? :low : mod(t - 1, n) < 20 ? :f : :u
    return (; mode, sign, arm)
end

function probe_maps(reg, caldir)
    commands = read_image(joinpath(caldir, "commands.fits"))
    fields = directions(reg, caldir, probe_ids)
    maps = map(eachindex(probe_ids)) do j
        command = commands[:, probe_ids[j]] .* Float32(PROBE_NM * 1e-9)
        @assert maximum(abs, command) < 1e-6
        pair = map((1, -1)) do sign
            opd = reg.s.response.surface(sign .* command) - reg.s.flat
            @assert relative(vec(opd), sign * PROBE_NM * fields[:, j]) < 1e-5
            Float64.(opd)
        end
        return (; plus=pair[1], minus=pair[2])
    end
    return (; maps, fields)
end
