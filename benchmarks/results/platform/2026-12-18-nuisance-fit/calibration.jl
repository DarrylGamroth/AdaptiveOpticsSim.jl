const NMODES = 1411
const BLOCK = 32
const COUNTS = (1, 4, 8, 16, 32, 64)
owned(branch) = branch == :low ? (1, 2) : (3, 4)

function camera_models(caldir)
    flat = read_image(joinpath(caldir, "low-flat.fits"))
    return cameras((; low=flat); peak=1000)
end

function pixel_noise(images, branch, model)
    v(arm) = pixels(variance(images[arm], model))
    return branch == :low ? v(:low) : v(:f) + v(:u)
end

# Evaluate just the selected camera. Widen before SCC subtraction and
# before differencing the two mirror positions, separated by 1 nm RMS.
function read_camera(s, pupil, branch)
    image(graph) = Float64.(frame(s, graph, pupil))
    return branch == :low ? image(s.llowfs) : image(s.scc) - image(s.unfringed)
end

function measure_directions(reg, caldir, scratch, b, ids)
    s = reg.s
    path(i) = joinpath(scratch, "columns-$b-$i.bin")
    function derivative(d)
        opd = reshape(d, size(s.flat))
        image(h) = read_camera(s, Float32.(s.flat .+ h .* opd), b)
        return pixels(image(0.5) - image(-0.5))
    end
    blocks = Matrix{Float64}[]
    for (i, block) in enumerate(Iterators.partition(ids, 8))
        if !isfile(path(i))
            fields = directions(reg, caldir, block)
            response = stack(derivative, eachcol(fields))
            @assert all(isfinite, response)
            publish(path(i), (; ids=collect(block), response))
        end
        data = deserialize(path(i))
        @assert data.ids == block
        push!(blocks, data.response)
        println("calibrated ", b, " ", min(8i, length(ids)), "/", length(ids))
        flush(stdout)
    end
    return reduce(hcat, blocks)
end
