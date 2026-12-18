function compare_anchors(scratch, folder)
    open(joinpath(folder, "anchors.csv"), "w") do io
        println(io, "seed,backend,camera,arm,image_error,signed_flux,shape_error,paired_error")
        for seed in test_tracks, label in ("cu", "amd")
            load(tag) = deserialize(joinpath(scratch, "ref-$tag-$seed.bin"))
            ref, test = load("cpu"), load(label)
            for camera in (:low, :f, :u)
                image(x, arm) = Float64.(x[arm][camera])
                diff(x) = image(x, :shifted) - image(x, :base)
                paired_error = relative(diff(test), diff(ref))
                for arm in (:base, :shifted)
                    x, y = image(test, arm), image(ref, arm)
                    ratio = sum(x) / sum(y)
                    err = relative(x, y)
                    shape = relative(x ./ ratio, y)
                    row = (seed, label, camera, arm, err, ratio - 1, shape, paired_error)
                    println(io, join(row, ','))
                    @assert max(err, abs(ratio - 1)) < 1e-4
                end
            end
        end
    end
end

function compare_native(scratch, folder)
    maps = deserialize(joinpath(scratch, "maps.bin"))
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "seed,branch,raw_error,paired_error,estimate_rms_delta_nm")
        for seed in test_tracks, branch in (:low, :scc)
            load(tag) = deserialize(joinpath(scratch, "paired-$tag-$seed.bin"))
            amd, cu = load("amd"), load("cu")
            n = length(amd.base[branch])
            @assert amd.a == cu.a[:, 1:size(amd.a, 2)]
            raw = maximum(relative(Float64.(amd[arm][branch][j]), Float64.(cu[arm][branch][j]))
                for arm in (:base, :shifted), j in 1:n)
            data(x) = differential(branch, x.shifted[branch][1:n], x.base[branch][1:n])
            x, y = Float64.(data(amd)), Float64.(data(cu))
            e = sqrt(mean(abs2, maps.corrected[branch]' * (x - y)))
            println(io, join((seed, branch, raw, relative(x, y), e), ','))
            @assert raw < 1e-4
        end
    end
end
