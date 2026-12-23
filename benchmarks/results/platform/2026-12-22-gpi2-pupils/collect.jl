using LinearAlgebra, Statistics, YAML, PipeWireAORTC
const work = abspath(only(ARGS))
const sizes = (240, 360, 480)
const Calibration = PipeWireAORTC.InstrumentCalibration
const Artifacts = PipeWireAORTC.Artifacts
BLAS.set_num_threads(1)

function calibration(io, n)
    bundle = Calibration.read_bundle(joinpath(work, "calibration-$n"))
    report = bundle.report
    recipe = deepcopy(report["recipe"])
    @assert pop!(recipe, "settings") == Dict("pupil_resolution" => n)
    dims = (report["measurement_count"], report["mode_count"])
    @assert dims == (11104, 1509)
    function matrix(file, shape)
        source = Artifacts.FITSArtifact(bundle.artifacts[file]; axes=(2, 1),
            sha256=report["artifact_sha256"][file])
        result = Artifacts.read_fits_data(source, Float32, shape)
        @assert all(isfinite, result)
        return result
    end
    d = matrix("interaction-matrix.fits", dims)
    r = matrix("reconstructor.fits", reverse(dims))
    relative = norm(d * (r * d) - d) / norm(d)
    @assert isapprox(relative, report["relative_inverse_residual"]; rtol=1e-4)
    identity = report["source_prescription_identity"]
    hash = report["artifact_sha256"]["interaction-matrix.fits"]
    println(io, join((n, dims..., report["retained_rank"], relative, identity, hash), ','))
    return (; identity, hash, recipe, graph=report["graph_sha256"])
end

function checks()
    receipts = open(joinpath(work, "calibrations.csv"), "w") do io
        println(io, "pupil,measurements,modes,rank,inverse_residual,prescription,interaction_sha256")
        map(n -> calibration(io, n), sizes)
    end
    @assert allunique(getproperty.(receipts, :identity))
    @assert allunique(getproperty.(receipts, :hash))
    @assert allequal(getproperty.(receipts, :recipe)) && allequal(getproperty.(receipts, :graph))
    open(joinpath(work, "qualification.csv"), "w") do io
        println(io, "pupil,case,incident_nm,residual_nm,ratio")
        for (n, receipt) in zip(sizes, receipts)
            report = YAML.load_file(joinpath(work, "validation-cpu-$n-$n.yaml"))
            @assert report["passed"] && report["prescription_identity"] == receipt.identity
            for name in sort(collect(keys(report["cases"])))
                probe = report["cases"][name]
                before = probe["uncorrected_rms_m"]
                after = mean(probe["history_rms_m"][(end - 7):end])
                @assert after ≈ probe["residual_rms_m"] && after < 0.8before
                row = round.((1e9before, 1e9after, after / before); sigdigits=7)
                println(io, join((n, name, row...), ','))
            end
            moving = report["production"]
            @assert moving["dark_rejection_and_recovery_checked"]
            tail = (moving["steps"] ÷ 2):moving["steps"]
            before = mean(moving["paired_atmosphere_rms_m"][tail])
            after = mean(moving["paired_residual_rms_m"][tail])
            @assert after / before ≈ moving["trailing_mean_residual_ratio"] && after < before
            row = round.((1e9before, 1e9after, after / before); sigdigits=7)
            println(io, join((n, "native", row...), ','))
        end
    end
end

function paired()
    data = map(n -> readlines(joinpath(work, "paired", "paired-$n.csv")), sizes)
    @assert allequal(first.(data)) && all(rows -> length(rows) == 5, data)
    hashes = Set{String}()
    open(joinpath(work, "paired.csv"), "w") do io
        println(io, first(first(data)), ",delta_vs_240_nm")
        for (i, seed) in enumerate((1, 11, 21, 31))
            rows = map(lines -> split(lines[i + 1], ','), data)
            @assert allequal(last.(rows)) && allequal(getindex.(rows, 4))
            push!(hashes, last(first(rows)))
            for (n, row) in zip(sizes, rows)
                @assert parse.(Int, row[1:3]) == [seed, n, 128]
                @assert n != 480 || row[5] == row[8]
                delta = parse(Float64, row[5]) - parse(Float64, first(rows)[5])
                println(io, join(row, ','), ',', round(delta; digits=7))
            end
        end
    end
    @assert length(hashes) == 4
end

checks()
paired()
