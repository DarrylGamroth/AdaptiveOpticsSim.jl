using PipeWireAORTC, LinearAlgebra
const Calibration = PipeWireAORTC.InstrumentCalibration
const Artifacts = PipeWireAORTC.Artifacts
BLAS.set_num_threads(1)

function response(directory, name="interaction-matrix.fits")
    bundle = Calibration.read_bundle(directory)
    r = bundle.report
    source = Artifacts.FITSArtifact(bundle.artifacts[name]; axes=(2, 1),
        sha256=r["artifact_sha256"][name])
    shape = (r["measurement_count"], r["mode_count"])
    dims = name == "interaction-matrix.fits" ? shape : reverse(shape)
    matrix = Artifacts.read_fits_data(source, Float32, dims)
    @assert all(isfinite, matrix)
    return matrix, r
end

function compare(work, sides)
    data(side) = response(joinpath(work, "calibration-$side"))
    reference, receipt = data(first(sides))
    baseline, _ = response(joinpath(work, "calibration-$(first(sides))"), "reconstructor.fits")
    println("side,measurements,modes,rank,inverse_residual,reused_residual,relative_change,interaction_sha256")
    for side in sides
        matrix, r = data(side)
        for name in ("recipe", "graph_sha256", "poke_m", "tsvd_rtol", "dimensions")
            @assert r[name] == receipt[name]
        end
        @assert r["mode_rms"] ≈ receipt["mode_rms"]
        change = norm(matrix - reference) / norm(reference)
        reused = norm(matrix * (baseline * matrix) - matrix) / norm(matrix)
        if side == first(sides)
            @assert isapprox(reused, receipt["relative_inverse_residual"]; rtol=1e-4)
        end
        println(join((side, size(matrix)..., r["retained_rank"], r["relative_inverse_residual"],
            reused, change, r["artifact_sha256"]["interaction-matrix.fits"]), ','))
    end
end

compare(ARGS[1], ARGS[2:end])
