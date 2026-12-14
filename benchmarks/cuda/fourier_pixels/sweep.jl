# Hold lenslet count and detector pitch relative to the FFT fixed. Include
# the two grids used by the instrument replays and adjacent tile boundaries.
include("run.jl")

function sweep()
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    FFTW.set_num_threads(1)
    @show VERSION pkgversion(AdaptiveOpticsSim) pkgversion(CUDA) pkgversion(MathDx) pkgversion(ct)
    @show CUDA.runtime_version() CUDA.name(CUDA.device()) CUDA.capability(CUDA.device())
    for T in (Float32, Float64)
        for (sub, pixels) in ((6, 8), (8, 8), (12, 16), (15, 22), (16, 22),
                (24, 22), (30, 22), (32, 22))
            config = (; side=16, sub, padding=4, pixels, pitch=0.697, diameter=1.22)
            workload(T, config)
            GC.gc()
            CUDA.reclaim()
        end
    end
end

sweep()
