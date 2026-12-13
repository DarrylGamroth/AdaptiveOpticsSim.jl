# Offline numerical study. See ANALYSIS_PLAN.md for the CPU and CUDA commands.
using SpecialFunctions: besselj1
using Test
include("../examples/integrations/vortex_floor.jl")

# A charge-two vortex cancels an unobstructed disk in the open Lyot annulus.
# Subtracting a disk of radius a leaves (a/r)^2 exp(2iθ). Its Fourier integral
# uses d[J₁(t)/t]/dt = −J₂(t)/t and the angular factor −exp(2iφ).
function analytic_vortex()
    axis, annulus = science_annulus()
    x = axis
    y = transpose(axis)
    ρ = hypot.(x, y)
    a, inner, outer = 0.15, 0.21, 0.42
    jinc(t) = besselj1(t) / t  # All science samples are off the origin.
    radial(r) = jinc.(2π * r .* ρ)
    clear = 2π .* (outer^2 .* radial(outer) .- inner^2 .* radial(inner))
    phase = cis.(2 .* atan.(y, x))
    field = -2π * a^2 .* phase .* (radial(inner) .- radial(outer))
    return field[annulus] ./ maximum(abs, clear)
end

# Each sweep changes one parameter at fixed physical coordinates. Then
# refine pupil and focal support together along Nyquist.
function configurations()
    base = (; samples=256, padding=1, extent=32, coarse=4, fine=20,
        edge_samples=8, stop_samples=8, mask_samples=1)
    settings = [base]
    for (key, levels) in pairs((; samples=(64, 128, 512), padding=(2, 4),
            extent=(8, 16, 64, 128), coarse=(2, 8, 16), fine=(10, 40, 80),
            edge_samples=(1, 4, 16), stop_samples=(1, 4, 16), mask_samples=(2, 4, 8)))
        for level in levels
            push!(settings, merge(base, NamedTuple{(key,)}((level,))))
        end
    end
    for samples in (32, 64, 128, 256, 512)
        push!(settings, merge(base, (; samples, extent=samples ÷ 2)))
    end
    # Check whether cell averaging converges when the focal grid is refined.
    for coarse in (8, 16)
        push!(settings, merge(base, (; coarse, mask_samples=4)))
    end
    # Repeat the fine-grid checks where the outer truncation error is small.
    for samples in (256, 512)
        wide = merge(base, (; samples, extent=samples ÷ 2))
        push!(settings, merge(wide, (; fine=40)))
        push!(settings, merge(wide, (; edge_samples=16)))
        push!(settings, merge(wide, (; stop_samples=16)))
        push!(settings, merge(wide, (; coarse=8)))
        push!(settings, merge(wide, (; coarse=8, fine=40, edge_samples=16, stop_samples=16)))
    end
    return unique(settings)
end

function compare_fields(fields, reference, theory)
    # Delta power retains errors near a null even if a flux difference cancels.
    return (;
        clear_mean=mean(abs2, fields.clear),
        clear_max=maximum(abs2, fields.clear),
        obstructed_mean=mean(abs2, fields.obstructed),
        contrast_error=abs(mean(abs2, fields.obstructed) / mean(abs2, theory) - 1),
        field_error=norm(fields.obstructed - theory) / norm(theory),
        clear_delta_power=mean(abs2, fields.clear - reference.clear),
        obstructed_delta_power=mean(abs2, fields.obstructed - reference.obstructed))
end

function convergence(io, backends)
    theory = analytic_vortex()
    @test length(theory) == 1596
    # Independent quadrature of r J₀ and J₂/r with SciPy, on the same bins.
    @test mean(abs2, theory) ≈ 0.00041210956800179726 rtol=2e-14
    first_row = true
    for config in configurations()
        reference = vortex_fields(Float64, Array; config...)
        for (backend, storage) in pairs(backends), T in (Float64, Float32)
            fields = backend == :cpu && T == Float64 ? reference :
                vortex_fields(T, storage; config...)
            m = compare_fields(fields, reference, theory)
            row = (; backend, precision=T, config..., m...)
            if first_row
                println(io, join(keys(row), ','))
                first_row = false
            end
            println(io, join(values(row), ','))
            flush(io)
            @test all(isfinite, m)
            @test m.clear_delta_power < (T == Float32 ? 1e-13 : 1e-28)
            @test m.obstructed_delta_power < (T == Float32 ? 1e-13 : 1e-28)
            if config.samples == 512 && config.extent == 256
                @test m.field_error < 5e-4
                @test m.contrast_error < 5e-4
                @test m.clear_mean < 1e-10
            end
        end
    end
end

BLAS.set_num_threads(1)
backends = (; cpu=Array)
if "cuda" in ARGS
    import CUDA
    CUDA.allowscalar(false)
    global backends = (; backends..., cuda=CUDA.CuArray)
end
@testset "Charge-two vortex convergence" begin
    open(ARGS[1], "w") do io
        convergence(io, backends)
    end
end
