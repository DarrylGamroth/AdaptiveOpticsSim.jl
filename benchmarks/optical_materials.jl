# julia --startup-file=no --threads=1 --project=. benchmarks/optical_materials.jl
using AdaptiveOpticsSim
using Statistics

function material_table(wavelengths)
    cd = (1.03961212, 0.00600069867, 0.231792344, 0.0200179144, 1.01046945, 103.560653)
    bk7 = Optics.SellmeierGlass(Dict{String,Union{Int,typeof(cd)}}("formula" => 2, "CD" => cd))
    films = (Optics.OpticalLayer(1.38, 550e-9 / (4 * 1.38)), Optics.OpticalLayer(2.1, 80e-9))
    gaps = (Optics.OpticalLayer(1, 0.012), Optics.OpticalLayer(bk7, 0.002))
    return map(wavelengths) do λ
        d = Optics.optical_path_delays(gaps, λ; passes=(1, 3), reference_passes=(1, 1))
        f = Optics.coating_coefficients(1, bk7, films, λ)
        b = Optics.coating_coefficients(1, bk7, films, λ; reverse=true)
        (d.phase_m, d.group_m, d.reduced_m, f.r, f.t, b.r, b.t)
    end
end

function benchmark_materials()
    wavelengths = collect(range(400e-9, 1700e-9; length=512))
    table = material_table(wavelengths)
    @assert all(row -> all(isfinite, row), table)
    allocated = @allocated material_table(wavelengths)
    GC.gc()
    times = [1e3 * @elapsed(material_table(wavelengths)) for _ in 1:100]
    println((; channels=length(table), median_ms=median(times),
        p95_ms=quantile(times, 0.95), allocated, retained_bytes=Base.summarysize(table)))
    return table
end

benchmark_materials()
