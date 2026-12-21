include("budget.jl")
using AdaptiveOpticsSim, InteractiveUtils, Random
const O = AdaptiveOpticsSim.Optics
const B = AdaptiveOpticsSim.Backends
const checking = "check" in ARGS

function intensity!(y, field, scale)
    Base.mightalias(y, field) && throw(ArgumentError("overlapping detector and spectrum"))
    return O._intensity_async!(B.execution_style(y), y, field, scale)
end

function evidence(y, field, scale)
    f = O._intensity_async!
    types = Tuple{typeof(B.execution_style(y)), typeof(y), typeof(field), typeof(scale)}
    asm = sprint(io -> code_native(io, f, types; debuginfo=:none))
    llvm = sprint(io -> code_llvm(io, f, types; debuginfo=:none))
    println(stderr, types, " ", unique(m.match for m in eachmatch(r"<\d+ x (float|double)>", llvm)))
    lines = split(asm, '\n')
    for register in ("xmm", "ymm", "zmm")
        i = findfirst(s -> occursin(register, s) && occursin(r"mul|add", s), lines)
        isnothing(i) || println(stderr, strip(lines[i]))
    end
end

function camera(T, n, seed)
    input = randn(Xoshiro(seed), Complex{T}, n, n)
    input[1:7:end] .= 0
    field = similar(input)
    plan = plan_fft!(field)
    return (; input, field, plan, scale=inv(T(n)), out=zeros(T, n, n))
end

function capture_frame!(c)
    copyto!(c.field, c.input)
    c.plan * c.field
    return intensity!(c.out, c.field, c.scale)
end

function reference(field, n)
    return [(Float64(real(z)) / n)^2 + (Float64(imag(z)) / n)^2 for z in field]
end

function profile_image(io, T, n)
    setup = @elapsed cams = [camera(T, n, k) for k in 1:budget]
    for c in cams
        for sign in (1, -1)
            c.input[2] = sign
            ref = reference(fft(ComplexF64.(c.input)), n)
            fill!(c.out, T(NaN))
            @test capture_frame!(c) ≈ ref rtol=100eps(T)
            @test sum(Float64, c.out) ≈ sum(abs2, ComplexF64.(c.input)) rtol=100eps(T)
        end
        y = view(zeros(T, 2n, n), 1:2:2n, :)
        @test intensity!(y, c.field, c.scale) ≈ reference(c.field, n) rtol=10eps(T)
        data = reinterpret(T, c.field)
        @test_throws ArgumentError intensity!(view(data, 1:n, :), c.field, c.scale)
        fill!(c.out, T(NaN))
        @test intensity!(c.out, c.field, c.scale) ≈ y
    end
    checking && return
    c = first(cams)
    if budget == 1
        evidence(c.out, c.field, c.scale)
        println(stderr, FFTW.sprint_plan(c.plan))
        measure(() -> intensity!(c.out, c.field, c.scale), io, "$(T)_$(n)_intensity",
            1, 1, 1, setup, Base.summarysize(c); trials=31)
    end
    measure(io, "$(T)_$(n)_frame", budget, 1, budget, setup, Base.summarysize(cams);
            trials=31) do
        lanes!(budget, budget) do _, j
            capture_frame!(cams[j])
        end
    end
end

println(stderr, Sys.CPU_NAME, " ", Base.libllvm_version, " ", FFTW.version)
forbidden = ("CUDA", "AMDGPU", "CUDACore")
@assert !any(p -> p.name in forbidden, keys(Base.loaded_modules))
open(ARGS[1], "w") do io
    println(io, header)
    for T in (Float32, Float64), n in (checking ? (13,) : (127, 512))
        profile_image(io, T, n)
    end
end
