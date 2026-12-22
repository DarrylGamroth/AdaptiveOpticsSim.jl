isdefined(@__MODULE__, :mirror) || include("qualification.jl")

# Perturb the physical columns, then mix nearest neighbours along actuator rows.
function plant(T, seed, level; drift=0)
    n = 16
    rng = Xoshiro(seed)
    gain = one(T) .+ T(0.08level) .* T.(randn(rng, n))
    gain[6] = T(1 - level)
    gain[11] = T(1 - 0.7level)
    for j in 1:n
        if mod1(j, 4) in (1,4) || cld(j,4) in (1,4)
            gain[j] *= T(1 - 0.12level)
        end
    end
    dm = mirror(T, 4, 16; width=1+0.12level, shift=0.03level+drift)
    coupling = Matrix{T}(I, n, n)
    for j in 1:n-1
        j % 4 == 0 && continue
        coupling[j, j+1] = coupling[j+1, j] = T(0.04level)
    end
    return columns(dm) * Diagonal(gain) * coupling
end

function evaluate(B, truth, X, noise, base_gain)
    Y = truth * X
    diff = B * X - Y
    inverse = pinv(B; rtol=eltype(X)(1e-4))
    gain = norm(inverse * noise) / norm(noise)
    return (norm(diff)/norm(Y), norm(inverse*Y-X)/norm(X), mean(diff),
        gain/base_gain, norm(inverse*(Y+noise)-X)/norm(X))
end

function candidates(T, A, X, Y)
    # Orthogonal excitation identifies the residual independently of its rank.
    dense_setup = @elapsed measured = Y / X
    residual_setup = @elapsed E = measured - Matrix(A)
    maps = map(Iterators.product((false,true), (0,1,4,8,16))) do (locality, r)
        setup = @elapsed begin
            S = nothing
            if locality
                S = spzeros(T, size(E)...)
                for j in axes(E, 2)
                    ids = partialsortperm(abs.(A[:,j]), 1:12; rev=true)
                    S[ids,j] = E[ids,j]
                end
            end
            if r == 0
                model = R.CorrectedMap(A, S, zeros(T, size(E,1), 0), zeros(T, size(E,2), 0))
            else
                # Retain the leading residual directions after subtracting S.
                V = svd(isnothing(S) ? E : E - S).V[:, 1:r]
                plan = C.prepare(R.EmpiricalCorrection(; rtol=T(1e-4), max_rank=r), (A, S))
                model = C.process(plan, (V, measured * V))
            end
            action = C.prepare(R.ResidualAction(), model)
            w = C.allocate_workspace(action)
        end
        if locality || r > 0
            setup += dense_setup + residual_setup
        end
        run! = (y,x) -> C.process!(y, w, action, x)
        (; name=locality ? "local" : "global", r, run!, setup, model,
            bytes=Base.summarysize(action), scratch=Base.summarysize(w))
    end
    dense = (; name="dense", r=0, model=measured, run! = (y,x) -> mul!(y, measured, x),
        setup=dense_setup, bytes=sizeof(measured), scratch=0)
    return (vec(maps)..., dense)
end

function experiment(io, T, seed, level)
    rng = Xoshiro(seed+100)
    dm = mirror(T, 4, 16)
    A = Cal._factored_response(dm.state)
    truth = plant(T, seed, level)
    @test Matrix(A) ≈ columns(dm) rtol=100eps(T)
    X = Matrix{T}(qr(randn(rng, 16, 16)).Q) .* T(50e-9)
    Y = truth * X
    validation = T(30e-9) .* T.(randn(rng, 16, 24))
    noise = T(0.2e-9) .* T.(randn(rng, 256, 24))
    nominal = pinv(Matrix(A); rtol=T(1e-4))
    gain = norm(nominal * noise) / norm(noise)
    maps = candidates(T, A, X, Y)
    records = map(maps) do c
        y = zeros(T, size(Y, 1))
        run(x) = copy(c.run!(fill!(y, T(NaN)), x))
        @test iszero(run(zeros(T,16)))
        function fold()
            B = similar(Y)
            for (j, x) in enumerate(eachcol(Matrix{T}(I,16,16)))
                c.run!(y, x)
                B[:, j] = y
            end
            return B
        end
        fold_s = @elapsed B = fold()
        folded = profile((out,x) -> mul!(out,B,x), y, X[:,1])
        if c.r == 16 || c.name == "dense"
            @test B ≈ truth rtol=500eps(T)
        end
        @test run(-X[:,1]) ≈ -B * X[:,1] rtol=500eps(T)
        timing = profile(c.run!, y, X[:,1])
        val = evaluate(B, truth, validation, noise, gain)
        valid = val[1] <= 0.03 && val[2] <= 0.08 && val[4] <= 1.25
        (; c, B, val, valid, timing, fold_s, folded)
    end
    eligible = filter(i -> records[i].valid, eachindex(records))
    chosen = isempty(eligible) ? 0 : argmin(i -> records[i].c.bytes, eligible)
    final = T(30e-9) .* T.(randn(rng, 16, 24))
    # Exercise frozen actions on opposite signs of unseen combinations.
    for a in records
        y = zeros(T, size(Y, 1))
        for x in eachcol(final)
            plus = copy(a.c.run!(fill!(y, T(NaN)), x))
            minus = a.c.run!(fill!(y, T(NaN)), -x)
            @test plus ≈ a.B * x rtol=500eps(T)
            @test minus ≈ -plus rtol=500eps(T)
        end
    end
    repeats = [T(0.2e-9) .* T.(randn(rng, 256, 24)) for _ in 1:3]
    for drift in (0, 0.08), (repeat, readout) in enumerate(repeats)
        changed = plant(T, seed, level; drift)
        ref = norm(nominal * readout) / norm(readout)
        for (i, a) in enumerate(records)
            (; c, B, val, valid, timing, fold_s, folded) = a
            metrics = evaluate(B, changed, final, readout, ref)
            println(io, join((T, seed, level, c.name, c.r, c.bytes, c.scratch, c.setup,
                timing..., fold_s, folded[3], val..., valid, i==chosen, drift, repeat, metrics...), ','))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    open(ARGS[1], "w") do io
        println(io, "type,seed,level,kind,rank,bytes,scratch,setup_s,alloc,min_us,median_us,max_us,fold_s,fold_us,val_opd,val_command,val_bias,val_gain,val_noisy,eligible,selected,drift,repeat,opd,command,bias,gain,noisy")
        for T in (Float32, Float64)
            experiment(devnull, T, 0, 0.5)
            for seed in (36, 136), level in (0, 0.25, 0.6, 1)
                experiment(io, T, seed, level)
            end
        end
    end
end
