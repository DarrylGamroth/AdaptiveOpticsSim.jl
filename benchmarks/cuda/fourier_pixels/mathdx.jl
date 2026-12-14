# The two cuBLASDx passes retain native precision and share one weight matrix
# across all lenslets. Each block of the first pass covers complete columns.
function dx_rows!(op, rows, fields, weights, valid, scale)
    w, power, product = MathDx.shared_arrays(op)
    group = Int(blockIdx().x) - 1
    lens = group ÷ (size(fields, 2) ÷ size(power, 2)) + 1
    @inbounds for i in MathDx.lane_indices(w)
        w[i] = weights[i]
    end
    @inbounds for i in MathDx.lane_indices(power)
        field = fields[group * length(power) + i]
        power[i] = valid[lens] ? SH._sh_cell_rate(field, scale) : 0f0
    end
    mul!(product, w, power)
    MathDx.store!(rows, product)
    return nothing
end

function write_pixels!(spots, image, product, nsub)
    j, i = divrem(Int(blockIdx().x) - 1, nsub)
    pixels = size(product, 1)
    @inbounds for k in MathDx.lane_indices(product)
        v, u = divrem(k - 1, pixels)
        SH._sh_write_sample!(spots, image, max(0f0, product[k]), i + 1, j + 1,
            u + 1, v + 1, nsub, pixels)
    end
    return nothing
end

function dx_pixels!(op, spots, image, rows, weights, nsub)
    r, wt, product = MathDx.shared_arrays(op)
    MathDx.load!(r, rows)
    @inbounds for i in MathDx.lane_indices(wt)
        v, y = divrem(i - 1, size(wt, 1))
        wt[i] = weights[v + 1, y + 1]
    end
    mul!(product, r, wt)
    write_pixels!(spots, image, product, nsub)
    return nothing
end

function dx_detector(spots, image, fields, weights, valid, scale::Float32)
    m, n = size(weights)
    nsub = size(valid, 1)
    columns = first(k for k in min(24, n):-1:1 if n % k == 0)
    rows = similar(weights, m, n, length(valid))
    left = MathDx.plan_kernel(dx_rows!, MathDx.BlockGEMM(Float32, (m, columns, n)),
        rows, fields, weights, valid, scale)
    right = MathDx.plan_kernel(dx_pixels!, MathDx.BlockGEMM(Float32, (m, m, n)),
        spots, image, rows, weights, nsub)
    function integrate!()
        left(rows, fields, weights, valid, scale; blocks=length(valid) * (n ÷ columns))
        right(spots, image, rows, weights, nsub; blocks=length(valid))
        return nothing
    end
    return integrate!
end

# Small grids can hold both FFTs and both matrix products in one block.
# Preserve the complex field in the same in-place stack as cuFFT.
function dx_fft_pixels!(ops, spots, image, fields, weights, valid, scale)
    first = MathDx.shared_array(ops[1])
    second = MathDx.shared_array(ops[2])
    w, power, rows = MathDx.shared_arrays(ops[3])
    partial, wt, pixels = MathDx.shared_arrays(ops[4])
    lens = Int(blockIdx().x)
    n = size(power, 1)
    fft!(MathDx.load!(first, fields))
    @inbounds for i in MathDx.lane_indices(first)
        y, x = divrem(i - 1, n)
        second[x * n + y + 1] = first[i]
    end
    fft!(second)
    @inbounds for i in MathDx.lane_indices(power)
        y, x = divrem(i - 1, n)
        value = second[x * n + y + 1]
        fields[x + 1, y + 1, lens] = value
        power[i] = valid[lens] ? SH._sh_cell_rate(value, scale) : 0f0
    end
    @inbounds for i in MathDx.lane_indices(w)
        y, u = divrem(i - 1, size(w, 1))
        w[i] = weights[i]
        wt[u * n + y + 1] = weights[i]
    end
    mul!(rows, w, power)
    @inbounds for i in MathDx.lane_indices(rows)
        partial[i] = rows[i]
    end
    mul!(pixels, partial, wt)
    write_pixels!(spots, image, pixels, size(valid, 1))
    return nothing
end

function dx_fused(spots, image, fields, weights, valid, scale::Float32)
    m, n = size(weights)
    transform = MathDx.BlockFFT(ComplexF32, n; ffts_per_block=n)
    ops = (transform, transform, MathDx.BlockGEMM(Float32, (m, n, n)),
        MathDx.BlockGEMM(Float32, (m, m, n)))
    plan = MathDx.plan_kernel(dx_fft_pixels!, ops, spots, image, fields, weights, valid,
        scale; workspace=:separate)
    return () -> plan(spots, image, fields, weights, valid, scale; blocks=length(valid))
end
