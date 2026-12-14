# One block per lenslet. Strip-mine the y axis so only a few columns of
# W |F/N|² are live at once. Accumulate signed contributions before clipping.
function tile_pixels!(spots, mosaic, fields, weights, valid, scale::T,
        nx::Int, ny::Int, m::Int) where {T}
    i, j = ct.bid(1), ct.bid(2)
    lens = (j - Int32(1)) * size(valid, 1) + i
    pixels = zeros(T, m, m)
    if valid[i, j]
        w = ct.load(weights; index=(1, 1), shape=(m, nx), padding_mode=ct.PaddingMode.Zero)
        for k in Int32(1):cld(size(fields, 3), Int32(ny))
            f = ct.load(fields; index=(1, 1, k, lens), shape=(2, nx, ny, 1),
                padding_mode=ct.PaddingMode.Zero)
            re = reshape(ct.extract(f, (1, 1, 1, 1), (1, nx, ny, 1)), (nx, ny)) .* scale
            im = reshape(ct.extract(f, (2, 1, 1, 1), (1, nx, ny, 1)), (nx, ny)) .* scale
            rows = w * (re .* re .+ im .* im)
            wy = ct.load(weights; index=(1, k), shape=(m, ny), padding_mode=ct.PaddingMode.Zero)
            pixels = muladd(rows, transpose(wy), pixels)
        end
    end
    positive = max.(pixels, zero(T))
    ct.store(spots; index=(lens, 1, 1), tile=reshape(positive, (1, m, m)))
    ct.store(mosaic; index=(1, i, 1, j), tile=reshape(positive, (m, 1, m, 1)))
    return nothing
end

function tile_detector(spots, image, fields, weights, valid, scale)
    m, n = size(weights)
    s = size(valid, 1)
    # Both reshapes are storage aliases. Tile boundaries clip stores to each
    # lenslet's true extent, including the final partial tile on either axis.
    packed = reinterpret(reshape, eltype(weights), fields)
    mosaic = reshape(image, m, s, m, s)
    nx = ct.Constant(nextpow(2, n))
    ny = ct.Constant(min(16, nextpow(2, n)))
    width = ct.Constant(nextpow(2, m))
    function integrate!()
        @cuda backend=cuTile blocks=(s, s) tile_pixels!(
            spots, mosaic, packed, weights, valid, scale, nx, ny, width)
        return nothing
    end
    return integrate!
end
