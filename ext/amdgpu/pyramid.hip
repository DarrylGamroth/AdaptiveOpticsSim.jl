// rocFFT interleaved complex callbacks. SIDE and WIDTH are fixed at preparation.
// In Julia column-major order, the second forward axis reads (y, fx, plane)
// from the first axis's packed (fx, active column, plane) output.
__device__ float2 load_padded(float2 *, size_t offset, void *data, void *) {
    const unsigned index = offset;
    const unsigned y = index % SIDE;
    const unsigned column = y - (SIDE - WIDTH) / 2;
    // Unsigned subtraction puts the left padding above the upper bound too.
    if (column >= WIDTH)
        return {0, 0};
    const unsigned line = index / SIDE;
    const unsigned fx = line % SIDE;
    const unsigned plane = line / SIDE;
    return static_cast<const float2 *>(data)[fx + SIDE * (column + WIDTH * plane)];
}

// Spectrum and mask share (fy, fx) order. Reuse the mask in every plane.
__device__ float2 load_masked(float2 *spectrum, size_t offset, void *data, void *) {
    const unsigned index = offset;
    const auto m = static_cast<const float2 *>(data)[index % (SIDE * SIDE)];
    const auto x = spectrum[index];
    return {x.x * m.x - x.y * m.y, x.x * m.y + x.y * m.x};
}

// A load-only binding fails during HIP graph capture on ROCm 7.2.
__device__ void store_result(float2 *output, size_t offset, float2 value, void *, void *) {
    output[offset] = value;
}

// The second inverse axis consumes the complex stack. The transposed
// spectrum is now free for one real intensity per point. Scale before
// squaring to match the range of the ordinary electric-field calculation.
__device__ float2 load_value(float2 *input, size_t offset, void *, void *) {
    return input[offset];
}

__device__ void store_intensity(float2 *, size_t offset, float2 z, void *data, void *) {
    const float scale = 1.0f / (float(SIDE) * float(SIDE));
    const float re = z.x * scale, im = z.y * scale;
    static_cast<float *>(data)[offset] = re * re + im * im;
}

struct Callbacks {
    decltype(&load_padded) forward;
    decltype(&load_masked) backward;
    decltype(&store_result) store;
    decltype(&load_value) load;
    decltype(&store_intensity) intensity;
};

extern "C" __device__ Callbacks pyramid_callbacks = {
    load_padded, load_masked, store_result, load_value, store_intensity
};
