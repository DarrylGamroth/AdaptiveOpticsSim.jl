// Each first inverse output (y, fx, k) owns one distinct (fx, y, k)
// in the consumed packed-input buffer. The source spectrum stays disjoint.
__device__ void store_transposed(float2 *, size_t offset, float2 z, void *data, void *) {
    const unsigned index = offset;
    const unsigned y = index % SIDE;
    const unsigned line = index / SIDE;
    const unsigned fx = line % SIDE;
    const unsigned plane = line / SIDE;
    static_cast<float2 *>(data)[fx + SIDE * (y + SIDE * plane)] = z;
}

__device__ float2 load_value(float2 *input, size_t offset, void *, void *) {
    return input[offset];
}

// The previous spectrum buffer is free by the final inverse transform.
// Normalize before squaring. Each plane has its own real output.
__device__ void store_intensity(float2 *, size_t offset, float2 z, void *data, void *) {
    const float scale = 1.0f / (float(SIDE) * float(SIDE));
    const float re = z.x * scale, im = z.y * scale;
    static_cast<float *>(data)[offset] = re * re + im * im;
}

struct Stores {
    decltype(&store_transposed) transpose;
    decltype(&load_value) load;
    decltype(&store_intensity) intensity;
};

extern "C" __device__ Stores stores = {store_transposed, load_value, store_intensity};
