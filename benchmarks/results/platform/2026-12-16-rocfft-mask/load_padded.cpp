// The first transform only visits nonzero pupil columns. Supply the second
// transform's transposed input directly from those packed columns.
#include <hip/hip_runtime.h>
#include <cstdint>

template <class Complex>
struct PackedColumns {
    const Complex *values;
    uint32_t side;
    uint32_t width;
};

template <class Complex>
__device__ Complex load_padded(Complex *, size_t offset, void *data, void *) {
    const auto &p = *static_cast<const PackedColumns<Complex> *>(data);
    const auto index = static_cast<uint32_t>(offset);
    // The target is (y, fx, plane). Left padding wraps to an unsigned
    // index outside [0, width), so neither side reads a padding element.
    const auto y = index % p.side;
    const auto column = y - (p.side - p.width) / 2;
    if (column >= p.width)
        return Complex{0, 0};
    const auto line = index / p.side;
    const auto fx = line % p.side;
    const auto plane = line / p.side;
    return p.values[fx + p.side * (column + p.width * plane)];
}

__device__ auto padded32 = &load_padded<float2>;
__device__ auto padded64 = &load_padded<double2>;

extern "C" hipError_t padding_callback(void **load, size_t bytes) {
    if (bytes == sizeof(float2))
        return hipMemcpyFromSymbol(load, HIP_SYMBOL(padded32), sizeof(*load));
    if (bytes == sizeof(double2))
        return hipMemcpyFromSymbol(load, HIP_SYMBOL(padded64), sizeof(*load));
    return hipErrorInvalidValue;
}
