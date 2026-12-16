// rocFFT interleaved complex load callback. The same 2-D mask applies to
// each contiguous plane, stored in the spectrum's own axis order.
#include <hip/hip_runtime.h>

template <class Complex>
struct Mask {
    const Complex *values;
    size_t area;
};

template <class Complex>
__device__ Complex load_mask(Complex *input, size_t offset, void *data, void *) {
    const auto &mask = *static_cast<const Mask<Complex> *>(data);
    const auto x = input[offset];
    const auto m = mask.values[offset % mask.area];
    return Complex{x.x * m.x - x.y * m.y, x.x * m.y + x.y * m.x};
}

// Supply the identity store explicitly. A load-only execution failed
// during HIP graph capture on ROCm 7.2.1.
template <class Complex>
__device__ void store_result(Complex *output, size_t offset, Complex value, void *, void *) {
    output[offset] = value;
}

__device__ auto load32 = &load_mask<float2>;
__device__ auto load64 = &load_mask<double2>;
__device__ auto store32 = &store_result<float2>;
__device__ auto store64 = &store_result<double2>;

// rocFFT takes device function addresses, not host launch stubs.
extern "C" hipError_t mask_callbacks(void **load, void **store, size_t bytes) {
    if (bytes != sizeof(float2) && bytes != sizeof(double2))
        return hipErrorInvalidValue;
    const bool single = bytes == sizeof(float2);
    auto status = single ? hipMemcpyFromSymbol(load, HIP_SYMBOL(load32), sizeof(*load))
                         : hipMemcpyFromSymbol(load, HIP_SYMBOL(load64), sizeof(*load));
    if (status != hipSuccess)
        return status;
    return single ? hipMemcpyFromSymbol(store, HIP_SYMBOL(store32), sizeof(*store))
                  : hipMemcpyFromSymbol(store, HIP_SYMBOL(store64), sizeof(*store));
}
