// Valid replacement functions for the rocFFT host table lifetime test.
#include <hip/hip_runtime.h>

__device__ float2 identity_load(float2 *x, size_t i, void *, void *) {
    return x[i];
}

__device__ void negate_store(float2 *x, size_t i, float2 value, void *, void *) {
    x[i] = {-value.x, -value.y};
}

__device__ auto identity_pointer = &identity_load;
__device__ auto negate_pointer = &negate_store;

extern "C" hipError_t probe_callbacks(void **load, void **store) {
    auto status = hipMemcpyFromSymbol(load, HIP_SYMBOL(identity_pointer), sizeof(*load));
    if (status != hipSuccess)
        return status;
    return hipMemcpyFromSymbol(store, HIP_SYMBOL(negate_pointer), sizeof(*store));
}
