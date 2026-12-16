// Idle HIP peer. Retain either memory or streams between commands.
#include <hip/hip_runtime.h>
#include <iostream>
#include <vector>
#include <unistd.h>

void check(hipError_t e) {
    if (e != hipSuccess) {
        std::cerr << hipGetErrorString(e) << std::endl;
        std::exit(1);
    }
}

__global__ void touch(float *x) {
    x[threadIdx.x] = 1.f;
}

int main() {
    check(hipInit(0));
    std::cout << "PID " << getpid() << std::endl;
    float *small = nullptr;
    void *buffer = nullptr;
    std::vector<hipStream_t> streams;
    std::string op;
    while ((std::cout << "READY" << std::endl) && std::cin >> op) {
        if (op == "exit") break;
        unsigned n;
        std::cin >> n;
        if (op == "mib") {
            if (buffer) check(hipFree(buffer));
            buffer = nullptr;
            if (n) {
                const size_t bytes = size_t(n) << 20;
                check(hipMalloc(&buffer, bytes));
                check(hipMemset(buffer, 7, bytes));
            }
        } else if (op == "streams") {
            if (!small) check(hipMalloc(&small, 4096));
            while (streams.size() < n) {
                hipStream_t s;
                check(hipStreamCreateWithFlags(&s, hipStreamNonBlocking));
                streams.push_back(s);
                touch<<<1, 256, 0, s>>>(small);
                check(hipStreamSynchronize(s));
            }
        } else return 2;
        check(hipDeviceSynchronize());
    }
    for (auto s : streams) check(hipStreamDestroy(s));
    if (small) check(hipFree(small));
    if (buffer) check(hipFree(buffer));
}
