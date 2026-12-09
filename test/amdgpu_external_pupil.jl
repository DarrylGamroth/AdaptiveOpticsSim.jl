# Explicit optional selector: julia --project=<AMDGPU/Proper environment> test/amdgpu_external_pupil.jl
using Test, AdaptiveOpticsSim, Proper, AMDGPU
using AdaptiveOpticsSim.AlgorithmGraphs
import AdaptiveOpticsSim.Backends

AMDGPU.allowscalar(false)
const TARGET = Backends.AcceleratorComputeDevice(Backends.AMDGPUBackend(),1)
@test Backends.compute_device_is_available(Backends.compute_device_availability(TARGET))

include("external_pupil_optics_fixture.jl")
test_external_pupil_optics(TARGET)

@testset "AMDGPU intensity validation precedes exposure mutation" begin
    exposure=IntensityExposure((4,4),ModelDuration(4);target=TARGET)
    products=Matrix{Float64}[]
    emit=(image,args...)->push!(products,Array(image))
    a=AMDGPU.ROCArray(fill(1.0,4,4))
    integrate_intensity!(emit,exposure,a,ModelTimestamp(0),ModelDuration(2))
    fill!(a,3)
    integrate_intensity!(emit,exposure,a,ModelTimestamp(2),ModelDuration(2))
    @test only(products)==fill(2.0,4,4)
    for value in (-1.0,NaN,Inf)
        fill!(a,value)
        @test_throws AlgorithmGraphError integrate_intensity!(emit,exposure,a,ModelTimestamp(4),ModelDuration(2))
        @test exposure.next_ns==4 && exposure.covered_ns==0 && exposure.sequence==1
    end
    @test_throws AlgorithmGraphError integrate_intensity!(emit,exposure,zeros(4,4),ModelTimestamp(4),ModelDuration(2))
end
@test !any(p.name=="CUDA" for p in keys(Base.loaded_modules))
