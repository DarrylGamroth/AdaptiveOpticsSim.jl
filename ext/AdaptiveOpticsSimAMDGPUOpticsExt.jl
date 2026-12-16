module AdaptiveOpticsSimAMDGPUOpticsExt

import AdaptiveOpticsSim
import AdaptiveOpticsSim: Backends
import AMDGPU
import Proper
import YAML

# YAML brings in additional String conversions. In AMDGPU 2.13.1 those
# invalidate the memory pool preference reader and its optical callers.
# Cache the host calls with both method tables present. No HIP work runs here.
if Base.generating_output()
    let train = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
        field = Base.promote_op(AMDGPU.ROCMatrix{ComplexF32}, UndefInitializer, Int, Int)
        context = Base.promote_op(Proper.RunContext, Type{field})
        wavefront = Base.promote_op(Proper.WaveFront, field, Float64, Float64, Float64, Float64)
        plane = Base.promote_op(AMDGPU.ROCMatrix{Float32}, UndefInitializer, Int, Int)
        if all(isconcretetype, (field, context, wavefront, plane))
            # Compile the reusable entrance, surfaces and readout independently
            # of the number, names and order of elements in a prescription.
            precompile(Proper._begin_entrance!, (wavefront, Float64, Float64, Float64,
                plane, plane, Nothing, Tuple{plane,plane}))
            for key in (:radius_m, :focal_length_m, :distance_m, :offset_m)
                step = NamedTuple{(:op, :name, key),Tuple{Symbol,String,Float64}}
                precompile(train._train_optic!, (wavefront, step, Nothing, context))
            end
            precompile(train._finish_optical_train!, (wavefront, plane, Val{:intensity}))

            target = Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend,Int}
            precompile(train._prepare_train_multiplier, (field, target, Matrix{ComplexF32}))
            precompile(train._prepare_train_propagations!, (wavefront,
                Proper.WaveFrontGeometry{Float64}, Float64, context, Val{:axes}))
        end
    end
end

end
