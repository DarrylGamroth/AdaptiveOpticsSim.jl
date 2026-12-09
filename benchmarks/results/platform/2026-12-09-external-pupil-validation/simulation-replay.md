# SPIDERS external-pupil replay

The replay loads `spiders/simulation/configuration-proper.yaml` and its `definition-proper.yaml` from `adaptive-optics-simulations` at `321af0da7231597ce1a279a67e7607f76213a5e4`. The instrument compiler reads the authored source graph, generated optical graphs, measured DM influence functions, sampled masks, and detector settings. The application inputs under `spiders/instrument.yaml`, `spiders/simulation`, and `spiders/optics/generated` matched that revision. The replay uses the 102 × 102 entrance pupil and the 128 × 128 physical DM OPD, monochromatic 1.55 µm propagation on the 1024 × 1024 grid, transmitted fringed and unfringed SCC paths, and reflected LLOWFS. The camera grids are 221 × 221 at 15 µm for SCC and 256 × 320 at 30 µm for LLOWFS. Each 10 ms held-pupil sample covers a full noiseless InGaAs exposure. [Instrument regression test](../../../../test/spiders_external_pupil.jl)

The three optical paths share 20 optical operations through the Lyot plane, including the DM at operation 9. The replay varies native DM commands at indices 100 and 200 while retaining the authored facility-AO source and pupil registration. In sample 3, LLOWFS receives the previous sample's DM OPD. The execution graph and step counters require shared, shared, independent, and shared propagation, in that order. Both GPU runs require a captured propagation graph with four nodes and a captured detector response for each camera. An independent step runs only LLOWFS and the active chopped SCC phase. The shared steps publish all three pixel-integration products.

The CPU reference independently prepares and explicitly steps each path using the same physical inputs. An explicit calculation converts its optical pixel flux through the declared photon-rate scale, Float32 response input, quantum efficiency, and exposure time. Each run compares 11 relative pixel-flux products and eight emitted detector frames against that reference. It also checks output order, sample and exposure sequence, timing, shape, sampling, schema, and the two SCC chopper phases. Image error is ‖replay − CPU‖₂ / ‖CPU‖₂. Total error uses Float64 pixel sums and the reference total as denominator.

The fitted SPIDERS definition uses `compiled_optical_paths_f32` for the SCC paths and dispatches to independent propagation. The replay's four samples establish software numerical agreement for the alternate monochromatic prescription and injected mismatch at the AOS application boundary.

## Numerical agreement

The candidate starts from AOS `08234fda4a8ec1a877ab064fa3cef2be32c2d6c7`. The runtime diff for `ext/proper_shared_prefix.jl`, `src/algorithm_graphs/execution.jl`, and `src/algorithm_graphs/external_pupil.jl` had SHA-256 `27b524468a8241e0860f638db870488c6e4655e519b320c0c456a5d349ddf998`. Each entry below is the maximum across all products of the listed type.

| Backend | Product | Comparisons | Relative image difference | Relative pixel-sum difference |
| --- | --- | ---: | ---: | ---: |
| CPU | Optical pixel flux | 11 | 0 | 0 |
| CPU | Detector electrons | 8 | 6.79 × 10⁻⁸ | 4.96 × 10⁻⁸ |
| CUDA | Optical pixel flux | 11 | 3.42 × 10⁻⁶ | 2.69 × 10⁻⁶ |
| CUDA | Detector electrons | 8 | 3.36 × 10⁻⁶ | 2.64 × 10⁻⁶ |
| AMDGPU | Optical pixel flux | 11 | 2.36 × 10⁻⁶ | 5.83 × 10⁻⁷ |
| AMDGPU | Detector electrons | 8 | 2.36 × 10⁻⁶ | 6.26 × 10⁻⁷ |

CPU, CUDA, and AMDGPU each advanced the shared graph three times. Their independent LLOWFS, fringed SCC, and unfringed SCC graphs advanced once, once, and zero times respectively during the deliberately mismatched sample.

## Reproduce

Run from the AdaptiveOpticsSim checkout. The primary Julia project uses the candidate AOS source and the selected backend. The stacked project supplies PipeWireAORTC 0.7.44, AdaptiveOpticsSimPipeWireHIL 0.5.14, and YAML. The replay uses read-only access to the instrument repository and prepares the graphs in-process, outside PipeWire transport.

```bash
export JULIA_NUM_THREADS=1
export JULIA_LOAD_PATH="@:$instrument_project:@stdlib"
replay=test/spiders_external_pupil.jl
julia --startup-file=no --project="$cpu_project" "$replay" cpu "$simulations_checkout"
julia --startup-file=no --project="$cuda_project" "$replay" cuda "$simulations_checkout"
HSA_OVERRIDE_GFX_VERSION=10.3.0 LD_LIBRARY_PATH=/opt/rocm/lib \
  julia --startup-file=no --project="$amdgpu_project" "$replay" amdgpu "$simulations_checkout"
```

The local runs use Julia 1.13.4 and one Julia, BLAS, and FFT-provider thread. CPU and AMDGPU 2.9.2 use published Proper 0.4.4. CUDA 6.6.0 uses Proper source revision `751164245c157f74d0d8170c16d549e05acc62d4` for cuFFT compatibility.

Pass `trace` as the third argument under the corresponding GPU profiler. The replay verifies all four samples, then runs two warmups and four traced submissions on the same plant with the last pupil and staged DM. Each `spiders_matched` range surrounds one `step_external_pupil!` call, including detector response and a callback that counts frames. The trace emits each SCC phase twice and four LLOWFS frames.

The subsequent synchronization study traces individual waits in these frames and identifies their source in the graph, exposure, or GPU memory owner. [SPIDERS frame synchronization](spiders-waits.md)

The unprofiled follow-up measures warmed frame service time for the same replay on CUDA and AMDGPU, including a standalone AMDGPU control. [SPIDERS frame timing](spiders-frame-timing.md)
