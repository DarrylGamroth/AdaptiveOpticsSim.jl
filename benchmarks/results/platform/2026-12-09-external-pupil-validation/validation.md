# External pupil validation results

The CPU and GPU tests covered host pupil conversion, blocked OPD, validation of every active observation and chopped phase before integration, and unchanged admission and exposure state after preflight rejected a contiguous sample. They also exercised optical graph writes through declared and hidden bindings, sampling accessors that throw or overwrite intensity, and callback writes before a trailing partial exposure, across observations, and between chopped phases. CUDA and AMDGPU checked writes from the current stream and from an unrelated delayed stream. [Shared execution fixture](../../../../test/external_exposure_execution_fixture.jl)

The baseline CPU callback regression reproduced two defects. A callback could drive a later detector response beyond Float32 range without rejecting the sample, and it could invalidate the intensity for a trailing partial interval after an exposure had emitted. The tests also checked which exposures and sample state had advanced.

The candidate was compared against `fffab9086b581fcfb83c4adba4e8118426c92c44`. The combined diff for `src/algorithm_graphs/external_pupil.jl` and `ext/AdaptiveOpticsSimProperExt.jl` had SHA-256 `bda806b3ab188d9c7dccfa7cb1928d625b853f61ec925944c3c3894950980525`. [Trace report and platform details](README.md)

## Local checks

CPU passed 177 focused execution assertions and 762 affected Proper assertions on the final candidate. CUDA and AMDGPU each passed 249 execution assertions and 325 optical assertions. CUDA passed 76 prepared exposure helper assertions. AMDGPU passed eight direct integration assertions. The full CPU Proper suite passed 5,786 assertions across 60 testsets on the preceding candidate.

The maintained CPU selector `julia --project=<test-environment> test/runtests.jl algorithm-graphs` passed 1,671 assertions on the final candidate, including 136 external-pupil checks. [CPU regression tests](../../../../test/testsets/external_pupil_validation.jl)

## Optical propagation

The real optical fixture propagated a 16 × 16 pupil through a lossless lens and onto a 32 × 32 focal-plane grid. It exercised monochromatic and two-channel optical trains, time-weighted exposures, and a noiseless detector response. Each configuration compared five CPU and GPU frames. In the scalar case, unitary propagation preserves the summed squared pupil amplitude. The optical exposure is its time-weighted mean. For the detector, the expected total is the same pupil power integrated over the exposure and multiplied by the photon-rate scale and quantum efficiency. [Optical fixture](../../../../test/external_pupil_optics_fixture.jl)

CUDA.jl 6.6.0 required Proper.jl commit `751164245c157f74d0d8170c16d549e05acc62d4` for the cuFFT 6.6.0 plan type. Published Proper 0.4.4 failed to load its CUDA extension with that cuFFT release. CPU and AMDGPU used published Proper 0.4.4. [CUDA optical selector](../../../../test/cuda_external_pupil.jl) · [AMDGPU optical selector](../../../../test/amdgpu_external_pupil.jl)

Each entry is the maximum across the five frames in that configuration. Image differences use ‖GPU − CPU‖₂ / ‖CPU‖₂. Totals use Float64 pixel sums. Relative total differences use the CPU total as the denominator, and analytical errors use the predicted total. The scalar lossless train provides the analytical flux check.

| Backend | Train | Product | Relative image difference | Relative total difference | Analytical total error, CPU / GPU |
| --- | --- | --- | ---: | ---: | ---: |
| CUDA | Scalar | Intensity | 4.19 × 10⁻¹⁶ | 3.29 × 10⁻¹⁶ | 3.62 × 10⁻¹⁶ / 1.97 × 10⁻¹⁶ |
| CUDA | Scalar | Detector frame | 0 | 0 | 4.71 × 10⁻⁸ / 4.71 × 10⁻⁸ |
| CUDA | Two-channel | Intensity | 3.25 × 10⁻¹⁶ | 2.01 × 10⁻¹⁶ | — |
| CUDA | Two-channel | Detector frame | 0 | 0 | — |
| AMDGPU | Scalar | Intensity | 3.23 × 10⁻¹⁶ | 2.02 × 10⁻¹⁶ | 3.62 × 10⁻¹⁶ / 3.62 × 10⁻¹⁶ |
| AMDGPU | Scalar | Detector frame | 0 | 0 | 4.71 × 10⁻⁸ / 4.71 × 10⁻⁸ |
| AMDGPU | Two-channel | Intensity | 3.85 × 10⁻¹⁶ | 3.79 × 10⁻¹⁶ | — |
| AMDGPU | Two-channel | Detector frame | 0 | 0 | — |

## Detector and coordinated-step allocation follow-up

The additional coordinated case shares the lens and propagation between two captured GPU branches. The branches then multiply field amplitude by 1 and 0.5. Both CPU paths propagate independently at unit transmission, so the second GPU branch is compared against one quarter of the CPU intensity or detector counts. The test checks that each public step used the coordinated graph. It also checks generation changes, masked nonfinite pupil OPDs, exposure boundaries, image pixels, and Float64 pixel sums. [Optical test](../../../../test/external_pupil_optics_fixture.jl)

Each backend produced five frames per train and product. Across the scalar, two-channel, and coordinated trains, all 15 noiseless Float32 detector frames on each GPU matched the CPU reference at every pixel and in total counts. The largest relative difference from the analytical count for the scalar and coordinated trains was 4.71 × 10⁻⁸. For Float64 optical intensity across all three trains, the largest relative image difference was 4.19 × 10⁻¹⁶ on CUDA and 3.85 × 10⁻¹⁶ on AMDGPU. The corresponding maximum relative total-flux differences were 3.29 × 10⁻¹⁶ and 3.79 × 10⁻¹⁶. Baseline and candidate gave the same measured errors.

## Independent fallback when correction screens differ

Two captured branches received the same 16 × 16 Float32 pupil and separate 17 × 17 OPD correction screens. Equal screens allowed shared propagation. Unequal screens made each branch propagate independently. The comparison revision was `ee19edb9`. Four warmed steps in each mode included two completed exposures and two partial exposures per branch.

| Transfers per step | Equal screens, before → after | Unequal screens, before → after |
| --- | ---: | ---: |
| CUDA, 1 KiB host-to-device transfers | 4 → 4 | 8 → 4 |
| AMDGPU, `hipMemcpyWithStream` calls | 6 → 6 | 10 → 6 |

With changing amplitude and pupil OPD, all eight emitted images per GPU agreed with two independently propagated CPU branches. Maximum relative errors in image and total flux were 4.58 × 10⁻⁷ and 5.66 × 10⁻⁷ on CUDA, and 2.60 × 10⁻⁷ and 1.25 × 10⁻⁷ on AMDGPU. The CPU regression also checks the current pupil in the inactive chopped branch across a transition to independent propagation and back. [CPU regression](../../../../test/proper/shared_prefix.jl)

After 64 warmup steps per mode, the final 2,000-step runs measured zero host and device bytes in both modes on CUDA 6.6.0 and registered AMDGPU 2.9.2. A second AMDGPU process reproduced those results. A preceding AMDGPU fallback run recorded 112 host bytes over 2,000 steps, consistent with the previously measured periodic dependency refresh. [Allocation measurements](README.md#detector-and-coordinated-step-allocation-follow-up)

## Matched-branch submission

The coordinator stages the same pupil for each branch, compares the branch correction screens and submits the shared optics if they match. Starting from `08234fda`, the matched submission reuses that comparison. A later direct submission checks both pupil planes and every shared correction input again. The test changes one branch's amplitude immediately after a match, submits the graph directly, and checks failure, reset, and the next step. It also checks that a pending direct ticket holds the graph until completion. [GPU regression](../../../../test/external_pupil_optics_fixture.jl) · [CPU failure and reset tests](../../../../test/proper/shared_prefix.jl)

In the two-branch trace, every matched step went from four equality kernels to one on each GPU. Each also saved one host wait (`cuEventSynchronize` or `hipStreamSynchronize`). Each mismatched step kept one equality kernel and its original wait count. These are comparisons between corresponding partial or complete exposures across four public steps per mode. [Two-branch driver](matched_prefix.jl)

On the 1024 × 1024 monochromatic SPIDERS simulation, each of three optical branches binds a physical DM screen. The first screen is compared with each of the other two. Equality kernels went from eight to two on both GPUs. Across all four traced frames, including the detectors, CUDA host waits went from 18 to 17 and AMDGPU host waits from 37 to 36. All 19 recorded image-error and pixel-sum comparisons per GPU were identical before and after the change. [Per-step native counts](matched-prefix-counts.csv) · [SPIDERS optical and detector comparisons](simulation-replay.md)

The unprofiled replay varied both pupil planes and alternated matched and mismatched corrections over eight emitted Float32 images per GPU. Relative image and total-flux differences from independent CPU propagation were at most 4.58 × 10⁻⁷ and 5.66 × 10⁻⁷ on CUDA, and 2.60 × 10⁻⁷ and 1.25 × 10⁻⁷ on AMDGPU, the same as the baseline. Separate 2,000-step runs in each mode included 1,000 partial exposures and 1,000 emissions after 64 warmup samples. Both modes recorded zero host bytes, zero device allocations and zero device bytes on CUDA 6.6.0 and stock AMDGPU 2.9.2. The benchmark specializes its forwarding function on the callback type so its own argument boxing is excluded from the measurement.

The CPU shared-prefix and graph selectors passed 2,050 assertions. The external-pupil optical selectors exercised both stream and captured submission on each GPU, including the directly mutated pupil, pending ticket and reset. CUDA passed 779 assertions. AMDGPU passed 787 in the optical selector and 46 in the runtime-OPD selector.

To reproduce the allocation runs, use the coordinated GPU environments in the [platform report](README.md#reproduction) and run `matched_prefix.jl cuda allocations` or `matched_prefix.jl amdgpu allocations`. For the traces, use the same profiler commands with `matched_prefix.jl <backend> trace`. Use the candidate's driver for both package revisions, direct CUDA output to `trace-<revision>-cuda/external-pupil`, and direct ROCprofiler output to `trace-<revision>-amd`. The instrument runs use directories beginning with `spiders-` and the [SPIDERS replay command](simulation-replay.md#reproduce). Summarize the marked steps with `python3 matched_prefix_counts.py <output-directory> <two-branch|spiders> baseline final`.
