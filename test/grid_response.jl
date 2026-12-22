module GridResponseTests

using Test, LinearAlgebra, Random
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
const W = S.WavefrontSensors

function exercise(storage)
    @testset "Masked sensor response $T" for T in (Float32, Float64)
        rng = MersenneTwister(183)
        factors = ntuple(k -> (randn(rng, T, 4, 3, k), randn(rng, T, 5, 2, k)), 2)
        sites = [5, 2, 3, 1]
        weights = rand(rng, T, 4, 5, 2)
        weights[1, :, 1] .= 0
        host = vcat(map(factors) do (l, r)
            sum(kron(Float64.(r[:, :, k]), Float64.(l[:, :, k])) for k in axes(l, 3))
        end...)
        dense = vec(weights) .* host[:, sites]
        a = W.prepare_grid_response(factors, sites, storage(weights))
        @test size(a) == size(dense)
        command = randn(rng, T, 4)
        data = randn(rng, T, 40)
        x, y = storage(command), storage(data)
        output, gradient = similar(y), similar(x)
        fill!(output, T(NaN))
        fill!(gradient, T(NaN))
        mul!(output, a, x)
        mul!(gradient, a', y)
        tol = T === Float32 ? 5e-6 : 1e-12
        @test Array(output) ≈ dense * command rtol=tol
        @test Array(gradient) ≈ dense' * data rtol=tol
        @test dot(Array(output), data) ≈ dot(command, Array(gradient)) rtol=tol
        @test_throws S.DimensionMismatchError mul!(x, a, y)
        @test_throws S.InvalidConfiguration mul!(y, a, view(y, 1:4))
        @test_throws S.InvalidConfiguration mul!(a.weights, a, x)
        @test_throws S.InvalidConfiguration W.prepare_grid_response(factors, [1,1], storage(weights))
        @test_throws S.InvalidConfiguration W.prepare_grid_response(factors, [7], storage(weights))
        @test_throws S.InvalidConfiguration W.prepare_grid_response(factors, sites, storage(-weights))
        @test_throws S.DimensionMismatchError W.prepare_grid_response(factors, sites,
            storage(ones(T, 4, 4, 2)))
        damping = T(0.25)
        p = C.prepare(C.Reconstructors.IterativeFit(; rtol=T(tol), damping,
            max_iterations=30), (a, y))
        result = C.allocate_result(p)
        work = C.allocate_workspace(p)
        C.process!(result, work, p, y)
        reference = [dense; damping * I(4)] \ [data; zeros(4)]
        @test Array(result.commands) ≈ reference rtol=10tol
        @test result.relative_residual <= tol
        failed = C.prepare(C.Reconstructors.IterativeFit(; rtol=T(tol), damping,
            max_iterations=1), (a, y))
        previous = Array(result.commands)
        @test_throws ArgumentError C.process!(result, work, failed, y)
        @test Array(result.commands) == previous
        fill!(y, T(NaN))
        @test_throws ArgumentError C.process!(result, work, p, y)
        @test Array(result.commands) == previous
        fill!(y, zero(T))
        C.process!(result, work, p, y)
        @test iszero(Array(result.commands)) && iszero(result.iterations)
    end
end

function differences(frame, windows)
    a, b = windows
    return vcat(vec(frame[a,a] - frame[b,a] + frame[a,b] - frame[b,b]),
        vec(frame[a,a] + frame[b,a] - frame[a,b] - frame[b,b]))
end

function optical()
    @testset "Physical Pyramid derivative" begin
        n = 16
        tel = Telescope(; resolution=n, diameter=4, T=Float64)
        set_pupil!(tel, trues(n,n))
        amplitude = (collect(range(0.4, 1; length=n)), collect(range(0.9, 0.5; length=n)))
        set_pupil_reflectivity!(tel, (amplitude[1] * amplitude[2]').^2)
        pupil = PupilFunction(tel)
        src = Source(; band=:custom, wavelength=760e-9, photon_irradiance=5.0)
        sensor = PyramidWFS(tel; pupil_samples=8, modulation=1.25, modulation_points=8,
            n_pix_separation=8, n_pix_edge=4)
        front = PyramidOpticalFrontEnd(sensor, src)
        rate = photon_rate_map(front, pupil)
        prepared = prepare_wfs_optics(front, pupil, rate)
        rng = MersenneTwister(42)
        basis = (randn(rng, n, 4), randn(rng, n, 3))
        sites = [8, 1, 11, 3]
        windows = (5:12, 21:28)
        model = W.pyramid_response_factors(prepared, basis, amplitude, windows;
            rank=16, command_unit_m=1e-9)
        a = W.prepare_grid_response(model.channels, sites, ones(8,8,2))
        @test all(iszero, model.discarded)
        dense = zeros(128, length(sites))
        for (k, site) in enumerate(sites)
            i, j = Tuple(CartesianIndices((4, 3))[site])
            frames = map((0.01, -0.01)) do step
                pupil.opd .= (step * 1e-9) .* (basis[1][:,i] * basis[2][:,j]')
                form_wfs_optical_products!(rate, pupil, prepared)
                differences(rate.values, windows)
            end
            expected = (frames[1] - frames[2]) ./ 0.02
            dense[:, k] .= expected
            actual = fill(NaN, 128)
            mul!(actual, a, Float64.(sites .== sites[k]))
            @test actual ≈ expected rtol=1e-6
        end
        # Drive both feedback loops with nonlinear exposures. Only the dense
        # reference uses the independent two-sided optical probe derivatives.
        damping = 1e-4
        plan = C.prepare(C.Reconstructors.IterativeFit(; rtol=1e-10, damping,
            max_iterations=16), (a, Float64[]))
        fit, work = C.allocate_result(plan), C.allocate_workspace(plan)
        function observe(command)
            grid = zeros(4, 3)
            grid[sites] .= command
            pupil.opd .= 1e-9 .* (basis[1] * grid * basis[2]')
            form_wfs_optical_products!(rate, pupil, prepared)
            return differences(rate.values, windows)
        end
        flat = observe(zeros(4))
        disturbance = [2.5, -1.25, 0.5, 3.0]
        reference = zeros(4)
        estimate = zeros(4)
        for _ in 1:12
            b = observe(disturbance - reference) - flat
            reference .+= 0.4 .* ([dense; damping * I(4)] \ [b; zeros(4)])
            C.process!(fit, work, plan, observe(disturbance - estimate) - flat)
            estimate .+= 0.4 .* fit.commands
            @test estimate ≈ reference rtol=1e-6
        end
        @test norm(disturbance - estimate) < 0.01 * norm(disturbance)
        @test_throws S.InvalidConfiguration W.pyramid_response_factors(prepared,
            basis, amplitude, (1:8, 8:15); rank=1, command_unit_m=1e-9)
    end
end
end
