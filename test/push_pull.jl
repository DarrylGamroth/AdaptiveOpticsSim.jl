module PushPullTests

import AdaptiveOpticsCalibration as AOC
import AdaptiveOpticsSim as AOS
using AdaptiveOpticsSim.Optics: Telescope, PupilFunction, DeformableMirror,
    n_actuators, opd_map
using AdaptiveOpticsSim.WavefrontSensors: WFSMeasurement, measurement_storage
using AdaptiveOpticsSim.Calibration: interaction_matrix, modal_basis, push_pull_observations
using Test

const PB = AOC.ProbeBases
const IM = AOC.InteractionMatrices

# CPU SPECULA 4376e0ebc6867d0c7f0432d44d37b8ba714300aa. ImCalibrator took
# the same 64 flattened OPD samples as ordered vectors for the two zonal
# pairs at ±0.25 and ±0.125 without bias. The derivative matched exactly.
# Intmat.generate_rec(cut_modes=0) agreed to 5.51e-18 relative Frobenius
# error. Hadamard and biased cases use the independent unit response.
@testset "Signed AOS observations and AOC derivatives ($T)" for T in (Float32, Float64)
    tel = Telescope(; resolution=8, diameter=8.0, central_obstruction=0.0, T)
    dm = DeformableMirror(tel; n_act=2, influence_width=0.4, T)
    pupil = PupilFunction(tel; T)
    basis = modal_basis(dm, tel; n_modes=2)
    buffer = fill(T(-2), 64)
    measurement = WFSMeasurement(buffer; units=:metre, kind=:phase)
    measure! = (m, p) -> copyto!(measurement_storage(m), vec(opd_map(p)))
    biased! = (m, p) -> (measurement_storage(m) .= vec(opd_map(p)) .+ T(0.125))
    unit = interaction_matrix(measure!, dm, measurement, pupil, basis.M2C)
    quarter = interaction_matrix(measure!, dm, measurement, pupil, basis.M2C;
        amplitude=0.25)
    @test quarter.matrix ≈ T(0.25) .* unit.matrix
    @test any(!iszero, unit.matrix)
    @test !applicable(IM.interaction_matrix, quarter)
    @test !applicable(AOC.Reconstructors.SVDReconstructorInputs, quarter)

    for (method, rows) in ((PB.ZonalPushPull, 4), (PB.HadamardPushPull, 8))
        amplitudes = [0.25, 0.125]
        obs = push_pull_observations(biased!, dm, measurement, pupil,
            method(amplitudes), basis)
        fill!(amplitudes, NaN)
        @test obs.units === :metre
        @test obs.metadata.kind === :phase
        @test size(obs.responses) == (rows, 64)
        @test eltype(obs.responses) === T
        @test all(==(T(-2)), buffer)
        @test all(iszero, opd_map(pupil))
        @test all(iszero, dm.state.coefs)
        if method === PB.ZonalPushPull
            @test obs.responses[1, :] ≈ T(0.125) .+ quarter.matrix[:, 1]
            @test obs.responses[2, :] ≈ T(0.125) .- quarter.matrix[:, 1]
        end
        result = interaction_matrix(obs)
        @test result.status === IM.StructuredValid
        @test IM.interaction_matrix(result) ≈ unit.matrix rtol=32eps(T)
        obs.responses[1, 1] = T(NaN)
        @test interaction_matrix(obs).status === IM.StructuredNonFiniteResponse
    end

    # With no modal basis, coordinates are native mirror coefficients.
    direct = push_pull_observations(measure!, dm, measurement, pupil,
        PB.ZonalPushPull(fill(T(0.25), n_actuators(dm))))
    @test IM.interaction_matrix(interaction_matrix(direct)) ≈
        interaction_matrix(measure!, dm, measurement, pupil).matrix
    @test_throws AOS.DimensionMismatchError push_pull_observations(
        measure!, dm, measurement, pupil, PB.ZonalPushPull(T[1]), basis)
    @test_throws ArgumentError push_pull_observations(
        measure!, dm, measurement, pupil, PB.ZonalPushPull(T[0, 1]), basis)
    @test_throws AOS.DimensionMismatchError push_pull_observations(
        measure!, dm, measurement, pupil, PB.ZonalPushPull(T[1]))
    other = T === Float32 ? Float64 : Float32
    mismatched = WFSMeasurement(zeros(other, 64); units=:metre, kind=:phase)
    @test_throws AOS.InvalidConfiguration push_pull_observations(
        (m, p) -> error("must reject before first exposure"), dm, mismatched, pupil,
        PB.ZonalPushPull(T[1, 1]), basis)
    @test_throws ErrorException push_pull_observations(
        (m, p) -> error("failed exposure"), dm, measurement, pupil,
        PB.ZonalPushPull(T[1, 1]), basis)
    @test all(==(T(-2)), buffer)
    @test all(iszero, opd_map(pupil))
    @test all(iszero, dm.state.coefs)
end

end
