# Plane-to-plane propagation is translation and rotation invariant. Both arrays
# stay in the same centered cell convention, even for an inter-sample origin.
struct ProperPlaneTransfer{P}
    propagation::P
end

function Optics.propagate!(out::Optics.ElectricField, field::Optics.ElectricField,
        model::ProperPlaneTransfer)
    Proper.propagate!(out.values, model.propagation, field.values; centered=true)
    Backends.synchronize_backend!(Backends.execution_style(out.values))
    return out
end

"""
    Optics.prepare_field_response(field, context::Proper.RunContext, perturbation; distance_m)

Use Proper's envelope-only, fixed-pitch planar drift for both the reference
and directional fields. The grid must be square with equal steps. Distances
and optical parameters are evaluated at Proper's field precision. Never
supply a spherical-reference amplitude as a planar field.
"""
function Optics.prepare_field_response(field::Optics.ElectricField,
        context::Proper.RunContext, perturbation::Optics.FieldPerturbation;
        distance_m::Real)
    input = field.metadata
    Optics._require_propagation_grid(input, "Proper field response")
    # Preparation may resize the FFT scratch or overwrite it while planning.
    scratch = Proper.fft_workspace(context).scratch
    Backends.compute_device(scratch) == input.device || throw(
        AdaptiveOpticsSim.InvalidConfiguration("Proper context and field devices differ"))
    Base.mightalias(scratch, field.values) && throw(
        AdaptiveOpticsSim.InvalidConfiguration("Proper FFT scratch aliases the incident field"))
    T = real(input.numeric_type)
    λ = T(Optics.electric_field_wavelength(input.spectral))
    model = Backends._with_compute_device(input.device) do
        wf = Proper.WaveFront(similar(field.values), λ, T(first(input.sampling)), zero(T), one(T))
        prepared = Proper.prepare_propagation(wf, T(distance_m), context)
        Backends.compute_device(prepared.field) == input.device || throw(
            AdaptiveOpticsSim.InvalidConfiguration("Proper scratch and field devices differ"))
        ProperPlaneTransfer(prepared)
    end
    output = Optics._plane_metadata(Optics.IntermediatePlane(), input.dimensions,
        input.numeric_type, input.backend, input.device; input.coordinate_domain,
        input.sampling, input.origin, input.centering, input.orientation, input.spectral,
        input.normalization, input.spatial_measure, input.coherence)
    return Optics._prepare_field_response(field, model, output, perturbation)
end
