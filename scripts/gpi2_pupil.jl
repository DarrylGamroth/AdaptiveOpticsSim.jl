# Two offline steps so the instrument loader and the publisher can use their
# own environments. Neither step needs a running RTC or a PipeWire service.
function generate_pupil(root, output)
    ic = PipeWireAORTC.InstrumentConfiguration
    path = joinpath(root, "gpi2", "generated", "simulation.yaml")
    graph = ic.prepare_system(path; simulation_graph="optical-reference").graph
    step_graph!(graph)
    opd = graph_output(graph, :pupil_opd)
    amplitude = graph_input(graph, :pupil_amplitude)
    @assert size(opd) == size(amplitude) == (240, 240)
    @assert eltype(opd) == eltype(amplitude) == Float32
    @assert all(isfinite, opd) && !issymmetric(opd)
    @assert all(x -> 0 <= x <= 1, amplitude) && !iszero(amplitude)
    # Keep the original Julia [x,y] arrays for independent reconstruction.
    write(joinpath(output, "native.bin"), opd, amplitude)
end

function pack_pupil(output)
    opd, amplitude = zeros(Float32, 240, 240), zeros(Float32, 240, 240)
    open(joinpath(output, "native.bin")) do io
        read!(io, opd)
        read!(io, amplitude)
        @assert eof(io)
    end
    packet = zeros(Float32, 2, 240, 240)
    ExternalPupil.pack_pupil!(packet, opd, amplitude)
    @assert packet[1, :, :] == transpose(opd)
    @assert packet[2, :, :] == transpose(amplitude)
    write(joinpath(output, "packet.bin"), packet)
end

using LinearAlgebra
BLAS.set_num_threads(1)
if length(ARGS) == 2
    using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, PipeWireAORTC, Proper
    AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
    generate_pupil(ARGS[1], mkpath(ARGS[2]))
elseif length(ARGS) == 1
    import AdaptiveOpticsSimPipeWireHIL.ExternalPupil
    pack_pupil(only(ARGS))
else
    error("Pass SIM_ROOT OUTPUT to generate, then OUTPUT alone to pack")
end
