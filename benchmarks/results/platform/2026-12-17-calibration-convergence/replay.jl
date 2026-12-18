# Test the estimator on independent upstream screens, including spatial
# structure outside the calibrated control basis. The mirror is held fixed
# across each fringed/unfringed pair. No detector or transport delay model.
function screens(reg; samples=8, stride=32)
    s = reg.s
    iscal = s.name == "cal2"
    path = joinpath(root, iscal ? "gpi2" : s.name, s.recipe["upstream_simulation"])
    source = IC.prepare_system(path; settings=Dict(),
        simulation_graph=iscal ? "production" : "source",
        target=B.HostComputeDevice(), execution=StreamGraphExecution()).graph
    out = Matrix{Float32}[]
    for t in 0:(samples-1)*stride
        step_graph!(source)
        iszero(t % stride) || continue
        opd = copy(graph_output(source, :pupil_opd))
        if iscal
            # The GPI2 production plant has no live RTC attached in this test.
            # Use the shape only and fix its amplitude in the small-signal regime.
            opd .-= mean(opd[reg.support])
            opd .*= 5f-9 / std(opd[reg.support]; corrected=false)
        end
        @assert all(isfinite, opd) && !iszero(norm(opd))
        push!(out, opd)
    end
    @assert first(out) != last(out)
    return out
end

function illuminate!(s, opd)
    for graph in (s.scc, s.unfringed)
        AlgorithmGraphs.copyto_graph_input!(graph, :pupil_opd, permutedims(opd))
    end
end

function sample_camera(reg, screen, command)
    s = reg.s
    if s.name == "cal2"
        pupil = screen + s.response.surface(command)
        low = vec(permutedims(frame(s, s.llowfs, pupil)))
        f = frame(s, s.scc, pupil)
        u = frame(s, s.unfringed, pupil)
        measurements = vcat(low, vec(permutedims(f - u)))
        rms = std(Float64.(pupil[reg.support]); corrected=false) * 1e9
    else
        illuminate!(s, screen)
        measurements = observe(reg, command)
        u = Array(graph_output(s.unfringed, :intensity))
        # SPIDERS' phase screen and DM occupy distinct planes.
        rms = missing
    end
    return (; measurements, rms, image=u[reg.mask])
end

function replay(reg, data, inputs, sizes, folder; fit=reconstructors)
    s = reg.s
    zero_command = zeros(Float32, s.count)
    flat = sample_camera(reg, zero(first(inputs)), zero_command)
    @assert flat.measurements == data.flat
    try
        open(joinpath(folder, "$(s.name)-screens.csv"), "w") do io
            println(io, "instrument,modes,screen,iteration,input_nm,pupil_nm,scc_ratio,image_ratio,flux_over_flat,peak_command")
            for k in sizes
                arms = fit(s, data, k)
                rows = last(branches(s, data, 8))[2]
                for (index, screen) in pairs(inputs)
                    command = copy(zero_command)
                    initial = sample_camera(reg, screen, command)
                    signal = norm((initial.measurements - data.flat)[rows])
                    halo = norm(initial.image - flat.image)
                    value = initial
                    for iteration in 1:3
                        estimate = correction(arms, value.measurements - data.flat, k)
                        command .-= physical(reg, data, estimate)
                        limit = s.name == "cal2" ? 1f-6 : 0.5f0
                        @assert maximum(abs, command) <= limit
                        value = sample_camera(reg, screen, command)
                        ratio = norm((value.measurements - data.flat)[rows]) / signal
                        image = norm(value.image - flat.image) / halo
                        flux = sum(Float64, value.image) / sum(Float64, flat.image)
                        println(io, join((s.name, k, index, iteration, initial.rms, value.rms,
                            ratio, image, flux, maximum(abs, command)), ','))
                        # Record divergence instead of driving an unstable static iteration.
                        ratio > 3 && break
                    end
                end
                flush(io)
            end
        end
    finally
        sample_camera(reg, zero(first(inputs)), zero_command)
    end
end
