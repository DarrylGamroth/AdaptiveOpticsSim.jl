# Single-process fast-loop replay. The plant includes the UInt16 camera.
# Respect calibration ordering and the previous-frame normalization.
function controller(root)
    data = joinpath(root, "gpi2/calibration/artifacts")
    read_map(name) = read_image(joinpath(data, name * ".fits"))
    table(name) = permutedims(read_map(name))
    mask = table("pupil-mask") .!= 0
    origins = table("pupil-origins")
    background, flat = table("background"), table("flat")
    regions = [CartesianIndices((Int(r) .+ axes(mask, 1), Int(c) .+ axes(mask, 2)))
        for (r, c) in eachrow(origins)]
    selected = [region[i, j] for region in regions for i in axes(mask, 1)
        for j in axes(mask, 2) if mask[i, j]]
    K = table("reconstructor")
    @assert size(K, 2) == length(selected)
    bias = read_map("modal-reference")
    W = table("woofer-vdm-to-pdm") * table("woofer-active-to-full") * table("woofer-selection")
    T = table("tweeter-vdm-to-pdm") * table("tweeter-active-to-full")
    R = table("tweeter-full-to-active")
    select = table("tweeter-selection")
    reverse_woofer = table("woofer-vdm-to-controller") * table("woofer-full-to-active") * table("woofer-pdm-to-vdm")
    @assert table("tweeter-vdm-to-controller") == transpose(select)
    @assert table("tweeter-vdm-to-pdm") == I
    @assert all(iszero, read_map("modal-filter-coefficients")[:, 1, 2:end])
    @assert all(isone, read_map("modal-filter-coefficients")[:, 1, 1])
    tip = table("controller-to-tiptilt")
    subtract = table("tiptilt-to-woofer")
    filter = read_map("tiptilt-filter-coefficients")
    return (; regions, selected, background, flat, K, bias, W, reverse_woofer, T, R, select, tip, subtract, filter)
end

function corrected_frames(g, ctrl, support, folder; warm=128, count=320,
        record_residual=(step, residual) -> nothing,
        record_command=(step, w, t, tilt) -> nothing)
    (; regions, selected, background, flat, K, bias, W, reverse_woofer, T, R, select, tip, subtract, filter) = ctrl
    command = zeros(Float32, size(K, 1))
    previous = zeros(Float32, 2)
    stage = zero(previous)
    frames = Matrix{Float32}[]
    previous_mean = 0f0
    reset_graph!(g)
    for name in (:woofer, :tweeter, :tiptilt)
        fill!(graph_input(g, name), 0)
    end
    open(joinpath(folder, "fast-loop.csv"), "w") do io
        println(io, "step,incident_nm,corrected_nm,mean,clips")
        for i in 1:warm+count
            step_graph!(g)
            raw = Array(graph_output(g, :frame))
            @assert eltype(raw) == UInt16 && size(raw) == size(background)
            pupil = Array(graph_output(g, :pupil_opd))
            atm = Array(graph_output(g, :atmosphere_opd))
            calibrated = (Float32.(raw) - background) .* flat
            level = mean(region -> mean(view(calibrated, region)), regions)
            @assert level >= 0.0128f0
            if i > 1
                y = calibrated[selected] ./ previous_mean
                residual = K * y + bias
                i > warm && record_residual(i - warm, residual)
                command .-= 0.3f0 .* residual
            end
            previous_mean = level
            input = tip * command
            stage .= filter[:, 1, 1] .* input + filter[:, 1, 2] .* previous -
                filter[:, 1, 4] .* stage
            previous .= input
            tilt = clamp.(stage, -1f-6, 1f-6)
            w = W * command - subtract * tilt
            t = T * (select * command)
            wc = clamp.(w, -3.4f-6, 3.4f-6)
            tc = clamp.(t, -1f-6, 1f-6)
            # This command enters the plant at the next step.
            i >= warm && i < warm + count && record_command(i - warm + 1, wc, tc, tilt)
            command .+= reverse_woofer * (wc - w) + transpose(select) * (R * (tc - t))
            for (name, cmd) in ((:woofer, wc), (:tweeter, tc), (:tiptilt, tilt))
                AlgorithmGraphs.copyto_graph_input!(g, name, cmd)
            end
            rms(x) = std(Float64.(x[support]); corrected=false) * 1e9
            clips = sum(wc .!= w) + sum(tc .!= t) + sum(tilt .!= stage)
            println(io, join((i, rms(atm), rms(pupil), level, clips), ','))
            if i <= 3 || i % 32 == 0
                println("loop ", i, " ", rms(atm), " ", rms(pupil), " ", clips)
                flush(stdout)
                flush(io)
            end
            i > warm && push!(frames, pupil)
        end
    end
    return frames
end
