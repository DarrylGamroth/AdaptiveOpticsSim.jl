# Modal replay in measured differential-response units. This is the gain
# response at the archived calibration scale, not an identified DM plant.
function measured_loop(sp, source, folder)
    mask = read_image(joinpath(source, "LOWFS/image-mask.fits")) .!= 0
    images = read_image(joinpath(source, "LOWFS/differential-response-images.fits"))
    # Verify the empirical scale against the stored map before replay.
    low = 3 .* Float64.(reshape(images, length(mask), :)[vec(mask), :])
    @assert relative(ridge(low, 10).K, sp.L) < 1e-5
    nl = size(low, 2)
    high_commands = pinv(sp.fitted) * sp.high
    @assert relative(sp.fitted * high_commands, sp.high) < 1e-5
    high = sp.D * high_commands
    # The upstream measurement cubes do not contain the cross responses.
    # Use only those measured columns and explicitly check output leakage.
    H = sp.A * hcat(sp.low * (sp.L * low), sp.decoded * high)
    ref = zeros(size(H))
    ref[1:nl, 1:nl] .= sp.L * low
    ref[nl+1:end, nl+1:end] .= sp.target * high
    @assert relative(H, ref) < 0.001
    rng = Xoshiro(1672)
    open(joinpath(folder, "spiders-loop.csv"), "w") do io
        println(io, "case,step,remaining_command_fraction,remaining_sensor_fraction,peak_command")
        for (label, rows) in (("low", 1:nl), ("high", nl+1:size(H, 1)), ("both", axes(H, 1)))
            a = zeros(size(H, 1), 16)
            a[rows, :] .= randn(rng, length(rows), 16)
            a .*= 0.005 / maximum(abs, sp.M * a)
            offset = zero(a)
            for i in 0:2000
                residual = a + offset
                y = H * residual
                if i in (0, 1, 16, 128, 512, 2000)
                    fraction = norm(sp.M * residual) / norm(sp.M * a)
                    sensor = norm(y) / norm(H * a)
                    peak = maximum(abs, sp.M * offset)
                    println(io, join((label, i, fraction, sensor, peak), ','))
                    @assert peak < 0.2 && (i == 0 || sensor < 1)
                end
                offset .-= sp.gain .* y
            end
        end
    end
end
