# The sibling satellite profile specifies an illustrative detector-plane
# LLOWFS zero point integrated over the reference ROI. Apply QE once.
const QE = 0.8
const LOW_SECONDS = 0.002
const ZERO_POINT = 1e8
const MAGNITUDE = 1.0

function levels(flat)
    photons = ZERO_POINT * 10.0^(-0.4 * MAGNITUDE)
    fraction = maximum(flat.low) / sum(Float64, flat.low)
    return (; example=photons * QE * LOW_SECONDS * fraction,
        nominal=1000.0, bright=10_000.0)
end

function radiometry(flat, caldir, folder)
    archived = read_image(joinpath(caldir, "low-flat.fits"))
    @assert relative(pixels(flat.low), archived) < 1e-4
    open(joinpath(folder, "radiometry.csv"), "w") do io
        println(io, "level,channel,peak_e,total_e,photons_s_at_assumed_qe,well_fraction")
        for (level, peak) in pairs(levels(flat))
            models = cameras(flat; peak)
            for channel in (:low, :f, :u)
                low = channel == :low
                model = low ? models.low : models.scc
                total = sum(Float64, flat[channel]) * model.scale
                maximum_e = maximum(flat[channel]) * model.scale
                rate = total / (QE * (low ? LOW_SECONDS : 0.010))
                if low
                    @assert maximum_e ≈ peak
                    if level == :example
                        @assert rate ≈ ZERO_POINT * 10.0^(-0.4 * MAGNITUDE)
                    end
                end
                row = (level, channel, maximum_e, total, rate,
                    (maximum_e + model.dark) / model.well)
                println(io, join(row, ','))
            end
        end
    end
end

# Validate the noise generator at uniform expected charge, independently
# of reconstruction. Readout subtracts the expected dark pedestal.
function moments(peak; samples=250_000)
    model = cameras((; low=ones(1, 1)); peak).low
    x, saturated = readout(ones(Float32, samples), model, 9283, 1)
    charge = Float64.(x) .* model.scale
    expected = peak + 365 * LOW_SECONDS + 23^2
    return (; average=mean(charge), variance=var(charge), expected, saturated)
end

function verify_detector(flat, folder)
    open(joinpath(folder, "detector.csv"), "w") do io
        println(io, "expected_e,mean_e,variance_e2,expected_variance_e2,saturated")
        for peak in values(levels(flat))
            m = moments(peak)
            println(io, join((peak, values(m)...), ','))
            @assert abs(m.average - peak) < 6sqrt(m.expected / 250_000)
            @assert isapprox(m.variance, m.expected; rtol=0.02)
            @assert m.saturated == 0
        end
    end
end
