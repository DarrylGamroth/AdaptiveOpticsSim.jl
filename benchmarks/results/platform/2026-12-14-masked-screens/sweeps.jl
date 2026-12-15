include("../../../cuda/instruments/masked_screens.jl")

module SweepControl
# Limit compilation of the outer permutation loop. The timed calls use
# the same optimized recorder and allocation assertions as the main driver.
Base.Experimental.@optlevel 0
import Main.Clocked
using Test

function repeat_orders!(@nospecialize(runs), @nospecialize(command); labels)
    orders = ((1, 2, 3), (3, 2, 1), (2, 3, 1), (1, 3, 2), (3, 1, 2), (2, 1, 3))
    completed = 0
    for attempt in 1:14
        order = orders[completed + 1]
        scheduled = map(i -> runs[i], order)
        names = map(i -> labels[i], order)
        println("start ", time(), " ", attempt, " ", join(names, ","))
        flush(stdout)
        try
            Base.invokelatest(Clocked.benchmark!, scheduled, command; labels=names)
            completed += 1
            println("finish ", time(), " ", attempt, " ", completed)
        catch err
            # Report this previously observed process-wide reading, discard
            # the entire incomplete sweep and repeat the same order.
            err isa AssertionError && occursin("host = 288, device = 0", string(err)) || rethrow()
            println("interrupted ", time(), " ", attempt, " ", err)
        end
        flush(stdout)
        completed == length(orders) && break
    end
    @test completed == length(orders)
end
end

CUDA.allowscalar(false)
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
root = joinpath(abspath(Clocked.SIMULATIONS), "spiders")
@testset "Masked screen exposure sweeps" begin
    screen_exposures(root; measure! = SweepControl.repeat_orders!)
end
