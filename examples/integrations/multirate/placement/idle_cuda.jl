# Optional single-GPU qualification on a shared CUDA host. A separate
# process checks for competing contexts even when Julia is compiling.
include("gate_d.jl")

function append_case(output, batch)
    for (root, _, files) in walkdir(batch), name in files
        endswith(name, ".csv") || error("unexpected case output")
        src = joinpath(root, name)
        dest = joinpath(output, relpath(src, batch))
        mkpath(dirname(dest))
        open(src) do input
            header = readline(input)
            if isfile(dest)
                readline(dest) == header || error("case schema changed")
            else
                write(dest, header * "\n")
            end
            open(io -> write(io, read(input)), dest, "a")
        end
    end
end

function idle_case(f, folder)
    while true
        accepted = mktempdir() do batch
            marker = joinpath(batch, "busy")
            # Sample immediately and once per second until Julia signals done.
            script = raw"""
            set -eu
            while true; do
                pids=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)
                for pid in $pids; do
                    if [ "$pid" != "$1" ]; then echo "$pid" >> "$2"; fi
                done
                if test -f "$3"; then exit 0; fi
                sleep 1
            done
            """
            done = joinpath(batch, "done")
            output = mkpath(joinpath(batch, "results"))
            worker = run(`sh -c $script monitor $(getpid()) $marker $done`; wait=false)
            pending = nothing
            try
                sleep(2)
                process_running(worker) || error("CUDA monitor stopped")
                isfile(marker) || (pending = f(output))
            finally
                touch(done)
                wait(worker)
            end
            success(worker) || error("CUDA monitor failed")
            isfile(marker) && return nothing
            append_case(folder, output)
            return Some(pending)
        end
        isnothing(accepted) || return something(accepted)
        println("Competing CUDA context, waiting before repeating this case")
        flush(stdout)
        sleep(10)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    first(ARGS) == "cuda" || error("select cuda")
    gate_d(ARGS; run_case=idle_case)
end
