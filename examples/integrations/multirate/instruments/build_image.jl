# Build only the host application. CUDA extensions contain device-only
# symbols that cannot be linked into a Julia host system image.
# Run with PackageCompiler in a separate, disposable tool environment.
# Arguments are the application build project, a trusted local trace from
# cuda/startup.jl and an unused destination. Never load an untrusted trace.
using PackageCompiler
include("image_cache.jl")

function build_image(project, trace, output)
    isfile(joinpath(project, "Manifest.toml")) || error("instantiate the build environment")
    key = image_key(project, trace, pkgversion(PackageCompiler))
    if cached_image(output, key)
        println("Using verified application image ", key)
        return output
    end
    any(p -> ispath(p) || islink(p), (output, output * ".sha256")) &&
        error("image is stale or incomplete, use a fresh destination")
    mktempdir() do dir
        statements = joinpath(dir, "statements.jl")
        count = 0
        open(statements, "w") do io
            for line in eachline(trace)
                # Main contains one-off measurement types. The reusable
                # application and its loaded extensions have stable names.
                line = replace(line, r"^#=.*?=#\s*" => "")
                startswith(line, "precompile(") || continue
                occursin(r"Main\.|CUDA|GPUArrays|GPUCompiler|cuFFT|cuBLAS", line) && continue
                println(io, line)
                count += 1
            end
        end
        count > 0 || error("no reusable precompile statements")
        @show VERSION pkgversion(PackageCompiler) count
        elapsed = @elapsed create_sysimage([:REVOLTReplay];
            project=abspath(project), sysimage_path=abspath(output), cpu_target="native",
            precompile_statements_file=statements, import_into_main=false)
        @show elapsed filesize(output)
        run(`$(Base.julia_cmd()) --startup-file=no --project=$project -J$output -e 'using REVOLTReplay'`)
    end
    write(output * ".sha256", image_record(output, key))
    return output
end

build_image(ARGS...)
