using SHA

# Local single-writer build cache. The native image contains host code only.
# Check CUDA identity separately, when reading a device placement record.
function image_key(project, trace, compiler; root=normpath(joinpath(@__DIR__, "../../../..")),
        cpu=Sys.CPU_NAME, version=VERSION)
    flags = if isfile("/proc/cpuinfo")
        open("/proc/cpuinfo") do io
            for line in eachline(io)
                startswith(line, "flags") && return line
            end
            return ""
        end
    else
        ""
    end
    application = joinpath(root, "examples/integrations/multirate")
    paths = [trace, joinpath(root, "Project.toml")]
    for dir in (project, joinpath(application, "instruments"), dirname(Base.active_project()))
        for name in ("Project.toml", "Manifest.toml", "LocalPreferences.toml")
            file = joinpath(dir, name)
            isfile(file) && push!(paths, file)
        end
    end
    for tree in (joinpath(root, "src"), joinpath(root, "ext"), application)
        for (dir, children, files) in walkdir(tree)
            dir == application && filter!(==("instruments"), children)
            for name in files
                endswith(name, ".jl") && push!(paths, joinpath(dir, name))
            end
        end
    end
    sources = map(sort!(unique!(abspath.(paths)))) do file
        (file, bytes2hex(open(sha256, file)))
    end
    return bytes2hex(sha256(repr((version, Sys.MACHINE, cpu, flags, compiler,
        Base.GIT_VERSION_INFO.commit, get(ENV, "JULIA_CPU_TARGET", ""), sources);
        context=:limit => false)))
end

function image_record(output, key)
    return key * " " * bytes2hex(open(sha256, output))
end

function cached_image(output, key)
    record = output * ".sha256"
    all(p -> isfile(p) && !islink(p), (output, record)) || return false
    data = open(io -> read(io, 130), record)
    length(data) == 129 && startswith(String(copy(data)), key * " ") || return false
    return String(data) == image_record(output, key)
end
