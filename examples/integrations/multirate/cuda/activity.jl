function profile_range!(run!::F, folder, label) where {F}
    activity = CUDA.@profile external=false trace=true run!()
    open(joinpath(folder, label * ".json"), "w") do io
        show(io, "application/json", activity)
    end
    return nothing
end
