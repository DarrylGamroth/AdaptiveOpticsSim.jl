# Diagnostic oracle only. Both cameras must see the same instantaneous
# field, which is generally impossible with asynchronous chopped exposures.
function paired_trial(folder, scratch, n, weights, label; trials=4)
    data = load_columns(scratch, 115712, n)
    p = 50176
    low = Float64.(data[1:p, :])
    high = Float64.(data[p+1:end, :])
    G, H = low' * low, high' * high
    open(joinpath(folder, "paired-$label-$n.csv"), "w") do io
        println(io, "weight,trial,nm,modal_error,low_error,scc_error")
        for w in weights
            A = cholesky(Symmetric(G + w^2 * H))
            open(joinpath(scratch, "holdouts-$label.bin")) do stream
                deserialize(stream)
                while !eof(stream)
                    x = deserialize(stream)
                    x.n == n && x.i <= trials || continue
                    b = low' * Float64.(x.y[1:p]) + w^2 * (high' * Float64.(x.y[p+1:end]))
                    a = A \ b
                    e(rows) = relative(a[rows], x.a[rows])
                    println(io, join((w, x.i, x.amplitude, relative(a, x.a),
                        e(1:28), e(29:n)), ','))
                end
            end
        end
    end
end
