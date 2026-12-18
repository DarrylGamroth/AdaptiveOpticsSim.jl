function flat_probes(reg, caldir, scratch)
    directions_nm = directions(reg, caldir, probe_ids)
    s = reg.s
    function columns(camera)
        return stack(eachcol(directions_nm)) do direction
            response(s, camera, s.flat, direction)
        end
    end
    D = (; low=columns(s.llowfs), f=columns(s.scc), u=columns(s.unfringed))
    serialize(joinpath(scratch, "flat.bin"), D)
end
