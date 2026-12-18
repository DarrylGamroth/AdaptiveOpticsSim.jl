function save_products(caldir, basis, info, scratch)
    write_image(joinpath(caldir, "commands.fits"), basis.commands)
    write_image(joinpath(caldir, "roughness.fits"), basis.λ)
    write_image(joinpath(caldir, "low-flat.fits"), info.flat[1:info.nlow])
    write_image(joinpath(caldir, "scc-flat.fits"), info.flat[info.nlow+1:end])
    cols = load_columns(scratch, length(info.flat), size(basis.commands, 2))
    write_image(joinpath(caldir, "interaction.fits"), cols)
end
