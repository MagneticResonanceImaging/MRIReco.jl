# Included in OutputWriter. Preserve complex data and a single preview scale.
function store_volume(stage,formats,meta,v,maps,recipe)
    grid=Tuple(recipe["grid"])
    nx,ny,nz=grid
    nc=recipe["channels"]
    x=recipe["solver"]
    ne=isnothing(x) ? 1 : max(1,length(x["echoes"]))
    all(isfinite,v) && nz>1 || error("Invalid volume")
    coils=nothing
    if isnothing(x)
        size(v)==(nx,ny,nz*(nc==1 ? 1 : 1+nc)) || error("Invalid packed volume")
        image=v[:,:,1:nz]
        nc>1 && (coils=reshape(view(v,:,:,nz+1:size(v,3)),grid...,nc))
    else
        size(v)==(ne==1 ? grid : (grid...,ne)) || error("Invalid echo count")
        size(maps)==(grid...,x["rank"]) && all(isfinite,maps) || error("Invalid maps")
        image=v
    end
    method=recipe["method"]
    folder=mkdir(joinpath(stage,method))
    write(joinpath(mkdir(joinpath(folder,"recipe")),"project.json"),JSON.json(recipe))
    mag=abs.(image)
    peak=maximum(mag)
    peak>0 || error("No signal")
    meta["preview_peak"]=peak
    meta["axes"]=ne==1 ? ["x","y","z"] : ["x","y","z","echo"]
    meta["te_ms"]=ne==1 ? Float64[] : [e["te"] for e in x["echoes"]]
    meta["voxel_mm"]=recipe["volume"]["fov"]./recipe["grid"]
    meta["formats"]=[n for (i,n) in enumerate(("JLD2","PNG","NumPy")) if formats[i]=='1']
    if !isnothing(meta["dicom"])
        g=meta["dicom"]
        dz=meta["voxel_mm"][3]
        ne==1 && isapprox(abs(g["step"]),dz;rtol=1e-4) && isapprox(g["thickness"],dz;rtol=1e-4) ||
            error("Unverified slice spacing or echo axis")
        meta["dicom_export"]=DerivedDICOM.export_series(folder,collect(eachslice(mag;dims=3)),g,method;
            peak,fov=recipe["volume"]["fov"])
        push!(meta["formats"],"DICOM")
    end
    arrays=Dict{String,Any}("magnitude"=>mag)
    method in ("RSS","Calibrated-RSS") || (arrays["image"]=image)
    isnothing(coils) || (arrays["coil_images"]=coils)
    for (sub,items) in (("volumes",arrays),("maps",Dict("sensitivity"=>maps)))
        sub=="maps" && isnothing(maps) && continue
        formats[1]=='0' && formats[3]=='0' && continue
        dir=mkdir(joinpath(folder,sub))
        if formats[1]=='1'
            JLD2.jldopen(joinpath(dir,sub*".jld2"),"w") do file
                file["settings_json"]=JSON.json(meta)
                for (k,a) in items
                    file[k]=Array(a)
                end
            end
        end
        if formats[3]=='1'
            for (k,a) in items
                npy(joinpath(dir,k*".npy"),a)
            end
            DerivedDICOM.ZipArchives.ZipWriter(joinpath(dir,sub*".npz")) do zip
                for k in keys(items)
                    DerivedDICOM.ZipArchives.zip_writefile(zip,k*".npy",read(joinpath(dir,k*".npy")))
                end
            end
        end
    end
    if formats[2]=='1'
        for e in 1:ne
            dir=mkpath(joinpath(folder,"previews","echo-"*lpad(e,2,'0')))
            for z in 1:nz
                png(joinpath(dir,"slice-"*lpad(z,4,'0')*".png"),view(mag,:,:,z,e),0,peak)
            end
        end
    end
    write(joinpath(folder,"settings.json"),JSON.json(meta))
end
