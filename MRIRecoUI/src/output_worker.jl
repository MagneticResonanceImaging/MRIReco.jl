include("worker_bootstrap.jl")
MRIRecoUI.include(joinpath(UI_DIR,"src","output_writer.jl"))
function export_coordinates(dir,binding)
    MRIRecoUI.include(joinpath(UI_DIR,"src","siemens_reader.jl"))
    Base.invokelatest(MRIRecoUI.OutputWriter.export_coordinates,dir,binding,MRIRecoUI.SiemensReader)
end
MRIRecoUI.OutputWriter.main(export_coordinates)
