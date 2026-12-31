using Pkg

isinstalled(pkg::String) = any(x -> x.name == pkg && x.is_direct_dep, values(Pkg.dependencies()))

# Install required packages
for P in ["HTTP", "CairoMakie", "FFTW", "MRIReco", "MRIFiles", "MRICoilSensitivities"]
  !isinstalled(P) && Pkg.add(P)
end

# Download data
include("downloadData.jl")

using CairoMakie, MRIReco, MRIFiles, MRICoilSensitivities, FFTW

##################
## Data Loading ##
##################
f = ISMRMRDFile("data/ksp_knee_3dfse.h5")
acqRaw = RawAcquisitionData(f)

# kspace-center is not specified in the raw data file.
# So we let MRIReco estimate it
acqData = AcquisitionData(acqRaw; estimateProfileCenter=true)

# convert to 2d
acqData2d = convert3dTo2d(acqData)

# extract slices
sl = [50,100,150,200]
acqData2d.kdata = acqData2d.kdata[:,sl,:]
acqData2d.encodingSize = (274,208)

####################################
## generate coil sensitivity maps ##
####################################
@info "Espirit"
smaps = espirit(acqData2d, (6,6), 30, eigThresh_1=0.04, eigThresh_2=0.98)

#figure(2, figsize=(4,4))
#imshow(abs.(smaps[:,:,4,1]))

############################
## Perform reconstruction ##
############################

@info "Perform Reconstruction "
@time img = reconstruct("multiCoil", acqData2d; senseMaps = smaps, solver = "ADMM", iterations = 30, rho = 0.1,
                        absTol = 1e-4, relTol = 1e-3, tolInner = 1e-2, normalizeReg = "measurement",
                        penalties = [L1(0.1)], sparseTrafo = "Wavelet")
img = fftshift(parent(img)[:, :, :, 1, 1, 1], 2)

###########################
## Visualize the results ##
###########################

f = Figure(size = (190, 600))
for (i, s) in enumerate([1, 2, 3, 4])
  ax = Axis(f[i, 1:4], title = "slice $(sl[s])")
  heatmap!(ax, abs.(img[:, :, s]))
  hidedecorations!(ax)
  hidespines!(ax)
end
f
