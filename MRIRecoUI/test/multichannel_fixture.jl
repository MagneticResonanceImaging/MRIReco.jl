# A known asymmetric complex object. No scanner acquisition is needed.
function multichannel_fixture(path; grid=(32,24,5), channels=2, gains=(1f0,))
    R = MRIRecoUI.MRDReader
    M, F, fft = R.M, R.MRIFiles, R.FFTW
    nx,ny,nz = grid
    source = zeros(ComplexF32,grid...,channels)
    for c in 1:channels, z in 1:nz
        gain = ComplexF32(cis(0.3c+0.2z)/sqrt(channels))
        source[4:11,7:18,z,c] .= gain*(0.2+z/nz)
        source[19:25,3:6,z,c] .= gain*(c/channels)
    end
    axes = (1,2,3)
    k = fft.fftshift(fft.fft(fft.ifftshift(source,axes),axes),axes)
    params = M.minimalHeader(grid,(160.,120.,20.);f_res=63860000)
    params["reconSize"] = [nx÷2,ny,nz]
    params["reconFOV"] = [80.,120.,20.]
    params["receiverChannels"] = 99
    rows = M.Profile[]
    for (echo,scale) in enumerate(gains), z in nz:-1:1, y in ny:-1:1
        rev = iseven(y)
        head = M.AcquisitionHeader(version=1,number_of_samples=nx+3,active_channels=channels,
            available_channels=channels, center_sample=2+nx÷2-Int(rev),
            channel_mask=ntuple(i->i==1 ? (UInt64(1)<<channels)-UInt64(1) : UInt64(0),16),
            discard_pre=2,discard_post=1, flags=rev ? M.ACQ_IS_REVERSE : 0,
            idx=M.EncodingCounters(contrast=echo-1,kspace_encode_step_1=y-1,kspace_encode_step_2=z-1))
        signal = scale .* k[:,y,z,:]
        data = vcat(fill(9f0+0f0im,2,channels),rev ? reverse(signal;dims=1) : signal,
                    fill(9f0+0f0im,1,channels))
        push!(rows,M.Profile(head,zeros(Float32,0,0),data))
    end
    raw = M.RawAcquisitionData(params,rows)
    F.save(F.ISMRMRDFile(path),raw)
    (; source,raw)
end
