export applySubspace
"""
    applySubspace(I, basis)

computes the echo images from the coefficient maps `I` of the reconstruction type `"multiCoilMultiEchoSubspace"`, by
multiplying the dimension of the coefficient maps with `basis'`.

`I` has the dimensions x, y, z, coefficient maps, coils and repetitions. `basis` is the matrix passed as `:basis`, with
one row per echo and one column per coefficient map, and has the element type of `I`. The result has the dimensions of
`I`, with the echoes instead of the coefficient maps.
"""
function applySubspace(I::AbstractArray{Complex{T},6}, basis::AbstractMatrix{Complex{T}}) where {T}
  sx,sy,sz,numEchoes,numCoils,numReps = size(I)
  I = reshape(I,sx*sy*sz,numEchoes,numCoils,numReps)

  I2 = zeros(Complex{T},sx*sy*sz,size(basis,1),numCoils,numReps)
  for i in 1:numCoils, j in 1:numReps
    I2[:,:,i,j] .= I[:,:,i,j] * basis'
  end

  I2 = reshape(I2,sx,sy,sz,:,numCoils,numReps)
  return I2
end

function applySubspace(I::TomoImages.AbstractTomoImage{Complex{T},6}, basis::AbstractMatrix{Complex{T}}) where {T}
  I2 = applySubspace(parent(I), basis)
  d = TomoImages.dims(I)
  k = keys(d)
  dims = NamedTuple{(k[1], k[2], k[3], :echo, k[5], k[6])}((d[1], d[2], d[3], Base.OneTo(size(I2, 4)), d[5], d[6]))
  return TomoImages.TomoImage(I2, TomoImages.geometry(I); dims, meta=TomoImages.meta(I))
end
