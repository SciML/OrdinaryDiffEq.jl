using ComponentArrays, CUDA, Adapt, RecursiveArrayTools, FastBroadcast,
    OrdinaryDiffEq, Test
using OrdinaryDiffEqCore

a = ComponentArray(
    (
        a = reshape(Float32.(1:25) ./ 50, 5, 5),
        b = reshape(Float32.(26:50) ./ 50, 5, 5),
    )
)
a = adapt(CuArray, a)
pa = ArrayPartition(a)
pb = deepcopy(pa)
pc = deepcopy(pa)
pd = deepcopy(pa)
pe = deepcopy(pa)
k = [pd, pe]
t = trues(length(pa))

OrdinaryDiffEqCore.hermite_interpolant!(pa, 0.1, 0.2, pb, pc, k, nothing, Val{0}, t) # if this doesn't error we're good

@test pa.x[1] != pb.x[1]
