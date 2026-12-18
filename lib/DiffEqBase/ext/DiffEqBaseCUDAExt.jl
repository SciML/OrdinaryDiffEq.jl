module DiffEqBaseCUDAExt

import DiffEqBase
import SciMLBase
import CUDA: CuArray

function DiffEqBase.ODE_DEFAULT_NORM(
        u::CuArray{T}, t
    ) where {T <: Union{AbstractFloat, Complex{<:AbstractFloat}}}
    return sqrt(sum(SciMLBase.sse, u; init = SciMLBase.sse(zero(T))) / SciMLBase.totallength(u))
end

end
