module DiffEqBaseMPIExt

import SciMLBase
import MPI

if isdefined(MPI, :AbstractMultiRequest)
    function SciMLBase.anyeltypedual(
            ::Type{T},
            counter = 0
        ) where {T <: MPI.AbstractMultiRequest}
        return Any
    end
end

end
