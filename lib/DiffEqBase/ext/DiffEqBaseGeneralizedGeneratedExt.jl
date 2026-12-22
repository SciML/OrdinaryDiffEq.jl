module DiffEqBaseGeneralizedGeneratedExt

import SciMLBase
import GeneralizedGenerated

function SciMLBase.numargs(::GeneralizedGenerated.RuntimeFn{Args}) where {Args}
    return GeneralizedGenerated.from_type(Args) |> length
end

end
