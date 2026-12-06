module OrdinaryDiffEqNonlinearSolveLineSearchesExt

import OrdinaryDiffEqNonlinearSolve: _is_non_descent_error
using LineSearches: BackTracking, LineSearchException

function _is_non_descent_error(::BackTracking, err::LineSearchException)
    return iszero(err.alpha) && err.message == "Search direction is not a direction of descent."
end

end
