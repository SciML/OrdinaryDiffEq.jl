module OrdinaryDiffEqNonlinearSolveLineSearchesExt

import OrdinaryDiffEqNonlinearSolve: _is_non_descent_error
using LineSearches: LineSearchException

function _is_non_descent_error(err::LineSearchException)
    return iszero(err.alpha) && err.message == "Search direction is not a direction of descent."
end

end
