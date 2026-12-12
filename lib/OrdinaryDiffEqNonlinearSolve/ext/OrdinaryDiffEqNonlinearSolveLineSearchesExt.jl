module OrdinaryDiffEqNonlinearSolveLineSearchesExt

using LineSearches: BackTracking, LineSearchException
import OrdinaryDiffEqNonlinearSolve: _uphill_linesearch_α

function _uphill_linesearch_α(linesearch::BackTracking, ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0, stale_J)
    if !stale_J
        evaluated_trial = Ref(false)
        function trial_merit(α)
            evaluated_trial[] = true
            return ϕ(α)
        end
        try
            α, _ = linesearch(trial_merit, dϕ, ϕdϕ, α0, ϕ0, dϕ0)
            return α
        catch err
            (err isa LineSearchException && !evaluated_trial[]) || rethrow()
        end
    end
    return ϕ(α0) < ϕ0 ? α0 : nothing
end

end
