# An in-place `SplitSDEFunction` evaluates `f1` into `_func_cache`, which `SplitSDEProblem`
# allocates as a plain array of `u0`'s element type. An implicit method that differentiates
# the whole drift with dual numbers cannot store them there, so the integrator's function
# gets a `DiffCache`, as `SplitODEProblem` does. The problem's own function is not changed.
dual_safe_func_cache(f) = f
function dual_safe_func_cache(f::SciMLBase.SplitSDEFunction{true})
    cache = f._func_cache
    cache isa AbstractArray{<:Number} || return f
    return SciMLBase.remake(f; _func_cache = PreallocationTools.DiffCache(copy(cache)))
end
