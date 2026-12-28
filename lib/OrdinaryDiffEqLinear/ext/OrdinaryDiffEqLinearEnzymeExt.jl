module OrdinaryDiffEqLinearEnzymeExt

@static if isempty(VERSION.prerelease)
    import Enzyme
    import OrdinaryDiffEqLinear: OrdinaryDiffEqLinear, LinearExponentialMatrixCache

    @inline OrdinaryDiffEqLinear._enzyme_active(::LinearExponentialMatrixCache) =
        Enzyme.within_autodiff()
end

end
