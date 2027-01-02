using SciMLTesting, OrdinaryDiffEqRosenbrockTableaus, EnzymeCore, Test
using JET

run_qa(
    OrdinaryDiffEqRosenbrockTableaus;
    explicit_imports = true,
    ei_kwargs = (
        all_qualified_accesses_are_public = (; ignore = (:EnzymeRules, :inactive_type)),
    ),
)
