using DiffEqBase, ExplicitImports, Mooncake, Test

ext = Base.get_extension(DiffEqBase, :DiffEqBaseMooncakeExt)
@test ext !== nothing
@test check_no_implicit_imports(ext) === nothing
@test check_no_stale_explicit_imports(ext) === nothing
@test check_all_explicit_imports_via_owners(ext) === nothing
@test check_all_qualified_accesses_via_owners(ext) === nothing
