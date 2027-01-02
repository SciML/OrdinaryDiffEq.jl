<!-- sciml-agents-repo v0.2.2 sha256:0xec835ba7c419 generated, do not edit; see AGENTS.md -->
_Rules for this repository alone, generated from what maintainers said in reviews of agent work here and from this repository's earlier `AGENTS.md`. The whole file is replaced at each update, so do not edit it: to change it, open an issue in this repository._

# Repository guidance

- DiffEqBase and OrdinaryDiffEqCore have independent releases. When Core relies on a
  DiffEqBase API or return contract, version that API appropriately and require the
  matching DiffEqBase version in Core's compat lower bound.
- Monorepo `[sources]` entries select local packages. Validate compatibility with
  minimum supported dependency versions, or exclude incompatible versions through
  compat bounds; tests using the checkout do not cover those combinations.

<!-- pitfalls: kept unchanged at each update -->
## Common pitfalls

_Problems that came up in several pull requests in this repository. Each update keeps this section._

- A sublibrary that uses a new OrdinaryDiffEqCore function fails with `UndefVarError` when its compat range still admits a Core version without that function, and a lower bound at the version the default branch already declares still admits one. Bump the OrdinaryDiffEqCore version in the same pull request and make that new version the lower bound of the sublibrary.
