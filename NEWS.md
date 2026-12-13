# News

## Unreleased

### New

* Package skeleton: project layout, Graphs.jl weak dependency with an empty
  `PermanentalNetworksGraphsExt`, tests with Aqua and JET, Documenter set-up and CI on
  Linux, macOS and Windows for the Julia LTS and current release.

### Differences from the implementation plan

* No ExchangeClearing.jl weak dependency yet: ExchangeClearing.jl is our own sibling
  package and does not exist yet. The dependency and extension arrive in Phase 4.
