# DiffEqDevTools.jl

[![Join the chat at https://julialang.zulipchat.com #sciml-bridged](https://img.shields.io/static/v1?label=Zulip&message=chat&color=9558b2&labelColor=389826)](https://julialang.zulipchat.com/#narrow/stream/279055-sciml-bridged)
[![Global Docs](https://img.shields.io/badge/docs-SciML-blue.svg)](https://docs.sciml.ai/DiffEqDocs/stable/)

[![ColPrac: Contributor's Guide on Collaborative Practices for Community Packages](https://img.shields.io/badge/ColPrac-Contributor%27s%20Guide-blueviolet)](https://github.com/SciML/ColPrac)
[![SciML Code Style](https://img.shields.io/static/v1?label=code%20style&message=SciML&color=9558b2&labelColor=389826)](https://github.com/SciML/SciMLStyle)

DiffEqDevTools.jl is a component of the [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl) monorepo. Development and testing tools for differential equation solvers, including convergence analysis, work-precision diagrams, and tableau utilities.
This package provides tools for benchmarking and testing differential equation solvers.

The shared cross-domain benchmarking core (work-precision types, tagging, analysis, catalogs, reports, and persistence) lives in [SciMLBenchmarkTools.jl](https://docs.sciml.ai/SciMLBenchmarkTools/stable/).
