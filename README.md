# FixedTargetBackgrounds

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://amorenobr.github.io/FixedTargetBackgrounds.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://amorenobr.github.io/FixedTargetBackgrounds.jl/dev/)
[![Build Status](https://github.com/amorenobr/FixedTargetBackgrounds.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/amorenobr/FixedTargetBackgrounds.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/amorenobr/FixedTargetBackgrounds.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/amorenobr/FixedTargetBackgrounds.jl)

A Julia toolkit for estimating **generator-level charm and kaon-decay-muon backgrounds** in fixed-target proton-nucleus
collisions, built around [PYTHIA8.jl](https://github.com/JuliaHEP/PYTHIA8.jl). It targets the **SHiP** configuration,
a 400 GeV proton beam on a molybdenum (Mo-96) target (√s ≈ 27.4 GeV), but the kinematics, nucleus registration, and
measurement loops are general to any fixed-target energy and target.

## What it does

Hidden particle searches at SHiP sit on top of large Standard Model backgrounds from **charmed-hadrons and kaon decays**
produced in the target. This package provides a small, tested, reproducible pipeline to quantify those backgrounds at the
generator level:

- **Fixed target kinematics** - Boost a CM-frame generation to the lab and compute lab-frame pseudorapidity, with a
forward acceptance window as a proxy for the SHiP aperture.
- **Composable Pythia configuration** - One line helpers for p+p, p+n, and p+A beams (including nuclei Pythia does not
predefine), charm enriched `HardQCD`, and kaon-muon `SoftQCD`.
- **p+A via two routes** - The full **Angantyr** nuclear model, or a fast **p+p / p+n superposition** approximation
weighted by the target's Z:N content (exact for hard charm, ~1.8x low for soft kaons).
- **Self-describing measurements** - Each run returns `(config, results)` NamedTuples with scalar rates (regression tested
against reference numbers) plus η/pₜ spectra vectors.
- **Optional plotting** - A Makie extension for overlapping η, pₜ, and multiplicity spectra, loaded only when a Makie
backend is imported (no plotting dependency in the core).

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/amorenobr/FixedTargetBackgrounds.jl")
```

The package depends on `PYTHIA8.jl`, which provides the PYTHIA 8 event generator; event generation therefore requires a
working Pythia build (supplied by `PYTHIA8.jl`). Requires Julia ≥ 1.12.

## Quick start

Charm yield for p+Mo at SHiP energy, built from p+p and p+n runs via the superposition model:

```julia
using FixedTargetBackgrounds
using PYTHIA8

function run_charm(idB)
    p = PYTHIA8.Pythia()
    configure_beams!(p; idA=2212, idB=idB)	# CM-frame beams, √s ≈ 27.4 GeV
    configure_charm!(p)
    PYTHIA8.init(p)
    _, r = measure_charm(p, ship_frame; n_events = 20_000)
    return r
end

pp = run_charm(2212)	# p+p
pn = run_charm(2112)	# p+n

# Superpose to Mo-96 (42 protons : 54 neutrons)
# Combine ratios by superposing numerator and denominator separately, never average ratios
D_per_event = superpose(pp.D_per_event, pn.D_per_event, mo96)

println("D mesons per collision (p+Mo): ", round(D_per_event; digits=3))
# Reference: ∼1.78 D/event, ∼80.7% in the η_lab 1-5 window, species D⁰/D⁺/Ds ≈ 59/31/9 %
```

Kaon-decay muons use the same shape with `configure_kaon!` and `measure_kaon_muons`.

## Core concepts

**Kinematics (`kinematics.jl`).** A `Boost(e_beam)` holds β, γ, boost rapidity, and √s for a fixed-target setup. A
`GenerationFrame` says how events were generated, `CMFrame` (generated in the CM frame, boosted to the lab; the SHiP
workflow) or `LabFrame` (used as-is). `lab_eta(frame, pz, e, pT)` dispatches on the frame, so switching generation
frames need no change in the measurement loops. `ship_boost`, `ship_frame`, and `ship_eta_window=(1.0,5.0)` are the
canonical SHiP defaults.

**Pythia setup (`pythia_setup.jl`).** Thin, chainable wrappers over `readString`: `register_nucleus!`/ `register_mo96!`
add a nuclear beam Pythia does not predefine; `configure_beams!` sets CM-frame p/p, p/n, or p/A beams; `configure_angantyr!`
pins the nuclear cross-section fit for reproducible p+A; `configure_charm!` enables charm production and freezes the D mesons
so they are final-state and countable; `configure_kaon!` isolates muons from kaon decays.

**Measurements (`measurements.jl`).** `measure_charm`, `measure_kaon_muons`, and `measure_multiplicity` each take a
configured, initialized Pythia object and a frame, run N events, and return `(config, results)`. Scalar rates
(`D_per_event`, `mu_per_event`, `mean_nch`, `accept_frac`, species/charge splits) are the canonical, regression tested
outputs; the returned `η_lab`/`pT` vectors let you bin spectra without pulling in a plotting dependency.

**Superposition (`superposition.jl`).** `NuclearComposition(Z=42, A=96)`, `w_pp`, `w_pn`, and `superpose(x_pp, x_pn, comp)`
give the Z/A : N/A weighted average of any per-collision quantity; `mo96` is the predefined SHiP target.

**Plotting (Makie extension).** `plot_eta`, `plot_pT`, and `plot_multiplicity` overlay result spectra. Methods live
in `ext/FixedTargetBackgroundsMakieExt.jl` and activate automatically once a Makie backend (e.g. CairoMakie) is loaded.

## Scripts

Runnable analyses live in `scripts/`, e.g. `charm_pMo.jl` (charm p+Mo via superposition), `kaon_muon.jl`, `spectra_plots.jl`,
and `superposition_vs_angantyr.jl` (cross-checking the fast superposition model against the full Angantyr result). Run one
with:

```bash
julia --project=. scripts/charm_pMo.jl
```

## Testing

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```
Fast kinematics, nucleus-ID, and superposition tests run by default. The slower Pythia-generation tests, determinism (same
seed reproduces), and regression against canonical numbers (∼1.78 D/event, D⁰≈59%, μ/event≈0.61), are gated behind an
environment flag:

```bash
FTB_RUN_PYTHIA=true julia --project=. -e 'using Pkg; Pkg.test()'
```

## Status

Version `1.0.0-DEV`, under active development; the core kinematics, configuration, measurement, and superposition API is in
place and regression tested.

## Citation

If this toolkit contributes to your work, please cite the repository (see `CITATION.cff`) and PYTHIA8. A companion note is
in preparation.

## Author and License

Alexander Moreno Briceño
Released under the MIT License. See [LICENSE](LICENSE)
