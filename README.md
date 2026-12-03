# e8-multispin-bh-entropy

[![CI](https://github.com/kqalea/e8-multispin-bh-entropy/actions/workflows/ci.yml/badge.svg)](https://github.com/kqalea/e8-multispin-bh-entropy/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24759523.svg)](https://doi.org/10.5281/zenodo.24759523)

Six dependency-free Rust engines that compute multi-spin entanglement area laws on a 3D
E8 → H3 icosahedral quasicrystal, the induced Newton constant they imply, and the universal
logarithmic corrections to black-hole entropy.

Reproducibility artifact for *Multi-Spin Entanglement Area Laws on a 3D E8 → H3 Quasicrystal,
the Induced Newton Constant, and One-Loop Black-Hole Entropy* (manuscript in `paper/`).

## What this is

The two layers are kept explicitly separate, because conflating them is the single fastest way
to a desk rejection in `hep-th`:

**Layer A — real 3D E8 → H3 real-space DEC complexes.**

| engine | what it does | wall clock |
| --- | --- | --- |
| `e8_planck_mvp` | 16 non-origin observers, scalar area law, `alpha_E8` and the `kappa` ladder | ~9 s |
| `e8_phase7_null_cone_collision` | CHM modular diamonds, Lorentz-boost isotropy, Penington UV cascade | ~2 s |
| `e8_phase8_2_m3b_sparse_3d_maxwell_area` | large-cavity sparse 3D Maxwell, `E = 7,290` modes, gauge-weight envelope | ~3 s |

**Layer B — spherical-harmonic radial / 1D grids with an E8 UV softening kernel.** These are
regularisation-immunity audits, not real-space lattice computations.

| engine | what it does | wall clock |
| --- | --- | --- |
| `e8_phase8_2_m3_multispin_microstate_entropy` | flat causal-diamond four-spin logarithmic anomalies | ~1 s |
| `e8_phase9a_m2b_dirac_log_entropy` | Dirac `-11/90` and the D1 two-hop isolation law | ~1 s |
| `e8_phase8_2_m4_bh_106_45_bridge` | 4D Euclidean Schwarzschild GPY negative mode and the Sen `+106/45 ln A_H` bridge | ~2 s |

Every engine is a single `.rs` file using only `std`. Compile with `rustc -O src/<engine>.rs -o <engine>`.
All six build at **0 error / 0 warning**.

## Headline numbers

### Canonical $D_6$ cut-and-project ($w_\perp = 0.80$) -- the paper baseline

| quantity | value | source |
| --- | --- | --- |
| 16-observer scalar area law, power | `p = 2.061 +- 0.098`, `R^2 = 0.99917` | `e8_planck_mvp --canonical` |
| **entanglement coefficient** | **`alpha_E8 = 0.02694 +- 0.00092` (SD; `+- 0.00023` SEM, 16 observers) | same |
| **`kappa_SM` (118 SM d.o.f.)** | **`3.566 +- 0.061 l_P`** | same |
| Maxwell-weight band | `[3.392, 3.669] l_P` | same |
| dominant unmeasured-fermion band | `eta_{1/2} in [0.5, 2.0]` gives `[2.80, 4.73] l_P` | same |
| `alpha_E8 / alpha_cubic` | `0.9529` | same |

### Legacy Icosian variant ($w_\perp ~ 1.36$, the Paper 3A input) -- quoted separately, never averaged

| quantity | value | source |
| --- | --- | --- |
| 16-observer scalar area law, power | `p = 1.960 +- 0.054`, `R^2 = 0.99948` | `e8_planck_mvp` default |
| entanglement coefficient | `alpha_E8 = 0.02462 +- 0.00065` | same |
| `kappa_SM` (118 SM d.o.f.) | `3.4092 +- 0.0452 l_P` | same |
| three-scheme envelope | `[3.2427, 3.5069] l_P` | `e8_phase8_2_m3b_sparse_3d_maxwell_area` |

### Further quantities

| quantity | value | source |
| --- | --- | --- |
| gauge flux entropy ratio `eta_EM` | `1.2034` (E8) vs `0.6773` (Z^3) | same |
| per-mode flux entropy | `0.4489` vs `0.4809` (6.6% apart) | same |
| CHM locality | `99.9%` at all three radii | `e8_phase7_null_cone_collision` |
| boost isotropy advantage | **`629x`** at `v/c = 0.85` (Z^3 `0.1258%` vs E8 `0.0002%`) | same |
| Penington UV cascade | `26.7% -> 77.8% -> 85.3%` (uncontrolled) | same |
| short-distance light-cone foam | E8 wavefront `0.8298c`, 20-direction CV `6.175%` | same |
| GPY negative mode | `-0.76661/r_H^2` vs `-0.76772` (+0.14%) | `e8_phase8_2_m4_bh_106_45_bridge` |
| pure-gravity log coefficient | **`+2.353797 ln A_H`** vs `+106/45` (-0.0747%) | same |
| Dirac flat-diamond anomaly | `-0.121907` vs `-11/90` (+0.26%) | `e8_phase9a_m2b_dirac_log_entropy` |

## The honest part

**`alpha_E8` is not universal, and the paper says so.** The area-law coefficient depends on
the ultraviolet discretisation, on the spin, and — for gauge fields — on which centre of the
boundary algebra you choose. The `kappa_SM` envelope `[3.2427, 3.5069] l_P` is not noise; it is
three defensible gauge-weighting schemes, and the envelope is quoted wherever `kappa_SM`
appears. Dividing by the 1-form mode density brings the two lattices to within 6.6% per mode,
which is the statement the data actually supports.

**The universal part is the logarithmic term, and the two kinds are kept apart.** The flat-space
four-spin anomalies `(-1/90, -11/90, -31/45, -61/45)` are universal. On 4D Schwarzschild the
non-universal `a_0` and `a_2` coefficients are regulator-dependent, whereas the universal
logarithmic `a_4` coefficient `(+106/45 ln A_H)` stays invariant. A macroscopic zero-mode piece
sits alongside it, and the engine separates that the way Sen (2013, arXiv:1205.0971) does, with
the logarithm taken of `A_H` and not of `r_s`.

**The E8 softening is an audit, not a cure.** The Layer B runs show smooth E8 UV softening
shifting the non-universal `a_0` by `+24.63%` and `a_2` by `+8.59%`, while leaving the universal
`a_4` invariant to `-0.0483%`. That selectivity is the point, and it is why the Layer B engines
are labelled as regularisation-immunity checks rather than as discrete-spacetime computations.

## Reproducing

See `REPRODUCE.md`. Short version: `rustc -O` each engine, run it, and pass the output and the
shipped log to `tools/compare_log_numbers.py`.

The shipped logs are bit-exact on the reference machine. A different compiler or CPU can move
the last digit of a double-precision cancellation; the comparator has a documented tolerance
ladder for exactly that reason.

## Citation and license

Code is MIT; manuscript, figures and logs are CC BY 4.0. See `CITATION.cff`, `LICENSE` and
`LICENSING.md`.

Archived at Zenodo Concept DOI [10.5281/zenodo.24759523](https://doi.org/10.5281/zenodo.24759523).

Companion artifacts: Paper 2 quasicrystal lattice field theory
[10.5281/zenodo.24734895](https://doi.org/10.5281/zenodo.24734895) and Paper 3A discrete Regge
gravity [10.5281/zenodo.24750508](https://doi.org/10.5281/zenodo.24750508).
