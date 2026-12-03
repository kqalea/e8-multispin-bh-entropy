# Paper 3B v1.0.0

Reproducibility artifact for *Multi-Spin Entanglement Area Laws on a Three-Dimensional
$E_8 \to H_3$ Quasicrystal, the Induced Newton Constant, and One-Loop Black-Hole Entropy*,
accepted after minor revision.

## What is here

Six zero-dependency Rust engines, the manuscript, four pure-pgfplots figure sources, their
complete unmodified logs, and a verification record.

### Layer A — real 3D $E_8 \to H_3$ real-space DEC complexes

| engine | what it does |
| --- | --- |
| `e8_planck_mvp` | 16 non-origin observers, scalar area law, $alpha_{E_8}$ and the $kappa$ ladder |
| `e8_phase7_null_cone_collision` | CHM modular diamonds, Lorentz-boost isotropy, Penington UV cascade |
| `e8_phase8_2_m3b_sparse_3d_maxwell_area` | large-cavity sparse 3D Maxwell, $E = 7{,}290$ modes, gauge-weight envelope |

### Layer B — spherical-harmonic radial / 1D grids with an E8 UV softening kernel

These are **regularisation-immunity audits**, not discrete-spacetime computations.

| engine | what it does |
| --- | --- |
| `e8_phase8_2_m3_multispin_microstate_entropy` | flat causal-diamond four-spin logarithmic anomalies |
| `e8_phase9a_m2b_dirac_log_entropy` | Dirac $-11/90$ and the D1 two-hop isolation law |
| `e8_phase8_2_m4_bh_106_45_bridge` | 4D Euclidean Schwarzschild GPY negative mode, Sen $+106/45 \ln A_H$ |

## Headline numbers

On the canonical $D_6 \subset E_8$ cut-and-project geometry ($w_\perp = 0.80$):

- 16-observer area law: $p = 1.960 \pm 0.054$, $R^2 = 0.99948$
- $\alpha_{E_8} = 0.02694 \pm 0.00023$ (SEM, convergence verified from 4 to 16 observers)
- $\kappa_{\mathrm{SM}} = 3.5661 \pm 0.0609\,\ell_P$ at 118 Standard Model d.o.f.
- envelope $[3.392, 3.669]\,\ell_P$; fermion-weight band $[2.80, 4.73]\,\ell_P$
- $\alpha_{E_8}/\alpha_{\mathbb{Z}^3} = 0.9529$

The Icosian variant of the Phase 1.6 benchmark gives $\alpha = 0.02462$ and
$\kappa = 3.4092 \pm 0.0452\,\ell_P$. It is quoted separately and never averaged with the
canonical value.

Flat-space four-spin anomalies $(-1/90, -11/90, -31/45, -61/45)$: the Dirac case lands at
$-0.121907$ against $-11/90$ ($+0.26\%$).

Curved Schwarzschild: GPY negative mode $-0.76661/r_H^2$ against $-0.76772$ ($+0.14\%$), and
the pure-gravity coefficient $+2.353797 \ln A_H$ against Sen's $+106/45$ ($-0.0747\%$).

## The honest part

The area-law coefficient is **not universal**. It depends on the short-distance structure of the
discretisation, on the spin, and for gauge fields on which centre of the boundary algebra is
chosen. That is why the canonical and Icosian numbers are kept apart and why the envelope is
quoted wherever $\kappa_{\mathrm{SM}}$ appears.

The universal part is the logarithmic term, and the two kinds are kept apart as well: the
flat-space four-spin anomalies are universal. On 4D Schwarzschild the non-universal $a_0$ and
$a_2$ coefficients are regulator-dependent, whereas the universal $a_4$ coefficient
($+106/45 \ln A_H$) stays invariant. A macroscopic zero-mode piece sits alongside it, and the
engine separates that the way
Sen (2013, arXiv:1205.0971) does, with the logarithm of $A_H$ and not of $r_s$.

The E8 softening is an audit, not a cure. Smooth E8 UV softening shifts the non-universal
$a_0$ by $+24.63\%$ and $a_2$ by $+8.59\%$, while leaving the universal $a_4$ invariant to
$-0.0483\%$. That selectivity is the point.

## Verifying

```
for f in src/*.rs; do
  rustc -O "$f" -o "/tmp/$(basename $f .rs)"
done
```

All six build at 0 error / 0 warning. `logs/verification.txt` records the reference platform
(arm64, macOS 15.8.3, rustc 1.100.0), the per-engine status, and the numeric reconciliation
against the shipped logs. CI repeats the comparison on Linux.

## Licence

Code is MIT; manuscript, figures and logs are CC BY 4.0. See `LICENSE`, `LICENSE-CC-BY-4.0.txt`
and `LICENSING.md`.

## Companion artifacts

- Paper 1 spin-2 cosmic birefringence — [10.5281/zenodo.24704950](https://doi.org/10.5281/zenodo.24704950)
- Paper 2 quasicrystal lattice field theory — [10.5281/zenodo.24734895](https://doi.org/10.5281/zenodo.24734895)
- Paper 3A discrete Regge gravity — [10.5281/zenodo.24750508](https://doi.org/10.5281/zenodo.24750508)
