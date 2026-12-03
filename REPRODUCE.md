# Reproducing the results

Six single-file Rust engines, no external crates, no build system beyond the compiler, and no
downloaded data. E8 -> H3 point sets are generated on the fly.

## 1. Compile and run

`@
for f in src/*.rs; do
  n=$(basename "$f" .rs)
  rustc -O "$f" -o "/tmp/$n"
  "/tmp/$n" > "/tmp/$n.log"
  python3 tools/compare_log_numbers.py "logs/$n.log" "/tmp/$n.log"
done

# Two engines carry optional flags that Paper 3B relies on.
# The canonical D6 baseline is not the default; ask for it explicitly.
/tmp/e8_planck_mvp --canonical > /tmp/paper3b_canonical_geometry.log
/tmp/e8_planck_mvp --r1-stats  > /tmp/paper3b_r1d_stats.log
/tmp/e8_phase8_2_m3b_sparse_3d_maxwell_area --r1-stats >> /tmp/paper3b_r1d_stats.log
`@

Each comparison should end with `numeric sequence identical (N tokens)`. All six build at
**0 error / 0 warning**.

| engine | default run | notes |
| --- | --- | --- |
| e8_planck_mvp | 8.55 s | 10.27 s with `--canonical` |
| e8_phase7_null_cone_collision | 1.72 s | |
| e8_phase8_2_m3_multispin_microstate_entropy | 7.43 s | |
| e8_phase8_2_m3b_sparse_3d_maxwell_area | 104.27 s | |
| e8_phase8_2_m4_bh_106_45_bridge | 0.13 s | |
| e8_phase9a_m2b_dirac_log_entropy | 11.77 s | |
| **total** | **133.87 s** | the figure in Table 1 of the manuscript |

## 2. Where each number lives

| quantity | engine | log |
| --- | --- | --- |
| **`alpha_E8 = 0.02694`, `kappa_SM = 3.566 l_P` (canonical D6)** | e8_planck_mvp `--canonical` | `paper3b_canonical_geometry.log` |
| observer-count convergence, 16 observers | e8_planck_mvp `--r1-stats` | `paper3b_r1d_stats.log` |
| per-observer spread, 3 observers | e8_phase8_2_m3b_sparse_3d_maxwell_area `--r1-stats` | `paper3b_r1d_stats.log` |
| `alpha_E8 = 0.02462`, `kappa = 3.409 l_P` (legacy Icosian) | e8_planck_mvp (default) | `phase1_e8_planck_mvp.log` |
| CHM locality, 629x boost, Penington cascade | e8_phase7_null_cone_collision | `e8_phase7_null_cone_collision.log` |
| four-spin anomalies | e8_phase8_2_m3_multispin_microstate_entropy | matching `.log` |
| gauge envelope, `eta_EM`, mode density | e8_phase8_2_m3b_sparse_3d_maxwell_area | matching `.log` |
| GPY mode, Sen `+106/45` | e8_phase8_2_m4_bh_106_45_bridge | matching `.log` |
| Dirac `-11/90`, D1 isolation | e8_phase9a_m2b_dirac_log_entropy | matching `.log` |

## 3. The two layers

`e8_planck_mvp`, `e8_phase7_null_cone_collision` and `e8_phase8_2_m3b_sparse_3d_maxwell_area`
run on real 3D E8 -> H3 real-space DEC complexes: they generate point clouds, build the DEC
operators, and solve on those grids.

`e8_phase8_2_m3_multispin_microstate_entropy`, `e8_phase9a_m2b_dirac_log_entropy` and
`e8_phase8_2_m4_bh_106_45_bridge` run on spherical-harmonic radial or 1D grids with an E8 UV
softening kernel applied to the dispersion. They are **regularisation-immunity audits**: they ask
whether the universal logarithmic coefficients survive an E8-shaped short-distance correction,
and they are not discrete-spacetime simulations. The manuscript states this distinction at the
top rather than burying it.

## 4. Comparing floating point across machines

The shipped logs are bit-exact on the reference machine. They are not bit-identical on Linux,
and the mechanisms are documented rather than papered over: machine-precision residuals, ratios
with a machine-zero denominator, logarithms of machine zeros, rounding boundaries, and
basis-dependent columns over degenerate subspaces.

The three Layer A engines are largely deterministic sums and reproduce across platforms. The
Layer B engines integrate ODEs over many steps and are more sensitive; when comparing on a
different platform, pass `--fp-floor 1e-6 --fp-rel 0.005 --fp-rounded` before treating a
difference as physical.

## 5. What is NOT claimed

There is no `a -> 0` continuum extrapolation and no Osterwalder-Schrader reflection positivity.
The area-law coefficient is explicitly non-universal. The Lean 4 modules formalise known
algebraic identities and single-step lemmas; there is no formal refinement link to the Rust
binaries.
