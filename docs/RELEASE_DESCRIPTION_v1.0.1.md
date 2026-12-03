# Paper 3B v1.0.1

Patch release. The manuscript, the six engines and the physics are unchanged from `v1.0.0`;
this version fixes the artifacts around them.

Concept DOI: [10.5281/zenodo.24759523](https://doi.org/10.5281/zenodo.24759523)

---

## The substantive fix: the formalisation is now actually here

`v1.0.0` shipped no `.lean` files at all, even though both the Reproducibility Statement and
Appendix A say the Lean 4 formalisation is archived with the artifact. An external audit caught
that, and this release closes it.

`formal/` is now a self-contained Lake project holding exactly the subset Paper 3B cites:

| file | content |
| --- | --- |
| `E8Core/Link5_QuantumEntropy.lean` | the 18 theorems Appendix A names |
| `E8Core/Link4_CliffordDW.lean` | 31 theorems, including `d1_two_hop_iff` |
| `E8Core.lean` | imports only those two modules |
| `E8Core/Audit.lean` | `#print axioms` over all 49 theorems |
| `lakefile.toml`, `lake-manifest.json`, `lean-toolchain` | pinned to `leanprover/lean4:v4.36.0` |

Neither module imports any other `E8Core` module; both depend only on Mathlib.

`tools/verify_lean.sh` is the gate, and CI runs it in a separate `lean` job. It checks three
things separately, because a build can pass while the claim is still false:

1. `lake build` completes with 0 errors and 0 warnings;
2. no `sorry`, `admit`, custom `axiom` or `native_decide` appears in the sources;
3. every audited theorem's axiom footprint stays inside `{propext, Classical.choice, Quot.sound}`.

A theorem reachable through a custom axiom would look green under (1) alone, which is why (2) and
(3) are checked independently.

---

## Two physics corrections

Both are wording errors in the metadata layer, not in the engines or the manuscript.

**The softening shifts were misreported.** The README said E8 softening moves the non-universal
`a_2` by `-24.6%`. The engine log reports:

| coefficient | shift under smooth E8 UV softening |
| --- | --- |
| `a_0` (vacuum energy) | **+24.63%** |
| `a_2` (induced `1/G_N` / area law) | **+8.59%** |
| `a_4` (universal log coefficient) | **-0.0483%** |

**The universality argument was inverted.** Two files called `a_4` non-universal. It is the other
way round: `a_0` and `a_2` are the regulator-dependent coefficients, and `a_4` — the
`+106/45 ln A_H` term — is the universal one. Saying otherwise undercuts the paper's own point.

---

## The canonical baseline is now the headline

The headline table led with the Icosian power `1.960 ± 0.054` under a canonical heading. The two
discretisations are now kept apart:

**Canonical \(D_6\) cut-and-project (\(w_\perp = 0.80\)) — the paper baseline**

| quantity | value |
| --- | --- |
| 16-observer scalar area law | `p = 2.061 ± 0.098`, `R² = 0.99917` |
| entanglement coefficient | `α_E8 = 0.02694 ± 0.00092` (SD; ± 0.00023 SEM) |
| `κ_SM` (118 SM d.o.f.) | `3.566 ± 0.061 ℓ_P` |
| Maxwell-weight band | `[3.392, 3.669] ℓ_P` |
| unmeasured-fermion band (`η_{1/2} ∈ [0.5, 2.0]`) | `[2.80, 4.73] ℓ_P` |

**Legacy Icosian variant (\(w_\perp \approx 1.36\), the Paper 3A input) — quoted separately**

| quantity | value |
| --- | --- |
| 16-observer scalar area law | `p = 1.960 ± 0.054`, `R² = 0.99948` |
| entanglement coefficient | `α = 0.02462 ± 0.00065` |
| `κ_SM` | `3.4092 ± 0.0452 ℓ_P` |
| three-scheme envelope | `[3.2427, 3.5069] ℓ_P` |

The two are never averaged. The dead `N_dof = 248` row is gone.

---

## Reproduction is now complete

`REPRODUCE.md` never mentioned the two optional flags the paper depends on, and `logs/` did not
ship their output. Both are now documented and both logs ship:

```
./e8_planck_mvp --canonical          > logs/paper3b_canonical_geometry.log
./e8_planck_mvp --r1-stats           > logs/paper3b_r1d_stats.log
./e8_phase8_2_m3b_sparse_3d_maxwell_area --r1-stats >> logs/paper3b_r1d_stats.log
```

The wall-clock table now matches Table 1 of the manuscript instead of guessing:

| engine | default run | notes |
| --- | --- | --- |
| `e8_planck_mvp` | 8.55 s | 10.27 s with `--canonical` |
| `e8_phase7_null_cone_collision` | 1.72 s | |
| `e8_phase8_2_m3_multispin_microstate_entropy` | 7.43 s | |
| `e8_phase8_2_m3b_sparse_3d_maxwell_area` | 104.27 s | |
| `e8_phase8_2_m4_bh_106_45_bridge` | 0.13 s | |
| `e8_phase9a_m2b_dirac_log_entropy` | 11.77 s | |
| **total** | **133.87 s** | |

---

## Citation fixes

The README and the release notes cited Sen (2012). The manuscript cites Sen (2013,
[arXiv:1205.0971](https://arxiv.org/abs/1205.0971)) throughout, and the metadata now does too.

---

## Verifying

```
cd formal && lake exe cache get && lake build
bash tools/verify_lean.sh
```

and for the engines:

```
for f in src/*.rs; do
  rustc -O "$f" -o "/tmp/$(basename $f .rs)"
done
```

All six build at 0 error / 0 warning and emit English only. `logs/verification.txt` records the
reference platform and the per-engine numeric reconciliation.

## Licence

Code is MIT; manuscript, figures and logs are CC BY 4.0. See `LICENSE`, `LICENSE-CC-BY-4.0.txt`
and `LICENSING.md`.

## Companion artifacts

- Paper 1 spin-2 cosmic birefringence — [10.5281/zenodo.24704950](https://doi.org/10.5281/zenodo.24704950)
- Paper 2 quasicrystal lattice field theory — [10.5281/zenodo.24734895](https://doi.org/10.5281/zenodo.24734895)
- Paper 3A discrete Regge gravity — [10.5281/zenodo.24750508](https://doi.org/10.5281/zenodo.24750508)
