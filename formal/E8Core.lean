module

public import E8Core.Link5_QuantumEntropy
public import E8Core.Link4_CliffordDW

/-!
# E8Core -- Paper 3B formal subset

Paper 3B cites exactly two modules from the wider formalisation. This subproject ships only
those two, so a reader can build the part the manuscript actually rests on without pulling in
the other ten modules of the master tree.

  * `Link5_QuantumEntropy` -- flat-space four-spin logarithmic anomalies and the curved
    Schwarzschild Sen/Astra coefficient family, in exact rational arithmetic. Paper 3B
    Appendix A names all eighteen theorems.

  * `Link4_CliffordDW` -- the 4D Clifford algebra and the Kaplan-Shamir mode, including
    `d1_two_hop_iff`, the two-hop isolation bound quoted in the D1 discussion.

Neither module imports any other E8Core module; both depend only on Mathlib. `Audit.lean`
prints the axiom footprint of every theorem in the two modules, and `tools/verify_lean.sh`
enforces a clean build with no `sorry`, no custom axiom and no `native_decide`.
-/

public section

end
