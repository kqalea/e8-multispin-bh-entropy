module

public import E8Core

/-!
# Audit -- axiom footprint of every theorem Paper 3B cites

Paper 3B Appendix A names the eighteen `Link5_QuantumEntropy` theorems and cites
`Link4_CliffordDW.d1_two_hop_iff` from the D1 discussion. This file prints the axiom footprint
of those and of every other theorem in the two shipped modules, so a reader can see exactly
what each one rests on. Any `sorryAx` or custom axiom in the output would mean the formalisation
is not closed, and `tools/verify_lean.sh` fails on exactly that.
-/

public section

/-! ### Link 5: quantum-gravity entropy bridge (18 theorems) -/
#print axioms E8Core.Link5.flat_scalar_value
#print axioms E8Core.Link5.flat_dirac_value
#print axioms E8Core.Link5.flat_weyl_value
#print axioms E8Core.Link5.flat_vector_two_pol
#print axioms E8Core.Link5.flat_vector_with_edge
#print axioms E8Core.Link5.flat_graviton_value
#print axioms E8Core.Link5.cBH_pure_gravity
#print axioms E8Core.Link5.cBH_singlet
#print axioms E8Core.Link5.cBH_increment_scalar
#print axioms E8Core.Link5.cBH_increment_dirac
#print axioms E8Core.Link5.cBH_increment_vector
#print axioms E8Core.Link5.cBH_astrophysical
#print axioms E8Core.Link5.cBH_standard_model
#print axioms E8Core.Link5.cBH_add_scalar
#print axioms E8Core.Link5.cBH_add_dirac
#print axioms E8Core.Link5.cBH_add_vector
#print axioms E8Core.Link5.cBH_pure_gravity_pos
#print axioms E8Core.Link5.flat_order

/-! ### Link 4: Clifford algebra, Kaplan-Shamir mode and D1 isolation (31 theorems) -/
#print axioms E8Core.Link4.beta_sq
#print axioms E8Core.Link4.gamma5_sq
#print axioms E8Core.Link4.beta_gamma5_anticomm
#print axioms E8Core.Link4.alpha0_beta
#print axioms E8Core.Link4.alpha1_beta
#print axioms E8Core.Link4.alpha2_beta
#print axioms E8Core.Link4.alpha0_sq
#print axioms E8Core.Link4.alpha1_sq
#print axioms E8Core.Link4.alpha2_sq
#print axioms E8Core.Link4.alpha01_anticomm
#print axioms E8Core.Link4.alpha02_anticomm
#print axioms E8Core.Link4.alpha12_anticomm
#print axioms E8Core.Link4.gamma5_alpha0
#print axioms E8Core.Link4.gamma5_alpha1
#print axioms E8Core.Link4.gamma5_alpha2
#print axioms E8Core.Link4.alpha5_beta
#print axioms E8Core.Link4.alpha5_alpha0
#print axioms E8Core.Link4.alpha5_alpha1
#print axioms E8Core.Link4.alpha5_alpha2
#print axioms E8Core.Link4.alpha5_sq
#print axioms E8Core.Link4.ii_mul_neg
#print axioms E8Core.Link4.alpha5_eq
#print axioms E8Core.Link4.B3_conj
#print axioms E8Core.Link4.B3_not_naive
#print axioms E8Core.Link4.B3_not_naive_real
#print axioms E8Core.Link4.kaplan_recurrence
#print axioms E8Core.Link4.psi_right
#print axioms E8Core.Link4.psi_left
#print axioms E8Core.Link4.psi_decay_right
#print axioms E8Core.Link4.psi_decay_left
#print axioms E8Core.Link4.d1_two_hop_iff

end
