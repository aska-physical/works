import EquivariantDekkerCerts

/-
  VerifyAxioms.lean
  Audits the axiom footprint of every exported theorem in EquivariantDekkerCerts.
  Every theorem must depend only on axioms subset of `{propext}` (zero `sorryAx`,
  zero `Classical.choice`, zero `Quot.sound`, zero `Lean.ofReduceBool`).
-/

#print axioms EquivariantDekkerCerts.det2_row_swap
#print axioms EquivariantDekkerCerts.det2_col_swap
#print axioms EquivariantDekkerCerts.det2_transpose
#print axioms EquivariantDekkerCerts.det2_row_add
#print axioms EquivariantDekkerCerts.dekker_two_prod_det2_exact
#print axioms EquivariantDekkerCerts.dekker_two_prod_row_swap
#print axioms EquivariantDekkerCerts.orient2d_swap_ab
#print axioms EquivariantDekkerCerts.orient2d_swap_bc
#print axioms EquivariantDekkerCerts.orient2d_swap_ac
#print axioms EquivariantDekkerCerts.orient2d_cyclic
#print axioms EquivariantDekkerCerts.orient2d_translation_invariant
#print axioms EquivariantDekkerCerts.canonEval2_swap_ab
#print axioms EquivariantDekkerCerts.canonEval2_swap_bc
#print axioms EquivariantDekkerCerts.canonEval2_cyclic
#print axioms EquivariantDekkerCerts.canonEval2_exact_agrees
#print axioms EquivariantDekkerCerts.orient3d_swap_ab
#print axioms EquivariantDekkerCerts.orient3d_swap_bc
#print axioms EquivariantDekkerCerts.orient3d_swap_cd
#print axioms EquivariantDekkerCerts.orient3d_translation_invariant
#print axioms EquivariantDekkerCerts.wilkinson_tube_sign_sound
#print axioms EquivariantDekkerCerts.wilkinson_tube_sharpness_witness
#print axioms EquivariantDekkerCerts.wilkinson_tube_factor2_acceptance
#print axioms EquivariantDekkerCerts.wilkinson_tube_factor2_sharpness
#print axioms EquivariantDekkerCerts.adaptiveGuard3_sound
#print axioms EquivariantDekkerCerts.sym2_completion_identity
#print axioms EquivariantDekkerCerts.sym2_spd_sufficient
#print axioms EquivariantDekkerCerts.sym2_buckling_witness
#print axioms EquivariantDekkerCerts.sym2_critical_nullmode
#print axioms EquivariantDekkerCerts.bareiss3_sylvester_identity
#print axioms EquivariantDekkerCerts.sym3_bareiss_completion_identity
#print axioms EquivariantDekkerCerts.sym3_spd_sufficient
#print axioms EquivariantDekkerCerts.sym3_buckling_witness
#print axioms EquivariantDekkerCerts.sym3_critical_nullmode
#print axioms EquivariantDekkerCerts.von_mises_shallow_snap_precedes_sway
#print axioms EquivariantDekkerCerts.bar_material_stiffness_psd
