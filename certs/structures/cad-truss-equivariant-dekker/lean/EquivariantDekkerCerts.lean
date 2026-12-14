/-
  EquivariantDekkerCerts.lean
  Pure-Init Lean 4.36.0 soundness certificates for:
    1. Exact 2x2 / 2D / 3D geometric orientation predicates (`det2`, `orient2d`, `orient3d`)
       and canonical-order equivariant antisymmetry (proving that lexicographic canonical
       sorting forces exact S3 antisymmetry on ANY deterministic floating-point evaluator,
       including FMA-contracted implementations), plus Dekker error-free TwoProd splitting.
    2. Universal Wilkinson-tube sign-stability soundness, sharpness witness (proving strict
       inequality cannot be relaxed to equality), factor-of-2 fast-path acceptance, and
       three-tier adaptive guard soundness.
    3. Structural truss tangent-stiffness K_T stability via exact 2x2 and 3x3 Sylvester /
       Bareiss completion of squares, explicit negative-energy buckling-mode witnesses,
       and shallow von Mises snap-through arch critical-load ordering.

  Dependencies: Lean 4 core `Init` only (zero external packages, zero `sorry`,
  zero `axiom`, zero `native_decide`, zero `Classical.choice`, zero `Quot.sound`,
  axioms strictly subset of `{propext}`).
-/

namespace EquivariantDekkerCerts

-- ============================================================================
-- Section 0: Constructive Pure-Init Integer & Decidable Helpers (axioms ⊆ {propext})
-- ============================================================================

private theorem dec_cases {P : Prop} [Decidable P] {Q : Prop} (ht : P → Q) (hf : ¬P → Q) : Q :=
  if h : P then ht h else hf h

private theorem int_neg_eq_iff {a b : Int} (h : a = -b) : -a = b := by
  rw [h, Int.neg_neg]

private theorem int_two_mul (x : Int) : 2 * x = x + x := by
  have h2 : (2 : Int) = 1 + 1 := rfl
  rw [h2, Int.add_mul, Int.one_mul]

private theorem int_add_sub_add_cancel (a b t : Int) : (a + t) - (b + t) = a - b := by
  rw [Int.sub_eq_add_neg, Int.sub_eq_add_neg, Int.neg_add]
  have h : a + t + (-b + -t) = (a + -b) + (t + -t) := by ac_rfl
  rw [h, Int.add_right_neg, Int.add_zero]

private theorem int_sub_shift (a c d : Int) : a - c = (a - d) - (c - d) := by
  rw [Int.sub_eq_add_neg, Int.sub_eq_add_neg, Int.sub_eq_add_neg, Int.sub_eq_add_neg,
      Int.neg_add, Int.neg_neg]
  have h : a + -d + (-c + d) = (a + -c) + (d + -d) := by ac_rfl
  rw [h, Int.add_right_neg, Int.add_zero]

private theorem int_add_cancel_pair (u v : Int) : u + v + -v = u :=
  Int.add_neg_cancel_right u v

private theorem int_sub_cancel_add (u v w : Int) : (u + w) - (v + w) = u - v :=
  int_add_sub_add_cancel u v w

private theorem int_neg_nonneg_of_nonpos {t : Int} (h : t ≤ 0) : 0 ≤ -t := by
  have h1 := Int.add_le_add_right h (-t)
  rw [Int.add_right_neg, Int.zero_add] at h1
  exact h1

private theorem int_neg_pos_of_neg {t : Int} (h : t < 0) : 0 < -t := by
  have h1 := Int.add_lt_add_right h (-t)
  rw [Int.add_right_neg, Int.zero_add] at h1
  exact h1

private theorem int_ofNat_natAbs_of_nonpos {x : Int} (h : x ≤ 0) : (x.natAbs : Int) = -x := by
  rw [← Int.natAbs_neg]
  exact Int.natAbs_of_nonneg (int_neg_nonneg_of_nonpos h)

private theorem int_sub_pos_of_lt {a b : Int} (h : a < b) : 0 < b - a := by
  have h1 := Int.add_lt_add_right h (-a)
  rw [Int.add_right_neg, ← Int.sub_eq_add_neg] at h1
  exact h1

private theorem int_sub_neg_of_lt {a b : Int} (h : a < b) : a - b < 0 := by
  have h1 := Int.add_lt_add_right h (-b)
  rw [Int.add_right_neg, ← Int.sub_eq_add_neg] at h1
  exact h1

private theorem int_add_pos_of_nonneg_of_pos {a b : Int} (ha : 0 ≤ a) (hb : 0 < b) : 0 < a + b := by
  have h1 : 0 + 0 < a + b := Int.lt_of_le_of_lt (Int.add_le_add_right ha 0) (Int.add_lt_add_left hb a)
  rw [Int.add_zero] at h1
  exact h1

private theorem int_add_pos_of_pos_of_nonneg {a b : Int} (ha : 0 < a) (hb : 0 ≤ b) : 0 < a + b := by
  rw [Int.add_comm]
  exact int_add_pos_of_nonneg_of_pos hb ha

private theorem int_add_nonneg {a b : Int} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a + b := by
  have h1 := Int.add_le_add ha hb
  rw [Int.add_zero] at h1
  exact h1

private theorem int_mul_pos_iff_right {a b : Int} (ha : 0 < a) (hab : 0 < a * b) : 0 < b := by
  rcases Int.lt_trichotomy b 0 with hlt | heq | hgt
  · have hnp : a * b ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos (Int.le_of_lt ha) (Int.le_of_lt hlt)
    exact absurd (Int.lt_of_lt_of_le hab hnp) (Int.lt_irrefl 0)
  · rw [heq, Int.mul_zero] at hab
    exact absurd hab (Int.lt_irrefl 0)
  · exact hgt

private theorem int_mul_neg_iff_right {a b : Int} (ha : 0 < a) (hab : a * b < 0) : b < 0 := by
  rcases Int.lt_trichotomy b 0 with hlt | heq | hgt
  · exact hlt
  · rw [heq, Int.mul_zero] at hab
    exact absurd hab (Int.lt_irrefl 0)
  · have hnn : 0 ≤ a * b := Int.mul_nonneg (Int.le_of_lt ha) (Int.le_of_lt hgt)
    exact absurd (Int.lt_of_le_of_lt hnn hab) (Int.lt_irrefl 0)

-- ============================================================================
-- Section 1: Exact 2x2 Determinant, Dekker TwoProd & 2D/3D Orientation
-- ============================================================================

/-- Exact 2x2 determinant over integers. -/
def det2 (a b c d : Int) : Int := a * d - b * c

/-- 2D exact integer point. -/
structure Pt2 where
  x : Int
  y : Int
  deriving DecidableEq, Repr

/-- 3D exact integer point. -/
structure Pt3 where
  x : Int
  y : Int
  z : Int
  deriving DecidableEq, Repr

/-- Exact 2D orientation determinant: (a - c) x (b - c). -/
def orient2d (a b c : Pt2) : Int :=
  (a.x - c.x) * (b.y - c.y) - (a.y - c.y) * (b.x - c.x)

/-- Exact 3D orientation determinant: det [a - d; b - d; c - d]. -/
def orient3d (a b c d : Pt3) : Int :=
  let ax := a.x - d.x; let ay := a.y - d.y; let az := a.z - d.z
  let bx := b.x - d.x; let by_ := b.y - d.y; let bz := b.z - d.z
  let cx := c.x - d.x; let cy := c.y - d.y; let cz := c.z - d.z
  ax * (by_ * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by_ * cx)

/-- Translation of a 2D point. -/
def shift2 (p t : Pt2) : Pt2 := ⟨p.x + t.x, p.y + t.y⟩

/-- Translation of a 3D point. -/
def shift3 (p t : Pt3) : Pt3 := ⟨p.x + t.x, p.y + t.y, p.z + t.z⟩

theorem det2_row_swap (a b c d : Int) :
    det2 c d a b = -det2 a b c d := by
  unfold det2
  rw [Int.mul_comm c b, Int.mul_comm d a, Int.neg_sub]

theorem det2_col_swap (a b c d : Int) :
    det2 b a d c = -det2 a b c d := by
  unfold det2
  rw [Int.neg_sub]

theorem det2_transpose (a b c d : Int) :
    det2 a c b d = det2 a b c d := by
  unfold det2
  rw [Int.mul_comm c b]

theorem det2_row_add (a b c d k : Int) :
    det2 (a + k * c) (b + k * d) c d = det2 a b c d := by
  unfold det2
  rw [Int.add_mul, Int.add_mul, Int.mul_assoc, Int.mul_assoc, Int.mul_comm d c]
  exact int_sub_cancel_add (a * d) (b * c) (k * (c * d))

/-- Dekker error-free TwoProd decomposition identity for det2:
    if p1 + e1 = a * d and p2 + e2 = b * c, then (p1 - p2) + (e1 - e2) = det2 a b c d. -/
theorem dekker_two_prod_det2_exact
    (a b c d p1 e1 p2 e2 : Int)
    (h1 : p1 + e1 = a * d)
    (h2 : p2 + e2 = b * c) :
    (p1 - p2) + (e1 - e2) = det2 a b c d := by
  unfold det2
  rw [← h1, ← h2]
  rw [Int.sub_eq_add_neg, Int.sub_eq_add_neg, Int.sub_eq_add_neg, Int.neg_add]
  ac_rfl

/-- Equivariance of exact Dekker decomposition under row swap. -/
theorem dekker_two_prod_row_swap
    (a b c d p1 e1 p2 e2 q1 f1 q2 f2 : Int)
    (h1 : p1 + e1 = a * d) (h2 : p2 + e2 = b * c)
    (h3 : q1 + f1 = c * b) (h4 : q2 + f2 = d * a) :
    (q1 - q2) + (f1 - f2) = -((p1 - p2) + (e1 - e2)) := by
  have hd1 := dekker_two_prod_det2_exact a b c d p1 e1 p2 e2 h1 h2
  have hd2 := dekker_two_prod_det2_exact c d a b q1 f1 q2 f2 h3 h4
  rw [hd1, hd2]
  exact det2_row_swap a b c d

theorem orient2d_swap_ab (a b c : Pt2) :
    orient2d b a c = -orient2d a b c := by
  unfold orient2d
  rw [Int.mul_comm (b.x - c.x) (a.y - c.y), Int.mul_comm (b.y - c.y) (a.x - c.x), Int.neg_sub]

/-- Expanded antisymmetric form of orient2d (invariant to pivot choice). -/
private theorem orient2d_expanded (a b c : Pt2) :
    orient2d a b c =
      (a.x * b.y - a.y * b.x) + (b.x * c.y - b.y * c.x) + (c.x * a.y - c.y * a.x) := by
  unfold orient2d
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.sub_mul, Int.mul_sub, Int.mul_sub]
  rw [Int.mul_comm c.y c.x, Int.mul_comm c.y b.x, Int.mul_comm a.y c.x,
      Int.mul_comm a.x c.y, Int.mul_comm c.x b.y]
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
  have hrearr :
      a.x * b.y + -(c.y * a.x) + (-(b.y * c.x) + c.x * c.y) +
        (-(a.y * b.x) + c.x * a.y + (b.x * c.y + -(c.x * c.y))) =
      a.x * b.y + -(a.y * b.x) + (b.x * c.y + -(b.y * c.x)) + (c.x * a.y + -(c.y * a.x)) +
        (c.x * c.y + -(c.x * c.y)) := by ac_rfl
  rw [hrearr, Int.add_right_neg, Int.add_zero]

theorem orient2d_swap_bc (a b c : Pt2) :
    orient2d a c b = -orient2d a b c := by
  rw [orient2d_expanded, orient2d_expanded]
  rw [Int.mul_comm a.x c.y, Int.mul_comm a.y c.x, Int.mul_comm c.x b.y,
      Int.mul_comm c.y b.x, Int.mul_comm b.x a.y, Int.mul_comm b.y a.x]
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
  ac_rfl

theorem orient2d_swap_ac (a b c : Pt2) :
    orient2d c b a = -orient2d a b c := by
  have h1 := orient2d_swap_ab a b c
  have h2 := orient2d_swap_bc b a c
  have h3 := orient2d_swap_ab b c a
  rw [h3, h2, h1, Int.neg_neg]

theorem orient2d_cyclic (a b c : Pt2) :
    orient2d b c a = orient2d a b c := by
  have h1 := orient2d_swap_ab a b c
  have h2 := orient2d_swap_bc b a c
  rw [h2, h1, Int.neg_neg]

theorem orient2d_translation_invariant (a b c t : Pt2) :
    orient2d (shift2 a t) (shift2 b t) (shift2 c t) = orient2d a b c := by
  unfold orient2d shift2
  rw [int_add_sub_add_cancel a.x c.x t.x, int_add_sub_add_cancel b.y c.y t.y,
      int_add_sub_add_cancel a.y c.y t.y, int_add_sub_add_cancel b.x c.x t.x]

-- ============================================================================
-- Section 2: Canonical Lexicographic Ordering -> Universal S3 Antisymmetry
-- ============================================================================

/-- Strict lexicographic order on 2D points. -/
def pt2Lt (a b : Pt2) : Prop :=
  a.x < b.x ∨ (a.x = b.x ∧ a.y < b.y)

instance : DecidableRel pt2Lt := fun a b => by
  unfold pt2Lt
  infer_instance

/-- Canonical 3-point sorting network returning sorted triple and permutation parity. -/
def sort3 (a b c : Pt2) : Pt2 × Pt2 × Pt2 × Int :=
  if pt2Lt a b then
    if pt2Lt b c then (a, b, c, 1)
    else if pt2Lt a c then (a, c, b, -1)
    else (c, a, b, 1)
  else
    if pt2Lt a c then (b, a, c, -1)
    else if pt2Lt b c then (b, c, a, 1)
    else (c, b, a, -1)

/-- Canonicalized evaluation of ANY deterministic evaluator f : Pt2 -> Pt2 -> Pt2 -> Int.
    Models our C11 Tier-1 canonical-input guard: even when f breaks antisymmetry under
    FMA contraction, `canonEval2 f` is provably S3-antisymmetric! -/
def canonEval2 (f : Pt2 → Pt2 → Pt2 → Int) (a b c : Pt2) : Int :=
  if a = b ∨ b = c ∨ a = c then 0
  else
    let res := sort3 a b c
    res.2.2.2 * f res.1 res.2.1 res.2.2.1

private theorem pt2_eq_of_not_lt (a b : Pt2) (h1 : ¬pt2Lt a b) (h2 : ¬pt2Lt b a) : a = b := by
  cases a with | mk ax ay =>
  cases b with | mk bx by_ =>
  unfold pt2Lt at h1 h2
  simp only at h1 h2
  have hx : ax = bx := by
    rcases Int.lt_trichotomy ax bx with hlt | heq | hgt
    · exact absurd (Or.inl hlt) h1
    · exact heq
    · exact absurd (Or.inl hgt) h2
  subst hx
  have hy : ay = by_ := by
    rcases Int.lt_trichotomy ay by_ with hlt | heq | hgt
    · exact absurd (Or.inr ⟨rfl, hlt⟩) h1
    · exact heq
    · exact absurd (Or.inr ⟨rfl, hgt⟩) h2
  subst hy
  rfl

private theorem pt2Lt_asym {a b : Pt2} (h : pt2Lt a b) : ¬pt2Lt b a := by
  unfold pt2Lt at *
  intro hba
  rcases h with h1 | ⟨hx1, hy1⟩
  · rcases hba with h2 | ⟨hx2, _⟩
    · exact Int.lt_asymm h1 h2
    · rw [hx2] at h1; exact Int.lt_irrefl _ h1
  · rcases hba with h2 | ⟨_, hy2⟩
    · rw [hx1] at h2; exact Int.lt_irrefl _ h2
    · exact Int.lt_asymm hy1 hy2

private theorem pt2Lt_trans {a b c : Pt2} (h1 : pt2Lt a b) (h2 : pt2Lt b c) : pt2Lt a c := by
  unfold pt2Lt at *
  rcases h1 with hx1 | ⟨ex1, hy1⟩
  · rcases h2 with hx2 | ⟨ex2, _⟩
    · exact Or.inl (Int.lt_trans hx1 hx2)
    · rw [← ex2]; exact Or.inl hx1
  · rcases h2 with hx2 | ⟨ex2, hy2⟩
    · rw [ex1]; exact Or.inl hx2
    · exact Or.inr ⟨Eq.trans ex1 ex2, Int.lt_trans hy1 hy2⟩

private theorem pt2Lt_of_not_lt_of_ne {a b : Pt2} (hne : a ≠ b) (hnot : ¬pt2Lt a b) : pt2Lt b a :=
  dec_cases (P := pt2Lt b a) (fun h => h) (fun h => absurd (pt2_eq_of_not_lt a b hnot h) hne)

theorem canonEval2_swap_ab (f : Pt2 → Pt2 → Pt2 → Int) (a b c : Pt2) :
    canonEval2 f b a c = -canonEval2 f a b c := by
  unfold canonEval2 sort3
  refine dec_cases (P := a = b ∨ b = c ∨ a = c) (fun hdeg => ?_) (fun hdeg => ?_)
  · have hdeg' : b = a ∨ a = c ∨ b = c := by
      rcases hdeg with rfl | rfl | rfl <;> simp
    simp [hdeg, hdeg']
  · have hab_ne : a ≠ b := fun h => hdeg (Or.inl h)
    have hbc_ne : b ≠ c := fun h => hdeg (Or.inr (Or.inl h))
    have hac_ne : a ≠ c := fun h => hdeg (Or.inr (Or.inr h))
    have hdeg' : ¬(b = a ∨ a = c ∨ b = c) := by
      intro h; rcases h with h1 | h2 | h3
      · exact hab_ne h1.symm
      · exact hac_ne h2
      · exact hbc_ne h3
    simp only [hdeg, hdeg', ↓reduceIte]
    refine dec_cases (P := pt2Lt a b) (fun hab => ?_) (fun hab => ?_)
    · have hba : ¬pt2Lt b a := pt2Lt_asym hab
      refine dec_cases (P := pt2Lt b c) (fun hbc => ?_) (fun hbc => ?_)
      · simp [hab, hba, hbc]
      · refine dec_cases (P := pt2Lt a c) (fun hac => ?_) (fun hac => ?_)
        · simp [hab, hba, hbc, hac]
        · simp [hab, hba, hbc, hac]
    · have hba : pt2Lt b a := pt2Lt_of_not_lt_of_ne hab_ne hab
      refine dec_cases (P := pt2Lt a c) (fun hac => ?_) (fun hac => ?_)
      · simp [hab, hba, hac]
      · refine dec_cases (P := pt2Lt b c) (fun hbc => ?_) (fun hbc => ?_)
        · simp [hab, hba, hbc, hac]
        · simp [hab, hba, hbc, hac]

theorem canonEval2_swap_bc (f : Pt2 → Pt2 → Pt2 → Int) (a b c : Pt2) :
    canonEval2 f a c b = -canonEval2 f a b c := by
  unfold canonEval2 sort3
  refine dec_cases (P := a = b ∨ b = c ∨ a = c) (fun hdeg => ?_) (fun hdeg => ?_)
  · have hdeg' : a = c ∨ c = b ∨ a = b := by
      rcases hdeg with rfl | rfl | rfl <;> simp
    simp [hdeg, hdeg']
  · have hab_ne : a ≠ b := fun h => hdeg (Or.inl h)
    have hbc_ne : b ≠ c := fun h => hdeg (Or.inr (Or.inl h))
    have hac_ne : a ≠ c := fun h => hdeg (Or.inr (Or.inr h))
    have hdeg' : ¬(a = c ∨ c = b ∨ a = b) := by
      intro h; rcases h with h1 | h2 | h3
      · exact hac_ne h1
      · exact hbc_ne h2.symm
      · exact hab_ne h3
    simp only [hdeg, hdeg', ↓reduceIte]
    refine dec_cases (P := pt2Lt a b) (fun hab => ?_) (fun hab => ?_)
    · refine dec_cases (P := pt2Lt b c) (fun hbc => ?_) (fun hbc => ?_)
      · have hac : pt2Lt a c := pt2Lt_trans hab hbc
        have hcb : ¬pt2Lt c b := pt2Lt_asym hbc
        simp [hab, hbc, hac, hcb]
      · have hcb : pt2Lt c b := pt2Lt_of_not_lt_of_ne hbc_ne hbc
        refine dec_cases (P := pt2Lt a c) (fun hac => ?_) (fun hac => ?_)
        · simp [hab, hbc, hac, hcb]
        · simp [hab, hbc, hac]
    · have hba : pt2Lt b a := pt2Lt_of_not_lt_of_ne hab_ne hab
      refine dec_cases (P := pt2Lt a c) (fun hac => ?_) (fun hac => ?_)
      · have hbc : pt2Lt b c := pt2Lt_trans hba hac
        have hcb : ¬pt2Lt c b := pt2Lt_asym hbc
        simp [hab, hac, hcb]
      · refine dec_cases (P := pt2Lt b c) (fun hbc => ?_) (fun hbc => ?_)
        · have hcb : ¬pt2Lt c b := pt2Lt_asym hbc
          simp [hab, hbc, hac, hcb]
        · have hcb : pt2Lt c b := pt2Lt_of_not_lt_of_ne hbc_ne hbc
          simp [hab, hbc, hac, hcb]

theorem canonEval2_cyclic (f : Pt2 → Pt2 → Pt2 → Int) (a b c : Pt2) :
    canonEval2 f b c a = canonEval2 f a b c := by
  have h1 := canonEval2_swap_ab f a b c
  have h2 := canonEval2_swap_bc f b a c
  rw [h2, h1, Int.neg_neg]

/-- Canonicalization preserves exact `orient2d` identically across all inputs. -/
theorem canonEval2_exact_agrees (a b c : Pt2) :
    canonEval2 orient2d a b c = orient2d a b c := by
  unfold canonEval2 sort3
  refine dec_cases (P := a = b ∨ b = c ∨ a = c) (fun hdeg => ?_) (fun hdeg => ?_)
  · simp only [hdeg, ↓reduceIte]
    rcases hdeg with rfl | rfl | rfl
    · unfold orient2d
      rw [Int.mul_comm (a.x - c.x) (a.y - c.y), Int.sub_self]
    · unfold orient2d; simp
    · unfold orient2d; simp
  · simp only [hdeg, ↓reduceIte]
    split
    · split
      · simp
      · split
        · simp only [Int.neg_mul, Int.one_mul]
          rw [orient2d_swap_bc, Int.neg_neg]
        · simp only [Int.one_mul]
          rw [orient2d_cyclic, orient2d_cyclic]
    · split
      · simp only [Int.neg_mul, Int.one_mul]
        rw [orient2d_swap_ab, Int.neg_neg]
      · split
        · simp only [Int.one_mul]
          exact orient2d_cyclic a b c
        · simp only [Int.neg_mul, Int.one_mul]
          rw [orient2d_swap_ac, Int.neg_neg]

-- ============================================================================
-- Section 3: Exact 3D CNC / STL Orientation (`orient3d`) Antisymmetry
-- ============================================================================

private theorem det3_row_swap_12
    (ax ay az bx by_ bz cx cy cz : Int) :
    bx * (ay * cz - az * cy) - by_ * (ax * cz - az * cx) + bz * (ax * cy - ay * cx) =
    -(ax * (by_ * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by_ * cx)) := by
  have e1 : bx * (ay * cz - az * cy) = ay * (bx * cz) - az * (bx * cy) := by
    rw [Int.mul_sub, Int.mul_left_comm bx ay cz, Int.mul_left_comm bx az cy]
  have e2 : by_ * (ax * cz - az * cx) = ax * (by_ * cz) - az * (by_ * cx) := by
    rw [Int.mul_sub, Int.mul_left_comm by_ ax cz, Int.mul_left_comm by_ az cx]
  have e3 : bz * (ax * cy - ay * cx) = ax * (bz * cy) - ay * (bz * cx) := by
    rw [Int.mul_sub, Int.mul_left_comm bz ax cy, Int.mul_left_comm bz ay cx]
  rw [e1, e2, e3, Int.mul_sub ax, Int.mul_sub ay, Int.mul_sub az]
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
  ac_rfl

theorem orient3d_swap_ab (a b c d : Pt3) :
    orient3d b a c d = -orient3d a b c d := by
  unfold orient3d
  exact det3_row_swap_12
    (a.x - d.x) (a.y - d.y) (a.z - d.z)
    (b.x - d.x) (b.y - d.y) (b.z - d.z)
    (c.x - d.x) (c.y - d.y) (c.z - d.z)

theorem orient3d_swap_bc (a b c d : Pt3) :
    orient3d a c b d = -orient3d a b c d := by
  unfold orient3d
  dsimp only
  have h1 : (c.y - d.y) * (b.z - d.z) - (c.z - d.z) * (b.y - d.y) =
      -((b.y - d.y) * (c.z - d.z) - (b.z - d.z) * (c.y - d.y)) := by
    rw [Int.mul_comm (c.y - d.y), Int.mul_comm (c.z - d.z), Int.neg_sub]
  have h2 : (c.x - d.x) * (b.z - d.z) - (c.z - d.z) * (b.x - d.x) =
      -((b.x - d.x) * (c.z - d.z) - (b.z - d.z) * (c.x - d.x)) := by
    rw [Int.mul_comm (c.x - d.x), Int.mul_comm (c.z - d.z), Int.neg_sub]
  have h3 : (c.x - d.x) * (b.y - d.y) - (c.y - d.y) * (b.x - d.x) =
      -((b.x - d.x) * (c.y - d.y) - (b.y - d.y) * (c.x - d.x)) := by
    rw [Int.mul_comm (c.x - d.x), Int.mul_comm (c.y - d.y), Int.neg_sub]
  rw [h1, h2, h3, Int.mul_neg, Int.mul_neg, Int.mul_neg]
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]

private theorem det3_shift_neg_row3
    (ax ay az bx by_ bz cx cy cz : Int) :
    (ax - cx) * ((by_ - cy) * (-cz) - (bz - cz) * (-cy))
    - (ay - cy) * ((bx - cx) * (-cz) - (bz - cz) * (-cx))
    + (az - cz) * ((bx - cx) * (-cy) - (by_ - cy) * (-cx)) =
    -(ax * (by_ * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by_ * cx)) := by
  have c1 : (by_ - cy) * (-cz) - (bz - cz) * (-cy) = -(by_ * cz - bz * cy) := by
    rw [Int.sub_mul, Int.sub_mul, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_comm cz cy]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
    have h : -(by_ * cz) + cy * cz + (bz * cy + -(cy * cz)) = -(by_ * cz) + bz * cy + (cy * cz + -(cy * cz)) := by ac_rfl
    rw [h, Int.add_right_neg, Int.add_zero]
  have c2 : (bx - cx) * (-cz) - (bz - cz) * (-cx) = -(bx * cz - bz * cx) := by
    rw [Int.sub_mul, Int.sub_mul, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_comm cz cx]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
    have h : -(bx * cz) + cx * cz + (bz * cx + -(cx * cz)) = -(bx * cz) + bz * cx + (cx * cz + -(cx * cz)) := by ac_rfl
    rw [h, Int.add_right_neg, Int.add_zero]
  have c3 : (bx - cx) * (-cy) - (by_ - cy) * (-cx) = -(bx * cy - by_ * cx) := by
    rw [Int.sub_mul, Int.sub_mul, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_comm cy cx]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
    have h : -(bx * cy) + cx * cy + (by_ * cx + -(cx * cy)) = -(bx * cy) + by_ * cx + (cx * cy + -(cx * cy)) := by ac_rfl
    rw [h, Int.add_right_neg, Int.add_zero]
  rw [c1, c2, c3, Int.sub_mul, Int.sub_mul, Int.sub_mul]
  rw [Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_neg, Int.mul_neg]
  have z1 : cx * (by_ * cz - bz * cy) = by_ * (cx * cz) - bz * (cx * cy) := by
    rw [Int.mul_sub, Int.mul_left_comm cx by_ cz, Int.mul_left_comm cx bz cy]
  have z2 : cy * (bx * cz - bz * cx) = bx * (cy * cz) - bz * (cx * cy) := by
    rw [Int.mul_sub, Int.mul_left_comm cy bx cz, Int.mul_left_comm cy bz cx, Int.mul_comm cy cx]
  have z3 : cz * (bx * cy - by_ * cx) = bx * (cy * cz) - by_ * (cx * cz) := by
    rw [Int.mul_sub, Int.mul_left_comm cz bx cy, Int.mul_comm cz cy,
        Int.mul_left_comm cz by_ cx, Int.mul_comm cz cx]
  rw [z1, z2, z3]
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
  have hfin :
      -(ax * (by_ * cz + -(bz * cy))) + (by_ * (cx * cz) + -(bz * (cx * cy))) +
        (ay * (bx * cz + -(bz * cx)) + (-(bx * (cy * cz)) + bz * (cx * cy))) +
        (-(az * (bx * cy + -(by_ * cx))) + (bx * (cy * cz) + -(by_ * (cx * cz)))) =
      -(ax * (by_ * cz + -(bz * cy))) + ay * (bx * cz + -(bz * cx)) +
        -(az * (bx * cy + -(by_ * cx))) +
        ((by_ * (cx * cz) + -(by_ * (cx * cz))) +
         (bz * (cx * cy) + -(bz * (cx * cy))) +
         (bx * (cy * cz) + -(bx * (cy * cz)))) := by ac_rfl
  rw [hfin, Int.add_right_neg, Int.add_right_neg, Int.add_right_neg, Int.add_zero, Int.add_zero, Int.add_zero]

theorem orient3d_swap_cd (a b c d : Pt3) :
    orient3d a b d c = -orient3d a b c d := by
  unfold orient3d
  have hax : a.x - c.x = (a.x - d.x) - (c.x - d.x) := int_sub_shift a.x c.x d.x
  have hay : a.y - c.y = (a.y - d.y) - (c.y - d.y) := int_sub_shift a.y c.y d.y
  have haz : a.z - c.z = (a.z - d.z) - (c.z - d.z) := int_sub_shift a.z c.z d.z
  have hbx : b.x - c.x = (b.x - d.x) - (c.x - d.x) := int_sub_shift b.x c.x d.x
  have hby : b.y - c.y = (b.y - d.y) - (c.y - d.y) := int_sub_shift b.y c.y d.y
  have hbz : b.z - c.z = (b.z - d.z) - (c.z - d.z) := int_sub_shift b.z c.z d.z
  have hdx : d.x - c.x = -(c.x - d.x) := (Int.neg_sub c.x d.x).symm
  have hdy : d.y - c.y = -(c.y - d.y) := (Int.neg_sub c.y d.y).symm
  have hdz : d.z - c.z = -(c.z - d.z) := (Int.neg_sub c.z d.z).symm
  simp only [hax, hay, haz, hbx, hby, hbz, hdx, hdy, hdz]
  exact det3_shift_neg_row3
    (a.x - d.x) (a.y - d.y) (a.z - d.z)
    (b.x - d.x) (b.y - d.y) (b.z - d.z)
    (c.x - d.x) (c.y - d.y) (c.z - d.z)

theorem orient3d_translation_invariant (a b c d t : Pt3) :
    orient3d (shift3 a t) (shift3 b t) (shift3 c t) (shift3 d t) = orient3d a b c d := by
  unfold orient3d shift3
  simp only [int_add_sub_add_cancel]

-- ============================================================================
-- Section 4: Universal Wilkinson-Tube Sign-Stability & Three-Tier Guard
-- ============================================================================

/-- Exact integer sign function in {-1, 0, +1}. -/
def sgn (x : Int) : Int :=
  if x > 0 then 1 else if x < 0 then -1 else 0

/-- Universal Wilkinson-tube sign-stability theorem:
    if |approx| > bound and |approx - exact| <= bound, then sgn(approx) = sgn(exact). -/
theorem wilkinson_tube_sign_sound
    (approx exact bound : Int)
    (hb : 0 ≤ bound)
    (hmargin : Int.natAbs approx > Int.natAbs bound)
    (herr : Int.natAbs (approx - exact) ≤ Int.natAbs bound) :
    sgn approx = sgn exact := by
  have hb_eq : (bound.natAbs : Int) = bound := Int.natAbs_of_nonneg hb
  have hm_int : bound < (approx.natAbs : Int) := by
    rw [← hb_eq]; exact Int.ofNat_lt.mpr hmargin
  have he_int : ((approx - exact).natAbs : Int) ≤ bound := by
    rw [← hb_eq]; exact Int.ofNat_le.mpr herr
  rcases Int.lt_trichotomy approx 0 with ha_neg | ha_zero | ha_pos
  · -- approx < 0 => -approx > bound => exact < 0
    have ha_abs : (approx.natAbs : Int) = -approx := int_ofNat_natAbs_of_nonpos (Int.le_of_lt ha_neg)
    rw [ha_abs] at hm_int
    have hex_neg : exact < 0 := by
      rcases Int.lt_trichotomy exact 0 with he_neg | he_zero | he_pos
      · exact he_neg
      · subst he_zero
        rw [Int.sub_zero, ha_abs] at he_int
        exact absurd (Int.lt_of_lt_of_le hm_int he_int) (Int.lt_irrefl _)
      · have hdiff_neg : approx - exact ≤ 0 := Int.le_of_lt (int_sub_neg_of_lt (Int.lt_trans ha_neg he_pos))
        have hdiff_abs : ((approx - exact).natAbs : Int) = -(approx - exact) :=
          int_ofNat_natAbs_of_nonpos hdiff_neg
        rw [hdiff_abs, Int.neg_sub] at he_int
        have hlt : -approx < exact - approx := by
          have h := Int.add_lt_add_right he_pos (-approx)
          rw [Int.zero_add, ← Int.sub_eq_add_neg] at h
          exact h
        exact absurd (Int.lt_of_lt_of_le (Int.lt_trans hm_int hlt) he_int) (Int.lt_irrefl _)
    unfold sgn
    have hna : ¬(approx > 0) := Int.lt_asymm ha_neg
    have hne : ¬(exact > 0) := Int.lt_asymm hex_neg
    simp [hna, hne, ha_neg, hex_neg]
  · -- approx = 0 contradicts |approx| > |bound| >= 0
    subst ha_zero
    exact absurd hmargin (Nat.not_lt_zero _)
  · -- approx > 0 => approx > bound => exact > 0
    have ha_abs : (approx.natAbs : Int) = approx := Int.natAbs_of_nonneg (Int.le_of_lt ha_pos)
    rw [ha_abs] at hm_int
    have hex_pos : 0 < exact := by
      rcases Int.lt_trichotomy exact 0 with he_neg | he_zero | he_pos
      · have hdiff_pos : 0 ≤ approx - exact := Int.le_of_lt (int_sub_pos_of_lt (Int.lt_trans he_neg ha_pos))
        have hdiff_abs : ((approx - exact).natAbs : Int) = approx - exact := Int.natAbs_of_nonneg hdiff_pos
        rw [hdiff_abs] at he_int
        have hlt : approx < approx - exact := by
          have h := Int.add_lt_add_left (int_neg_pos_of_neg he_neg) approx
          rw [Int.add_zero, ← Int.sub_eq_add_neg] at h
          exact h
        exact absurd (Int.lt_of_lt_of_le (Int.lt_trans hm_int hlt) he_int) (Int.lt_irrefl _)
      · subst he_zero
        rw [Int.sub_zero, ha_abs] at he_int
        exact absurd (Int.lt_of_lt_of_le hm_int he_int) (Int.lt_irrefl _)
      · exact he_pos
    unfold sgn
    simp [ha_pos, hex_pos]

/-- Sharpness witness: relaxing strict inequality `>` to `>=` admits a sign flip. -/
theorem wilkinson_tube_sharpness_witness :
    ∃ approx exact bound : Int,
      0 ≤ bound ∧
      Int.natAbs approx = Int.natAbs bound ∧
      Int.natAbs (approx - exact) ≤ Int.natAbs bound ∧
      sgn approx ≠ sgn exact := by
  refine ⟨1, 0, 1, ?_, ?_, ?_, ?_⟩ <;> decide

/-- Sharp factor-of-2 fast-path acceptance theorem:
    whenever |exact| > 2 * bound and |approx - exact| <= bound, Tier 0 always accepts
    directly without escalating to Tier 1 or Tier 2. -/
theorem wilkinson_tube_factor2_acceptance
    (approx exact bound : Int)
    (_hb : 0 ≤ bound)
    (hfar : Int.natAbs exact > 2 * Int.natAbs bound)
    (herr : Int.natAbs (approx - exact) ≤ Int.natAbs bound) :
    Int.natAbs approx > Int.natAbs bound := by
  have hdecomp : exact = approx + (exact - approx) := by
    rw [Int.sub_eq_add_neg]
    have h : approx + (exact + -approx) = exact + (approx + -approx) := by ac_rfl
    rw [h, Int.add_right_neg, Int.add_zero]
  have htri : exact.natAbs ≤ approx.natAbs + (exact - approx).natAbs := by
    conv => lhs; rw [hdecomp]
    exact Int.natAbs_add_le approx (exact - approx)
  have hswap : (exact - approx).natAbs = (approx - exact).natAbs := by
    rw [← Int.natAbs_neg, Int.neg_sub]
  rw [hswap] at htri
  have hle : exact.natAbs ≤ approx.natAbs + bound.natAbs :=
    Nat.le_trans htri (Nat.add_le_add_left herr approx.natAbs)
  have h2 : bound.natAbs + bound.natAbs = 2 * bound.natAbs := by
    rw [Nat.two_mul]
  have hlt : bound.natAbs + bound.natAbs < approx.natAbs + bound.natAbs :=
    Nat.lt_of_lt_of_le (by rw [h2]; exact hfar) hle
  exact Nat.lt_of_add_lt_add_right hlt

/-- Factor-of-2 sharpness witness: at |exact| = 2 * bound, worst-case rounding can
    push |approx| down to bound, triggering escalation. -/
theorem wilkinson_tube_factor2_sharpness :
    ∃ approx exact bound : Int,
      0 ≤ bound ∧
      Int.natAbs exact = 2 * Int.natAbs bound ∧
      Int.natAbs (approx - exact) ≤ Int.natAbs bound ∧
      Int.natAbs approx = Int.natAbs bound := by
  refine ⟨1, 2, 1, ?_, ?_, ?_, ?_⟩ <;> decide

/-- Three-tier adaptive guard evaluation model (Tier 0 fast, Tier 1 Dekker, Tier 2 exact). -/
def adaptiveGuard3 (t0 b0 t1 b1 exact : Int) : Int :=
  if Int.natAbs t0 > Int.natAbs b0 then sgn t0
  else if Int.natAbs t1 > Int.natAbs b1 then sgn t1
  else sgn exact

/-- End-to-end soundness of the three-tier adaptive guard: zero sign flips across all inputs. -/
theorem adaptiveGuard3_sound
    (t0 b0 t1 b1 exact : Int)
    (hb0 : 0 ≤ b0) (hb1 : 0 ≤ b1)
    (he0 : Int.natAbs (t0 - exact) ≤ Int.natAbs b0)
    (he1 : Int.natAbs (t1 - exact) ≤ Int.natAbs b1) :
    adaptiveGuard3 t0 b0 t1 b1 exact = sgn exact := by
  unfold adaptiveGuard3
  split
  · rename_i h0
    exact wilkinson_tube_sign_sound t0 exact b0 hb0 h0 he0
  · split
    · rename_i _ h1
      exact wilkinson_tube_sign_sound t1 exact b1 hb1 h1 he1
    · rfl

-- ============================================================================
-- Section 5: Structural Truss & Shallow von Mises Arch K_T Buckling Soundness
-- ============================================================================

/-- Symmetric 2x2 tangent-stiffness quadratic form u^T K_T u for K_T = [[a, b], [b, c]]. -/
def quad2 (a b c x y : Int) : Int :=
  a * x * x + 2 * b * x * y + c * y * y

/-- Symmetric 3x3 tangent-stiffness quadratic form u^T K_T u for
    K_T = [[a, b, c], [b, d, e], [c, e, f]]. -/
def quad3 (a b c d e f x y z : Int) : Int :=
  a * x * x + d * y * y + f * z * z + 2 * b * x * y + 2 * c * x * z + 2 * e * y * z

/-- Exact 2x2 leading principal minor Delta_2 = a*c - b^2. -/
def delta2 (a b c : Int) : Int := a * c - b * b

/-- Exact 3x3 determinant Delta_3 of symmetric [[a, b, c], [b, d, e], [c, e, f]]. -/
def delta3 (a b c d e f : Int) : Int :=
  a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d)

private theorem sq_nonneg (t : Int) : 0 ≤ t * t := by
  rcases Int.le_total 0 t with h | h
  · exact Int.mul_nonneg h h
  · have h' : 0 ≤ -t := int_neg_nonneg_of_nonpos h
    rw [← Int.neg_mul_neg]
    exact Int.mul_nonneg h' h'

private theorem sq_pos_of_ne_zero {t : Int} (ht : t ≠ 0) : 0 < t * t := by
  rcases Int.lt_or_gt_of_ne ht with h | h
  · have h' : 0 < -t := int_neg_pos_of_neg h
    rw [← Int.neg_mul_neg]
    exact Int.mul_pos h' h'
  · exact Int.mul_pos h h

/-- Exact 2x2 Sylvester / Bareiss completion-of-squares identity. -/
theorem sym2_completion_identity (a b c x y : Int) :
    a * quad2 a b c x y = (a * x + b * y) * (a * x + b * y) + delta2 a b c * (y * y) := by
  unfold quad2 delta2
  have lhs : a * (a * x * x + 2 * b * x * y + c * y * y) =
      (a * x) * (a * x) + 2 * ((a * x) * (b * y)) + (a * c) * (y * y) := by
    rw [Int.mul_add, Int.mul_add]
    have t1 : a * (a * x * x) = (a * x) * (a * x) := by ac_rfl
    have t2 : a * (2 * b * x * y) = 2 * ((a * x) * (b * y)) := by ac_rfl
    have t3 : a * (c * y * y) = (a * c) * (y * y) := by ac_rfl
    rw [t1, t2, t3]
  have rhs1 : (a * x + b * y) * (a * x + b * y) =
      (a * x) * (a * x) + 2 * ((a * x) * (b * y)) + (b * b) * (y * y) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have m1 : (b * y) * (a * x) = (a * x) * (b * y) := by ac_rfl
    have m2 : (b * y) * (b * y) = (b * b) * (y * y) := by ac_rfl
    rw [m1, m2, int_two_mul]
    ac_rfl
  have rhs2 : (a * c - b * b) * (y * y) = (a * c) * (y * y) - (b * b) * (y * y) :=
    Int.sub_mul _ _ _
  rw [lhs, rhs1, rhs2, Int.sub_eq_add_neg]
  have h :
      (a * x) * (a * x) + 2 * ((a * x) * (b * y)) + (b * b) * (y * y) +
        ((a * c) * (y * y) + -((b * b) * (y * y))) =
      (a * x) * (a * x) + 2 * ((a * x) * (b * y)) + (a * c) * (y * y) +
        ((b * b) * (y * y) + -((b * b) * (y * y))) := by ac_rfl
  rw [h, Int.add_right_neg, Int.add_zero]

/-- 2x2 Sylvester SPD sufficiency theorem: a > 0 and a*c - b^2 > 0 implies strictly stable K_T. -/
theorem sym2_spd_sufficient
    (a b c x y : Int)
    (ha : 0 < a)
    (hd : 0 < delta2 a b c)
    (hnz : x ≠ 0 ∨ y ≠ 0) :
    0 < quad2 a b c x y := by
  have hid := sym2_completion_identity a b c x y
  have hprod : 0 < a * quad2 a b c x y := by
    rw [hid]
    refine dec_cases (P := y = 0) (fun hy => ?_) (fun hy => ?_)
    · subst hy
      have hx : x ≠ 0 := by rcases hnz with h | h; exact h; exact absurd rfl h
      have hax : a * x ≠ 0 := Int.mul_ne_zero (Int.ne_of_gt ha) hx
      simp only [Int.mul_zero, Int.add_zero]
      exact sq_pos_of_ne_zero hax
    · have hsq1 : 0 ≤ (a * x + b * y) * (a * x + b * y) := sq_nonneg _
      have hy2 : 0 < y * y := sq_pos_of_ne_zero hy
      have hterm2 : 0 < delta2 a b c * (y * y) := Int.mul_pos hd hy2
      exact int_add_pos_of_nonneg_of_pos hsq1 hterm2
  exact int_mul_pos_iff_right ha hprod

/-- 2x2 explicit buckling-mode witness: when a > 0 and a*c - b^2 < 0, mode u = (-b, a)
    yields strictly negative tangent energy u^T K_T u < 0 (snap-through instability!). -/
theorem sym2_buckling_witness
    (a b c : Int)
    (ha : 0 < a)
    (hd : delta2 a b c < 0) :
    quad2 a b c (-b) a < 0 := by
  have hid := sym2_completion_identity a b c (-b) a
  have hz : a * (-b) + b * a = 0 := by
    rw [Int.mul_neg, Int.mul_comm b a, Int.add_comm, Int.add_right_neg]
  rw [hz, Int.zero_mul, Int.zero_add] at hid
  have ha2 : 0 < a * a := Int.mul_pos ha ha
  have hneg : a * quad2 a b c (-b) a < 0 := by
    rw [hid]
    exact Int.mul_neg_of_neg_of_pos hd ha2
  exact int_mul_neg_iff_right ha hneg

/-- 2x2 exact critical snap-through zero-energy mode: when a > 0 and a*c - b^2 = 0,
    mode u = (-b, a) has identically zero tangent stiffness energy. -/
theorem sym2_critical_nullmode
    (a b c : Int)
    (ha : 0 < a)
    (hd : delta2 a b c = 0) :
    quad2 a b c (-b) a = 0 := by
  have hid := sym2_completion_identity a b c (-b) a
  have hz : a * (-b) + b * a = 0 := by
    rw [Int.mul_neg, Int.mul_comm b a, Int.add_comm, Int.add_right_neg]
  rw [hz, hd] at hid
  simp only [Int.zero_mul, Int.add_zero] at hid
  rcases Int.mul_eq_zero.mp hid with h1 | h2
  · exact absurd h1 (Int.ne_of_gt ha)
  · exact h2

/-- 3x3 algebraic Bareiss/Sylvester identity:
    (a*d - b^2) * (a*f - c^2) - (a*e - b*c)^2 = a * Delta_3. -/
theorem bareiss3_sylvester_identity (a b c d e f : Int) :
    delta2 a b d * (a * f - c * c) - (a * e - b * c) * (a * e - b * c) =
      a * delta3 a b c d e f := by
  unfold delta2 delta3
  have lhs1 : (a * d - b * b) * (a * f - c * c) =
      a * a * d * f + -(a * d * c * c) + -(b * b * a * f) + b * b * c * c := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have h1 : a * d * (a * f) = a * a * d * f := by ac_rfl
    have h2 : a * d * (c * c) = a * d * c * c := by ac_rfl
    have h3 : b * b * (a * f) = b * b * a * f := by ac_rfl
    have h4 : b * b * (c * c) = b * b * c * c := by ac_rfl
    rw [h1, h2, h3, h4]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
    ac_rfl
  have lhs2 : (a * e - b * c) * (a * e - b * c) =
      a * a * e * e + -(a * b * c * e) + -(a * b * c * e) + b * b * c * c := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have h1 : a * e * (a * e) = a * a * e * e := by ac_rfl
    have h2 : a * e * (b * c) = a * b * c * e := by ac_rfl
    have h3 : b * c * (a * e) = a * b * c * e := by ac_rfl
    have h4 : b * c * (b * c) = b * b * c * c := by ac_rfl
    rw [h1, h2, h3, h4]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
    ac_rfl
  have rhs : a * (a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d)) =
      a * a * d * f + -(a * a * e * e) + -(b * b * a * f) +
        (a * b * c * e + a * b * c * e) + -(a * d * c * c) := by
    rw [Int.mul_add, Int.mul_sub, Int.mul_sub, Int.mul_sub, Int.mul_sub,
        Int.mul_sub, Int.mul_sub, Int.mul_sub]
    have r1 : a * (a * (d * f)) = a * a * d * f := by ac_rfl
    have r2 : a * (a * (e * e)) = a * a * e * e := by ac_rfl
    have r3 : a * (b * (b * f)) = b * b * a * f := by ac_rfl
    have r4 : a * (b * (c * e)) = a * b * c * e := by ac_rfl
    have r5 : a * (c * (b * e)) = a * b * c * e := by ac_rfl
    have r6 : a * (c * (c * d)) = a * d * c * c := by ac_rfl
    rw [r1, r2, r3, r4, r5, r6]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
    ac_rfl
  rw [lhs1, lhs2, rhs]
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
  have hfin :
      a * a * d * f + -(a * d * c * c) + -(b * b * a * f) + b * b * c * c +
        (-(a * a * e * e) + a * b * c * e + a * b * c * e + -(b * b * c * c)) =
      a * a * d * f + -(a * a * e * e) + -(b * b * a * f) +
        (a * b * c * e + a * b * c * e) + -(a * d * c * c) +
        (b * b * c * c + -(b * b * c * c)) := by ac_rfl
  rw [hfin, Int.add_right_neg, Int.add_zero]

/-- Exact 3x3 Bareiss completion-of-squares identity (for 3D space tripod arches):
    a * Delta_2 * Q3(x,y,z) =
      Delta_2 * (a*x + b*y + c*z)^2
      + (Delta_2 * y + (a*e - b*c) * z)^2
      + a * Delta_3 * z^2. -/
theorem sym3_bareiss_completion_identity (a b c d e f x y z : Int) :
    a * delta2 a b d * quad3 a b c d e f x y z =
      delta2 a b d * ((a * x + b * y + c * z) * (a * x + b * y + c * z))
      + (delta2 a b d * y + (a * e - b * c) * z) * (delta2 a b d * y + (a * e - b * c) * z)
      + a * delta3 a b c d e f * (z * z) := by
  have step_x : a * quad3 a b c d e f x y z =
      (a * x + b * y + c * z) * (a * x + b * y + c * z)
      + quad2 (delta2 a b d) (a * e - b * c) (a * f - c * c) y z := by
    unfold quad3 quad2 delta2
    have hsq : (a * x + b * y + c * z) * (a * x + b * y + c * z) =
        (a * x) * (a * x) + (b * y) * (b * y) + (c * z) * (c * z)
        + 2 * ((a * x) * (b * y)) + 2 * ((a * x) * (c * z)) + 2 * ((b * y) * (c * z)) := by
      rw [Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_add,
          Int.mul_add, Int.mul_add, Int.mul_add]
      have c1 : (b * y) * (a * x) = (a * x) * (b * y) := by ac_rfl
      have c2 : (c * z) * (a * x) = (a * x) * (c * z) := by ac_rfl
      have c3 : (c * z) * (b * y) = (b * y) * (c * z) := by ac_rfl
      rw [c1, c2, c3, int_two_mul, int_two_mul, int_two_mul]
      ac_rfl
    have t1 : (a * x) * (a * x) = a * (a * x * x) := by ac_rfl
    have t2 : (b * y) * (b * y) = (b * b) * (y * y) := by ac_rfl
    have t3 : (c * z) * (c * z) = (c * c) * (z * z) := by ac_rfl
    have t4 : 2 * ((a * x) * (b * y)) = a * (2 * b * x * y) := by ac_rfl
    have t5 : 2 * ((a * x) * (c * z)) = a * (2 * c * x * z) := by ac_rfl
    have t6 : 2 * ((b * y) * (c * z)) = 2 * (b * c) * y * z := by ac_rfl
    have q1 : (a * d - b * b) * y * y = a * (d * y * y) - (b * b) * (y * y) := by
      rw [Int.mul_assoc (a * d - b * b) y y, Int.sub_mul]
      have h : a * d * (y * y) = a * (d * y * y) := by ac_rfl
      rw [h]
    have q2 : 2 * (a * e - b * c) * y * z = a * (2 * e * y * z) - 2 * (b * c) * y * z := by
      rw [Int.mul_sub, Int.sub_mul, Int.sub_mul]
      have h : 2 * (a * e) * y * z = a * (2 * e * y * z) := by ac_rfl
      rw [h]
    have q3 : (a * f - c * c) * z * z = a * (f * z * z) - (c * c) * (z * z) := by
      rw [Int.mul_assoc (a * f - c * c) z z, Int.sub_mul]
      have h : a * f * (z * z) = a * (f * z * z) := by ac_rfl
      rw [h]
    rw [hsq, t1, t2, t3, t4, t5, t6, q1, q2, q3]
    rw [Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add]
    simp only [Int.sub_eq_add_neg]
    have hrearr :
        a * (a * x * x) + b * b * (y * y) + c * c * (z * z) + a * (2 * b * x * y) +
          a * (2 * c * x * z) + 2 * (b * c) * y * z +
          (a * (d * y * y) + -(b * b * (y * y)) + (a * (2 * e * y * z) + -(2 * (b * c) * y * z)) +
            (a * (f * z * z) + -(c * c * (z * z)))) =
        a * (a * x * x) + a * (d * y * y) + a * (f * z * z) + a * (2 * b * x * y) +
          a * (2 * c * x * z) + a * (2 * e * y * z) +
          ((b * b * (y * y) + -(b * b * (y * y))) +
           (c * c * (z * z) + -(c * c * (z * z))) +
           (2 * (b * c) * y * z + -(2 * (b * c) * y * z))) := by ac_rfl
    rw [hrearr, Int.add_right_neg, Int.add_right_neg, Int.add_right_neg, Int.add_zero, Int.add_zero, Int.add_zero]
  have step_y := sym2_completion_identity (delta2 a b d) (a * e - b * c) (a * f - c * c) y z
  have sylv := bareiss3_sylvester_identity a b c d e f
  have hmul : delta2 a b d * (a * quad3 a b c d e f x y z) =
      delta2 a b d * ((a * x + b * y + c * z) * (a * x + b * y + c * z))
      + delta2 a b d * quad2 (delta2 a b d) (a * e - b * c) (a * f - c * c) y z := by
    rw [step_x, Int.mul_add]
  have hcomm : a * delta2 a b d * quad3 a b c d e f x y z =
      delta2 a b d * (a * quad3 a b c d e f x y z) := by ac_rfl
  rw [hcomm, hmul, step_y]
  unfold delta2 at sylv ⊢
  rw [sylv]
  ac_rfl

/-- 3x3 Sylvester SPD sufficiency theorem: a > 0, Delta_2 > 0, Delta_3 > 0 implies strictly stable K_T. -/
theorem sym3_spd_sufficient
    (a b c d e f x y z : Int)
    (ha : 0 < a)
    (hd2 : 0 < delta2 a b d)
    (hd3 : 0 < delta3 a b c d e f)
    (hnz : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) :
    0 < quad3 a b c d e f x y z := by
  have hid := sym3_bareiss_completion_identity a b c d e f x y z
  have ha_d2 : 0 < a * delta2 a b d := Int.mul_pos ha hd2
  have hprod : 0 < a * delta2 a b d * quad3 a b c d e f x y z := by
    rw [hid]
    have ht1 : 0 ≤ delta2 a b d * ((a * x + b * y + c * z) * (a * x + b * y + c * z)) :=
      Int.mul_nonneg (Int.le_of_lt hd2) (sq_nonneg _)
    have ht2 : 0 ≤ (delta2 a b d * y + (a * e - b * c) * z) *
        (delta2 a b d * y + (a * e - b * c) * z) := sq_nonneg _
    refine dec_cases (P := z = 0) (fun hz => ?_) (fun hz => ?_)
    · subst hz
      simp only [Int.mul_zero, Int.add_zero] at ht1 ht2 ⊢
      refine dec_cases (P := y = 0) (fun hy => ?_) (fun hy => ?_)
      · subst hy
        simp only [Int.mul_zero, Int.add_zero]
        have hx : x ≠ 0 := by
          rcases hnz with h | h | h
          · exact h
          · exact absurd rfl h
          · exact absurd rfl h
        have hax : a * x ≠ 0 := Int.mul_ne_zero (Int.ne_of_gt ha) hx
        exact Int.mul_pos hd2 (sq_pos_of_ne_zero hax)
      · have hdy : delta2 a b d * y ≠ 0 := Int.mul_ne_zero (Int.ne_of_gt hd2) hy
        exact int_add_pos_of_nonneg_of_pos ht1 (sq_pos_of_ne_zero hdy)
    · have hz2 : 0 < z * z := sq_pos_of_ne_zero hz
      have had3 : 0 < a * delta3 a b c d e f := Int.mul_pos ha hd3
      have ht3 : 0 < a * delta3 a b c d e f * (z * z) := Int.mul_pos had3 hz2
      exact int_add_pos_of_nonneg_of_pos (int_add_nonneg ht1 ht2) ht3
  exact int_mul_pos_iff_right ha_d2 hprod

/-- 3x3 explicit buckling-mode witness: when a > 0, Delta_2 > 0, Delta_3 < 0,
    the exact mode u = (b*e - c*d, b*c - a*e, Delta_2) has strictly negative energy u^T K_T u < 0! -/
theorem sym3_buckling_witness
    (a b c d e f : Int)
    (ha : 0 < a)
    (hd2 : 0 < delta2 a b d)
    (hd3 : delta3 a b c d e f < 0) :
    quad3 a b c d e f (b * e - c * d) (b * c - a * e) (delta2 a b d) < 0 := by
  have hid := sym3_bareiss_completion_identity a b c d e f (b * e - c * d) (b * c - a * e) (delta2 a b d)
  have hz1 : a * (b * e - c * d) + b * (b * c - a * e) + c * delta2 a b d = 0 := by
    unfold delta2
    rw [Int.mul_sub, Int.mul_sub, Int.mul_sub]
    have m1 : b * (b * c) = c * (b * b) := by ac_rfl
    have m2 : b * (a * e) = a * (b * e) := by ac_rfl
    have m3 : c * (a * d) = a * (c * d) := by ac_rfl
    rw [m1, m2, m3]
    simp only [Int.sub_eq_add_neg]
    have h :
        a * (b * e) + -(a * (c * d)) + (c * (b * b) + -(a * (b * e))) +
          (a * (c * d) + -(c * (b * b))) =
        (a * (b * e) + -(a * (b * e))) + (a * (c * d) + -(a * (c * d))) +
          (c * (b * b) + -(c * (b * b))) := by ac_rfl
    rw [h, Int.add_right_neg, Int.add_right_neg, Int.add_right_neg, Int.add_zero, Int.add_zero]
  have hz2 : delta2 a b d * (b * c - a * e) + (a * e - b * c) * delta2 a b d = 0 := by
    rw [Int.mul_comm (a * e - b * c) (delta2 a b d), ← Int.mul_add]
    have s : (b * c - a * e) + (a * e - b * c) = 0 := by
      rw [Int.sub_eq_add_neg, Int.sub_eq_add_neg]
      have h : b * c + -(a * e) + (a * e + -(b * c)) =
          (b * c + -(b * c)) + (a * e + -(a * e)) := by ac_rfl
      rw [h, Int.add_right_neg, Int.add_right_neg, Int.add_zero]
    rw [s, Int.mul_zero]
  rw [hz1, hz2] at hid
  simp only [Int.mul_zero, Int.zero_add] at hid
  have ha_d2 : 0 < a * delta2 a b d := Int.mul_pos ha hd2
  have hd2_sq : 0 < delta2 a b d * delta2 a b d := Int.mul_pos hd2 hd2
  have had3 : a * delta3 a b c d e f < 0 := Int.mul_neg_of_pos_of_neg ha hd3
  have hneg : a * delta2 a b d * quad3 a b c d e f (b * e - c * d) (b * c - a * e) (delta2 a b d) < 0 := by
    rw [hid]
    exact Int.mul_neg_of_neg_of_pos had3 hd2_sq
  exact int_mul_neg_iff_right ha_d2 hneg

/-- Exact symmetric 2-bar von Mises shallow arch tangent stiffness diagonal entries
    (scaled by positive bar length cube L_bar^3):
      K_xx = 2 * (EA * L^2 - N * h^2)  (lateral sway mode)
      K_yy = 2 * (EA * h^2 - N * L^2)  (vertical snap-through mode). -/
def vonMisesKxx (ea L h N : Int) : Int := 2 * (ea * (L * L) - N * (h * h))
def vonMisesKyy (ea L h N : Int) : Int := 2 * (ea * (h * h) - N * (L * L))

/-- Shallow von Mises arch snap-through ordering theorem:
    whenever half-span L > rise h > 0 and axial stiffness EA > 0, at compressive bar
    load N = EA, the vertical snap-through stiffness K_yy is strictly negative while the
    lateral sway stiffness K_xx remains strictly positive: vertical snap-through precedes
    lateral sway. -/
theorem von_mises_shallow_snap_precedes_sway
    (ea L h : Int)
    (hea : 0 < ea)
    (hh : 0 < h)
    (hshallow : h < L) :
    vonMisesKyy ea L h ea < 0 ∧ 0 < vonMisesKxx ea L h ea := by
  unfold vonMisesKyy vonMisesKxx
  have hL : 0 < L := Int.lt_trans hh hshallow
  have hsq : h * h < L * L :=
    Int.lt_trans (Int.mul_lt_mul_of_pos_left hshallow hh) (Int.mul_lt_mul_of_pos_right hshallow hL)
  have hmul : ea * (h * h) < ea * (L * L) := Int.mul_lt_mul_of_pos_left hsq hea
  have h2pos : (0 : Int) < 2 := by decide
  exact ⟨Int.mul_neg_of_pos_of_neg h2pos (int_sub_neg_of_lt hmul),
         Int.mul_pos h2pos (int_sub_pos_of_lt hmul)⟩

/-- Every single-bar material stiffness contribution EA * (v . u)^2 is positive semidefinite. -/
theorem bar_material_stiffness_psd (ea vx vy ux uy : Int) (hea : 0 ≤ ea) :
    0 ≤ ea * ((vx * ux + vy * uy) * (vx * ux + vy * uy)) :=
  Int.mul_nonneg hea (sq_nonneg _)

/-- Exact 3x3 critical snap-through zero-energy witness: when a > 0, Delta_2 > 0, Delta_3 = 0,
    mode u = (b*e - c*d, b*c - a*e, Delta_2) is a nonzero nullmode with zero tangent energy. -/
theorem sym3_critical_nullmode
    (a b c d e f : Int)
    (ha : 0 < a)
    (hd2 : 0 < delta2 a b d)
    (hd3 : delta3 a b c d e f = 0) :
    quad3 a b c d e f (b * e - c * d) (b * c - a * e) (delta2 a b d) = 0 := by
  have hid := sym3_bareiss_completion_identity a b c d e f (b * e - c * d) (b * c - a * e) (delta2 a b d)
  have hz1 : a * (b * e - c * d) + b * (b * c - a * e) + c * delta2 a b d = 0 := by
    unfold delta2
    rw [Int.mul_sub, Int.mul_sub, Int.mul_sub]
    have m1 : b * (b * c) = c * (b * b) := by ac_rfl
    have m2 : b * (a * e) = a * (b * e) := by ac_rfl
    have m3 : c * (a * d) = a * (c * d) := by ac_rfl
    rw [m1, m2, m3]
    simp only [Int.sub_eq_add_neg]
    have h :
        a * (b * e) + -(a * (c * d)) + (c * (b * b) + -(a * (b * e))) +
          (a * (c * d) + -(c * (b * b))) =
        (a * (b * e) + -(a * (b * e))) + (a * (c * d) + -(a * (c * d))) +
          (c * (b * b) + -(c * (b * b))) := by ac_rfl
    rw [h, Int.add_right_neg, Int.add_right_neg, Int.add_right_neg, Int.add_zero, Int.add_zero]
  have hz2 : delta2 a b d * (b * c - a * e) + (a * e - b * c) * delta2 a b d = 0 := by
    rw [Int.mul_comm (a * e - b * c) (delta2 a b d), ← Int.mul_add]
    have s : (b * c - a * e) + (a * e - b * c) = 0 := by
      rw [Int.sub_eq_add_neg, Int.sub_eq_add_neg]
      have h : b * c + -(a * e) + (a * e + -(b * c)) =
          (b * c + -(b * c)) + (a * e + -(a * e)) := by ac_rfl
      rw [h, Int.add_right_neg, Int.add_right_neg, Int.add_zero]
    rw [s, Int.mul_zero]
  rw [hz1, hz2, hd3] at hid
  simp only [Int.mul_zero, Int.zero_mul, Int.zero_add] at hid
  have ha_d2 : a * delta2 a b d ≠ 0 := Int.mul_ne_zero (Int.ne_of_gt ha) (Int.ne_of_gt hd2)
  rcases Int.mul_eq_zero.mp hid with h1 | h2
  · exact absurd h1 ha_d2
  · exact h2

end EquivariantDekkerCerts
