/-
  PowerGridKuramotoCerts.lean
  Pure-Init Lean 4.36.0 soundness certificates for AC power-flow voltage-collapse
  and Kuramoto swing-equation stability verification:
    1. Exact 2x2 Sylvester PSD/PD completion-of-squares, 3x3 scalar and 4x4 block
       Kron-reduction Schur-complement determinant identities, and sign transfer.
    2. Arbitrary-graph Kuramoto swing-equation weighted-Laplacian sum-of-squares
       positivity, shift invariance, 3-bus matrix-to-edge identity, single-corridor
       negative-cosine instability witness, and parallel-ring Braess threshold.
    3. Arbitrary-dimension dyadic graded diagonal congruence (D M D) determinant
       scaling, sign invariance, and bidirectional PSD/PD invariance over Int.
    4. Arbitrary-dimension shunt-damping / diagonal-shift stability ejection
       (H + a I), monotonicity, strict-PD ejection threshold, and under-compensation
       witness propagation.
    5. Wilkinson-tube adaptive guard sign-sufficiency, exact zero-false-safe
       soundness, boundary sharpness witness, Rump shifted-Cholesky PD soundness,
       and certified negative Rayleigh witness soundness.

  Dependencies: Lean 4 core `Init` only (zero Mathlib, zero `sorry`, zero `axiom`,
  zero `omega`, zero `native_decide`, zero `Classical.choice`, zero `Quot.sound`,
  axioms strictly subset of `{propext}`).
-/

namespace PowerGridKuramotoCerts

-- ============================================================================
-- Section 0: Constructive Pure-Init Integer Helpers (zero omega, axioms ⊆ {propext})
-- ============================================================================

private theorem int_two_mul (x : Int) : 2 * x = x + x := by
  have h2 : (2 : Int) = 1 + 1 := rfl
  rw [h2, Int.add_mul, Int.one_mul]

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  rcases Int.lt_trichotomy x 0 with hlt | heq | hgt
  · have hn : 0 < -x := by
      have h1 := Int.add_lt_add_right hlt (-x)
      rw [Int.add_right_neg, Int.zero_add] at h1
      exact h1
    have hmul : 0 < (-x) * (-x) := Int.mul_pos hn hn
    rw [Int.neg_mul_neg] at hmul
    exact Int.le_of_lt hmul
  · rw [heq, Int.mul_zero]
    exact Int.le_refl 0
  · exact Int.le_of_lt (Int.mul_pos hgt hgt)

private theorem int_sq_pos_of_ne_zero {x : Int} (hx : x ≠ 0) : 0 < x * x := by
  rcases Int.lt_trichotomy x 0 with hlt | heq | hgt
  · have hn : 0 < -x := by
      have h1 := Int.add_lt_add_right hlt (-x)
      rw [Int.add_right_neg, Int.zero_add] at h1
      exact h1
    have hmul : 0 < (-x) * (-x) := Int.mul_pos hn hn
    rw [Int.neg_mul_neg] at hmul
    exact hmul
  · exact absurd heq hx
  · exact Int.mul_pos hgt hgt

private theorem int_add_nonneg {a b : Int} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a + b := by
  have h1 := Int.add_le_add ha hb
  rw [Int.add_zero] at h1
  exact h1

private theorem int_add_pos_of_nonneg_of_pos {a b : Int} (ha : 0 ≤ a) (hb : 0 < b) : 0 < a + b := by
  have h1 : 0 + 0 < a + b :=
    Int.lt_of_le_of_lt (Int.add_le_add_right ha 0) (Int.add_lt_add_left hb a)
  rw [Int.add_zero] at h1
  exact h1

private theorem int_add_pos_of_pos_of_nonneg {a b : Int} (ha : 0 < a) (hb : 0 ≤ b) : 0 < a + b := by
  rw [Int.add_comm]
  exact int_add_pos_of_nonneg_of_pos hb ha

private theorem int_neg_pos_of_neg {x : Int} (h : x < 0) : 0 < -x := by
  have h1 := Int.add_lt_add_right h (-x)
  rw [Int.add_right_neg, Int.zero_add] at h1
  exact h1

private theorem int_mul_nonneg_right {s x : Int} (hs : 0 < s) (hsx : 0 ≤ s * x) : 0 ≤ x := by
  rcases Int.lt_trichotomy x 0 with hlt | heq | hgt
  · have hneg : 0 < s * (-x) := Int.mul_pos hs (int_neg_pos_of_neg hlt)
    rw [Int.mul_neg] at hneg
    have hlt0 : s * x < 0 := by
      have h1 := Int.add_lt_add_left hneg (s * x)
      rw [Int.add_zero, Int.add_right_neg] at h1
      exact h1
    exact absurd (Int.lt_of_le_of_lt hsx hlt0) (Int.lt_irrefl 0)
  · rw [heq]; exact Int.le_refl 0
  · exact Int.le_of_lt hgt

private theorem int_mul_pos_right {s x : Int} (hs : 0 < s) (hsx : 0 < s * x) : 0 < x := by
  rcases Int.lt_trichotomy x 0 with hlt | heq | hgt
  · have hneg : 0 < s * (-x) := Int.mul_pos hs (int_neg_pos_of_neg hlt)
    rw [Int.mul_neg] at hneg
    have hlt0 : s * x < 0 := by
      have h1 := Int.add_lt_add_left hneg (s * x)
      rw [Int.add_zero, Int.add_right_neg] at h1
      exact h1
    exact absurd (Int.lt_trans hsx hlt0) (Int.lt_irrefl 0)
  · rw [heq, Int.mul_zero] at hsx
    exact absurd hsx (Int.lt_irrefl 0)
  · exact hgt

private theorem int_mul_neg_of_pos_of_neg {a b : Int} (ha : 0 < a) (hb : b < 0) : a * b < 0 := by
  have h1 : 0 < a * (-b) := Int.mul_pos ha (int_neg_pos_of_neg hb)
  rw [Int.mul_neg] at h1
  have h2 := Int.add_lt_add_left h1 (a * b)
  rw [Int.add_zero, Int.add_right_neg] at h2
  exact h2

private theorem int_mul_neg_right {s x : Int} (hs : 0 < s) (hsx : s * x < 0) : x < 0 := by
  rcases Int.lt_trichotomy x 0 with hlt | heq | hgt
  · exact hlt
  · rw [heq, Int.mul_zero] at hsx
    exact absurd hsx (Int.lt_irrefl 0)
  · have hp : 0 < s * x := Int.mul_pos hs hgt
    exact absurd (Int.lt_trans hp hsx) (Int.lt_irrefl 0)

private theorem int_mul_eq_zero_right {s x : Int} (hs : s ≠ 0) (hsx : s * x = 0) : x = 0 := by
  rcases Int.lt_trichotomy s 0 with hslt | hseq | hsgt
  · have hns : 0 < -s := int_neg_pos_of_neg hslt
    have hnsx : (-s) * x = 0 := by rw [Int.neg_mul, hsx, Int.neg_zero]
    rcases Int.lt_trichotomy x 0 with hxlt | hxeq | hxgt
    · have h1 := int_mul_neg_of_pos_of_neg hns hxlt
      rw [hnsx] at h1; exact absurd h1 (Int.lt_irrefl 0)
    · exact hxeq
    · have h1 := Int.mul_pos hns hxgt
      rw [hnsx] at h1; exact absurd h1 (Int.lt_irrefl 0)
  · exact absurd hseq hs
  · rcases Int.lt_trichotomy x 0 with hxlt | hxeq | hxgt
    · have h1 := int_mul_neg_of_pos_of_neg hsgt hxlt
      rw [hsx] at h1; exact absurd h1 (Int.lt_irrefl 0)
    · exact hxeq
    · have h1 := Int.mul_pos hsgt hxgt
      rw [hsx] at h1; exact absurd h1 (Int.lt_irrefl 0)

private theorem int_mul_left_cancel {s x y : Int} (hs : s ≠ 0) (h : s * x = s * y) : x = y := by
  have hsub : s * (x - y) = 0 := by
    rw [Int.mul_sub, h, Int.sub_self]
  have hxy : x - y = 0 := int_mul_eq_zero_right hs hsub
  have h1 := congrArg (fun t => t + y) hxy
  rw [Int.sub_eq_add_neg, Int.add_assoc, Int.add_left_neg, Int.add_zero, Int.zero_add] at h1
  exact h1

private theorem int_sub_pos_of_lt {a b : Int} (h : a < b) : 0 < b - a := by
  have h1 := Int.add_lt_add_right h (-a)
  rw [Int.add_right_neg, ← Int.sub_eq_add_neg] at h1
  exact h1

private theorem int_add_sub_cancel (a b : Int) : a + b - b = a := by
  rw [Int.sub_eq_add_neg, Int.add_assoc, Int.add_right_neg, Int.add_zero]

private theorem int_sub_add_cancel (a b : Int) : a - b + b = a := by
  rw [Int.sub_eq_add_neg, Int.add_assoc, Int.add_left_neg, Int.add_zero]

private theorem int_sub_shift (a b c : Int) : (a + c) - (b + c) = a - b := by
  rw [Int.sub_eq_add_neg, Int.sub_eq_add_neg, Int.neg_add]
  have h : a + c + (-b + -c) = (a + -b) + (c + -c) := by ac_rfl
  rw [h, Int.add_right_neg, Int.add_zero]

private theorem int_mul_sub_add_cancel (u v : Int) : (u - v) + v = u :=
  int_sub_add_cancel u v

-- ============================================================================
-- Section 1: Exact 2x2 Sylvester & 3x3 / 4x4 Block Kron-Schur Identities
-- ============================================================================

/-- Exact determinant of a 2x2 integer matrix `[[a, b], [c, d]]`. -/
def det2 (a b c d : Int) : Int := a * d - b * c

/-- Exact symmetric 2x2 quadratic form `a x^2 + 2 b x y + c y^2`. -/
def quad2 (a b c x y : Int) : Int := a * x * x + 2 * b * x * y + c * y * y

/-- Exact determinant of a 3x3 integer matrix. -/
def det3 (a11 a12 a13 a21 a22 a23 a31 a32 a33 : Int) : Int :=
  a11 * det2 a22 a23 a32 a33 - a12 * det2 a21 a23 a31 a33 + a13 * det2 a21 a22 a31 a32

/-- 4-element integer row vector for exact 4x4 block determinants. -/
structure Vec4 where
  x0 : Int
  x1 : Int
  x2 : Int
  x3 : Int

/-- Scalar multiplication of a 4-element row vector. -/
def Vec4.scale (s : Int) (v : Vec4) : Vec4 :=
  ⟨s * v.x0, s * v.x1, s * v.x2, s * v.x3⟩

/-- Componentwise addition of two 4-element row vectors. -/
def Vec4.add (u v : Vec4) : Vec4 :=
  ⟨u.x0 + v.x0, u.x1 + v.x1, u.x2 + v.x2, u.x3 + v.x3⟩

/-- Exact determinant of a 4x4 integer matrix given by its four row vectors. -/
def det4 (r0 r1 r2 r3 : Vec4) : Int :=
  r0.x0 * det3 r1.x1 r1.x2 r1.x3 r2.x1 r2.x2 r2.x3 r3.x1 r3.x2 r3.x3
  - r0.x1 * det3 r1.x0 r1.x2 r1.x3 r2.x0 r2.x2 r2.x3 r3.x0 r3.x2 r3.x3
  + r0.x2 * det3 r1.x0 r1.x1 r1.x3 r2.x0 r2.x1 r2.x3 r3.x0 r3.x1 r3.x3
  - r0.x3 * det3 r1.x0 r1.x1 r1.x2 r2.x0 r2.x1 r2.x2 r3.x0 r3.x1 r3.x2

/-- Exact 2x2 integer matrix block. -/
structure Mat2 where
  m11 : Int
  m12 : Int
  m21 : Int
  m22 : Int

/-- Determinant of a `Mat2`. -/
def Mat2.det (M : Mat2) : Int := det2 M.m11 M.m12 M.m21 M.m22

/-- Classical adjugate of a `Mat2`. -/
def Mat2.adj (M : Mat2) : Mat2 := ⟨M.m22, -M.m12, -M.m21, M.m11⟩

/-- Product of two `Mat2` blocks. -/
def Mat2.mul (X Y : Mat2) : Mat2 :=
  ⟨X.m11 * Y.m11 + X.m12 * Y.m21, X.m11 * Y.m12 + X.m12 * Y.m22,
   X.m21 * Y.m11 + X.m22 * Y.m21, X.m21 * Y.m12 + X.m22 * Y.m22⟩

/-- Scalar multiple of a `Mat2` block. -/
def Mat2.scale (s : Int) (X : Mat2) : Mat2 :=
  ⟨s * X.m11, s * X.m12, s * X.m21, s * X.m22⟩

/-- Difference of two `Mat2` blocks. -/
def Mat2.sub (X Y : Mat2) : Mat2 :=
  ⟨X.m11 - Y.m11, X.m12 - Y.m12, X.m21 - Y.m21, X.m22 - Y.m22⟩

/-- Cleared-denominator Kron-reduced 2x2 reactive Jacobian `det(A)*D - C*adj(A)*B`. -/
def kronSchur2x2 (A B C D : Mat2) : Mat2 :=
  Mat2.sub (Mat2.scale A.det D) (Mat2.mul (Mat2.mul C A.adj) B)

/-- 4x4 block Jacobian determinant `det [[A, B], [C, D]]`. -/
def det4Block (A B C D : Mat2) : Int :=
  det4 ⟨A.m11, A.m12, B.m11, B.m12⟩
       ⟨A.m21, A.m22, B.m21, B.m22⟩
       ⟨C.m11, C.m12, D.m11, D.m12⟩
       ⟨C.m21, C.m22, D.m21, D.m22⟩

/-- Theorem 1: 2x2 determinant is transpose-invariant. -/
theorem det2_transpose (a b c d : Int) : det2 a c b d = det2 a b c d := by
  unfold det2
  rw [Int.mul_comm c b]

/-- Theorem 2: Exact Sylvester completion-of-squares identity for symmetric 2x2 forms. -/
theorem sym_quad2_completion (a b c x y : Int) :
    a * quad2 a b c x y = (a * x + b * y) * (a * x + b * y) + det2 a b b c * (y * y) := by
  unfold quad2 det2
  rw [int_two_mul b]
  simp only [Int.mul_add, Int.add_mul, Int.sub_eq_add_neg, Int.neg_mul]
  have h1 : a * (a * x * x) + (a * (b * x * y) + a * (b * x * y)) + a * (c * y * y) =
      a * x * (a * x) + (b * y * (a * x) + a * x * (b * y)) + (b * y * (b * y) + -(b * b * (y * y))) + a * c * (y * y) := by
    have hcancel : b * y * (b * y) + -(b * b * (y * y)) = 0 := by
      have heq : b * y * (b * y) = b * b * (y * y) := by ac_rfl
      rw [heq, Int.add_right_neg]
    rw [hcancel, Int.add_zero]
    have t1 : a * (a * x * x) = a * x * (a * x) := by ac_rfl
    have t2 : a * (b * x * y) = b * y * (a * x) := by ac_rfl
    have t3 : a * (b * x * y) = a * x * (b * y) := by ac_rfl
    have t4 : a * (c * y * y) = a * c * (y * y) := by ac_rfl
    rw [t1, t4]
    have hmid : a * (b * x * y) + a * (b * x * y) = b * y * (a * x) + a * x * (b * y) := by
      rw [← t2, ← t3]
    rw [hmid]
  rw [h1]
  ac_rfl

/-- Theorem 3: Sylvester 2x2 PSD sufficiency (`a > 0`, `det >= 0` implies `quad2 >= 0`). -/
theorem sylvester_2x2_psd {a b c : Int} (ha : 0 < a) (hd : 0 ≤ det2 a b b c) (x y : Int) :
    0 ≤ quad2 a b c x y := by
  have h1 : 0 ≤ (a * x + b * y) * (a * x + b * y) := int_sq_nonneg (a * x + b * y)
  have h2 : 0 ≤ det2 a b b c * (y * y) := Int.mul_nonneg hd (int_sq_nonneg y)
  have h3 : 0 ≤ a * quad2 a b c x y := by
    rw [sym_quad2_completion]
    exact int_add_nonneg h1 h2
  exact int_mul_nonneg_right ha h3

/-- Theorem 4: Sylvester 2x2 strict PD sufficiency (`a > 0`, `det > 0` implies `quad2 > 0` on nonzero vectors). -/
theorem sylvester_2x2_pd {a b c : Int} (ha : 0 < a) (hd : 0 < det2 a b b c)
    {x y : Int} (hnz : x ≠ 0 ∨ y ≠ 0) :
    0 < quad2 a b c x y := by
  have hsum : 0 < (a * x + b * y) * (a * x + b * y) + det2 a b b c * (y * y) := by
    by_cases hy : y = 0
    · have hx : x ≠ 0 := by
        cases hnz with
        | inl h => exact h
        | inr h => exact absurd hy h
      have hax : a * x ≠ 0 := by
        intro h0
        have ha0 : a ≠ 0 := fun hz => by rw [hz] at ha; exact Int.lt_irrefl 0 ha
        exact hx (int_mul_eq_zero_right ha0 h0)
      rw [hy, Int.mul_zero, Int.add_zero, Int.mul_zero, Int.mul_zero, Int.add_zero]
      exact int_sq_pos_of_ne_zero hax
    · have hterm2 : 0 < det2 a b b c * (y * y) := Int.mul_pos hd (int_sq_pos_of_ne_zero hy)
      exact int_add_pos_of_nonneg_of_pos (int_sq_nonneg (a * x + b * y)) hterm2
  have hmul : 0 < a * quad2 a b c x y := by
    rw [sym_quad2_completion]
    exact hsum
  exact int_mul_pos_right ha hmul

/-- Theorem 5: Explicit Schur null-direction witness of strict instability when `a > 0` and `det < 0`. -/
theorem sylvester_2x2_indef_witness {a b c : Int} (ha : 0 < a) (hd : det2 a b b c < 0) :
    quad2 a b c (-b) a < 0 := by
  have hcomp := sym_quad2_completion a b c (-b) a
  have hzero : a * (-b) + b * a = 0 := by
    rw [Int.mul_neg, Int.mul_comm b a, Int.add_left_neg]
  rw [hzero, Int.mul_zero, Int.zero_add] at hcomp
  have haa : 0 < a * a := Int.mul_pos ha ha
  have hneg : det2 a b b c * (a * a) < 0 := by
    rw [Int.mul_comm]
    exact int_mul_neg_of_pos_of_neg haa hd
  rw [← hcomp] at hneg
  exact int_mul_neg_right ha hneg

/-- Theorem 6: Exact 3x3 scalar Kron-reduction Schur-complement determinant expansion. -/
theorem kron_schur_3x3_det_identity (a b u c d v e f w : Int) :
    det3 a b u c d v e f w =
      det2 a b c d * w - (e * (d * u - b * v) + f * (a * v - c * u)) := by
  unfold det3 det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.mul_neg, Int.neg_mul,
             Int.neg_add, Int.neg_neg]
  have t1 : a * (d * w) = a * d * w := by ac_rfl
  have t2 : -(a * (v * f)) = -(f * (a * v)) := by ac_rfl
  have t3 : -(b * (c * w)) = -(b * c * w) := by ac_rfl
  have t4 : b * (v * e) = e * (b * v) := by ac_rfl
  have t5 : u * (c * f) = f * (c * u) := by ac_rfl
  have t6 : -(u * (d * e)) = -(e * (d * u)) := by ac_rfl
  rw [t1, t2, t3, t4, t5, t6]
  ac_rfl

-- Helper lemmas for row operations on exact 4x4 determinants (used to prove Theorem 7 cleanly)
private theorem det2_add_row1 (a b c d e f : Int) :
    det2 (a + e) (b + f) c d = det2 a b c d + det2 e f c d := by
  unfold det2
  simp only [Int.add_mul, Int.sub_eq_add_neg, Int.neg_add]
  ac_rfl

private theorem det2_add_row2 (a b c d e f : Int) :
    det2 a b (c + e) (d + f) = det2 a b c d + det2 a b e f := by
  unfold det2
  simp only [Int.mul_add, Int.sub_eq_add_neg, Int.neg_add]
  ac_rfl

private theorem det2_scale_row1 (s a b c d : Int) :
    det2 (s * a) (s * b) c d = s * det2 a b c d := by
  unfold det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : s * a * d = s * (a * d) := by ac_rfl
  have h2 : -(s * b * c) = -(s * (b * c)) := by ac_rfl
  rw [h1, h2]

private theorem det2_scale_row2 (s a b c d : Int) :
    det2 a b (s * c) (s * d) = s * det2 a b c d := by
  unfold det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : a * (s * d) = s * (a * d) := by ac_rfl
  have h2 : -(b * (s * c)) = -(s * (b * c)) := by ac_rfl
  rw [h1, h2]

private theorem det2_dup (a b : Int) : det2 a b a b = 0 := by
  unfold det2
  rw [Int.mul_comm b a, Int.sub_self]

private theorem det3_scale_row2 (s a11 a12 a13 a21 a22 a23 a31 a32 a33 : Int) :
    det3 a11 a12 a13 (s * a21) (s * a22) (s * a23) a31 a32 a33 =
      s * det3 a11 a12 a13 a21 a22 a23 a31 a32 a33 := by
  unfold det3
  rw [det2_scale_row1, det2_scale_row1, det2_scale_row1]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : a11 * (s * det2 a22 a23 a32 a33) = s * (a11 * det2 a22 a23 a32 a33) := by ac_rfl
  have h2 : -(a12 * (s * det2 a21 a23 a31 a33)) = -(s * (a12 * det2 a21 a23 a31 a33)) := by ac_rfl
  have h3 : a13 * (s * det2 a21 a22 a31 a32) = s * (a13 * det2 a21 a22 a31 a32) := by ac_rfl
  rw [h1, h2, h3]

private theorem det3_scale_row3 (s a11 a12 a13 a21 a22 a23 a31 a32 a33 : Int) :
    det3 a11 a12 a13 a21 a22 a23 (s * a31) (s * a32) (s * a33) =
      s * det3 a11 a12 a13 a21 a22 a23 a31 a32 a33 := by
  unfold det3
  rw [det2_scale_row2, det2_scale_row2, det2_scale_row2]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : a11 * (s * det2 a22 a23 a32 a33) = s * (a11 * det2 a22 a23 a32 a33) := by ac_rfl
  have h2 : -(a12 * (s * det2 a21 a23 a31 a33)) = -(s * (a12 * det2 a21 a23 a31 a33)) := by ac_rfl
  have h3 : a13 * (s * det2 a21 a22 a31 a32) = s * (a13 * det2 a21 a22 a31 a32) := by ac_rfl
  rw [h1, h2, h3]

private theorem det3_add_row2 (a11 a12 a13 a21 a22 a23 b21 b22 b23 a31 a32 a33 : Int) :
    det3 a11 a12 a13 (a21 + b21) (a22 + b22) (a23 + b23) a31 a32 a33 =
      det3 a11 a12 a13 a21 a22 a23 a31 a32 a33 + det3 a11 a12 a13 b21 b22 b23 a31 a32 a33 := by
  unfold det3
  rw [det2_add_row1, det2_add_row1, det2_add_row1]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.neg_add]
  ac_rfl

private theorem det3_add_row3 (a11 a12 a13 a21 a22 a23 a31 a32 a33 b31 b32 b33 : Int) :
    det3 a11 a12 a13 a21 a22 a23 (a31 + b31) (a32 + b32) (a33 + b33) =
      det3 a11 a12 a13 a21 a22 a23 a31 a32 a33 + det3 a11 a12 a13 a21 a22 a23 b31 b32 b33 := by
  unfold det3
  rw [det2_add_row2, det2_add_row2, det2_add_row2]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.neg_add]
  ac_rfl

private theorem det3_dup12 (a b c d e f : Int) : det3 a b c a b c d e f = 0 := by
  unfold det3 det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg, Int.neg_add, Int.neg_neg]
  have t1 : a * (b * f) = b * (a * f) := by ac_rfl
  have t2 : a * (c * e) = c * (a * e) := by ac_rfl
  have t3 : b * (c * d) = c * (b * d) := by ac_rfl
  rw [t1, t2, t3]
  have h : b * (a * f) + -(c * (a * e)) + (-(b * (a * f)) + c * (b * d)) + (c * (a * e) + -(c * (b * d))) =
      (b * (a * f) + -(b * (a * f))) + (c * (a * e) + -(c * (a * e))) + (c * (b * d) + -(c * (b * d))) := by ac_rfl
  rw [h, Int.add_right_neg, Int.add_right_neg, Int.add_right_neg, Int.add_zero, Int.add_zero]

private theorem det3_dup13 (a b c d e f : Int) : det3 a b c d e f a b c = 0 := by
  unfold det3 det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg, Int.neg_add, Int.neg_neg]
  have t1 : a * (e * c) = c * (a * e) := by ac_rfl
  have t2 : a * (f * b) = b * (a * f) := by ac_rfl
  have t3 : b * (d * c) = c * (d * b) := by ac_rfl
  have t4 : c * (e * a) = c * (a * e) := by ac_rfl
  have t5 : b * (f * a) = b * (a * f) := by ac_rfl
  have t6 : c * (d * b) = c * (d * b) := rfl
  rw [t1, t2, t3, t4, t5]
  have h : c * (a * e) + -(b * (a * f)) + (-(c * (d * b)) + b * (a * f)) + (c * (d * b) + -(c * (a * e))) =
      (c * (a * e) + -(c * (a * e))) + (b * (a * f) + -(b * (a * f))) + (c * (d * b) + -(c * (d * b))) := by ac_rfl
  rw [h, Int.add_right_neg, Int.add_right_neg, Int.add_right_neg, Int.add_zero, Int.add_zero]

private theorem det4_scale_r2 (s : Int) (r0 r1 r2 r3 : Vec4) :
    det4 r0 r1 (Vec4.scale s r2) r3 = s * det4 r0 r1 r2 r3 := by
  unfold det4 Vec4.scale
  dsimp
  rw [det3_scale_row2, det3_scale_row2, det3_scale_row2, det3_scale_row2]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : r0.x0 * (s * det3 r1.x1 r1.x2 r1.x3 r2.x1 r2.x2 r2.x3 r3.x1 r3.x2 r3.x3) =
      s * (r0.x0 * det3 r1.x1 r1.x2 r1.x3 r2.x1 r2.x2 r2.x3 r3.x1 r3.x2 r3.x3) := by ac_rfl
  have h2 : -(r0.x1 * (s * det3 r1.x0 r1.x2 r1.x3 r2.x0 r2.x2 r2.x3 r3.x0 r3.x2 r3.x3)) =
      -(s * (r0.x1 * det3 r1.x0 r1.x2 r1.x3 r2.x0 r2.x2 r2.x3 r3.x0 r3.x2 r3.x3)) := by ac_rfl
  have h3 : r0.x2 * (s * det3 r1.x0 r1.x1 r1.x3 r2.x0 r2.x1 r2.x3 r3.x0 r3.x1 r3.x3) =
      s * (r0.x2 * det3 r1.x0 r1.x1 r1.x3 r2.x0 r2.x1 r2.x3 r3.x0 r3.x1 r3.x3) := by ac_rfl
  have h4 : -(r0.x3 * (s * det3 r1.x0 r1.x1 r1.x2 r2.x0 r2.x1 r2.x2 r3.x0 r3.x1 r3.x2)) =
      -(s * (r0.x3 * det3 r1.x0 r1.x1 r1.x2 r2.x0 r2.x1 r2.x2 r3.x0 r3.x1 r3.x2)) := by ac_rfl
  rw [h1, h2, h3, h4]

private theorem det4_scale_r3 (s : Int) (r0 r1 r2 r3 : Vec4) :
    det4 r0 r1 r2 (Vec4.scale s r3) = s * det4 r0 r1 r2 r3 := by
  unfold det4 Vec4.scale
  dsimp
  rw [det3_scale_row3, det3_scale_row3, det3_scale_row3, det3_scale_row3]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : r0.x0 * (s * det3 r1.x1 r1.x2 r1.x3 r2.x1 r2.x2 r2.x3 r3.x1 r3.x2 r3.x3) =
      s * (r0.x0 * det3 r1.x1 r1.x2 r1.x3 r2.x1 r2.x2 r2.x3 r3.x1 r3.x2 r3.x3) := by ac_rfl
  have h2 : -(r0.x1 * (s * det3 r1.x0 r1.x2 r1.x3 r2.x0 r2.x2 r2.x3 r3.x0 r3.x2 r3.x3)) =
      -(s * (r0.x1 * det3 r1.x0 r1.x2 r1.x3 r2.x0 r2.x2 r2.x3 r3.x0 r3.x2 r3.x3)) := by ac_rfl
  have h3 : r0.x2 * (s * det3 r1.x0 r1.x1 r1.x3 r2.x0 r2.x1 r2.x3 r3.x0 r3.x1 r3.x3) =
      s * (r0.x2 * det3 r1.x0 r1.x1 r1.x3 r2.x0 r2.x1 r2.x3 r3.x0 r3.x1 r3.x3) := by ac_rfl
  have h4 : -(r0.x3 * (s * det3 r1.x0 r1.x1 r1.x2 r2.x0 r2.x1 r2.x2 r3.x0 r3.x1 r3.x2)) =
      -(s * (r0.x3 * det3 r1.x0 r1.x1 r1.x2 r2.x0 r2.x1 r2.x2 r3.x0 r3.x1 r3.x2)) := by ac_rfl
  rw [h1, h2, h3, h4]

private theorem det4_add_r2 (r0 r1 a b r3 : Vec4) :
    det4 r0 r1 (Vec4.add a b) r3 = det4 r0 r1 a r3 + det4 r0 r1 b r3 := by
  unfold det4 Vec4.add
  dsimp
  rw [det3_add_row2, det3_add_row2, det3_add_row2, det3_add_row2]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.neg_add]
  ac_rfl

private theorem det4_add_r3 (r0 r1 r2 a b : Vec4) :
    det4 r0 r1 r2 (Vec4.add a b) = det4 r0 r1 r2 a + det4 r0 r1 r2 b := by
  unfold det4 Vec4.add
  dsimp
  rw [det3_add_row3, det3_add_row3, det3_add_row3, det3_add_row3]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.neg_add]
  ac_rfl

private theorem det4_dup12 (r0 r1 r3 : Vec4) : det4 r0 r1 r1 r3 = 0 := by
  unfold det4
  rw [det3_dup12, det3_dup12, det3_dup12, det3_dup12]
  simp only [Int.mul_zero, Int.sub_self, Int.add_zero]

private theorem det4_dup13 (r0 r1 r2 : Vec4) : det4 r0 r1 r2 r1 = 0 := by
  unfold det4
  rw [det3_dup13, det3_dup13, det3_dup13, det3_dup13]
  simp only [Int.mul_zero, Int.sub_self, Int.add_zero]

private theorem det4_dup02 (r0 r1 r3 : Vec4) : det4 r0 r1 r0 r3 = 0 := by
  unfold det4 det3 det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg, Int.neg_add, Int.neg_neg]
  -- Pair off all 24 monomials: each pair (r0.xi * r0.xj) cancels with opposite sign.
  have p1 : r0.x0 * (r1.x1 * (r0.x2 * r3.x3)) = r0.x2 * (r1.x1 * (r0.x0 * r3.x3)) := by ac_rfl
  have p2 : r0.x0 * (r1.x1 * (r0.x3 * r3.x2)) = r0.x3 * (r1.x1 * (r0.x0 * r3.x2)) := by ac_rfl
  have p3 : r0.x0 * (r1.x2 * (r0.x1 * r3.x3)) = r0.x1 * (r1.x2 * (r0.x0 * r3.x3)) := by ac_rfl
  have p4 : r0.x0 * (r1.x2 * (r0.x3 * r3.x1)) = r0.x3 * (r1.x2 * (r0.x0 * r3.x1)) := by ac_rfl
  have p5 : r0.x0 * (r1.x3 * (r0.x1 * r3.x2)) = r0.x1 * (r1.x3 * (r0.x0 * r3.x2)) := by ac_rfl
  have p6 : r0.x0 * (r1.x3 * (r0.x2 * r3.x1)) = r0.x2 * (r1.x3 * (r0.x0 * r3.x1)) := by ac_rfl
  have p7 : r0.x1 * (r1.x0 * (r0.x2 * r3.x3)) = r0.x2 * (r1.x0 * (r0.x1 * r3.x3)) := by ac_rfl
  have p8 : r0.x1 * (r1.x0 * (r0.x3 * r3.x2)) = r0.x3 * (r1.x0 * (r0.x1 * r3.x2)) := by ac_rfl
  have p9 : r0.x1 * (r1.x2 * (r0.x3 * r3.x0)) = r0.x3 * (r1.x2 * (r0.x1 * r3.x0)) := by ac_rfl
  have p10 : r0.x1 * (r1.x3 * (r0.x2 * r3.x0)) = r0.x2 * (r1.x3 * (r0.x1 * r3.x0)) := by ac_rfl
  have p11 : r0.x2 * (r1.x0 * (r0.x3 * r3.x1)) = r0.x3 * (r1.x0 * (r0.x2 * r3.x1)) := by ac_rfl
  have p12 : r0.x2 * (r1.x1 * (r0.x3 * r3.x0)) = r0.x3 * (r1.x1 * (r0.x2 * r3.x0)) := by ac_rfl
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12]
  have h :
    r0.x2 * (r1.x1 * (r0.x0 * r3.x3)) + -(r0.x3 * (r1.x1 * (r0.x0 * r3.x2))) +
      (-(r0.x1 * (r1.x2 * (r0.x0 * r3.x3))) + r0.x3 * (r1.x2 * (r0.x0 * r3.x1))) +
      (r0.x1 * (r1.x3 * (r0.x0 * r3.x2)) + -(r0.x2 * (r1.x3 * (r0.x0 * r3.x1)))) +
      (-(r0.x2 * (r1.x0 * (r0.x1 * r3.x3))) + r0.x3 * (r1.x0 * (r0.x1 * r3.x2)) +
        (r0.x1 * (r1.x2 * (r0.x0 * r3.x3)) + -(r0.x3 * (r1.x2 * (r0.x1 * r3.x0)))) +
        (-(r0.x1 * (r1.x3 * (r0.x0 * r3.x2))) + r0.x2 * (r1.x3 * (r0.x1 * r3.x0)))) +
      (r0.x2 * (r1.x0 * (r0.x1 * r3.x3)) + -(r0.x3 * (r1.x0 * (r0.x2 * r3.x1))) +
        (-(r0.x2 * (r1.x1 * (r0.x0 * r3.x3))) + r0.x3 * (r1.x1 * (r0.x2 * r3.x0))) +
        (r0.x2 * (r1.x3 * (r0.x0 * r3.x1)) + -(r0.x2 * (r1.x3 * (r0.x1 * r3.x0))))) +
      (-(r0.x3 * (r1.x0 * (r0.x1 * r3.x2))) + r0.x3 * (r1.x0 * (r0.x2 * r3.x1)) +
        (r0.x3 * (r1.x1 * (r0.x0 * r3.x2)) + -(r0.x3 * (r1.x1 * (r0.x2 * r3.x0)))) +
        (-(r0.x3 * (r1.x2 * (r0.x0 * r3.x1))) + r0.x3 * (r1.x2 * (r0.x1 * r3.x0)))) =
    (r0.x2 * (r1.x1 * (r0.x0 * r3.x3)) + -(r0.x2 * (r1.x1 * (r0.x0 * r3.x3)))) +
    (r0.x3 * (r1.x1 * (r0.x0 * r3.x2)) + -(r0.x3 * (r1.x1 * (r0.x0 * r3.x2)))) +
    (r0.x1 * (r1.x2 * (r0.x0 * r3.x3)) + -(r0.x1 * (r1.x2 * (r0.x0 * r3.x3)))) +
    (r0.x3 * (r1.x2 * (r0.x0 * r3.x1)) + -(r0.x3 * (r1.x2 * (r0.x0 * r3.x1)))) +
    (r0.x1 * (r1.x3 * (r0.x0 * r3.x2)) + -(r0.x1 * (r1.x3 * (r0.x0 * r3.x2)))) +
    (r0.x2 * (r1.x3 * (r0.x0 * r3.x1)) + -(r0.x2 * (r1.x3 * (r0.x0 * r3.x1)))) +
    (r0.x2 * (r1.x0 * (r0.x1 * r3.x3)) + -(r0.x2 * (r1.x0 * (r0.x1 * r3.x3)))) +
    (r0.x3 * (r1.x0 * (r0.x1 * r3.x2)) + -(r0.x3 * (r1.x0 * (r0.x1 * r3.x2)))) +
    (r0.x3 * (r1.x2 * (r0.x1 * r3.x0)) + -(r0.x3 * (r1.x2 * (r0.x1 * r3.x0)))) +
    (r0.x2 * (r1.x3 * (r0.x1 * r3.x0)) + -(r0.x2 * (r1.x3 * (r0.x1 * r3.x0)))) +
    (r0.x3 * (r1.x0 * (r0.x2 * r3.x1)) + -(r0.x3 * (r1.x0 * (r0.x2 * r3.x1)))) +
    (r0.x3 * (r1.x1 * (r0.x2 * r3.x0)) + -(r0.x3 * (r1.x1 * (r0.x2 * r3.x0)))) := by ac_rfl
  rw [h]
  simp only [Int.add_right_neg, Int.add_zero]

private theorem det4_dup03 (r0 r1 r2 : Vec4) : det4 r0 r1 r2 r0 = 0 := by
  unfold det4 det3 det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg, Int.neg_add, Int.neg_neg]
  have p1 : r0.x0 * (r1.x1 * (r2.x2 * r0.x3)) = r0.x3 * (r1.x1 * (r2.x2 * r0.x0)) := by ac_rfl
  have p2 : r0.x0 * (r1.x1 * (r2.x3 * r0.x2)) = r0.x2 * (r1.x1 * (r2.x3 * r0.x0)) := by ac_rfl
  have p3 : r0.x0 * (r1.x2 * (r2.x1 * r0.x3)) = r0.x3 * (r1.x2 * (r2.x1 * r0.x0)) := by ac_rfl
  have p4 : r0.x0 * (r1.x2 * (r2.x3 * r0.x1)) = r0.x1 * (r1.x2 * (r2.x3 * r0.x0)) := by ac_rfl
  have p5 : r0.x0 * (r1.x3 * (r2.x1 * r0.x2)) = r0.x2 * (r1.x3 * (r2.x1 * r0.x0)) := by ac_rfl
  have p6 : r0.x0 * (r1.x3 * (r2.x2 * r0.x1)) = r0.x1 * (r1.x3 * (r2.x2 * r0.x0)) := by ac_rfl
  have p7 : r0.x1 * (r1.x0 * (r2.x2 * r0.x3)) = r0.x3 * (r1.x0 * (r2.x2 * r0.x1)) := by ac_rfl
  have p8 : r0.x1 * (r1.x0 * (r2.x3 * r0.x2)) = r0.x2 * (r1.x0 * (r2.x3 * r0.x1)) := by ac_rfl
  have p9 : r0.x1 * (r1.x2 * (r2.x0 * r0.x3)) = r0.x3 * (r1.x2 * (r2.x0 * r0.x1)) := by ac_rfl
  have p10 : r0.x1 * (r1.x3 * (r2.x0 * r0.x2)) = r0.x2 * (r1.x3 * (r2.x0 * r0.x1)) := by ac_rfl
  have p11 : r0.x2 * (r1.x0 * (r2.x1 * r0.x3)) = r0.x3 * (r1.x0 * (r2.x1 * r0.x2)) := by ac_rfl
  have p12 : r0.x2 * (r1.x1 * (r2.x0 * r0.x3)) = r0.x3 * (r1.x1 * (r2.x0 * r0.x2)) := by ac_rfl
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12]
  have h :
    r0.x3 * (r1.x1 * (r2.x2 * r0.x0)) + -(r0.x2 * (r1.x1 * (r2.x3 * r0.x0))) +
      (-(r0.x3 * (r1.x2 * (r2.x1 * r0.x0))) + r0.x1 * (r1.x2 * (r2.x3 * r0.x0))) +
      (r0.x2 * (r1.x3 * (r2.x1 * r0.x0)) + -(r0.x1 * (r1.x3 * (r2.x2 * r0.x0)))) +
      (-(r0.x3 * (r1.x0 * (r2.x2 * r0.x1))) + r0.x2 * (r1.x0 * (r2.x3 * r0.x1)) +
        (r0.x3 * (r1.x2 * (r2.x0 * r0.x1)) + -(r0.x1 * (r1.x2 * (r2.x3 * r0.x0)))) +
        (-(r0.x2 * (r1.x3 * (r2.x0 * r0.x1))) + r0.x1 * (r1.x3 * (r2.x2 * r0.x0)))) +
      (r0.x3 * (r1.x0 * (r2.x1 * r0.x2)) + -(r0.x2 * (r1.x0 * (r2.x3 * r0.x1))) +
        (-(r0.x3 * (r1.x1 * (r2.x0 * r0.x2))) + r0.x2 * (r1.x1 * (r2.x3 * r0.x0))) +
        (r0.x2 * (r1.x3 * (r2.x0 * r0.x1)) + -(r0.x2 * (r1.x3 * (r2.x1 * r0.x0))))) +
      (-(r0.x3 * (r1.x0 * (r2.x1 * r0.x2))) + r0.x3 * (r1.x0 * (r2.x2 * r0.x1)) +
        (r0.x3 * (r1.x1 * (r2.x0 * r0.x2)) + -(r0.x3 * (r1.x1 * (r2.x2 * r0.x0)))) +
        (-(r0.x3 * (r1.x2 * (r2.x0 * r0.x1))) + r0.x3 * (r1.x2 * (r2.x1 * r0.x0)))) =
    (r0.x3 * (r1.x1 * (r2.x2 * r0.x0)) + -(r0.x3 * (r1.x1 * (r2.x2 * r0.x0)))) +
    (r0.x2 * (r1.x1 * (r2.x3 * r0.x0)) + -(r0.x2 * (r1.x1 * (r2.x3 * r0.x0)))) +
    (r0.x3 * (r1.x2 * (r2.x1 * r0.x0)) + -(r0.x3 * (r1.x2 * (r2.x1 * r0.x0)))) +
    (r0.x1 * (r1.x2 * (r2.x3 * r0.x0)) + -(r0.x1 * (r1.x2 * (r2.x3 * r0.x0)))) +
    (r0.x2 * (r1.x3 * (r2.x1 * r0.x0)) + -(r0.x2 * (r1.x3 * (r2.x1 * r0.x0)))) +
    (r0.x1 * (r1.x3 * (r2.x2 * r0.x0)) + -(r0.x1 * (r1.x3 * (r2.x2 * r0.x0)))) +
    (r0.x3 * (r1.x0 * (r2.x2 * r0.x1)) + -(r0.x3 * (r1.x0 * (r2.x2 * r0.x1)))) +
    (r0.x2 * (r1.x0 * (r2.x3 * r0.x1)) + -(r0.x2 * (r1.x0 * (r2.x3 * r0.x1)))) +
    (r0.x3 * (r1.x2 * (r2.x0 * r0.x1)) + -(r0.x3 * (r1.x2 * (r2.x0 * r0.x1)))) +
    (r0.x2 * (r1.x3 * (r2.x0 * r0.x1)) + -(r0.x2 * (r1.x3 * (r2.x0 * r0.x1)))) +
    (r0.x3 * (r1.x0 * (r2.x1 * r0.x2)) + -(r0.x3 * (r1.x0 * (r2.x1 * r0.x2)))) +
    (r0.x3 * (r1.x1 * (r2.x0 * r0.x2)) + -(r0.x3 * (r1.x1 * (r2.x0 * r0.x2)))) := by ac_rfl
  rw [h]
  simp only [Int.add_right_neg, Int.add_zero]

private theorem det4_block_upper (A B M : Mat2) :
    det4 ⟨A.m11, A.m12, B.m11, B.m12⟩
         ⟨A.m21, A.m22, B.m21, B.m22⟩
         ⟨0, 0, M.m11, M.m12⟩
         ⟨0, 0, M.m21, M.m22⟩ = A.det * M.det := by
  unfold det4 det3 Mat2.det det2
  simp only [Int.zero_mul, Int.mul_zero, Int.add_zero,
             Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.mul_neg, Int.neg_mul,
             Int.neg_add, Int.neg_neg, Int.neg_zero]
  have t1 : A.m11 * (A.m22 * (M.m11 * M.m22)) = A.m11 * A.m22 * (M.m11 * M.m22) := by ac_rfl
  have t2 : -(A.m11 * (A.m22 * (M.m12 * M.m21))) = -(A.m11 * A.m22 * (M.m12 * M.m21)) := by ac_rfl
  have t3 : -(A.m12 * (A.m21 * (M.m11 * M.m22))) = -(A.m12 * A.m21 * (M.m11 * M.m22)) := by ac_rfl
  have t4 : A.m12 * (A.m21 * (M.m12 * M.m21)) = A.m12 * A.m21 * (M.m12 * M.m21) := by ac_rfl
  rw [t1, t2, t3, t4]
  ac_rfl

private theorem kron_elim_entry_x0 (a11 a12 a21 a22 c1 c2 : Int) :
    (a11 * a22 - a12 * a21) * c1 + -(c1 * a22 + c2 * -a21) * a11 + -(c1 * -a12 + c2 * a11) * a21 = 0 := by
  simp only [Int.sub_eq_add_neg, Int.add_mul, Int.neg_add, Int.neg_mul,
             Int.mul_neg, Int.neg_neg]
  have t1 : a11 * a22 * c1 = c1 * a22 * a11 := by ac_rfl
  have t2 : a12 * a21 * c1 = c1 * a12 * a21 := by ac_rfl
  have t3 : c2 * a21 * a11 = c2 * a11 * a21 := by ac_rfl
  rw [t1, t2, t3]
  have h : c1 * a22 * a11 + -(c1 * a12 * a21) + (-(c1 * a22 * a11) + c2 * a11 * a21) +
      (c1 * a12 * a21 + -(c2 * a11 * a21)) =
      (c1 * a22 * a11 + -(c1 * a22 * a11)) + (c1 * a12 * a21 + -(c1 * a12 * a21)) +
      (c2 * a11 * a21 + -(c2 * a11 * a21)) := by ac_rfl
  rw [h]
  simp only [Int.add_right_neg, Int.add_zero]

private theorem kron_elim_entry_x1 (a11 a12 a21 a22 c1 c2 : Int) :
    (a11 * a22 - a12 * a21) * c2 + -(c1 * a22 + c2 * -a21) * a12 + -(c1 * -a12 + c2 * a11) * a22 = 0 := by
  simp only [Int.sub_eq_add_neg, Int.add_mul, Int.neg_add, Int.neg_mul,
             Int.mul_neg, Int.neg_neg]
  have t1 : a11 * a22 * c2 = c2 * a11 * a22 := by ac_rfl
  have t2 : a12 * a21 * c2 = c2 * a21 * a12 := by ac_rfl
  have t3 : c1 * a22 * a12 = c1 * a12 * a22 := by ac_rfl
  rw [t1, t2, t3]
  have h : c2 * a11 * a22 + -(c2 * a21 * a12) + (-(c1 * a12 * a22) + c2 * a21 * a12) +
      (c1 * a12 * a22 + -(c2 * a11 * a22)) =
      (c2 * a11 * a22 + -(c2 * a11 * a22)) + (c2 * a21 * a12 + -(c2 * a21 * a12)) +
      (c1 * a12 * a22 + -(c1 * a12 * a22)) := by ac_rfl
  rw [h]
  simp only [Int.add_right_neg, Int.add_zero]

private theorem kron_elim_entry_rhs (detA dval k1 k2 b1 b2 : Int) :
    detA * dval + -k1 * b1 + -k2 * b2 = detA * dval - (k1 * b1 + k2 * b2) := by
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_mul]
  ac_rfl

/-- Theorem 7: Exact 4x4 block Kron-reduction Schur-complement determinant identity.
    For `J_PF = [[A, B], [C, D]]` with invertible 2x2 angle block `A = J_{P,theta}`
    and cleared Kron-reduced reactive Jacobian `M_R = det(A)*D - C*adj(A)*B`,
    `det(A) * det(J_PF) = det(M_R)` identically over `Int`. -/
theorem kron_schur_block2x2_det_identity (A B C D : Mat2) (hA : A.det ≠ 0) :
    A.det * det4Block A B C D = (kronSchur2x2 A B C D).det := by
  let r0 : Vec4 := ⟨A.m11, A.m12, B.m11, B.m12⟩
  let r1 : Vec4 := ⟨A.m21, A.m22, B.m21, B.m22⟩
  let r2 : Vec4 := ⟨C.m11, C.m12, D.m11, D.m12⟩
  let r3 : Vec4 := ⟨C.m21, C.m22, D.m21, D.m22⟩
  let k11 : Int := C.m11 * A.m22 + C.m12 * (-A.m21)
  let k12 : Int := C.m11 * (-A.m12) + C.m12 * A.m11
  let k21 : Int := C.m21 * A.m22 + C.m22 * (-A.m21)
  let k22 : Int := C.m21 * (-A.m12) + C.m22 * A.m11
  let r2' : Vec4 := Vec4.add (Vec4.add (Vec4.scale A.det r2) (Vec4.scale (-k11) r0)) (Vec4.scale (-k12) r1)
  let r3' : Vec4 := Vec4.add (Vec4.add (Vec4.scale A.det r3) (Vec4.scale (-k21) r0)) (Vec4.scale (-k22) r1)
  have hr2 : det4 r0 r1 r2' r3 = A.det * det4 r0 r1 r2 r3 := by
    dsimp [r2']
    rw [det4_add_r2, det4_add_r2, det4_scale_r2, det4_scale_r2, det4_scale_r2,
        det4_dup02, det4_dup12, Int.mul_zero, Int.mul_zero, Int.add_zero, Int.add_zero]
  have hr3 : det4 r0 r1 r2' r3' = A.det * det4 r0 r1 r2' r3 := by
    dsimp [r3']
    rw [det4_add_r3, det4_add_r3, det4_scale_r3, det4_scale_r3, det4_scale_r3,
        det4_dup03, det4_dup13, Int.mul_zero, Int.mul_zero, Int.add_zero, Int.add_zero]
  have hcomb : det4 r0 r1 r2' r3' = A.det * (A.det * det4Block A B C D) := by
    rw [hr3, hr2]
    rfl
  let M : Mat2 := kronSchur2x2 A B C D
  have heq_r2' : r2' = ⟨0, 0, M.m11, M.m12⟩ := by
    dsimp [r2', r0, r1, r2, k11, k12, M, kronSchur2x2, Vec4.add, Vec4.scale,
           Mat2.sub, Mat2.scale, Mat2.mul, Mat2.adj, Mat2.det, det2]
    congr 1
    · exact kron_elim_entry_x0 A.m11 A.m12 A.m21 A.m22 C.m11 C.m12
    · exact kron_elim_entry_x1 A.m11 A.m12 A.m21 A.m22 C.m11 C.m12
    · exact kron_elim_entry_rhs (A.m11 * A.m22 - A.m12 * A.m21) D.m11
        (C.m11 * A.m22 + C.m12 * -A.m21) (C.m11 * -A.m12 + C.m12 * A.m11) B.m11 B.m21
    · exact kron_elim_entry_rhs (A.m11 * A.m22 - A.m12 * A.m21) D.m12
        (C.m11 * A.m22 + C.m12 * -A.m21) (C.m11 * -A.m12 + C.m12 * A.m11) B.m12 B.m22
  have heq_r3' : r3' = ⟨0, 0, M.m21, M.m22⟩ := by
    dsimp [r3', r0, r1, r3, k21, k22, M, kronSchur2x2, Vec4.add, Vec4.scale,
           Mat2.sub, Mat2.scale, Mat2.mul, Mat2.adj, Mat2.det, det2]
    congr 1
    · exact kron_elim_entry_x0 A.m11 A.m12 A.m21 A.m22 C.m21 C.m22
    · exact kron_elim_entry_x1 A.m11 A.m12 A.m21 A.m22 C.m21 C.m22
    · exact kron_elim_entry_rhs (A.m11 * A.m22 - A.m12 * A.m21) D.m21
        (C.m21 * A.m22 + C.m22 * -A.m21) (C.m21 * -A.m12 + C.m22 * A.m11) B.m11 B.m21
    · exact kron_elim_entry_rhs (A.m11 * A.m22 - A.m12 * A.m21) D.m22
        (C.m21 * A.m22 + C.m22 * -A.m21) (C.m21 * -A.m12 + C.m22 * A.m11) B.m12 B.m22
  have hupper : det4 r0 r1 r2' r3' = A.det * M.det := by
    rw [heq_r2', heq_r3']
    exact det4_block_upper A B M
  have hboth : A.det * (A.det * det4Block A B C D) = A.det * M.det := by
    rw [← hcomb, hupper]
  exact int_mul_left_cancel hA hboth

/-- Theorem 8: Exact Kron-reduction determinant sign transfer whenever `det(J_{P,theta}) > 0`. -/
theorem kron_schur_sign_transfer (A B C D : Mat2) (hA : 0 < A.det) :
    (0 < det4Block A B C D ↔ 0 < (kronSchur2x2 A B C D).det) ∧
    (det4Block A B C D = 0 ↔ (kronSchur2x2 A B C D).det = 0) ∧
    (det4Block A B C D < 0 ↔ (kronSchur2x2 A B C D).det < 0) := by
  have hAne : A.det ≠ 0 := fun hz => by rw [hz] at hA; exact Int.lt_irrefl 0 hA
  have hid := kron_schur_block2x2_det_identity A B C D hAne
  refine ⟨?_, ?_, ?_⟩
  · constructor
    · intro h; rw [← hid]; exact Int.mul_pos hA h
    · intro h; rw [← hid] at h; exact int_mul_pos_right hA h
  · constructor
    · intro h; rw [← hid, h, Int.mul_zero]
    · intro h; rw [← hid] at h; exact int_mul_eq_zero_right hAne h
  · constructor
    · intro h; rw [← hid]; exact int_mul_neg_of_pos_of_neg hA h
    · intro h; rw [← hid] at h; exact int_mul_neg_right hA h

-- ============================================================================
-- Section 2: Kuramoto Swing-Equation Weighted-Laplacian Sum-of-Squares & Braess
-- ============================================================================

/-- Kuramoto swing-equation weighted-Laplacian energy `sum_{(i,j,w)} w*(v_i - v_j)^2`
    over an arbitrary finite edge list. -/
def kuramotoQuadForm : List (Nat × Nat × Int) → (Nat → Int) → Int
  | [], _ => 0
  | (i, j, w) :: rest, v =>
      w * ((v i - v j) * (v i - v j)) + kuramotoQuadForm rest v

/-- Explicit 3-bus swing-equation Hessian quadratic form `v^T H_swing v`. -/
def swingQuad3Bus (w01 w02 w12 v0 v1 v2 : Int) : Int :=
  (w01 + w02) * v0 * v0 + (w01 + w12) * v1 * v1 + (w02 + w12) * v2 * v2
  - 2 * w01 * v0 * v1 - 2 * w02 * v0 * v2 - 2 * w12 * v1 * v2

/-- Reduced 3-bus swing Hessian quadratic form (slack bus grounded: `v0 = 0`). -/
def swingReduced3Bus (w01 w02 w12 v1 v2 : Int) : Int :=
  quad2 (w01 + w12) (-w12) (w02 + w12) v1 v2

/-- Theorem 9: Arbitrary-graph Kuramoto weighted-Laplacian sum-of-squares nonnegativity
    when all corridor cosine weights satisfy `w_ij >= 0` (`|theta_i - theta_j| <= pi/2`). -/
theorem kuramoto_edge_sos_nonneg (edges : List (Nat × Nat × Int)) (v : Nat → Int)
    (hw : ∀ e ∈ edges, 0 ≤ e.2.2) :
    0 ≤ kuramotoQuadForm edges v := by
  induction edges with
  | nil =>
      exact Int.le_refl 0
  | cons hd tl ih =>
      rcases hd with ⟨i, j, w⟩
      unfold kuramotoQuadForm
      have hw_hd : 0 ≤ w := hw (i, j, w) (List.Mem.head tl)
      have hw_tl : ∀ e ∈ tl, 0 ≤ e.2.2 := fun e he => hw e (List.Mem.tail _ he)
      have hterm : 0 ≤ w * ((v i - v j) * (v i - v j)) :=
        Int.mul_nonneg hw_hd (int_sq_nonneg (v i - v j))
      exact int_add_nonneg hterm (ih hw_tl)

/-- Theorem 10: Arbitrary-graph uniform phase-shift invariance (`v_i -> v_i + c`). -/
theorem kuramoto_shift_invariant (edges : List (Nat × Nat × Int)) (v : Nat → Int) (c : Int) :
    kuramotoQuadForm edges (fun i => v i + c) = kuramotoQuadForm edges v := by
  induction edges with
  | nil => rfl
  | cons hd tl ih =>
      rcases hd with ⟨i, j, w⟩
      unfold kuramotoQuadForm
      rw [int_sub_shift (v i) (v j) c, ih]

/-- Theorem 11: Exact identity between 3-bus swing Hessian `v^T H_swing v` and
    edgewise sum-of-squares `w01*(v0-v1)^2 + w02*(v0-v2)^2 + w12*(v1-v2)^2`. -/
theorem kuramoto_laplacian_sos_3bus (w01 w02 w12 v0 v1 v2 : Int) :
    swingQuad3Bus w01 w02 w12 v0 v1 v2 =
      w01 * ((v0 - v1) * (v0 - v1)) +
      w02 * ((v0 - v2) * (v0 - v2)) +
      w12 * ((v1 - v2) * (v1 - v2)) := by
  unfold swingQuad3Bus
  rw [int_two_mul w01, int_two_mul w02, int_two_mul w12]
  simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.mul_neg, Int.neg_mul,
             Int.neg_add, Int.neg_neg]
  have a1 : w01 * v0 * v0 = w01 * (v0 * v0) := by ac_rfl
  have a2 : w02 * v0 * v0 = w02 * (v0 * v0) := by ac_rfl
  have a3 : w01 * v1 * v1 = w01 * (v1 * v1) := by ac_rfl
  have a4 : w12 * v1 * v1 = w12 * (v1 * v1) := by ac_rfl
  have a5 : w02 * v2 * v2 = w02 * (v2 * v2) := by ac_rfl
  have a6 : w12 * v2 * v2 = w12 * (v2 * v2) := by ac_rfl
  have b1 : w01 * v0 * v1 = w01 * (v0 * v1) := by ac_rfl
  have b2 : w01 * v0 * v1 = w01 * (v1 * v0) := by ac_rfl
  have b3 : w02 * v0 * v2 = w02 * (v0 * v2) := by ac_rfl
  have b4 : w02 * v0 * v2 = w02 * (v2 * v0) := by ac_rfl
  have b5 : w12 * v1 * v2 = w12 * (v1 * v2) := by ac_rfl
  have b6 : w12 * v1 * v2 = w12 * (v2 * v1) := by ac_rfl
  rw [a1, a2, a3, a4, a5, a6]
  have c1 : w01 * (v1 * v0) = w01 * (v0 * v1) := by ac_rfl
  have c2 : w02 * (v2 * v0) = w02 * (v0 * v2) := by ac_rfl
  have c3 : w12 * (v2 * v1) = w12 * (v1 * v2) := by ac_rfl
  rw [c1, c2, c3, b1, b3, b5]
  ac_rfl

/-- Theorem 12: Grounded 3-bus swing Hessian is strictly PD when spanning edges have
    `w01 > 0`, `w02 > 0`, and tie-line `w12 >= 0`. -/
theorem kuramoto_reduced_3bus_pd_when_pos {w01 w02 w12 v1 v2 : Int}
    (h01 : 0 < w01) (h02 : 0 < w02) (h12 : 0 ≤ w12) (hnz : v1 ≠ 0 ∨ v2 ≠ 0) :
    0 < swingReduced3Bus w01 w02 w12 v1 v2 := by
  have hid : swingReduced3Bus w01 w02 w12 v1 v2 =
      w01 * (v1 * v1) + w02 * (v2 * v2) + w12 * ((v1 - v2) * (v1 - v2)) := by
    unfold swingReduced3Bus quad2
    rw [int_two_mul (-w12)]
    simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.mul_neg, Int.neg_mul,
               Int.neg_add, Int.neg_neg]
    have t1 : w01 * v1 * v1 = w01 * (v1 * v1) := by ac_rfl
    have t2 : w12 * v1 * v1 = w12 * (v1 * v1) := by ac_rfl
    have t3 : w02 * v2 * v2 = w02 * (v2 * v2) := by ac_rfl
    have t4 : w12 * v2 * v2 = w12 * (v2 * v2) := by ac_rfl
    have t5 : w12 * v1 * v2 = w12 * (v1 * v2) := by ac_rfl
    have t6 : w12 * (v2 * v1) = w12 * (v1 * v2) := by ac_rfl
    rw [t1, t2, t3, t4, t5, t6]
    ac_rfl
  rw [hid]
  have ht3 : 0 ≤ w12 * ((v1 - v2) * (v1 - v2)) :=
    Int.mul_nonneg h12 (int_sq_nonneg (v1 - v2))
  cases hnz with
  | inl hv1 =>
      have ht1 : 0 < w01 * (v1 * v1) := Int.mul_pos h01 (int_sq_pos_of_ne_zero hv1)
      have ht2 : 0 ≤ w02 * (v2 * v2) := Int.mul_nonneg (Int.le_of_lt h02) (int_sq_nonneg v2)
      exact int_add_pos_of_pos_of_nonneg (int_add_pos_of_pos_of_nonneg ht1 ht2) ht3
  | inr hv2 =>
      have ht1 : 0 ≤ w01 * (v1 * v1) := Int.mul_nonneg (Int.le_of_lt h01) (int_sq_nonneg v1)
      have ht2 : 0 < w02 * (v2 * v2) := Int.mul_pos h02 (int_sq_pos_of_ne_zero hv2)
      exact int_add_pos_of_pos_of_nonneg (int_add_pos_of_nonneg_of_pos ht1 ht2) ht3

/-- Theorem 13: Single-corridor negative-cosine instability witness (`w < 0` past `pi/2`). -/
theorem kuramoto_single_corridor_instability {w : Int} (hw : w < 0) :
    kuramotoQuadForm [(0, 1, w)] (fun i => if i = 0 then 0 else 1) < 0 := by
  unfold kuramotoQuadForm
  dsimp only
  have hz : ((if (0 : Nat) = 0 then (0 : Int) else 1) - (if (1 : Nat) = 0 then (0 : Int) else 1)) *
      ((if (0 : Nat) = 0 then (0 : Int) else 1) - (if (1 : Nat) = 0 then (0 : Int) else 1)) = 1 := by
    decide
  rw [hz, Int.mul_one]
  change w + 0 < 0
  rw [Int.add_zero]
  exact hw

/-- Helper: Exact determinant of the 3-bus reduced parallel-ring swing Hessian. -/
private theorem swingReduced3Bus_det (w01 w02 w12 : Int) :
    det2 (w01 + w12) (-w12) (-w12) (w02 + w12) = w01 * w02 + w12 * (w01 + w02) := by
  unfold det2
  simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.neg_mul_neg]
  have h1 : w12 * w12 + -(w12 * w12) = 0 := Int.add_right_neg (w12 * w12)
  have hc : w01 * w12 = w12 * w01 := Int.mul_comm w01 w12
  rw [hc]
  have h2 : w01 * w02 + w12 * w02 + (w12 * w01 + w12 * w12) + -(w12 * w12) =
      w01 * w02 + (w12 * w01 + w12 * w02) + (w12 * w12 + -(w12 * w12)) := by ac_rfl
  rw [h2, h1, Int.add_zero]

/-- Theorem 14: Exact parallel-ring Braess stability threshold (strictly PD even when
    tie-line cosine `w12 < 0`, provided effective-resistance condition holds). -/
theorem kuramoto_braess_parallel_pd {w01 w02 w12 v1 v2 : Int}
    (hd1 : 0 < w01 + w12)
    (hdet : 0 < w01 * w02 + w12 * (w01 + w02))
    (hnz : v1 ≠ 0 ∨ v2 ≠ 0) :
    0 < swingReduced3Bus w01 w02 w12 v1 v2 := by
  unfold swingReduced3Bus
  have hdet' : 0 < det2 (w01 + w12) (-w12) (-w12) (w02 + w12) := by
    rw [swingReduced3Bus_det]; exact hdet
  exact sylvester_2x2_pd hd1 hdet' hnz

/-- Theorem 15: Exact parallel-ring Braess instability mode witness: the moment
    `w01*w02 + w12*(w01+w02) < 0`, mode `(v1, v2) = (w02, -w01)` gives negative energy. -/
theorem kuramoto_braess_parallel_instability_witness {w01 w02 w12 : Int}
    (h01 : 0 < w01) (h02 : 0 < w02)
    (hneg : w01 * w02 + w12 * (w01 + w02) < 0) :
    swingReduced3Bus w01 w02 w12 w02 (-w01) < 0 := by
  have hval : swingReduced3Bus w01 w02 w12 w02 (-w01) =
      (w01 + w02) * (w01 * w02 + w12 * (w01 + w02)) := by
    unfold swingReduced3Bus quad2
    rw [int_two_mul (-w12)]
    simp only [Int.add_mul, Int.mul_add, Int.mul_neg, Int.neg_mul,
               Int.neg_add, Int.neg_neg]
    have t1 : w01 * w02 * w02 = w02 * (w01 * w02) := by ac_rfl
    have t2 : w12 * w02 * w02 = w02 * (w12 * w02) := by ac_rfl
    have t3 : w12 * w02 * w01 = w01 * (w12 * w02) := by ac_rfl
    have t4 : w02 * w01 * w01 = w01 * (w01 * w02) := by ac_rfl
    have t5 : w12 * w01 * w01 = w01 * (w12 * w01) := by ac_rfl
    have t6 : w02 * (w12 * w01) = w01 * (w12 * w02) := by ac_rfl
    rw [t1, t2, t3, t4, t5, t6]
    ac_rfl
  rw [hval]
  have hsum : 0 < w01 + w02 := int_add_pos_of_pos_of_nonneg h01 (Int.le_of_lt h02)
  exact int_mul_neg_of_pos_of_neg hsum hneg

-- ============================================================================
-- Section 3: Dyadic Graded Diagonal Congruence (D M D) Sign & PSD Invariance
-- ============================================================================

/-- Exact integer power of two `2^e`. -/
def pow2Int : Nat → Int
  | 0 => 1
  | n + 1 => 2 * pow2Int n

/-- Exact integer sum `sum_{i=0}^{n-1} f i`. -/
def sumN : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumN n f + f n

/-- Exact integer product `prod_{i=0}^{n-1} f i`. -/
def prodN : Nat → (Nat → Int) → Int
  | 0, _ => 1
  | n + 1, f => prodN n f * f n

/-- Exact n-dimensional quadratic form `v^T M v = sum_{i<n} sum_{j<n} v_i * M(i,j) * v_j`. -/
def quadFormN (n : Nat) (M : Nat → Nat → Int) (v : Nat → Int) : Int :=
  sumN n (fun i => sumN n (fun j => v i * M i j * v j))

/-- Diagonal congruence `D M D` with diagonal vector `d`. -/
def diagCong (d : Nat → Int) (M : Nat → Nat → Int) : Nat → Nat → Int :=
  fun i j => d i * M i j * d j

private theorem sumN_congr {n : Nat} {f g : Nat → Int} (h : ∀ i, i < n → f i = g i) :
    sumN n f = sumN n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
      unfold sumN
      rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

private theorem sumN_add (n : Nat) (f g : Nat → Int) :
    sumN n (fun i => f i + g i) = sumN n f + sumN n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
      unfold sumN
      dsimp only
      rw [ih]
      ac_rfl

private theorem sumN_mul_left (n : Nat) (c : Int) (f : Nat → Int) :
    sumN n (fun i => c * f i) = c * sumN n f := by
  induction n with
  | zero => unfold sumN; rw [Int.mul_zero]
  | succ k ih =>
      unfold sumN
      dsimp only
      rw [ih, Int.mul_add]

private theorem sumN_nonneg {n : Nat} {f : Nat → Int} (h : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumN n f := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ k ih =>
      unfold sumN
      exact int_add_nonneg (ih (fun i hi => h i (Nat.lt_succ_of_lt hi))) (h k (Nat.lt_succ_self k))

private theorem sumN_le {n : Nat} {f g : Nat → Int} (h : ∀ i, i < n → f i ≤ g i) :
    sumN n f ≤ sumN n g := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ k ih =>
      unfold sumN
      exact Int.add_le_add (ih (fun i hi => h i (Nat.lt_succ_of_lt hi))) (h k (Nat.lt_succ_self k))

private theorem sumN_pos_of_nonneg_of_exists_pos {n : Nat} {f : Nat → Int}
    (hnn : ∀ i, i < n → 0 ≤ f i) (hex : ∃ i, i < n ∧ 0 < f i) :
    0 < sumN n f := by
  induction n with
  | zero =>
      rcases hex with ⟨i, hi, _⟩
      exact absurd hi (Nat.not_lt_zero i)
  | succ k ih =>
      unfold sumN
      rcases hex with ⟨i, hi, hpos⟩
      rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hi) with rfl | hlt
      · exact int_add_pos_of_nonneg_of_pos
          (sumN_nonneg (fun j hj => hnn j (Nat.lt_succ_of_lt hj))) hpos
      · exact int_add_pos_of_pos_of_nonneg
          (ih (fun j hj => hnn j (Nat.lt_succ_of_lt hj)) ⟨i, hlt, hpos⟩)
          (hnn k (Nat.lt_succ_self k))

private theorem sumN_zeros (m : Nat) : sumN m (fun _ => 0) = 0 := by
  induction m with
  | zero => rfl
  | succ r ihr => unfold sumN; rw [ihr, Int.add_zero]

private theorem sumN_single (n k : Nat) (val : Int) (hk : k < n) :
    sumN n (fun j => if k = j then val else 0) = val := by
  induction n with
  | zero => exact absurd hk (Nat.not_lt_zero k)
  | succ m ih =>
      unfold sumN
      rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hk) with rfl | hlt
      · have hzero : sumN k (fun j => if k = j then val else 0) = 0 := by
          have hc : sumN k (fun j => if k = j then val else 0) = sumN k (fun _ => 0) :=
            sumN_congr (fun j hj => by
              have hne : k ≠ j := fun heq => by rw [heq] at hj; exact Nat.lt_irrefl j hj
              simp [hne])
          rw [hc, sumN_zeros]
        rw [hzero, Int.zero_add]
        simp
      · have hne : k ≠ m := fun heq => by rw [heq] at hlt; exact Nat.lt_irrefl m hlt
        rw [ih hlt]
        simp [hne]

/-- Theorem 16: Every dyadic scaling factor `2^e` is strictly positive over `Int`. -/
theorem pow2Int_pos (e : Nat) : 0 < pow2Int e := by
  induction e with
  | zero => unfold pow2Int; decide
  | succ k ih =>
      unfold pow2Int
      have h2 : (0 : Int) < 2 := by decide
      exact Int.mul_pos h2 ih

/-- Theorem 17: Exact 2x2 diagonal congruence determinant scaling `det(D M D) = (d1*d2)^2 det(M)`. -/
theorem congruence_det2_scale (d1 d2 a b c d : Int) :
    det2 (d1 * a * d1) (d1 * b * d2) (d2 * c * d1) (d2 * d * d2) =
      (d1 * d2) * (d1 * d2) * det2 a b c d := by
  unfold det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : d1 * a * d1 * (d2 * d * d2) = d1 * d2 * (d1 * d2) * (a * d) := by ac_rfl
  have h2 : d1 * b * d2 * (d2 * c * d1) = d1 * d2 * (d1 * d2) * (b * c) := by ac_rfl
  rw [h1, h2]

/-- Theorem 18: Exact 3x3 diagonal congruence determinant scaling `det(D M D) = (d1*d2*d3)^2 det(M)`. -/
theorem congruence_det3_scale (d1 d2 d3 a11 a12 a13 a21 a22 a23 a31 a32 a33 : Int) :
    det3 (d1 * a11 * d1) (d1 * a12 * d2) (d1 * a13 * d3)
         (d2 * a21 * d1) (d2 * a22 * d2) (d2 * a23 * d3)
         (d3 * a31 * d1) (d3 * a32 * d2) (d3 * a33 * d3) =
      (d1 * d2 * d3) * (d1 * d2 * d3) * det3 a11 a12 a13 a21 a22 a23 a31 a32 a33 := by
  unfold det3 det2
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg, Int.neg_add, Int.neg_neg]
  have s1 : d1 * a11 * d1 * (d2 * a22 * d2 * (d3 * a33 * d3)) =
      d1 * d2 * d3 * (d1 * d2 * d3) * (a11 * (a22 * a33)) := by ac_rfl
  have s2 : d1 * a11 * d1 * (d2 * a23 * d3 * (d3 * a32 * d2)) =
      d1 * d2 * d3 * (d1 * d2 * d3) * (a11 * (a23 * a32)) := by ac_rfl
  have s3 : d1 * a12 * d2 * (d2 * a21 * d1 * (d3 * a33 * d3)) =
      d1 * d2 * d3 * (d1 * d2 * d3) * (a12 * (a21 * a33)) := by ac_rfl
  have s4 : d1 * a12 * d2 * (d2 * a23 * d3 * (d3 * a31 * d1)) =
      d1 * d2 * d3 * (d1 * d2 * d3) * (a12 * (a23 * a31)) := by ac_rfl
  have s5 : d1 * a13 * d3 * (d2 * a21 * d1 * (d3 * a32 * d2)) =
      d1 * d2 * d3 * (d1 * d2 * d3) * (a13 * (a21 * a32)) := by ac_rfl
  have s6 : d1 * a13 * d3 * (d2 * a22 * d2 * (d3 * a31 * d1)) =
      d1 * d2 * d3 * (d1 * d2 * d3) * (a13 * (a22 * a31)) := by ac_rfl
  rw [s1, s2, s3, s4, s5, s6]

/-- Theorem 19: Strict positive scalar multiplication preserves exact sign (`>0`, `=0`, `<0`). -/
theorem pos_scale_sign_invariant {s x : Int} (hs : 0 < s) :
    (0 < s * x ↔ 0 < x) ∧ (s * x = 0 ↔ x = 0) ∧ (s * x < 0 ↔ x < 0) := by
  have hsne : s ≠ 0 := fun hz => by rw [hz] at hs; exact Int.lt_irrefl 0 hs
  refine ⟨⟨int_mul_pos_right hs, Int.mul_pos hs⟩,
          ⟨int_mul_eq_zero_right hsne, fun hx => by rw [hx, Int.mul_zero]⟩,
          ⟨int_mul_neg_right hs, int_mul_neg_of_pos_of_neg hs⟩⟩

/-- Theorem 20: Exact n-dimensional congruence quadratic-form identity
    `v^T (D M D) v = (D v)^T M (D v)`. -/
theorem congruence_quadFormN_identity (n : Nat) (d : Nat → Int) (M : Nat → Nat → Int) (v : Nat → Int) :
    quadFormN n (diagCong d M) v = quadFormN n M (fun i => d i * v i) := by
  unfold quadFormN diagCong
  apply sumN_congr
  intro i _
  apply sumN_congr
  intro j _
  dsimp only
  ac_rfl

/-- Helper: Homogeneous quadratic scaling `quadFormN n M (c * w) = (c * c) * quadFormN n M w`. -/
private theorem quadFormN_scale_vec (n : Nat) (M : Nat → Nat → Int) (c : Int) (w : Nat → Int) :
    quadFormN n M (fun i => c * w i) = (c * c) * quadFormN n M w := by
  unfold quadFormN
  rw [← sumN_mul_left]
  apply sumN_congr
  intro i _
  rw [← sumN_mul_left]
  apply sumN_congr
  intro j _
  dsimp only
  ac_rfl

/-- Helper: Product of all entries of `d` over `[0, n)` except index `i`. -/
private def prodExcept (i : Nat) : Nat → (Nat → Int) → Int
  | 0, _ => 1
  | k + 1, d => if k = i then prodExcept i k d else prodExcept i k d * d k

private theorem prodExcept_mul_self (n i : Nat) (d : Nat → Int) (hi : i < n) :
    d i * prodExcept i n d = prodN n d := by
  induction n with
  | zero => exact absurd hi (Nat.not_lt_zero i)
  | succ k ih =>
      unfold prodN prodExcept
      rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hi) with rfl | hlt
      · have hrest : prodExcept i i d = prodN i d := by
          clear ih
          have gen : ∀ m, m ≤ i → prodExcept i m d = prodN m d := by
            intro m hm
            induction m with
            | zero => rfl
            | succ r ihr =>
                unfold prodExcept prodN
                have hne : r ≠ i := fun heq => by
                  rw [heq] at hm; exact Nat.not_succ_le_self i hm
                simp [hne, ihr (Nat.le_of_lt hm)]
          exact gen i (Nat.le_refl i)
        simp [hrest, Int.mul_comm]
      · have hne : k ≠ i := fun heq => by rw [heq] at hlt; exact Nat.lt_irrefl i hlt
        simp only [hne, ↓reduceIte]
        rw [← Int.mul_assoc, ih hlt]

private theorem prodN_pos {n : Nat} {d : Nat → Int} (hd : ∀ i, i < n → 0 < d i) :
    0 < prodN n d := by
  induction n with
  | zero => unfold prodN; decide
  | succ k ih =>
      unfold prodN
      exact Int.mul_pos (ih (fun i hi => hd i (Nat.lt_succ_of_lt hi))) (hd k (Nat.lt_succ_self k))

/-- Theorem 21: Bidirectional n-dimensional PSD invariance under positive diagonal congruence `D M D`. -/
theorem congruence_quadFormN_psd_iff (n : Nat) (d : Nat → Int) (M : Nat → Nat → Int)
    (hd : ∀ i, i < n → 0 < d i) :
    (∀ v, 0 ≤ quadFormN n M v) ↔ (∀ v, 0 ≤ quadFormN n (diagCong d M) v) := by
  constructor
  · intro hM v
    rw [congruence_quadFormN_identity]
    exact hM (fun i => d i * v i)
  · intro hD w
    let v : Nat → Int := fun i => prodExcept i n d * w i
    have hnonneg : 0 ≤ quadFormN n M (fun i => d i * v i) := by
      rw [← congruence_quadFormN_identity]
      exact hD v
    have hmatch : quadFormN n M (fun i => d i * v i) = quadFormN n M (fun i => prodN n d * w i) := by
      unfold quadFormN
      apply sumN_congr
      intro i hi
      apply sumN_congr
      intro j hj
      have hdi : d i * v i = prodN n d * w i := by
        dsimp [v]
        rw [← Int.mul_assoc, prodExcept_mul_self n i d hi]
      have hdj : d j * v j = prodN n d * w j := by
        dsimp [v]
        rw [← Int.mul_assoc, prodExcept_mul_self n j d hj]
      dsimp only
      rw [hdi, hdj]
    rw [hmatch, quadFormN_scale_vec] at hnonneg
    have hPpos : 0 < prodN n d * prodN n d := Int.mul_pos (prodN_pos hd) (prodN_pos hd)
    exact int_mul_nonneg_right hPpos hnonneg

/-- Theorem 22: Bidirectional n-dimensional strict-PD invariance under positive diagonal congruence `D M D`. -/
theorem congruence_quadFormN_pd_iff (n : Nat) (d : Nat → Int) (M : Nat → Nat → Int)
    (hd : ∀ i, i < n → 0 < d i) :
    (∀ v, (∃ i, i < n ∧ v i ≠ 0) → 0 < quadFormN n M v) ↔
    (∀ v, (∃ i, i < n ∧ v i ≠ 0) → 0 < quadFormN n (diagCong d M) v) := by
  constructor
  · intro hM v ⟨k, hk, hvk⟩
    rw [congruence_quadFormN_identity]
    apply hM (fun i => d i * v i)
    refine ⟨k, hk, ?_⟩
    intro h0
    have hdk : d k ≠ 0 := fun hz => by
      have hp := hd k hk; rw [hz] at hp; exact Int.lt_irrefl 0 hp
    exact hvk (int_mul_eq_zero_right hdk h0)
  · intro hD w ⟨k, hk, hwk⟩
    let v : Nat → Int := fun i => prodExcept i n d * w i
    have hPpos : 0 < prodN n d := prodN_pos hd
    have hPne : prodN n d ≠ 0 := fun hz => by rw [hz] at hPpos; exact Int.lt_irrefl 0 hPpos
    have hvk : v k ≠ 0 := by
      intro h0
      have hmul : d k * v k = 0 := by rw [h0, Int.mul_zero]
      have heq : d k * v k = prodN n d * w k := by
        dsimp [v]; rw [← Int.mul_assoc, prodExcept_mul_self n k d hk]
      rw [heq] at hmul
      exact hwk (int_mul_eq_zero_right hPne hmul)
    have hpos : 0 < quadFormN n M (fun i => d i * v i) := by
      rw [← congruence_quadFormN_identity]
      exact hD v ⟨k, hk, hvk⟩
    have hmatch : quadFormN n M (fun i => d i * v i) = quadFormN n M (fun i => prodN n d * w i) := by
      unfold quadFormN
      apply sumN_congr
      intro i hi
      apply sumN_congr
      intro j hj
      have hdi : d i * v i = prodN n d * w i := by
        dsimp [v]; rw [← Int.mul_assoc, prodExcept_mul_self n i d hi]
      have hdj : d j * v j = prodN n d * w j := by
        dsimp [v]; rw [← Int.mul_assoc, prodExcept_mul_self n j d hj]
      dsimp only
      rw [hdi, hdj]
    rw [hmatch, quadFormN_scale_vec] at hpos
    exact int_mul_pos_right (Int.mul_pos hPpos hPpos) hpos

-- ============================================================================
-- Section 4: Shunt-Damping / Diagonal-Shift Stability Ejection (H + a I)
-- ============================================================================

/-- Squared Euclidean norm `sum_{i<n} v_i^2`. -/
def normSqN (n : Nat) (v : Nat → Int) : Int :=
  sumN n (fun i => v i * v i)

/-- Diagonally shifted matrix `H + a I`. -/
def diagShift (H : Nat → Nat → Int) (a : Int) : Nat → Nat → Int :=
  fun i j => if i = j then H i j + a else H i j

/-- Theorem 23: Squared Euclidean norm is always nonnegative. -/
theorem normSqN_nonneg (n : Nat) (v : Nat → Int) : 0 ≤ normSqN n v :=
  sumN_nonneg (fun i _ => int_sq_nonneg (v i))

/-- Theorem 24: Squared Euclidean norm is strictly positive for any nonzero vector. -/
theorem normSqN_pos_of_nonzero {n : Nat} {v : Nat → Int} (hnz : ∃ i, i < n ∧ v i ≠ 0) :
    0 < normSqN n v := by
  rcases hnz with ⟨i, hi, hvi⟩
  exact sumN_pos_of_nonneg_of_exists_pos
    (fun j _ => int_sq_nonneg (v j))
    ⟨i, hi, int_sq_pos_of_ne_zero hvi⟩

/-- Theorem 25: Exact n-dimensional diagonal-shift quadratic-form identity
    `v^T (H + a I) v = v^T H v + a * ||v||_2^2`. -/
theorem quadFormN_diag_shift_identity (n : Nat) (H : Nat → Nat → Int) (a : Int) (v : Nat → Int) :
    quadFormN n (diagShift H a) v = quadFormN n H v + a * normSqN n v := by
  unfold quadFormN diagShift normSqN
  have hrow : ∀ i, i < n →
      sumN n (fun j => v i * (if i = j then H i j + a else H i j) * v j) =
      sumN n (fun j => v i * H i j * v j) + a * (v i * v i) := by
    intro i hi
    have hsplit : sumN n (fun j => v i * (if i = j then H i j + a else H i j) * v j) =
        sumN n (fun j => (v i * H i j * v j) + (if i = j then a * (v i * v i) else 0)) := by
      apply sumN_congr
      intro j _
      by_cases hij : i = j
      · subst hij
        simp only [↓reduceIte, Int.mul_add, Int.add_mul]
        have heq : v i * a * v i = a * (v i * v i) := by ac_rfl
        rw [heq]
      · simp [hij]
    rw [hsplit, sumN_add, sumN_single n i (a * (v i * v i)) hi]
  rw [sumN_congr hrow, sumN_add, sumN_mul_left]

/-- Theorem 26: Monotonicity of shunt-damping shift (`a <= b` increases quadratic energy). -/
theorem diag_shift_monotone (n : Nat) (H : Nat → Nat → Int) {a b : Int} (hab : a ≤ b) (v : Nat → Int) :
    quadFormN n (diagShift H a) v ≤ quadFormN n (diagShift H b) v := by
  rw [quadFormN_diag_shift_identity, quadFormN_diag_shift_identity]
  have hdiff : 0 ≤ b - a := by
    have h1 := Int.add_le_add_right hab (-a)
    rw [Int.add_right_neg, ← Int.sub_eq_add_neg] at h1
    exact h1
  have hmul : a * normSqN n v ≤ b * normSqN n v := by
    have hnn := Int.mul_nonneg hdiff (normSqN_nonneg n v)
    rw [Int.sub_mul] at hnn
    have h2 := Int.add_le_add_right hnn (a * normSqN n v)
    rw [Int.zero_add, int_sub_add_cancel] at h2
    exact h2
  exact Int.add_le_add_left hmul (quadFormN n H v)

/-- Theorem 27: Strict-PD stability ejection threshold (`v^T H v >= -m ||v||^2` and `a > m`
    implies `H + a I` is strictly positive definite). -/
theorem diag_shift_ejection_pd (n : Nat) (H : Nat → Nat → Int) {m a : Int}
    (hlb : ∀ v, -(m * normSqN n v) ≤ quadFormN n H v)
    (ha : m < a) {v : Nat → Int} (hnz : ∃ i, i < n ∧ v i ≠ 0) :
    0 < quadFormN n (diagShift H a) v := by
  rw [quadFormN_diag_shift_identity]
  have hda : 0 < a - m := int_sub_pos_of_lt ha
  have hns : 0 < normSqN n v := normSqN_pos_of_nonzero hnz
  have hgap : 0 < (a - m) * normSqN n v := Int.mul_pos hda hns
  have hstep : -(m * normSqN n v) + a * normSqN n v ≤ quadFormN n H v + a * normSqN n v :=
    Int.add_le_add_right (hlb v) (a * normSqN n v)
  have heq : (a - m) * normSqN n v = -(m * normSqN n v) + a * normSqN n v := by
    rw [Int.sub_mul, Int.sub_eq_add_neg, Int.add_comm]
  rw [heq] at hgap
  exact Int.lt_of_lt_of_le hgap hstep

/-- Theorem 28: Under-compensation witness propagation: if `H + a I` is strictly negative on `v`,
    then every smaller shift `a' <= a` is strictly negative on the same witness `v`. -/
theorem diag_shift_undercompensation_monotone (n : Nat) (H : Nat → Nat → Int) {a a' : Int}
    {v : Nat → Int} (hw : quadFormN n (diagShift H a) v < 0) (hle : a' ≤ a) :
    quadFormN n (diagShift H a') v < 0 :=
  Int.lt_of_le_of_lt (diag_shift_monotone n H hle v) hw

-- ============================================================================
-- Section 5: Wilkinson-Tube Adaptive Guard, Rump Cholesky & Rayleigh Soundness
-- ============================================================================

/-- Exact integer sign function in `{-1, 0, +1}`. -/
def intSign (x : Int) : Int :=
  if 0 < x then 1 else if x < 0 then -1 else 0

/-- Two-tier adaptive Wilkinson-tube guard: fast-path outside `[-tau, +tau]`,
    exact zero-float oracle fallback inside the Wilkinson tube. -/
def adaptiveGuard (exactVal estVal tau : Int) : Int :=
  if tau < estVal then 1
  else if estVal + tau < 0 then -1
  else intSign exactVal

/-- Theorem 29: Positive Wilkinson-tube sign-sufficiency (`|est - exact| <= tau` and `est > tau` implies `exact > 0`). -/
theorem wilkinson_tube_pos_sound {exactVal estVal tau : Int}
    (hub : estVal - exactVal ≤ tau) (hgt : tau < estVal) :
    0 < exactVal := by
  have h1 : estVal - exactVal < estVal := Int.lt_of_le_of_lt hub hgt
  have h2 := Int.add_lt_add_right h1 exactVal
  rw [int_sub_add_cancel] at h2
  have h3 := Int.add_lt_add_left h2 (-estVal)
  rw [Int.add_left_neg, ← Int.add_assoc, Int.add_left_neg, Int.zero_add] at h3
  exact h3

/-- Theorem 30: Negative Wilkinson-tube sign-sufficiency (`|est - exact| <= tau` and `est + tau < 0` implies `exact < 0`). -/
theorem wilkinson_tube_neg_sound {exactVal estVal tau : Int}
    (hlb : -tau ≤ estVal - exactVal) (hlt : estVal + tau < 0) :
    exactVal < 0 := by
  have h1 := Int.add_le_add_right hlb (tau + exactVal)
  have hlhs : -tau + (tau + exactVal) = exactVal := by
    rw [← Int.add_assoc, Int.add_left_neg, Int.zero_add]
  have hrhs : (estVal - exactVal) + (tau + exactVal) = estVal + tau := by
    rw [Int.sub_eq_add_neg]
    have h : estVal + -exactVal + (tau + exactVal) = (estVal + tau) + (exactVal + -exactVal) := by ac_rfl
    rw [h, Int.add_right_neg, Int.add_zero]
  rw [hlhs, hrhs] at h1
  exact Int.lt_of_le_of_lt h1 hlt

/-- Theorem 31: Exact sign agreement everywhere outside the certified Wilkinson tube. -/
theorem wilkinson_tube_sign_agree {exactVal estVal tau : Int}
    (htau : 0 ≤ tau)
    (hlb : -tau ≤ estVal - exactVal)
    (hub : estVal - exactVal ≤ tau)
    (hout : tau < estVal ∨ estVal + tau < 0) :
    intSign estVal = intSign exactVal := by
  cases hout with
  | inl hgt =>
      have hest : 0 < estVal := Int.lt_of_le_of_lt htau hgt
      have hex : 0 < exactVal := wilkinson_tube_pos_sound hub hgt
      unfold intSign
      simp [hest, hex]
  | inr hlt =>
      have hest : estVal < 0 := by
        have h1 := Int.add_le_add_left htau estVal
        rw [Int.add_zero] at h1
        exact Int.lt_of_le_of_lt h1 hlt
      have hex : exactVal < 0 := wilkinson_tube_neg_sound hlb hlt
      have hest_not : ¬ (0 < estVal) := fun hp => Int.lt_irrefl 0 (Int.lt_trans hp hest)
      have hex_not : ¬ (0 < exactVal) := fun hp => Int.lt_irrefl 0 (Int.lt_trans hp hex)
      unfold intSign
      simp [hest_not, hex_not, hest, hex]

/-- Theorem 32: Zero-False-Safe soundness of the two-tier adaptive Wilkinson-tube guard
    (recovers `intSign exactVal` identically for every valid error bound `|est - exact| <= tau`). -/
theorem adaptive_guard_exact_soundness {exactVal estVal tau : Int}
    (hlb : -tau ≤ estVal - exactVal) (hub : estVal - exactVal ≤ tau) :
    adaptiveGuard exactVal estVal tau = intSign exactVal := by
  unfold adaptiveGuard
  by_cases hgt : tau < estVal
  · simp only [hgt, ↓reduceIte]
    have hex : 0 < exactVal := wilkinson_tube_pos_sound hub hgt
    unfold intSign
    simp [hex]
  · simp only [hgt, ↓reduceIte]
    by_cases hlt : estVal + tau < 0
    · simp only [hlt, ↓reduceIte]
      have hex : exactVal < 0 := wilkinson_tube_neg_sound hlb hlt
      have hex_not : ¬ (0 < exactVal) := fun hp => Int.lt_irrefl 0 (Int.lt_trans hp hex)
      unfold intSign
      simp [hex_not, hex]
    · simp only [hlt, ↓reduceIte]

/-- Theorem 33: Boundary sharpness witness: at `estVal = tau > 0` and `exactVal = 0`,
    the error bound `|estVal - exactVal| <= tau` holds while unguarded `intSign estVal = +1`
    commits a silent False-Safe blackout miss, whereas `adaptiveGuard` escalates to `0`. -/
theorem wilkinson_tube_sharpness_false_safe {tau : Int} (htau : 0 < tau) :
    intSign tau = 1 ∧
    intSign 0 = 0 ∧
    -tau ≤ tau - 0 ∧
    tau - 0 ≤ tau ∧
    adaptiveGuard 0 tau tau = 0 := by
  have hneg : -tau ≤ tau := by
    have h1 : -tau < 0 := by
      have ha := Int.add_lt_add_right htau (-tau)
      rw [Int.zero_add, Int.add_right_neg] at ha
      exact ha
    exact Int.le_of_lt (Int.lt_trans h1 htau)
  have hnot_gt : ¬ (tau < tau) := Int.lt_irrefl tau
  have hnot_lt : ¬ (tau + tau < 0) := by
    have hp : 0 < tau + tau := int_add_pos_of_pos_of_nonneg htau (Int.le_of_lt htau)
    intro hlt
    exact Int.lt_irrefl 0 (Int.lt_trans hp hlt)
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · unfold intSign; simp [htau]
  · unfold intSign; decide
  · rw [Int.sub_zero]; exact hneg
  · rw [Int.sub_zero]; exact Int.le_refl tau
  · unfold adaptiveGuard intSign
    simp [hnot_gt, hnot_lt]

/-- Theorem 34: Rump shifted-Cholesky PD soundness: if `H - alpha * I` is PSD and `alpha > 0`,
    then `H` is strictly positive definite. -/
theorem rump_shifted_pd_soundness (n : Nat) (H : Nat → Nat → Int) {alpha : Int}
    (hpsd : ∀ v, 0 ≤ quadFormN n (diagShift H (-alpha)) v)
    (halpha : 0 < alpha) {v : Nat → Int} (hnz : ∃ i, i < n ∧ v i ≠ 0) :
    0 < quadFormN n H v := by
  have h1 := hpsd v
  rw [quadFormN_diag_shift_identity, Int.neg_mul] at h1
  have h2 := Int.add_le_add_right h1 (alpha * normSqN n v)
  rw [Int.zero_add, Int.add_assoc, Int.add_left_neg, Int.add_zero] at h2
  have hpos : 0 < alpha * normSqN n v := Int.mul_pos halpha (normSqN_pos_of_nonzero hnz)
  exact Int.lt_of_lt_of_le hpos h2

/-- Theorem 35: Certified negative Rayleigh witness soundness: if `|qhat - v^T H v| <= err`
    and `qhat + err < 0`, then `v^T H v < 0` (proving `H` is strictly indefinite / not PSD). -/
theorem rayleigh_neg_witness_soundness (n : Nat) (H : Nat → Nat → Int) (v : Nat → Int)
    {qhat err : Int}
    (hlb : -err ≤ qhat - quadFormN n H v)
    (hlt : qhat + err < 0) :
    quadFormN n H v < 0 :=
  wilkinson_tube_neg_sound hlb hlt

end PowerGridKuramotoCerts
