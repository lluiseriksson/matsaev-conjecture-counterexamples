/-
  Matsaev counterexample: Lean 4 (Init only) formal core.

  (1) Telescoping lemma for two-step potentials on finitely supported integer sequences.
  (2) Certificate principle: a pointwise inequality g(x,y,z) <= K h(x) + Phi(x,y) - Phi(y,z)
      with Phi(0,0) = 0 implies the summed inequality sum g <= K sum h for every sequence
      vanishing outside a window.  (This is the discrete mechanism behind the upper bound
      ||P(S)||_p^p <= K; it is stated over Int, i.e. for rescaled rational data.)
  (3) The exact integer arithmetic behind the p = 3 lower bound
      ||P(T) v||_3^3 > 112 ||v||_3^3 for T, v, P(z) = 1 - (5/2) z - (5/2) z^2 of the paper.

  No proof holes and no compiled evaluation; axioms are printed at the end of the file.
-/

namespace Matsaev

/-- Partial sums `S N = sum_{n < N} u n`. -/
def psum (u : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => psum u n + u n

theorem psum_add (u w : Nat → Int) (N : Nat) :
    psum (fun n => u n + w n) N = psum u N + psum w N := by
  induction N with
  | zero => simp [psum]
  | succ n ih => simp only [psum, ih]; omega

theorem psum_le (u w : Nat → Int) (h : ∀ n, u n ≤ w n) (N : Nat) :
    psum u N ≤ psum w N := by
  induction N with
  | zero => exact Int.le_refl 0
  | succ n ih => exact Int.add_le_add ih (h n)

/-- Telescoping for a two-step potential. -/
theorem telescope (Φ : Int → Int → Int) (f : Nat → Int) (N : Nat) :
    psum (fun n => Φ (f (n + 2)) (f (n + 1)) - Φ (f (n + 1)) (f n)) N
      = Φ (f (N + 1)) (f N) - Φ (f 1) (f 0) := by
  induction N with
  | zero => simp [psum]
  | succ n ih =>
    simp only [psum, ih]
    have e : n + 1 + 1 = n + 2 := rfl
    rw [e]; omega

/-- The telescoping sum vanishes for sequences with zero boundary values when `Φ 0 0 = 0`. -/
theorem telescope_zero (Φ : Int → Int → Int) (hΦ : Φ 0 0 = 0) (f : Nat → Int) (N : Nat)
    (h0 : f 0 = 0) (h1 : f 1 = 0) (hN : f N = 0) (hN1 : f (N + 1) = 0) :
    psum (fun n => Φ (f (n + 2)) (f (n + 1)) - Φ (f (n + 1)) (f n)) N = 0 := by
  rw [telescope, h0, h1, hN, hN1, hΦ]; omega

/-- Partial sums of a pointwise scaled sequence. -/
theorem psum_mul (K : Int) (u : Nat → Int) (N : Nat) :
    psum (fun n => K * u n) N = K * psum u N := by
  induction N with
  | zero => simp [psum]
  | succ n ih => simp only [psum, ih, Int.mul_add]

/-- Certificate principle (discrete Bellman inequality). -/
theorem certificate_principle (g : Int → Int → Int → Int) (h : Int → Int) (K : Int)
    (Φ : Int → Int → Int) (hΦ : Φ 0 0 = 0)
    (hcert : ∀ x y z, g x y z ≤ K * h x + Φ x y - Φ y z)
    (f : Nat → Int) (N : Nat)
    (h0 : f 0 = 0) (h1 : f 1 = 0) (hN : f N = 0) (hN1 : f (N + 1) = 0) :
    psum (fun n => g (f (n + 2)) (f (n + 1)) (f n)) N
      ≤ K * psum (fun n => h (f (n + 2))) N := by
  have step := psum_le (fun n => g (f (n + 2)) (f (n + 1)) (f n))
    (fun n => K * h (f (n + 2)) + (Φ (f (n + 2)) (f (n + 1)) - Φ (f (n + 1)) (f n)))
    (fun n => by
      have hc := hcert (f (n + 2)) (f (n + 1)) (f n)
      rw [Int.add_sub_assoc] at hc
      exact hc) N
  rw [psum_add, psum_mul, telescope_zero Φ hΦ f N h0 h1 hN hN1, Int.add_zero] at step
  exact step

/-! ### Exact arithmetic of the p = 3 lower bound

`T = Tn / 10^6`, `v = vn / (5 * 10^5)`, `P(z) = 1 - (5/2) z - (5/2) z^2`.
Then `2 * 10^12 * P(T) = 2 * 10^12 I - 5 * 10^6 Tn - 5 Tn^2` is an integer matrix `Q`, and
`||P(T) v||_3^3 > 112 ||v||_3^3` is equivalent to
`|Q vn|_3^3 > 112 * (2 * 10^12)^3 * |vn|_3^3`. -/

def t11 : Int := 247155
def t12 : Int := 860779
def t21 : Int := -974127
def t22 : Int := 114008
def v1 : Int := 368202
def v2 : Int := 338271

/-- entries of `Tn^2` -/
def s11 : Int := t11 * t11 + t12 * t21
def s12 : Int := t11 * t12 + t12 * t22
def s21 : Int := t21 * t11 + t22 * t21
def s22 : Int := t21 * t12 + t22 * t22

def c : Int := 2 * 10 ^ 12
def q11 : Int := c - 5 * 10 ^ 6 * t11 - 5 * s11
def q12 : Int := - 5 * 10 ^ 6 * t12 - 5 * s12
def q21 : Int := - 5 * 10 ^ 6 * t21 - 5 * s21
def q22 : Int := c - 5 * 10 ^ 6 * t22 - 5 * s22

def w1 : Int := q11 * v1 + q12 * v2
def w2 : Int := q21 * v1 + q22 * v2

def absCube (x : Int) : Int := x.natAbs * x.natAbs * x.natAbs

theorem p3_lower_bound :
    112 * (c * c * c) * (absCube v1 + absCube v2) < absCube w1 + absCube w2 := by
  decide

/-- The strict margin, `||P(T)v||^3 / ||v||^3 > 113.8 > 112`. -/
theorem p3_lower_bound_margin :
    1138 * (c * c * c) * (absCube v1 + absCube v2) < 10 * (absCube w1 + absCube w2) := by
  decide

end Matsaev

#print axioms Matsaev.psum_add
#print axioms Matsaev.psum_le
#print axioms Matsaev.psum_mul
#print axioms Matsaev.telescope
#print axioms Matsaev.certificate_principle
#print axioms Matsaev.telescope_zero
#print axioms Matsaev.p3_lower_bound
#print axioms Matsaev.p3_lower_bound_margin
