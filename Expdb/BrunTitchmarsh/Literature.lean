/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.BrunTitchmarsh.Constants
public import Expdb.ExponentialSums.ExponentPairs
public import Mathlib.NumberTheory.LSeries.DirichletContinuation

/-!
# Literature statements and historical tables for Brun–Titchmarsh type theorems

This module records the remaining literature theorem statements and integral auxiliary functions
from the blueprint's Brun–Titchmarsh type theorems chapter (`brun-titchmarsh-chapter`), together
with the implication `Expdb.lintRichert_of_montgomeryVaughan`.
-/

@[expose] public section

open Filter MeasureTheory Topology

noncomputable section

namespace Expdb

/-! ## Conditional and small-modulus asymptotics -/

/-- The Generalized Riemann Hypothesis for Dirichlet `L`-functions: every zero of `L(s, χ)` in the
critical strip `0 < Re s < 1` lies on the critical line `Re s = 1 / 2`. -/
def GeneralizedRiemannHypothesisDirichlet : Prop :=
  ∀ (q : ℕ) [NeZero q] (χ : DirichletCharacter ℂ q) (s : ℂ),
    DirichletCharacter.LFunction χ s = 0 → 0 < s.re → s.re < 1 → s.re = 1 / 2

/-- Statement of Titchmarsh's conditional Brun–Titchmarsh asymptotic under GRH (1930)
(blueprint Theorem `titchmarsh-GRH-asymptotic`). -/
def BrunTitchmarshGRHStatement : Prop :=
  GeneralizedRiemannHypothesisDirichlet →
    ∃ C : ℝ, 0 < C ∧
      ∀ (x : ℝ) (q : ℕ) (a : ℤ),
        2 ≤ x → 0 < q → (q : ℝ) < x → Int.gcd a (q : ℤ) = 1 →
        |(primeCountingAP x (q : ℤ) a : ℝ) - offsetLogIntegral x / (Nat.totient q : ℝ)| ≤
          C * Real.sqrt x * Real.log x

/-- Statement of Walfisz's Siegel–Walfisz theorem (1936)
(blueprint Theorem `walfisz-small-q-asymptotic`). -/
def WalfiszSmallQStatement : Prop :=
  ∀ B : ℝ, 0 ≤ B →
    ∃ A C : ℝ, 0 < A ∧ 0 < C ∧
      ∀ (x : ℝ) (q : ℕ) (a : ℤ),
        2 ≤ x → 0 < q → (q : ℝ) ≤ (Real.log x) ^ B → Int.gcd a (q : ℤ) = 1 →
        |(primeCountingAP x (q : ℤ) a : ℝ) - offsetLogIntegral x / (Nat.totient q : ℝ)| ≤
          C * x * Real.exp (-A * Real.sqrt (Real.log x))

/-! ## Sharp finite-range upper bounds of van Lint–Richert and Montgomery–Vaughan -/

/-- Statement of van Lint and Richert's Brun–Titchmarsh inequality (1965)
(blueprint Theorem `lint-richert-1965`). -/
def LintRichertBrunTitchmarshStatement : Prop :=
  ∀ (x y : ℝ) (q : ℕ) (a : ℤ),
    0 ≤ x → 0 < q → (q : ℝ) < y → Int.gcd a (q : ℤ) = 1 →
    ((primeCountingAP (x + y) (q : ℤ) a - primeCountingAP x (q : ℤ) a : ℕ) : ℝ) <
      (2 * y / ((Nat.totient q : ℝ) * Real.log (y / (q : ℝ)))) *
        min (3 / 2 : ℝ) (1 + 6 / Real.log (y / (q : ℝ)))

/-- Statement of Montgomery and Vaughan's sharp Brun–Titchmarsh inequality (1973)
(blueprint Theorem `montgomery-vaughan-1973`). -/
def MontgomeryVaughanBrunTitchmarshStatement : Prop :=
  ∀ (x y : ℝ) (q : ℕ) (a : ℤ),
    0 ≤ x → 0 < q → (q : ℝ) < y → Int.gcd a (q : ℤ) = 1 →
    ((primeCountingAP (x + y) (q : ℤ) a - primeCountingAP x (q : ℤ) a : ℕ) : ℝ) <
      2 * y / ((Nat.totient q : ℝ) * Real.log (y / (q : ℝ)))

/-- Montgomery and Vaughan's inequality (`montgomery-vaughan-1973`) immediately implies van Lint
and Richert's inequality (`lint-richert-1965`). -/
theorem lintRichert_of_montgomeryVaughan
    (hMV : MontgomeryVaughanBrunTitchmarshStatement) :
    LintRichertBrunTitchmarshStatement := by
  intro x y q a hx hq hqy hcop
  have hq_pos : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr hq
  have hlog_pos : 0 < Real.log (y / (q : ℝ)) := Real.log_pos ((one_lt_div hq_pos).mpr hqy)
  have hφ_pos : (0 : ℝ) < (Nat.totient q : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr hq)
  have h1_le_min : (1 : ℝ) ≤ min (3 / 2 : ℝ) (1 + 6 / Real.log (y / (q : ℝ))) :=
    le_min (by norm_num) (le_add_of_nonneg_right (div_nonneg (by norm_num) hlog_pos.le))
  refine (hMV x y q a hx hq hqy hcop).trans_le ?_
  have hden_pos : 0 < (Nat.totient q : ℝ) * Real.log (y / (q : ℝ)) := mul_pos hφ_pos hlog_pos
  have hy_pos : 0 ≤ y := (hq_pos.trans hqy).le
  calc
    2 * y / ((Nat.totient q : ℝ) * Real.log (y / (q : ℝ)))
      = (2 * y / ((Nat.totient q : ℝ) * Real.log (y / (q : ℝ)))) * 1 := (mul_one _).symm
    _ ≤ (2 * y / ((Nat.totient q : ℝ) * Real.log (y / (q : ℝ)))) *
          min (3 / 2 : ℝ) (1 + 6 / Real.log (y / (q : ℝ))) :=
        mul_le_mul_of_nonneg_left h1_le_min
          (div_nonneg (mul_nonneg (by norm_num) hy_pos) hden_pos.le)

/-! ## Xi–Zheng integral constants and conversion from exponent pairs -/

/-- The integral auxiliary function `C₁(θ)` of Xi and Zheng (2025) appearing in blueprint Table
`bt-ctheta-table`. -/
def xiZhengC1 (θ : ℝ) : ℝ :=
  -(66 / (33 - 16 * θ)) * (∫ t in (2 : ℝ)..4, Real.log (t - 1) / t) +
    (8 / (4 - (3 + 7 / 64) * θ)) *
      (∫ t in ((8 - (7 + 7 / 32) * θ) / (4 * θ))..
          (165 * (4 - (3 + 7 / 64) * θ) / (4 * (33 - 16 * θ)) - 1 / 4),
        Real.log (t - 1) / t) +
    (8 / (4 - (1 + 7 / 64) * θ)) *
      (∫ t in max ((4 - (1 + 7 / 64) * θ) / (2 * (2 - 3 * θ)) - 5 / 4) 2..
          ((8 - (7 + 7 / 32) * θ) / (4 * θ)),
        Real.log (t - 1) / t)

/-- The prime-modulus integral auxiliary function `C₂(θ)` of Xi and Zheng (2025) appearing in
blueprint Table `bt-ctheta-table`. -/
def xiZhengC2 (θ : ℝ) : ℝ :=
  -(66 / (33 - 16 * θ)) * (∫ t in (2 : ℝ)..4, Real.log (t - 1) / t) +
    (16 / (8 - 7 * θ)) *
      (∫ t in ((8 - 7 * θ) / (4 * θ))..(165 * (8 - 7 * θ) / (8 * (33 - 16 * θ))),
        Real.log (t - 1) / t) +
    (16 / (8 - 3 * θ)) *
      (∫ t in max (9 * θ / (4 * (2 - 3 * θ))) 2..((8 - 7 * θ) / (4 * θ)),
        Real.log (t - 1) / t)

/-- Statement of Xi and Zheng's conversion from exponent pairs `(k, ℓ)` to bounds on `C_θ`
(2024, Theorem 1.4; blueprint Theorem `convert`). -/
def ExponentPairToBrunTitchmarshStatement : Prop :=
  ∀ k l θ : ℝ,
    IsExponentPair k l →
    (1 + k - l) / (2 + 2 * k - 2 * l) ≤ θ →
    θ ≤ (1 + k - l) / (1 + 2 * k - l) →
    brunTitchmarshConstant θ ≤ 4 / ((3 + k - l) - (3 + 3 * k - l) * θ)

/-! ## Maynard's asymptotic lower bounds (2013) -/

/-- Statement of Maynard's lower bound for `π(x; q, a)` in the range `x > q ^ 8` (2013)
(blueprint Theorem `maynard-2013-lower-q8`). -/
def MaynardLowerBoundQ8Statement : Prop :=
  ∃ q₀ : ℕ, 0 < q₀ ∧
    ∃ c : ℝ, 0 < c ∧
      ∀ (q : ℕ) (a : ℤ) (x : ℝ),
        q₀ ≤ q → Int.gcd a (q : ℤ) = 1 → (q : ℝ) ^ (8 : ℝ) < x →
        c * (Real.log (q : ℝ) / Real.sqrt (q : ℝ)) *
          (x / ((Nat.totient q : ℝ) * Real.log x)) ≤ (primeCountingAP x (q : ℤ) a : ℝ)

/-- Statement of Maynard's asymptotic lower bound `(q ^ (-ε) x) / (φ(q) log x) ≪ π(x; q, a)` (2013)
(blueprint Theorem `maynard-2013-lower-eps`). -/
def MaynardLowerBoundEpsStatement : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ q₀ : ℕ, 0 < q₀ ∧
      ∃ c L₀ : ℝ, 0 < c ∧ 0 < L₀ ∧
        ∀ (q : ℕ) (a : ℤ) (x : ℝ),
          q₀ ≤ q → Int.gcd a (q : ℤ) = 1 → (q : ℝ) ^ L₀ < x →
          c * ((q : ℝ) ^ (-ε) * x / ((Nat.totient q : ℝ) * Real.log x)) ≤
            (primeCountingAP x (q : ℤ) a : ℝ)

end Expdb

end
