/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZetaGrowth.ZetaGrowthBounds

/-!
# Literature bounds and zero-counting characterization for `μ(σ)`

This module records the historical literature bounds on `μ(σ)` (Theorem `mu-hist` / Table
`mu-table`), the Trudgian–Yang piecewise affine and `(1 - σ)^{3/2}` estimates (Theorem
`mu_est_thm`), the literature exponent-pair hypotheses referenced by `zeta_growth.tex`, and
Backlund's equivalence between `μ(σ₀) = 0` and `o(log T)` zeroes in unit-height boxes.
-/

@[expose] public section

open Complex Filter Topology

noncomputable section

namespace Expdb

/-! ## Affine bounds on `μ(σ)` -/

/-- Exact rational data for an affine upper bound `slope * σ + intercept` on `μ(σ)` over a closed
interval `[lower, upper]`. -/
structure AffineMuBound where
  /-- The slope of the affine function. -/
  slope : ℚ
  /-- The constant term of the affine function. -/
  intercept : ℚ
  /-- The lower endpoint of the interval. -/
  lower : ℚ
  /-- The upper endpoint of the interval. -/
  upper : ℚ
  deriving DecidableEq, Repr

namespace AffineMuBound

/-- Evaluate the affine function associated to `b` at `σ`. -/
def eval (b : AffineMuBound) (σ : ℝ) : ℝ :=
  (b.slope : ℝ) * σ + (b.intercept : ℝ)

/-- The assertion that an affine `μ` bound holds on its closed interval `[lower, upper]`. -/
def IsValid (b : AffineMuBound) : Prop :=
  ∀ σ : ℝ, (b.lower : ℝ) ≤ σ → σ ≤ (b.upper : ℝ) →
    zetaGrowthExponent σ ≤ b.eval σ

/-- The assertion that an affine `μ` bound holds on the half-open interval `[lower, upper)`. -/
def IsValidHalfOpen (b : AffineMuBound) : Prop :=
  ∀ σ : ℝ, (b.lower : ℝ) ≤ σ → σ < (b.upper : ℝ) →
    zetaGrowthExponent σ ≤ b.eval σ

/-- Validity of every affine bound in a list on its closed interval. -/
def AllValid (bounds : List AffineMuBound) : Prop :=
  ∀ b ∈ bounds, b.IsValid

end AffineMuBound

/-! ## Literature exponent-pair hypotheses used in `zeta_growth.tex` -/

/-- Literature exponent pairs `(k, k + 1 / 2)` on the line of symmetry
(blueprint Theorem `line-sym`). -/
def LineSymmetryExponentPairsStatement : Prop :=
  IsExponentPair (9 / 56) (9 / 56 + 1 / 2) ∧
  IsExponentPair (89 / 560) (89 / 560 + 1 / 2) ∧
  IsExponentPair (17 / 108) (17 / 108 + 1 / 2) ∧
  IsExponentPair (89 / 570) (89 / 570 + 1 / 2) ∧
  IsExponentPair (32 / 205) (32 / 205 + 1 / 2) ∧
  IsExponentPair (13 / 84) (13 / 84 + 1 / 2)

/-- Huxley's 1996 Bombieri–Iwaniec exponent pair `(6299 / 43860, 29507 / 43860)`
(blueprint Theorem `exp_pair_bombieri-iwaniec` (ii)). -/
def Huxley1996BombieriIwaniecPairStatement : Prop :=
  IsExponentPair (6299 / 43860) (29507 / 43860)

/-- Sargos's 2003 derivative-test exponent pair `(1 / 204, 1 - 7 / 204)`
(blueprint Theorem `exp_pair_deriv_test` (ii)). -/
def Sargos2003DerivTestPairStatement : Prop :=
  IsExponentPair (1 / 204) (1 - 7 / 204)

/-- Heath-Brown's 2017 sequence of exponent pairs
`(2 / ((m - 1)^2 (m + 2)), 1 - (3 m - 2) / (m (m - 1) (m + 2)))` for `m ≥ 3`
(blueprint Theorem `heath-brown_exp_pair_2017`). -/
def HeathBrown2017ExponentPairsStatement : Prop :=
  ∀ m : ℕ, 3 ≤ m →
    IsExponentPair
      (2 / (((m : ℝ) - 1) ^ 2 * ((m : ℝ) + 2)))
      (1 - (3 * (m : ℝ) - 2) / ((m : ℝ) * ((m : ℝ) - 1) * ((m : ℝ) + 2)))

/-- Database-derived exponent pairs of blueprint Theorem `new-exp-pair`. -/
def NewExponentPairsStatement : Prop :=
  IsExponentPair (89 / 1282) (997 / 1282) ∧
  IsExponentPair (652397 / 9713986) (7599781 / 9713986) ∧
  IsExponentPair (10769 / 351096) (609317 / 702192) ∧
  IsExponentPair (89 / 3478) (15327 / 17390)

/-- Cushing's 2025 exponent pairs of blueprint Theorem `new-exp-pairs-2`. -/
def Cushing2025ExponentPairsStatement : Prop :=
  IsExponentPair (311 / 4822) (3799 / 4822) ∧
  IsExponentPair (80219 / 1298878) (515638 / 649439)

/-! ## Historical bounds on `μ(σ)` (`mu-hist`) -/

/-- Statement of the historical upper bounds on `μ(σ)` recorded in Table `mu-table`
(blueprint Theorem `mu-hist`). -/
def ZetaHistoricalMuBoundsStatement : Prop :=
  zetaGrowthExponent (1 / 2) ≤ 1 / 6 ∧
  zetaGrowthExponent (1 / 2) ≤ 163 / 988 ∧
  zetaGrowthExponent (1 / 2) ≤ 27 / 164 ∧
  zetaGrowthExponent (1 / 2) ≤ 229 / 1392 ∧
  zetaGrowthExponent (1 / 2) ≤ 19 / 116 ∧
  zetaGrowthExponent (1 / 2) ≤ 15 / 92 ∧
  zetaGrowthExponent (1 / 2) ≤ 6 / 37 ∧
  zetaGrowthExponent (1 / 2) ≤ 173 / 1067 ∧
  zetaGrowthExponent (1 / 2) ≤ 35 / 216 ∧
  zetaGrowthExponent (1 / 2) ≤ 139 / 858 ∧
  zetaGrowthExponent (1 / 2) ≤ 9 / 56 ∧
  zetaGrowthExponent (1 / 2) ≤ 89 / 560 ∧
  zetaGrowthExponent (1 / 2) ≤ 17 / 108 ∧
  zetaGrowthExponent (1 / 2) ≤ 89 / 570 ∧
  zetaGrowthExponent (1934 / 3655) ≤ 6299 / 43860 ∧
  zetaGrowthExponent (49 / 51) ≤ 1 / 204 ∧
  zetaGrowthExponent (361 / 370) ≤ 1 / 370 ∧
  zetaGrowthExponent (1 / 2) ≤ 32 / 205 ∧
  zetaGrowthExponent (3 / 5) ≤ 1409 / 12170 ∧
  zetaGrowthExponent (4 / 5) ≤ 3 / 71 ∧
  zetaGrowthExponent (1 / 2) ≤ 13 / 84 ∧
  (∀ σ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 →
    zetaGrowthExponent σ ≤ (8 / 63 : ℝ) * Real.sqrt 15 * (1 - σ) ^ ((3 : ℝ) / 2)) ∧
  zetaGrowthExponent (11 / 15) ≤ 1 / 15

/-! ## Trudgian–Yang piecewise and near-`1` estimates (`mu_est_thm`) -/

/-- The ten piecewise affine bounds on `μ(σ)` from Trudgian and Yang (2024, Theorems 2.4–2.6;
blueprint Theorem `mu_est_thm`). -/
def trudgianYangMuTable : List AffineMuBound :=
  [⟨-36 / 84, 31 / 84, 1 / 2, 88225 / 153852⟩,
   ⟨-251324 / 620612, 220633 / 620612, 88225 / 153852, 521 / 796⟩,
   ⟨-1508 / 3825, 1333 / 3825, 521 / 796, 53141 / 76066⟩,
   ⟨-454 / 1202, 405 / 1202, 53141 / 76066, 3620 / 5119⟩,
   ⟨-52938216 / 170145110, 49318855 / 170145110, 3620 / 5119, 52209 / 69128⟩,
   ⟨-502648 / 1682490, 471957 / 1682490, 52209 / 69128, 1389 / 1736⟩,
   ⟨-3016 / 10316, 2841 / 10316, 1389 / 1736, 134765 / 163248⟩,
   ⟨-908 / 3214, 859 / 3214, 134765 / 163248, 18193 / 21906⟩,
   ⟨-5 * 9067 / 180277, 5 * 8707 / 180277, 18193 / 21906, 249 / 280⟩,
   ⟨-30 / 130, 29 / 130, 249 / 280, 9 / 10⟩]

/-- Statement of Trudgian and Yang's combined bounds on `μ(σ)`
(blueprint Theorem `mu_est_thm`). -/
def TrudgianYangMuEstimateStatement : Prop :=
  AffineMuBound.AllValid trudgianYangMuTable ∧
  (∀ σ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 →
    zetaGrowthExponent σ ≤ (2 / 13 : ℝ) * Real.sqrt 10 * (1 - σ) ^ ((3 : ℝ) / 2)) ∧
  (∀ σ : ℝ, 117955 / 118272 ≤ σ → σ ≤ 1 →
    zetaGrowthExponent σ ≤
      (2 / (3 : ℝ) ^ ((3 : ℝ) / 2)) * (1 - σ) ^ ((3 : ℝ) / 2) +
        (103 / 300 : ℝ) * (1 - σ) ^ (2 : ℕ))

/-! ## Backlund's zero-counting equivalence -/

/-- The set of zeroes `σ + i t` of `ζ` in the unit-height strip box `σ ≥ σ₁`, `T ≤ t ≤ T + 1`. -/
def zetaZeroBox (σ₁ T : ℝ) : Set ℂ :=
  {s : ℂ | riemannZeta s = 0 ∧ σ₁ ≤ s.re ∧ T ≤ s.im ∧ s.im ≤ T + 1}

/-- Statement of Backlund's equivalence between `μ(σ₀) = 0` and `o(log T)` zeroes in unit-height
boxes `[σ₀ + ε, ∞) × [T, T + 1]` (blueprint Lemma `backlund-zeroes`). -/
def BacklundZeroEquivalenceStatement : Prop :=
  ∀ σ₀ : ℝ, 1 / 2 ≤ σ₀ → σ₀ < 1 →
    (zetaGrowthExponent σ₀ = 0 ↔
      ∀ ε : ℝ, 0 < ε →
        (fun T : ℝ ↦ (Nat.card (zetaZeroBox (σ₀ + ε) T) : ℝ)) =o[atTop] Real.log)

end Expdb

end
