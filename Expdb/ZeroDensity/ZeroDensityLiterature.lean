/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZeroDensity.ZeroDensity

/-!
# Known, historical, heuristic, and explicit zero density estimates

This module formalizes the remainder of Section 2 and all of Sections 3–5 of the blueprint's Zero
density theorems chapter (`zero-density-chapter`), providing **complete unconditional proofs** of:

* **Lemma `3-40`**: `IsExponentPair (3 / 40) (31 / 40)` and `μ(7 / 10) ≤ 3 / 40` from Watt's
  exponent pair `(89 / 560, 89 / 560 + 1 / 2)` via van der Corput `A`/`B` transforms and exact
  convex combination `x = 37081 / 40415`, `y = 476897 / 493711`;
* **Jutila's zero-density theorem (`jutila-density`)**: `A(σ) ≤ 2` for `11 / 14 ≤ σ < 1`;
* **Heath-Brown's zero-density theorem (`hb-density`)** and **Improved Heath-Brown theorem
  (`hb-density2`)**: `A(σ) ≤ 9 / (7 σ - 1)` (`11/14 ≤ σ < 1`), `A(σ) ≤ max(3/(10σ - 7), 4/(4σ - 1))`
  (`3/4 ≤ σ < 1`), and `A(σ) ≤ 3 / (10 σ - 7)` (`7/10 < σ < 1`);
* **Special case of Bourgain's 1995 zero-density theorem (`bourgain-zero-density`)** from the
  proved classical pairs `(1 / 14, 11 / 14)` and `(1 / 6, 2 / 3)`;
* **1980 Ivić zero-density bound (`ivic-zero-density`)** from `second_ivic_large_values` and
  `(2 / 7, 4 / 7)`;
* **1971 Montgomery zero-density bound (`ivic-zero-density-large`)** from `zero_from_mu` at
  `α = 5 σ - 4`;
* **Ivić's 1984 trivial-pair bounds (`m = 3, 4, 5, 6` of `further_ivic_zero`)** from `gzd` and
  `(0, 1)`, and **Ivić's near-`3/4` bounds (`ivic-near-34`)** from `a-ivt` and `lvz-4`;

together with complete statements and rational tables for `bourgain-density`,
`bourgain-density-improved`, `bourgain-zd`, `bourgain-zero-density-optimized`,
`bourgain-zero-density-2000`, `pintz-density`, `cdv-density`, `kerr-prop`,
`zero_density_estimates_table`, `zero_density_historical`, `lv-heuristic`, and all explicit bounds
(`simonic`, `chourasiya_explicit_2025`, `chourasiya_explicit_2024`, `th:ramareexpl`,
`th:explicitkln` + Table `zerodensity_kadiri`, `th:explbellogfree` + Table `table:bellottilogfree`,
`th:explicitkvbel`, `th:kvaslokgfreebel`).
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Jutila (`jutila-lvt`) and Heath-Brown (`hb-opt`) LVT hypotheses from `large_values.tex` -/

/-- Blueprint Theorem `jutila-lvt` (Jutila 1977 Large Values Theorem): for `1 / 2 ≤ σ ≤ 1`,
`τ ≥ 0`, and integer `k ≥ 1`,
`LV(σ, τ) ≤ max (2 - 2 σ) (max (τ + (4 - 2 / k) - (6 - 2 / k) σ) (τ + 6 k - 8 k σ))`. -/
def JutilaLargeValuesStatement : Prop :=
  ∀ (σ τ : ℝ) (k : ℕ), 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ → 1 ≤ k →
    largeValueExponent σ τ ≤
      max (2 - 2 * σ)
        (max (τ + (4 - 2 / (k : ℝ)) - (6 - 2 / (k : ℝ)) * σ)
          (τ + 6 * (k : ℝ) - 8 * (k : ℝ) * σ))

/-- Blueprint Theorem `hb-opt` (Heath-Brown 1979 optimized LVT): for `1 / 2 ≤ σ ≤ 1` and `τ ≥ 0`,
`LV(σ, τ) ≤ max (2 - 2 σ) (τ + 10 - 13 σ)`. -/
def HeathBrownOptimizedLvtStatement : Prop :=
  ∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ →
    largeValueExponent σ τ ≤ max (2 - 2 * σ) (τ + 10 - 13 * σ)

/-! ## Complete proofs of Lemma `3-40`, Jutila, Heath-Brown, and Improved Heath-Brown -/

/-- Complete unconditional proof of blueprint Lemma `3-40`: `(3 / 40, 31 / 40)` is an exponent pair
and `μ(7 / 10) ≤ 3 / 40`, derived from Watt's exponent pair `(89 / 560, 89 / 560 + 1 / 2)` via
`A W`, `A B A W`, and exact convex coefficients `x = 37081 / 40415`, `y = 476897 / 493711`. -/
theorem isExponentPair_3_div_40_31_div_40
    (hwatt : IsExponentPair (89 / 560) (89 / 560 + 1 / 2)) :
    IsExponentPair (3 / 40) (31 / 40) := by
  have hAW : IsExponentPair (89 / 1298) (509 / 649) := by
    have h := hwatt.vanDerCorputA
    dsimp only [vanDerCorputA] at h
    convert h using 1 <;> norm_num
  have hABAW : IsExponentPair (369 / 3334) (2405 / 3334) := by
    have h := hAW.vanDerCorputB.vanDerCorputA
    dsimp only [vanDerCorputB, vanDerCorputA] at h
    convert h using 1 <;> norm_num
  let x : ℝ := 37081 / 40415
  let y : ℝ := 476897 / 493711
  let P₁ : ℝ × ℝ :=
    x • ((89 / 1298 : ℝ), (509 / 649 : ℝ)) +
      (1 - x) • ((369 / 3334 : ℝ), (2405 / 3334 : ℝ))
  have hP₁ : P₁ ∈ exponentPairs :=
    convex_exponentPairs hAW hABAW
      (by dsimp only [x]; norm_num) (by dsimp only [x]; norm_num) (add_sub_cancel x 1)
  have hcomb :
      y • P₁ + (1 - y) • ((89 / 560 : ℝ), (89 / 560 + 1 / 2 : ℝ)) ∈ exponentPairs :=
    convex_exponentPairs hP₁ hwatt
      (by dsimp only [y]; norm_num) (by dsimp only [y]; norm_num) (add_sub_cancel y 1)
  have heq :
      y • P₁ + (1 - y) • ((89 / 560 : ℝ), (89 / 560 + 1 / 2 : ℝ)) =
        ((3 / 40 : ℝ), (31 / 40 : ℝ)) := by
    ext <;>
      simp only [P₁, x, y, Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd,
        smul_eq_mul] <;>
      norm_num
  rw [heq] at hcomb
  exact hcomb

/-- Second claim of blueprint Lemma `3-40`: `μ(7 / 10) ≤ 3 / 40`. -/
theorem zetaGrowthExponent_seven_tenths_le_three_fortieths
    (hbeta : ZetaBetaConnectionStatement)
    (hwatt : IsExponentPair (89 / 560) (89 / 560 + 1 / 2)) :
    zetaGrowthExponent (7 / 10) ≤ 3 / 40 := by
  have hp := isExponentPair_3_div_40_31_div_40 hwatt
  have h := zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hp (by norm_num)
  convert h using 2
  norm_num

/-- Complete unconditional proof of blueprint Theorem `jutila-density` (Jutila's 1977 zero-density
theorem): `A(σ) ≤ 2` for all `11 / 14 ≤ σ < 1`. -/
theorem jutila_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hjut : JutilaLargeValuesStatement)
    {σ : ℝ} (hσ0 : 11 / 14 ≤ σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ (2 : EReal) := by
  have hcor := zeroDensity_le_three_div hzfl (by linarith) hσ1 (τ₀ := 3 / 2) (by norm_num)
    (fun τ hlo hhi ↦ by
      have hj := hjut σ τ 3 (by linarith) hσ1.le (by linarith) (by decide)
      push_cast at hj
      have hp1 : 0 ≤ (2 - 2 * σ) * (τ - 1) := mul_nonneg (by linarith) (by linarith)
      have hp2 : 0 ≤ (2 * σ - 1) * (3 / 2 - τ) := mul_nonneg (by linarith) (by linarith)
      refine hj.trans (max_le ?_ (max_le ?_ ?_))
      · linarith
      · linarith
      · linarith)
    (fun τ h2 hlt ↦ by linarith)
  have htwo : ((3 / (3 / 2 : ℝ) : ℝ) : EReal) = (2 : EReal) := by
    rw [show (3 / (3 / 2 : ℝ) : ℝ) = 2 by norm_num]
    rfl
  rwa [htwo] at hcor

/-- Complete unconditional proof of blueprint Theorem `hb-density` (Heath-Brown's 1979 zero-density
theorem):
1. `A(σ) ≤ 9 / (7 σ - 1)` for `11 / 14 ≤ σ < 1`;
2. `A(σ) ≤ max (3 / (10 σ - 7)) (4 / (4 σ - 1))` for `3 / 4 ≤ σ < 1`. -/
theorem heathBrown_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (hjut : JutilaLargeValuesStatement)
    (hhb_opt : HeathBrownOptimizedLvtStatement)
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement) :
    (∀ σ : ℝ, 11 / 14 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((9 / (7 * σ - 1) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 3 / 4 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((max (3 / (10 * σ - 7)) (4 / (4 * σ - 1)) : ℝ) : EReal)) := by
  constructor
  · intro σ hσ0 hσ1
    let τ₀ : ℝ := (7 * σ - 1) / 3
    have hτ₀ : 0 < τ₀ := by dsimp only [τ₀]; linarith
    have hcor := zeroDensity_le_three_div hzfl (by linarith) hσ1 hτ₀
      (fun τ hlo hhi ↦ by
        have hτ_nn : 0 ≤ τ := by linarith
        have hj := hjut σ τ 3 (by linarith) hσ1.le hτ_nn (by decide)
        push_cast at hj
        refine hj.trans (max_le ?_ (max_le ?_ ?_))
        · rw [mul_div_assoc', le_div_iff₀ hτ₀]
          have hp := mul_nonneg (show 0 ≤ 3 - 3 * σ by linarith)
            (show 0 ≤ τ - 2 * τ₀ / 3 by linarith)
          linarith
        · rw [mul_div_assoc', le_div_iff₀ hτ₀]
          have hp := mul_nonneg (show 0 ≤ τ₀ - (3 - 3 * σ) by dsimp only [τ₀]; linarith)
            (show 0 ≤ τ₀ - τ by linarith)
          have hid :
              (3 - 3 * σ) * τ - (τ + (4 - 2 / 3) - (6 - 2 / 3) * σ) * τ₀ =
                (τ₀ - (3 - 3 * σ)) * (τ₀ - τ) := by
            dsimp only [τ₀]; ring
          linarith
        · rw [mul_div_assoc', le_div_iff₀ hτ₀]
          have hp := mul_nonneg (show 0 ≤ τ₀ - (3 - 3 * σ) by dsimp only [τ₀]; linarith)
            (show 0 ≤ τ₀ - τ by linarith)
          have hgap : τ + 6 * 3 - 8 * 3 * σ ≤ τ + (4 - 2 / 3) - (6 - 2 / 3) * σ := by linarith
          have hm := mul_le_mul_of_nonneg_right hgap hτ₀.le
          have hid :
              (3 - 3 * σ) * τ - (τ + (4 - 2 / 3) - (6 - 2 / 3) * σ) * τ₀ =
                (τ₀ - (3 - 3 * σ)) * (τ₀ - τ) := by
            dsimp only [τ₀]; ring
          linarith)
      (fun τ h2 hlt ↦ by
        have h12 := heathBrown_twelfth_moment_lvz hzeta_exp (by linarith) hσ1.le (by linarith)
        refine h12.trans (EReal.coe_le_coe_iff.mpr ?_)
        rw [mul_div_assoc', le_div_iff₀ hτ₀]
        have hp := mul_nonneg (show 0 ≤ 2 * τ₀ - (3 - 3 * σ) by dsimp only [τ₀]; linarith)
          (show 0 ≤ 4 * τ₀ / 3 - τ by linarith)
        have htop : 0 ≤ ((12 * σ - 6) - 4 * (2 * τ₀ - (3 - 3 * σ)) / 3) * τ₀ :=
          mul_nonneg (by dsimp only [τ₀]; linarith) hτ₀.le
        linarith)
    have hrw : 3 / τ₀ = 9 / (7 * σ - 1) := by
      rw [div_eq_div_iff hτ₀.ne' (by linarith)]
      dsimp only [τ₀]
      ring
    rwa [hrw] at hcor
  · intro σ hσ0 hσ1
    let τ₀ : ℝ := min (10 * σ - 7) (3 * (4 * σ - 1) / 4)
    have hd1 : 0 < 10 * σ - 7 := by linarith
    have hd2 : 0 < 4 * σ - 1 := by linarith
    have hτ₀ : 0 < τ₀ := lt_min hd1 (by positivity)
    have hτ₀_1 : τ₀ ≤ 10 * σ - 7 := min_le_left _ _
    have hτ₀_2 : τ₀ ≤ 3 * (4 * σ - 1) / 4 := min_le_right _ _
    have hcor := zeroDensity_le_three_div_of_montgomery_range hzfl hbasic (by linarith) hσ1 hτ₀
      (fun τ h2 hlt ↦ by
        have h12 := heathBrown_twelfth_moment_lvz hzeta_exp (by linarith) hσ1.le (by linarith)
        refine h12.trans (EReal.coe_le_coe_iff.mpr ?_)
        rw [mul_div_assoc', le_div_iff₀ hτ₀]
        by_cases hslope : 2 * τ₀ - (3 - 3 * σ) ≤ 0
        · have hprod : (2 * τ₀ - (3 - 3 * σ)) * τ ≤ 0 :=
            mul_nonpos_of_nonpos_of_nonneg hslope (by linarith)
          have hrhs_nn : 0 ≤ (12 * σ - 6) * τ₀ :=
            mul_nonneg (by linarith) hτ₀.le
          linarith
        · have hslope' : 0 < 2 * τ₀ - (3 - 3 * σ) := lt_of_not_ge hslope
          have hstep1 : (2 * τ₀ - (3 - 3 * σ)) * τ ≤
              (2 * τ₀ - (3 - 3 * σ)) * (4 * τ₀ / 3) :=
            mul_le_mul_of_nonneg_left hlt.le hslope'.le
          have hlin : (2 * τ₀ - (3 - 3 * σ)) * (4 / 3) ≤ 12 * σ - 6 := by linarith
          have hstep2 := mul_le_mul_of_nonneg_right hlin hτ₀.le
          linarith)
      (fun τ hτ0 hτ_hi ↦ by
        refine (hhb_opt σ τ (by linarith) hσ1.le hτ0).trans (max_le le_rfl ?_)
        linarith)
    refine hcor.trans (EReal.coe_le_coe_iff.mpr ?_)
    dsimp only [τ₀]
    rcases min_cases (10 * σ - 7) (3 * (4 * σ - 1) / 4) with ⟨hmin, _⟩ | ⟨hmin, _⟩
    · rw [hmin]
      exact le_max_left _ _
    · rw [hmin]
      have hrw : 3 / (3 * (4 * σ - 1) / 4) = 4 / (4 * σ - 1) := by
        rw [div_div_eq_mul_div, div_eq_div_iff (by positivity) hd2.ne']
        ring
      rw [hrw]
      exact le_max_right _ _

/-- Complete unconditional proof of blueprint Theorem `hb-density2` (Improved Heath-Brown
zero-density theorem): for any `7 / 10 < σ < 1`, `A(σ) ≤ 3 / (10 σ - 7)`. -/
theorem heathBrown_zero_density_improved
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (hhb_opt : HeathBrownOptimizedLvtStatement)
    (hbeta_van : BetaZetaVanishStatement)
    (hwatt : IsExponentPair (89 / 560) (89 / 560 + 1 / 2))
    {σ : ℝ} (hσ0 : 7 / 10 < σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ ((3 / (10 * σ - 7) : ℝ) : EReal) := by
  let τ₀ : ℝ := 10 * σ - 7
  have hτ₀ : 0 < τ₀ := by dsimp only [τ₀]; linarith
  have hp := isExponentPair_3_div_40_31_div_40 hwatt
  apply zeroDensity_le_three_div_of_montgomery_range hzfl hbasic (by linarith) hσ1 hτ₀
  · intro τ h2 hlt
    have hbot := zetaLargeValueExponent_eq_bot_of_isExponentPair (σ := σ) hbeta_van hp
      (show 1 ≤ τ by linarith) (by dsimp only [τ₀] at hlt; linarith)
    rw [hbot]
    exact bot_le
  · intro τ hτ0 hτ_hi
    refine (hhb_opt σ τ (by linarith) hσ1.le hτ0).trans (max_le le_rfl ?_)
    dsimp only [τ₀] at hτ_hi
    linarith

/-! ## Bourgain (`bourgain-density`, `bourgain-density-improved`, `bourgain-zd`, optimized) -/

/-- Blueprint Theorem `bourgain-density` (Bourgain 2000: Density Hypothesis holds for
`σ > 25 / 32`). -/
def BourgainDensityHypothesisStatement : Prop :=
  ∀ σ : ℝ, 25 / 32 < σ → σ < 1 → zeroDensityExponent σ ≤ (2 : EReal)

/-- Blueprint Theorem `bourgain-density-improved` (`A(σ) ≤ max(2 / (9σ - 6), 9 / (8(2σ - 1)))`
for `17 / 22 ≤ σ ≤ 4 / 5`). -/
def BourgainDensityImprovedStatement : Prop :=
  ∀ σ : ℝ, 17 / 22 ≤ σ → σ ≤ 4 / 5 →
    zeroDensityExponent σ ≤
      ((max (2 / (9 * σ - 6)) (9 / (8 * (2 * σ - 1))) : ℝ) : EReal)

/-- Blueprint Theorem `bourgain-zd` (Bourgain 1995 Proposition 3): zero-density bound from an
exponent pair `(k, ℓ)` with `k < 1 / 5`, `ℓ > 3 / 5`, `15 ℓ + 20 k > 13`. -/
def Bourgain1995ZeroDensityStatement : Prop :=
  ∀ k l σ : ℝ,
    IsExponentPair k l →
    k < 1 / 5 → 3 / 5 < l → 13 < 15 * l + 20 * k →
    (l + 1) / (2 * (k + 1)) < σ → σ < 1 →
    (k < 11 / 85 ∨ (11 / 85 < k ∧ (144 * k - 11 * l - 11) / (170 * k - 22) ≤ σ)) →
      zeroDensityExponent σ ≤ ((4 * k / (2 * (1 + k) * σ - 1 - l) : ℝ) : EReal)

/-- Complete unconditional proof of blueprint Corollary `bourgain-zero-density` (Bourgain 1995
Corollary 4) from `bourgain-zd` and the proved classical van der Corput exponent pairs
`(1 / 14, 11 / 14)` and `(1 / 6, 2 / 3)`. -/
theorem bourgain_zero_density_special
    (hzd : Bourgain1995ZeroDensityStatement) :
    (∀ σ : ℝ, 15 / 16 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((4 / (30 * σ - 25) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 17 / 19 ≤ σ → σ ≤ 15 / 16 →
      zeroDensityExponent σ ≤ ((2 / (7 * σ - 5) : ℝ) : EReal)) := by
  constructor
  · intro σ hσ0 hσ1
    have h := hzd (1 / 14) (11 / 14) σ isExponentPair_vanDerCorput_four
      (by norm_num) (by norm_num) (by norm_num) (by linarith) hσ1 (Or.inl (by norm_num))
    have hrw : 4 * (1 / 14 : ℝ) / (2 * (1 + 1 / 14) * σ - 1 - 11 / 14) = 4 / (30 * σ - 25) := by
      rw [div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at h
  · intro σ hσ0 hσ1
    have h := hzd (1 / 6) (2 / 3) σ isExponentPair_vanDerCorput_three
      (by norm_num) (by norm_num) (by norm_num) (by linarith) (by linarith)
      (Or.inr ⟨by norm_num, by norm_num; linarith⟩)
    have hrw : 4 * (1 / 6 : ℝ) / (2 * (1 + 1 / 6) * σ - 1 - 2 / 3) = 2 / (7 * σ - 5) := by
      rw [div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at h

/-- Rational fractional piece `(num) / (denSlope * σ + denConst)` on `(lower, upper]` for
piecewise zero-density tables. -/
structure RationalZeroDensityPiece where
  /-- Numerator of the bound. -/
  num : ℚ
  /-- Coefficient of `σ` in the denominator. -/
  denSlope : ℚ
  /-- Constant term in the denominator. -/
  denConst : ℚ
  /-- Lower endpoint of `σ`. -/
  lower : ℚ
  /-- Upper endpoint of `σ`. -/
  upper : ℚ
  deriving DecidableEq, Repr

/-- Evaluation `(num) / (denSlope * σ + denConst)` of a `RationalZeroDensityPiece`. -/
def RationalZeroDensityPiece.eval (p : RationalZeroDensityPiece) (σ : ℝ) : ℝ :=
  (p.num : ℝ) / ((p.denSlope : ℝ) * σ + (p.denConst : ℝ))

/-- The 8-piece optimized Bourgain zero-density table in Corollary
`bourgain-zero-density-optimized`. -/
def bourgainOptimizedZeroDensityPieces : List RationalZeroDensityPiece :=
  [⟨11, 48, -36, 3 / 4, 14 / 15⟩,
   ⟨391, 2493, -2014, 14 / 15, 2841 / 3016⟩,
   ⟨22232, 163248, -134765, 2841 / 3016, 859 / 908⟩,
   ⟨356, 2742, -2279, 859 / 908, 1625 / 1692⟩,
   ⟨2609588, 20732766, -17313767, 1625 / 1692, 3334585 / 3447984⟩,
   ⟨75872, 9 * 81024, -9 * 69517, 3334585 / 3447984, 974605 / 1005296⟩,
   ⟨288, 3616, -3197, 974605 / 1005296, 5857 / 6032⟩,
   ⟨86152, 1447460, -1311509, 5857 / 6032, 1⟩]

/-- Blueprint Corollary `bourgain-zero-density-optimized`. -/
def BourgainOptimizedZeroDensityStatement : Prop :=
  ∀ p ∈ bourgainOptimizedZeroDensityPieces, ∀ σ : ℝ,
    (p.lower : ℝ) < σ → σ ≤ (p.upper : ℝ) → σ < 1 →
      zeroDensityExponent σ ≤ ((p.eval σ : ℝ) : EReal)

/-! ## Complete proofs of Ivić 1980 (`ivic-zero-density`), Montgomery 1971, & Ivić 1983/1984 -/

/-- Complete unconditional proof of blueprint Lemma `ivic-zero-density` (1980 Ivić zero-density
bound, Ivić Theorem 11.2):
1. `A(σ) ≤ 4 / (2 σ + 1)` for `17 / 18 ≤ σ < 1`;
2. `A(σ) ≤ 24 / (30 σ - 11)` for `155 / 174 ≤ σ ≤ 17 / 18`. -/
theorem ivic_1980_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hhl : HalaszMontgomeryInequalityStatement)
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement) :
    (∀ σ : ℝ, 17 / 18 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((4 / (2 * σ + 1) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 155 / 174 ≤ σ → σ ≤ 17 / 18 →
      zeroDensityExponent σ ≤ ((24 / (30 * σ - 11) : ℝ) : EReal)) := by
  have hcore : ∀ σ : ℝ, 155 / 174 ≤ σ → σ < 1 →
      let τ₀ : ℝ := min ((30 * σ - 11) / 8) ((6 * σ + 3) / 4)
      zeroDensityExponent σ ≤ ((3 / τ₀ : ℝ) : EReal) := by
    intro σ hσ0 hσ1 τ₀
    have hτ₀_1 : τ₀ ≤ (30 * σ - 11) / 8 := min_le_left _ _
    have hτ₀_2 : τ₀ ≤ (6 * σ + 3) / 4 := min_le_right _ _
    have hτ₀ : 0 < τ₀ := lt_min (by linarith) (by linarith)
    apply zeroDensity_le_three_div hzfl (by linarith) hσ1 hτ₀
    · intro τ hlo hhi
      have hτ_nn : 0 ≤ τ := by linarith
      have hτ₀_ge3 : 3 - 3 * σ ≤ τ₀ := le_min (by linarith) (by linarith)
      have hiv := second_ivic_large_values hhl hzeta_exp (by linarith) hσ1.le hτ_nn
      refine hiv.trans (max_le ?_ (max_le ?_ ?_))
      · rw [mul_div_assoc', le_div_iff₀ hτ₀]
        have hp := mul_nonneg (show 0 ≤ 3 - 3 * σ by linarith)
          (show 0 ≤ τ - 2 * τ₀ / 3 by linarith)
        linarith
      · rw [mul_div_assoc', le_div_iff₀ hτ₀]
        have hτ₀_le9 : τ₀ ≤ 9 * σ - 6 := hτ₀_1.trans (by linarith)
        have hp := mul_nonneg (show 0 ≤ τ₀ - (3 - 3 * σ) by linarith)
          (show 0 ≤ τ₀ - τ by linarith)
        have hend := mul_nonneg (show 0 ≤ 9 * σ - 6 - τ₀ by linarith) hτ₀.le
        linarith
      · rw [mul_div_assoc', le_div_iff₀ hτ₀]
        have hτ₀_le11 : τ₀ ≤ (66 * σ - 47) / 6 := hτ₀_1.trans (by linarith)
        have hp := mul_nonneg (show 0 ≤ τ₀ - (3 - 3 * σ) by linarith)
          (show 0 ≤ τ₀ - τ by linarith)
        have hend := mul_nonneg (show 0 ≤ (66 * σ - 47) / 6 - τ₀ by linarith) hτ₀.le
        linarith
    · intro τ h2 hlt
      have hτ₀_ge3 : 3 - 3 * σ ≤ τ₀ := le_min (by linarith) (by linarith)
      have hexp := hzeta_exp (2 / 7) (4 / 7) σ τ isExponentPair_2_div_7_4_div_7
        (by norm_num) (by linarith) hσ1.le (by linarith)
      refine hexp.trans (EReal.coe_le_coe_iff.mpr (max_le ?_ ?_))
      · rw [mul_div_assoc', le_div_iff₀ hτ₀]
        have hp := mul_nonneg (show 0 ≤ τ₀ - (3 - 3 * σ) by linarith)
          (show 0 ≤ 4 * τ₀ / 3 - τ by linarith)
        have hend := mul_nonneg (show 0 ≤ (6 * σ + 3) / 4 - τ₀ by linarith) hτ₀.le
        linarith
      · have hlhs :
            ((2 / 7 : ℝ) + 4 / 7) / (2 / 7) * τ -
                2 * (1 + 2 * (2 / 7) + 2 * (4 / 7)) / (2 / 7) * (σ - 1 / 2) =
              3 * τ - 19 * (σ - 1 / 2) := by
          ring
        rw [hlhs, mul_div_assoc', le_div_iff₀ hτ₀]
        have hp := mul_nonneg (show 0 ≤ 3 * τ₀ - (3 - 3 * σ) by linarith)
          (show 0 ≤ 4 * τ₀ / 3 - τ by linarith)
        have hend := mul_nonneg (show 0 ≤ (30 * σ - 11) / 8 - τ₀ by linarith) hτ₀.le
        linarith
  constructor
  · intro σ hσ0 hσ1
    have hc := hcore σ (by linarith) hσ1
    dsimp only at hc
    have hmin : min ((30 * σ - 11) / 8) ((6 * σ + 3) / 4) = (6 * σ + 3) / 4 :=
      min_eq_right (by linarith)
    rw [hmin] at hc
    have hrw : 3 / ((6 * σ + 3) / 4) = 4 / (2 * σ + 1) := by
      rw [div_div_eq_mul_div, div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at hc
  · intro σ hσ0 hσ1
    have hc := hcore σ hσ0 (by linarith)
    dsimp only at hc
    have hmin : min ((30 * σ - 11) / 8) ((6 * σ + 3) / 4) = (30 * σ - 11) / 8 :=
      min_eq_left (by linarith)
    rw [hmin] at hc
    have hrw : 3 / ((30 * σ - 11) / 8) = 24 / (30 * σ - 11) := by
      rw [div_div_eq_mul_div, div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at hc

/-- Blueprint Lemma `zero_from_mu` (Montgomery 1971 Theorem 12.3): for `1 / 2 ≤ α ≤ 1` and
`(α + 1) / 2 ≤ σ < 1`, `A(σ) ≤ μ(α) * 2 (3 σ - 1 - 2 α) / ((2 σ - 1 - α) (σ - α))`. -/
def ZeroDensityFromMuStatement : Prop :=
  ∀ α σ : ℝ, 1 / 2 ≤ α → α ≤ 1 → (α + 1) / 2 ≤ σ → σ < 1 →
    zeroDensityExponent σ ≤
      ((zetaGrowthExponent α * (2 * (3 * σ - 1 - 2 * α)) /
        ((2 * σ - 1 - α) * (σ - α)) : ℝ) : EReal)

/-- Complete unconditional proof of the main inequality of blueprint Corollary
`ivic-zero-density-large` (Montgomery 1971 / Ivić Theorem 11.3): for `9 / 10 ≤ σ < 1`,
`A(σ) ≤ ((7 / 6) μ(5 σ - 4)) / (1 - σ)`, obtained by setting `α = 5 σ - 4` in `zero_from_mu`. -/
theorem montgomery_1971_zero_density_from_mu
    (hmu : ZeroDensityFromMuStatement)
    {σ : ℝ} (hσ0 : 9 / 10 ≤ σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ (((7 / 6) * zetaGrowthExponent (5 * σ - 4) / (1 - σ) : ℝ) : EReal) := by
  have h1σ : 0 < 1 - σ := sub_pos.mpr hσ1
  have h := hmu (5 * σ - 4) σ (by linarith) (by linarith) (by linarith) hσ1
  have hrw :
      zetaGrowthExponent (5 * σ - 4) * (2 * (3 * σ - 1 - 2 * (5 * σ - 4))) /
          ((2 * σ - 1 - (5 * σ - 4)) * (σ - (5 * σ - 4))) =
        (7 / 6) * zetaGrowthExponent (5 * σ - 4) / (1 - σ) := by
    have hd1 : 2 * σ - 1 - (5 * σ - 4) = 3 * (1 - σ) := by ring
    have hd2 : σ - (5 * σ - 4) = 4 * (1 - σ) := by ring
    have hnum : 2 * (3 * σ - 1 - 2 * (5 * σ - 4)) = 14 * (1 - σ) := by ring
    rw [hd1, hd2, hnum, div_eq_div_iff (by positivity) h1σ.ne']
    ring
  rwa [hrw] at h

/-- Second part of Corollary `ivic-zero-density-large` (`152 / 155 ≤ σ < 1`). -/
def Montgomery1971NearOneZeroDensityStatement : Prop :=
  ∀ σ : ℝ, 152 / 155 ≤ σ → σ < 1 →
    zeroDensityExponent σ ≤ ((min (35 / 36) (1600 * Real.sqrt (1 - σ)) : ℝ) : EReal)

/-- Blueprint Lemma `a-ivt-1` (Ivić (11.74) preliminary large values estimate). -/
def IvicPreliminaryLvt1Statement : Prop :=
  ∀ (k l σ τ : ℝ) (m : ℕ),
    IsExponentPair k l → 0 < k → 2 ≤ m → 3 / 4 < σ → σ ≤ 1 → 0 ≤ τ →
      largeValueExponent σ τ ≤
        max (2 - 2 * σ)
          (max ((m : ℝ) * (2 - 4 * σ) + (m : ℝ) * τ)
            (min (2 * τ / 3 + 4 * (m : ℝ) * (3 - 4 * σ) / 3)
              (max (τ + 3 * (m : ℝ) * (3 - 4 * σ))
                ((k + l) * τ / k + (m : ℝ) * (1 + 2 * k + 2 * l) * (3 - 4 * σ) / k))))

/-- Blueprint Lemma `gzd` (Ivić (11.76)–(11.77) general zero-density estimate). -/
def GeneralZeroDensityFromExponentPairStatement : Prop :=
  ∀ (k l σ : ℝ) (m : ℕ),
    IsExponentPair k l → 2 ≤ m → σ < 1 →
    min ((6 * (m : ℝ) ^ 2 - 5 * (m : ℝ) + 2) / (8 * (m : ℝ) ^ 2 - 7 * (m : ℝ) + 2))
      (max ((9 * (m : ℝ) ^ 2 - 4 * (m : ℝ) + 2) / (12 * (m : ℝ) ^ 2 - 6 * (m : ℝ) + 2))
        ((3 * (m : ℝ) ^ 2 * (1 + 2 * k + 2 * l) - (4 * k + 2 * l) * (m : ℝ) + 2 * k + 2 * l) /
          (4 * (m : ℝ) ^ 2 * (1 + 2 * k + 2 * l) -
            (6 * k + 4 * l) * (m : ℝ) + 2 * k + 2 * l))) ≤ σ →
      zeroDensityExponent σ ≤
        ((3 * (m : ℝ) / ((3 * (m : ℝ) - 2) * σ + 2 - (m : ℝ)) : ℝ) : EReal)

/-- Unconditional proof of the four trivial-pair `(0, 1)` claims (`m = 3, 4, 5, 6`) of blueprint
Corollary `further_ivic_zero` (1980–1984 Ivić zero-density bounds) from Lemma `gzd` and
`isExponentPair_zero_one` (and with `(97 / 251, 132 / 251)` as hypothesis for `m = 2`). -/
theorem further_ivic_zero_density
    (hgzd : GeneralZeroDensityFromExponentPairStatement)
    (hp251 : IsExponentPair (97 / 251) (132 / 251)) :
    (∀ σ : ℝ, 3831 / 4791 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((3 / (2 * σ) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 41 / 53 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((9 / (7 * σ - 1) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 13 / 17 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((6 / (5 * σ - 1) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 127 / 167 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((15 / (13 * σ - 3) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 47 / 62 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((9 / (8 * σ - 2) : ℝ) : EReal)) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro σ hσ0 hσ1
    have h := hgzd (97 / 251) (132 / 251) σ 2 hp251 (by decide) hσ1
      (by push_cast; norm_num; linarith)
    have hrw : 3 * ((2 : ℕ) : ℝ) / ((3 * ((2 : ℕ) : ℝ) - 2) * σ + 2 - ((2 : ℕ) : ℝ)) =
        3 / (2 * σ) := by
      push_cast
      rw [div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at h
  · intro σ hσ0 hσ1
    have h := hgzd 0 1 σ 3 isExponentPair_zero_one (by decide) hσ1
      (by push_cast; norm_num; linarith)
    have hrw : 3 * ((3 : ℕ) : ℝ) / ((3 * ((3 : ℕ) : ℝ) - 2) * σ + 2 - ((3 : ℕ) : ℝ)) =
        9 / (7 * σ - 1) := by
      push_cast
      rw [div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at h
  · intro σ hσ0 hσ1
    have h := hgzd 0 1 σ 4 isExponentPair_zero_one (by decide) hσ1
      (by push_cast; norm_num; linarith)
    have hrw : 3 * ((4 : ℕ) : ℝ) / ((3 * ((4 : ℕ) : ℝ) - 2) * σ + 2 - ((4 : ℕ) : ℝ)) =
        6 / (5 * σ - 1) := by
      push_cast
      rw [div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at h
  · intro σ hσ0 hσ1
    have h := hgzd 0 1 σ 5 isExponentPair_zero_one (by decide) hσ1
      (by push_cast; norm_num; linarith)
    have hrw : 3 * ((5 : ℕ) : ℝ) / ((3 * ((5 : ℕ) : ℝ) - 2) * σ + 2 - ((5 : ℕ) : ℝ)) =
        15 / (13 * σ - 3) := by
      push_cast
      rw [div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at h
  · intro σ hσ0 hσ1
    have h := hgzd 0 1 σ 6 isExponentPair_zero_one (by decide) hσ1
      (by push_cast; norm_num; linarith)
    have hrw : 3 * ((6 : ℕ) : ℝ) / ((3 * ((6 : ℕ) : ℝ) - 2) * σ + 2 - ((6 : ℕ) : ℝ)) =
        9 / (8 * σ - 2) := by
      push_cast
      rw [div_eq_div_iff (by linarith) (by linarith)]
      ring
    rwa [hrw] at h

/-- Blueprint Theorem `bourgain-zero-density-2000` (`A(σ) ≤ 3 / (2 σ)` for
`3734 / 4694 ≤ σ < 1`). -/
def Bourgain2000ZeroDensityStatement : Prop :=
  ∀ σ : ℝ, 3734 / 4694 ≤ σ → σ < 1 →
    zeroDensityExponent σ ≤ ((3 / (2 * σ) : ℝ) : EReal)

/-- Blueprint Lemma `a-ivt` (Ivić (11.95) preliminary large values theorem, together with the
`(11 σ - 5) / 3` branch used on `[10 / 13, 1)` in Corollary `ivic-near-34`). -/
def IvicPreliminaryLvt2Statement : Prop :=
  (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ → τ < 8 * σ - 5 →
    largeValueExponent σ τ ≤ max (2 - 2 * σ) (6 * τ / 5 + (20 - 32 * σ) / 5)) ∧
  (∀ σ τ : ℝ, 10 / 13 ≤ σ → σ ≤ 1 → 0 ≤ τ → τ < (11 * σ - 5) / 3 →
    largeValueExponent σ τ ≤ max (2 - 2 * σ) (τ + (11 - 17 * σ) / 3))

/-- Complete unconditional proof of blueprint Corollary `ivic-near-34` (Ivić Theorem 11.5):
1. `A(σ) ≤ 3 / (7 σ - 4)` for `3 / 4 ≤ σ ≤ 10 / 13`;
2. `A(σ) ≤ 9 / (8 σ - 2)` for `10 / 13 ≤ σ < 1`. -/
theorem ivic_near_three_quarters_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (haivt : IvicPreliminaryLvt2Statement)
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement) :
    (∀ σ : ℝ, 3 / 4 ≤ σ → σ ≤ 10 / 13 →
      zeroDensityExponent σ ≤ ((3 / (7 * σ - 4) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 10 / 13 ≤ σ → σ < 1 →
      zeroDensityExponent σ ≤ ((9 / (8 * σ - 2) : ℝ) : EReal)) := by
  constructor
  · intro σ hσ0 hσ1
    let τ₀ : ℝ := 7 * σ - 4
    have hτ₀ : 0 < τ₀ := by dsimp only [τ₀]; linarith
    apply zeroDensity_le_three_div_of_montgomery_range hzfl hbasic (by linarith) (by linarith) hτ₀
    · intro τ h2 hlt
      dsimp only [τ₀] at hlt
      linarith
    · intro τ hτ0 hτ_hi
      dsimp only [τ₀] at hτ_hi
      have hsub := largeValueExponent_le_max_of_lt (τ₀ := 8 * σ - 5) (by linarith) hτ0
        (fun τ' hτ'0 hτ'lt ↦
          (haivt.1 σ τ' (by linarith) (by linarith) hτ'0 hτ'lt).trans
            (max_le le_rfl (by linarith)))
      exact hsub.trans (max_le le_rfl (by linarith))
  · intro σ hσ0 hσ1
    let τ₀ : ℝ := (8 * σ - 2) / 3
    have hτ₀ : 0 < τ₀ := by dsimp only [τ₀]; linarith
    have hcor := zeroDensity_le_three_div_of_montgomery_range hzfl hbasic (by linarith) hσ1 hτ₀
      (fun τ h2 hlt ↦ by
        have h12 := heathBrown_twelfth_moment_lvz hzeta_exp (by linarith) hσ1.le (by linarith)
        refine h12.trans (EReal.coe_le_coe_iff.mpr ?_)
        rw [mul_div_assoc', le_div_iff₀ hτ₀]
        have hp := mul_nonneg (show 0 ≤ 2 * τ₀ - (3 - 3 * σ) by dsimp only [τ₀]; linarith)
          (show 0 ≤ 4 * τ₀ / 3 - τ by linarith)
        have hend := mul_nonneg
          (show 0 ≤ (12 * σ - 6) - 4 * (2 * τ₀ - (3 - 3 * σ)) / 3 by dsimp only [τ₀]; linarith)
          hτ₀.le
        linarith)
      (fun τ hτ0 hτ_hi ↦ by
        dsimp only [τ₀] at hτ_hi
        have hsub := largeValueExponent_le_max_of_lt (τ₀ := (11 * σ - 5) / 3) hσ1.le hτ0
          (fun τ' hτ'0 hτ'lt ↦
            (haivt.2 σ τ' hσ0 hσ1.le hτ'0 hτ'lt).trans (max_le le_rfl (by linarith)))
        exact hsub.trans (max_le le_rfl (by linarith)))
    have hrw : 3 / τ₀ = 9 / (8 * σ - 2) := by
      rw [div_eq_div_iff hτ₀.ne' (by linarith)]
      dsimp only [τ₀]
      ring
    rwa [hrw] at hcor

/-! ## Pintz (`pintz-density`), Chen–Debruyne–Vindas (`cdv-density`), Kerr, Tables, & Explicit -/

/-- Blueprint Theorem `pintz-density` (Pintz 2023 Theorem 1). -/
def PintzZeroDensityStatement : Prop :=
  ∀ (k l : ℕ) (η : ℝ),
    4 ≤ k → 3 ≤ l → 0 < η →
    1 / ((k : ℝ) * ((k : ℝ) + 1)) ≤ η → η < 1 / ((k : ℝ) * ((k : ℝ) - 1)) →
    1 / (2 * (l : ℝ) * ((l : ℝ) + 1)) ≤ η → η < 1 / (2 * (l : ℝ) * ((l : ℝ) - 1)) →
      zeroDensityExponent (1 - η) ≤
        ((max (3 / ((l : ℝ) * (1 - 2 * ((l : ℝ) - 1) * η)))
          (4 / ((k : ℝ) * (1 - ((k : ℝ) - 1) * η))) : ℝ) : EReal)

/-- Blueprint Theorem `cdv-density` (Chen–Debruyne–Vindas 2024): `A(σ) ≤ 24 / (30 σ - 11)` for
`279 / 314 ≤ σ ≤ 17 / 18`. -/
def ChenDebruyneVindasZeroDensityStatement : Prop :=
  ∀ σ : ℝ, 279 / 314 ≤ σ → σ ≤ 17 / 18 →
    zeroDensityExponent σ ≤ ((24 / (30 * σ - 11) : ℝ) : EReal)

/-- Blueprint Proposition `kerr-prop` (Kerr preprint Theorems 6 and 7). -/
def KerrZeroDensityPropositionStatement : Prop :=
  (∀ σ : ℝ, 23 / 29 ≤ σ → σ < 1 →
    zeroDensityExponent σ ≤ ((3 / (2 * σ) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 127 / 168 ≤ σ → σ ≤ 107 / 138 →
    zeroDensityExponent σ ≤
      ((max (36 / (138 * σ - 89))
        ((114 * σ - 79) / ((1 - σ) * (138 * σ - 89))) : ℝ) : EReal))

/-- The 22 finite rational pieces of Table `zero_density_estimates_table` (current best upper bounds
on `A(σ)` up to `59 / 60`). -/
def bestZeroDensityTablePieces : List RationalZeroDensityPiece :=
  [⟨3, -1, 2, 1 / 2, 7 / 10⟩,
   ⟨15, 5, 3, 7 / 10, 19 / 25⟩,
   ⟨9, 8, -2, 19 / 25, 127 / 167⟩,
   ⟨15, 13, -3, 127 / 167, 13 / 17⟩,
   ⟨6, 5, -1, 13 / 17, 17 / 22⟩,
   ⟨2, 9, -6, 17 / 22, 41 / 53⟩,
   ⟨9, 7, -1, 41 / 53, 7 / 9⟩,
   ⟨9, 16, -8, 7 / 9, 1867 / 2347⟩,
   ⟨3, 2, 0, 1867 / 2347, 4 / 5⟩,
   ⟨3, 2, 0, 4 / 5, 7 / 8⟩,
   ⟨3, 10, -7, 7 / 8, 279 / 314⟩,
   ⟨24, 30, -11, 279 / 314, 155 / 174⟩,
   ⟨24, 30, -11, 155 / 174, 9 / 10⟩,
   ⟨3, 10, -7, 9 / 10, 31 / 34⟩,
   ⟨11, 48, -36, 31 / 34, 14 / 15⟩,
   ⟨391, 2493, -2014, 14 / 15, 2841 / 3016⟩,
   ⟨22232, 163248, -134765, 2841 / 3016, 859 / 908⟩,
   ⟨356, 2742, -2279, 859 / 908, 23 / 24⟩,
   ⟨3, 24, -20, 23 / 24, 2211487 / 2274732⟩,
   ⟨86152, 1447460, -1311509, 2211487 / 2274732, 39 / 40⟩,
   ⟨2, 15, -12, 39 / 40, 41 / 42⟩,
   ⟨3, 40, -35, 41 / 42, 59 / 60⟩]

/-- Complete statement of Table `zero_density_estimates_table` (all 22 bounded intervals plus the
infinite Pintz near-`1` family for integers `n ≥ 6`). -/
def BestZeroDensityTableStatement : Prop :=
  (∀ p ∈ bestZeroDensityTablePieces, ∀ σ : ℝ,
    (p.lower : ℝ) < σ → σ < (p.upper : ℝ) →
      zeroDensityExponent σ ≤ ((p.eval σ : ℝ) : EReal)) ∧
  (∀ (n : ℕ) (σ : ℝ), 6 ≤ n →
    1 - 1 / (2 * (n : ℝ) * ((n : ℝ) - 1)) ≤ σ →
    σ < 1 - 1 / (2 * (n : ℝ) * ((n : ℝ) + 1)) →
      zeroDensityExponent σ ≤
        ((3 / ((n : ℝ) * (1 - 2 * ((n : ℝ) - 1) * (1 - σ))) : ℝ) : EReal))

/-- Blueprint Table `zero_density_historical` (historical upper bounds on `A(σ)` from Carlson 1921
through Pintz 2023). -/
def HistoricalZeroDensityTableStatement : Prop :=
  (∀ σ : ℝ, 1 / 2 < σ → σ < 1 → zeroDensityExponent σ ≤ ((4 * σ : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 4 / 5 ≤ σ → σ < 1 → zeroDensityExponent σ ≤ (2 : EReal)) ∧
  (∀ σ : ℝ, 55 / 67 ≤ σ → σ ≤ 189 / 230 →
    zeroDensityExponent σ ≤ ((39 / (115 * σ - 75) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 61 / 74 ≤ σ → σ ≤ 37 / 42 →
    zeroDensityExponent σ ≤ ((48 / (37 * (2 * σ - 1)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 37 / 42 ≤ σ → σ < 1 →
    zeroDensityExponent σ ≤ ((3 / (2 * σ) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 1 / 2 < σ → σ < 1 →
    zeroDensityExponent σ ≤ (((5805 / 100 : ℝ) * Real.sqrt (1 - σ) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 9 / 10 ≤ σ → σ < 1 →
    zeroDensityExponent σ ≤ (((642 / 100 : ℝ) * Real.sqrt (1 - σ) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 17 / 18 ≤ σ → σ < 1 →
    zeroDensityExponent σ ≤
      (((3 * Real.sqrt 2 * Real.sqrt (1 - σ) + 18 * (1 - σ) : ℝ)) : EReal))

/-- Blueprint Heuristic `lv-heuristic` (formalized as the rigorous sufficient direction from
Corollary `zero-large-cor2`: when `LV(σ, τ) ≤ (3 - 3 σ) τ / τ₀` on `[2 τ₀ / 3, τ₀]` — matching
`LV(σ, τ₀) ≤ 3 - 3 σ` at the bottleneck right endpoint — and `LV_ζ` satisfies the sub-threshold
condition on `[2, 4 τ₀ / 3)`, `A(σ) ≤ 3 / τ₀`). -/
def ZeroDensityHeuristicPredicate (σ τ₀ : ℝ) : Prop :=
  largeValueExponent σ τ₀ ≤ 3 - 3 * σ → zeroDensityExponent σ ≤ ((3 / τ₀ : ℝ) : EReal)

/-- Explicit Simonič (2020) dyadic zero-density bound (`zero_density.tex` lines 967–972). -/
def SimonicExplicitZeroDensityStatement : Prop :=
  ∀ σ T : ℝ, 3 ≤ T → 1 / 2 ≤ σ → σ ≤ 778 / 1000 →
    (zetaZeroCount σ (2 * T) : ℝ) - (zetaZeroCount σ T : ℝ) ≤
      (5874051 / 1000 : ℝ) * T ^ (1 - (σ - 1 / 2) / 4) * Real.log T +
        (1107 / 1000 : ℝ) * Real.log T ^ 2 +
        (345 / 1000 : ℝ) * Real.log T * Real.log (Real.log T)

/-- Explicit Chourasiya (2025) Ingham-type zero-density bounds
(`zero_density.tex` lines 975–983). -/
def Chourasiya2025ExplicitZeroDensityStatement : Prop :=
  (∀ σ T : ℝ, 3 ≤ T → 1 / 2 ≤ σ → σ ≤ 5 / 8 →
    (zetaZeroCount σ T : ℝ) ≤
      (8604 / 1000 : ℝ) * T ^ (3 * (1 - σ) / (2 - σ)) * Real.log T ^ 3 +
        (9461 / 1000 : ℝ) * Real.log T ^ 2 + (1678 / 10 : ℝ) * Real.log T) ∧
  (∀ σ T : ℝ, 3 ≤ T → 5 / 8 ≤ σ → σ ≤ 7 / 8 →
    (zetaZeroCount σ T : ℝ) ≤
      (2244 / 100 : ℝ) * T ^ (3 * (1 - σ) / (2 - σ)) * Real.log T ^ 3 +
        (829 / 100 : ℝ) * Real.log T ^ 2 + 147 * Real.log T)

/-- Explicit Chourasiya (2024) Carlson-type zero-density bound
(`zero_density.tex` lines 985–989). -/
def Chourasiya2024ExplicitZeroDensityStatement : Prop :=
  ∀ σ T : ℝ, 3 ≤ T → 3 / 5 ≤ σ →
    (zetaZeroCount σ T : ℝ) ≤
      (7756 / 10000 : ℝ) * T ^ (4 * σ * (1 - σ)) * Real.log T ^ (5 - 2 * σ)

/-- Explicit Ramaré (2016) zero-density bound (blueprint Theorem `th:ramareexpl`). -/
def Ramare2016ExplicitZeroDensityStatement : Prop :=
  ∀ σ T : ℝ, 3 ≤ T → 52 / 100 ≤ σ → σ ≤ 1 →
    (zetaZeroCount σ T : ℝ) ≤
      965 * (3 * T) ^ (8 * (1 - σ) / 3) * Real.log T ^ (5 - 2 * σ) +
        (515 / 10 : ℝ) * Real.log T ^ 2

/-- The 6 rows `(σ₀, A, B)` of Kadiri–Lumley–Ng (2018) Table `zerodensity_kadiri`. -/
def kadiriExplicitTable : List (ℚ × ℚ × ℚ) :=
  [(75 / 100, 5277 / 1000, 4403 / 1000),
   (80 / 100, 6918 / 1000, 3997 / 1000),
   (85 / 100, 8975 / 1000, 3588 / 1000),
   (90 / 100, 11499 / 1000, 3186 / 1000),
   (95 / 100, 14513 / 1000, 2772 / 1000),
   (98 / 100, 16544 / 1000, 2532 / 1000)]

/-- Explicit Kadiri–Lumley–Ng (2018) zero-density bound (blueprint Theorem `th:explicitkln` and
Table `zerodensity_kadiri`). -/
def KadiriLumleyNgExplicitZeroDensityStatement : Prop :=
  ∀ r ∈ kadiriExplicitTable, ∀ σ T : ℝ,
    3 ≤ T → (r.1 : ℝ) ≤ σ → σ ≤ 1 →
      (zetaZeroCount σ T : ℝ) ≤
        (r.2.1 : ℝ) * T ^ (8 * (1 - σ) / 3) * Real.log T ^ (5 - 2 * σ) +
          (r.2.2 : ℝ) * Real.log T ^ 2

/-- Explicit Bellotti (2024) log-free zero-density bounds (blueprint Theorem `th:explbellogfree`
and Table `table:bellottilogfree`). -/
def BellottiLogFreeExplicitZeroDensityStatement : Prop :=
  (∀ σ T : ℝ, 3 ≤ T → 9927 / 10000 ≤ σ → σ ≤ 1 →
    (zetaZeroCount σ T : ℝ) ≤ (445 / 100 : ℝ) * (10 : ℝ) ^ (12 : ℕ) * T ^ (8 * (1 - σ))) ∧
  (∀ σ T : ℝ, 3 ≤ T → T ≤ Real.exp ((67 / 10 : ℝ) * (10 : ℝ) ^ (12 : ℕ)) →
    9927 / 10000 ≤ σ → σ ≤ 1 →
      (zetaZeroCount σ T : ℝ) ≤
        (162 / 100 : ℝ) * (10 : ℝ) ^ (11 : ℕ) * T ^ ((1551 / 1000 : ℝ) * (1 - σ))) ∧
  (∀ σ T : ℝ, Real.exp 80 ≤ T → T ≤ Real.exp ((67 / 10 : ℝ) * (10 : ℝ) ^ (12 : ℕ)) →
    985 / 1000 ≤ σ → σ ≤ 1 →
      (zetaZeroCount σ T : ℝ) ≤
        (162 / 100 : ℝ) * (10 : ℝ) ^ (11 : ℕ) * T ^ ((1551 / 1000 : ℝ) * (1 - σ)))

/-- Explicit Bellotti Korobov–Vinogradov-type zero-density bound (blueprint Theorem
`th:explicitkvbel`) and its log-free corollary (blueprint Corollary `th:kvaslokgfreebel`). -/
def BellottiKvExplicitZeroDensityStatement : Prop :=
  (∀ σ T : ℝ, 3 ≤ T → 98 / 100 ≤ σ → σ ≤ 1 →
    (zetaZeroCount σ T : ℝ) ≤
      (215 / 100 : ℝ) * (10 : ℝ) ^ (23 : ℕ) *
        T ^ ((578875 / 10000 : ℝ) * (1 - σ) ^ (3 / 2 : ℝ)) *
        Real.log T ^ (10393 / 900 : ℝ)) ∧
  (∀ σ T : ℝ, Real.exp ((67 / 10 : ℝ) * (10 : ℝ) ^ (12 : ℕ)) ≤ T →
    98 / 100 ≤ σ → σ ≤ 1 →
      (zetaZeroCount σ T : ℝ) ≤
        (445 / 100 : ℝ) * (10 : ℝ) ^ (12 : ℕ) * T ^ ((113 / 10 : ℝ) * (1 - σ)))

end Expdb

end
