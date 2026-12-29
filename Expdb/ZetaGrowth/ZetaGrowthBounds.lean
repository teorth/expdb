/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ExponentialSums.ExponentPairs
public import Expdb.ZetaGrowth.ZetaGrowthExponentNonAsymptotic

/-!
# Fundamental properties and exponent-pair bounds for `μ(σ)`

This module formalizes the structural lemmas of the blueprint's Growth exponents for the Riemann
zeta function chapter (`zeta-growth-chapter`):
- trivial bound `μ(σ) = 0` for `σ ≥ 1` (`zeta-grow-triv`), deduced at the boundary `σ = 1` from
  convexity together with the unconditional result `zetaGrowthExponent_of_one_lt`;
- convexity (`zeta-convex`) and functional-equation relation (`zeta-functional`);
- exact formula `μ(σ) = 1 / 2 - σ` for `σ ≤ 0` (`zeta-left`);
- unconditional lower bound `max(0, 1 / 2 - σ) ≤ μ(σ)` on all of `ℝ` and convexity upper bound
  `μ(σ) ≤ (1 - σ) / 2` on `[0, 1]` (`zeta-convexity`);
- connection with dual exponent pairs `β(α)` (`mu-beta`), exponent-pair bound `μ(ℓ - k) ≤ k`
  (`exp-pair-mu`), implication from the exponent-pair conjecture to the Lindelöf hypothesis
  (`exp-pair_implies_lindelof`), and equivalence between `μ(σ) = max(0, 1 / 2 - σ)` everywhere
  and the Lindelöf hypothesis (`mu-conj`).
-/

@[expose] public section

open scoped NNReal

noncomputable section

namespace Expdb

/-! ## Structural analytic axioms for `μ(σ)` -/

/-- Statement of Phragmén–Lindelöf convexity of `μ(σ)` on `ℝ`
(blueprint Lemma `zeta-convex`). -/
def ZetaConvexityStatement : Prop :=
  ConvexOn ℝ Set.univ zetaGrowthExponent

/-- Statement of the functional-equation identity `μ(1 - σ) = μ(σ) + σ - 1 / 2`
(blueprint Lemma `zeta-functional`). -/
def ZetaFunctionalEquationStatement : Prop :=
  ∀ σ : ℝ, zetaGrowthExponent (1 - σ) = zetaGrowthExponent σ + σ - 1 / 2

/-- Specialization of the functional equation for `μ` to the half-strip `0 ≤ σ ≤ 1 / 2`
(blueprint Lemma `zeta-functional`). -/
theorem zetaGrowthExponent_one_sub_of_mem_Icc
    (hfunc : ZetaFunctionalEquationStatement) {σ : ℝ}
    (_hσ0 : 0 ≤ σ) (_hσhalf : σ ≤ 1 / 2) :
    zetaGrowthExponent (1 - σ) = zetaGrowthExponent σ + σ - 1 / 2 :=
  hfunc σ

/-! ## Trivial bound `σ ≥ 1`, left half-plane `σ ≤ 0`, and convexity bounds -/

/-- Trivial bound `μ(σ) = 0` for all `σ ≥ 1` (blueprint Lemma `zeta-grow-triv`), deduced from
our unconditional `zetaGrowthExponent_of_one_lt` on `(1, ∞)` together with convexity at `σ = 1`. -/
theorem zetaGrowthExponent_eq_zero_of_one_le
    (hconv : ZetaConvexityStatement) {σ : ℝ} (hσ : 1 ≤ σ) :
    zetaGrowthExponent σ = 0 := by
  rcases lt_or_eq_of_le hσ with hgt | rfl
  · exact zetaGrowthExponent_of_one_lt hgt
  · apply le_antisymm
    · apply le_of_forall_pos_le_add
      intro δ hδ
      rw [zero_add]
      let B : ℝ := |zetaGrowthExponent (1 / 2)| + 1
      have hBpos : 0 < B := by dsimp [B]; positivity
      let ε : ℝ := δ / (2 * B)
      have hεpos : 0 < ε := div_pos hδ (by positivity)
      let a : ℝ := 2 * ε / (1 + 2 * ε)
      let b : ℝ := 1 / (1 + 2 * ε)
      have hden_pos : 0 < 1 + 2 * ε := by linarith
      have ha0 : 0 ≤ a := div_nonneg (by linarith) hden_pos.le
      have hb0 : 0 ≤ b := div_nonneg zero_le_one hden_pos.le
      have hab1 : a + b = 1 := by
        dsimp [a, b]
        rw [← add_div]
        exact (div_eq_one_iff_eq hden_pos.ne').mpr (by ring)
      have hcomb : a * (1 / 2 : ℝ) + b * (1 + ε) = 1 := by
        dsimp [a, b]
        rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
        exact (div_eq_one_iff_eq hden_pos.ne').mpr (by ring)
      have hle := hconv.2 trivial trivial ha0 hb0 hab1 (x := (1 / 2 : ℝ)) (y := 1 + ε)
      simp only [smul_eq_mul, hcomb,
        zetaGrowthExponent_of_one_lt (by linarith : 1 < 1 + ε), mul_zero, add_zero] at hle
      have ha_le : a ≤ 2 * ε := by
        dsimp [a]
        exact div_le_self (by linarith) (by linarith)
      have hmu_le_B : zetaGrowthExponent (1 / 2) ≤ B := by
        dsimp [B]
        linarith [le_abs_self (zetaGrowthExponent (1 / 2))]
      calc
        zetaGrowthExponent 1 ≤ a * zetaGrowthExponent (1 / 2) := hle
        _ ≤ a * B := mul_le_mul_of_nonneg_left hmu_le_B ha0
        _ ≤ (2 * ε) * B := mul_le_mul_of_nonneg_right ha_le hBpos.le
        _ = δ := by
          dsimp [ε]
          field_simp [hBpos.ne']
    · have hcomb : (1 / 2 : ℝ) * (1 : ℝ) + (1 / 2 : ℝ) * (2 : ℝ) = (3 / 2 : ℝ) := by norm_num
      have hle := hconv.2 trivial trivial (by norm_num : (0 : ℝ) ≤ 1 / 2)
        (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num) (x := (1 : ℝ)) (y := (2 : ℝ))
      simp only [smul_eq_mul, hcomb,
        zetaGrowthExponent_of_one_lt (by norm_num : (1 : ℝ) < 3 / 2),
        zetaGrowthExponent_of_one_lt (by norm_num : (1 : ℝ) < 2), mul_zero, add_zero] at hle
      linarith

/-- Formula `μ(σ) = 1 / 2 - σ` to the left of the critical strip `σ ≤ 0`
(blueprint Lemma `zeta-left`). -/
theorem zetaGrowthExponent_of_nonpos
    (hconv : ZetaConvexityStatement) (hfunc : ZetaFunctionalEquationStatement)
    {σ : ℝ} (hσ : σ ≤ 0) :
    zetaGrowthExponent σ = 1 / 2 - σ := by
  have h1 : zetaGrowthExponent (1 - σ) = 0 :=
    zetaGrowthExponent_eq_zero_of_one_le hconv (by linarith)
  have h2 := hfunc σ
  linarith

/-- Unconditional lower bound `0 ≤ μ(σ)` for all `σ ∈ ℝ`, deduced from convexity and `μ = 0` on
`(1, ∞)`. -/
theorem zetaGrowthExponent_nonneg
    (hconv : ZetaConvexityStatement) (σ : ℝ) :
    0 ≤ zetaGrowthExponent σ := by
  by_cases hσ1 : 1 ≤ σ
  · rw [zetaGrowthExponent_eq_zero_of_one_le hconv hσ1]
  · have hσ1' : σ < 1 := lt_of_not_ge hσ1
    have hden : 0 < 3 - σ := by linarith
    let a : ℝ := 1 / (3 - σ)
    let b : ℝ := (2 - σ) / (3 - σ)
    have ha0 : 0 ≤ a := div_nonneg zero_le_one hden.le
    have hb0 : 0 ≤ b := div_nonneg (by linarith) hden.le
    have hab1 : a + b = 1 := by
      dsimp [a, b]
      rw [← add_div]
      exact (div_eq_one_iff_eq hden.ne').mpr (by ring)
    have hcomb : a * σ + b * (3 : ℝ) = (2 : ℝ) := by
      dsimp [a, b]
      rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
      exact (div_eq_iff hden.ne').mpr (by ring)
    have hle := hconv.2 trivial trivial ha0 hb0 hab1 (x := σ) (y := (3 : ℝ))
    simp only [smul_eq_mul, hcomb,
      zetaGrowthExponent_of_one_lt (by norm_num : (1 : ℝ) < 2),
      zetaGrowthExponent_of_one_lt (by norm_num : (1 : ℝ) < 3), mul_zero, add_zero] at hle
    have ha_pos : 0 < a := div_pos zero_lt_one hden
    exact nonneg_of_mul_nonneg_right hle ha_pos

/-- Lower bound `1 / 2 - σ ≤ μ(σ)` for all `σ ∈ ℝ`, deduced from convexity and `zeta-left`. -/
theorem half_sub_le_zetaGrowthExponent
    (hconv : ZetaConvexityStatement) (hfunc : ZetaFunctionalEquationStatement)
    (σ : ℝ) :
    1 / 2 - σ ≤ zetaGrowthExponent σ := by
  have h0 := zetaGrowthExponent_nonneg hconv (1 - σ)
  have hf := hfunc σ
  linarith

/-- Lower bound `max(0, 1 / 2 - σ) ≤ μ(σ)` for all `σ ∈ ℝ`
(first claim of blueprint Proposition `mu-conj`). -/
theorem max_le_zetaGrowthExponent
    (hconv : ZetaConvexityStatement) (hfunc : ZetaFunctionalEquationStatement)
    (σ : ℝ) :
    max 0 (1 / 2 - σ) ≤ zetaGrowthExponent σ :=
  max_le (zetaGrowthExponent_nonneg hconv σ) (half_sub_le_zetaGrowthExponent hconv hfunc σ)

/-- Convexity bounds `max(0, 1 / 2 - σ) ≤ μ(σ) ≤ (1 - σ) / 2` on the critical strip `0 ≤ σ ≤ 1`
(blueprint Lemma `zeta-convexity`). -/
theorem zetaGrowthExponent_convexity_bounds
    (hconv : ZetaConvexityStatement) (hfunc : ZetaFunctionalEquationStatement)
    {σ : ℝ} (hσ0 : 0 ≤ σ) (hσ1 : σ ≤ 1) :
    max 0 (1 / 2 - σ) ≤ zetaGrowthExponent σ ∧ zetaGrowthExponent σ ≤ (1 - σ) / 2 := by
  refine ⟨max_le_zetaGrowthExponent hconv hfunc σ, ?_⟩
  have hcomb : (1 - σ) * (0 : ℝ) + σ * (1 : ℝ) = σ := by ring
  have hle := hconv.2 trivial trivial (sub_nonneg.mpr hσ1) hσ0 (sub_add_cancel 1 σ)
    (x := (0 : ℝ)) (y := (1 : ℝ))
  simp only [smul_eq_mul] at hle
  rw [hcomb, zetaGrowthExponent_of_nonpos hconv hfunc (le_refl 0),
    zetaGrowthExponent_eq_zero_of_one_le hconv (le_refl 1)] at hle
  linarith

/-! ## Connection with dual exponent pairs and the Lindelöf hypothesis -/

/-- Statement of the Riemann–Siegel / dyadic decomposition bound
`μ(σ) ≤ sup_{0 ≤ α ≤ 1 / 2} (β(α) - α σ)` for `1 / 2 ≤ σ ≤ 1`
(blueprint Lemma `mu-beta`). -/
def ZetaBetaConnectionStatement : Prop :=
  ∀ σ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 →
    zetaGrowthExponent σ ≤
      sSup ((fun α : ℝ≥0 ↦ exponentSumGrowthExponent α - (α : ℝ) * σ) ''
        Set.Icc (0 : ℝ≥0) (1 / 2))

/-- If `(k, ℓ)` is an exponent pair with `1 / 2 ≤ ℓ - k`, then `μ(ℓ - k) ≤ k`. -/
theorem zetaGrowthExponent_le_of_isExponentPair_of_half_le
    (hbeta : ZetaBetaConnectionStatement) {k l : ℝ}
    (hp : IsExponentPair k l) (hkl : 1 / 2 ≤ l - k) :
    zetaGrowthExponent (l - k) ≤ k := by
  have hσ1 : l - k ≤ 1 := by linarith [hp.k_nonneg, hp.l_le_one]
  refine le_trans (hbeta (l - k) hkl hσ1) ?_
  apply csSup_le
  · exact ⟨exponentSumGrowthExponent 0 - ((0 : ℝ≥0) : ℝ) * (l - k),
      ⟨0, ⟨le_rfl, by norm_num⟩, rfl⟩⟩
  · rintro y ⟨α, hα, rfl⟩
    have hα1 : α ≤ 1 := le_trans hα.2 (by norm_num)
    have hduality := (isExponentPair_iff_forall_exponentSumGrowthExponent_le hp.1).mp hp α hα1
    linarith

/-- If `(k, ℓ)` is any exponent pair, then `μ(ℓ - k) ≤ k`
(blueprint Corollary `exp-pair-mu`). When `ℓ - k < 1 / 2`, this combines the van der Corput
`B`-transform `B(k, ℓ) = (ℓ - 1 / 2, k + 1 / 2)` with the functional equation for `μ`. -/
theorem zetaGrowthExponent_le_of_isExponentPair
    (hfunc : ZetaFunctionalEquationStatement)
    (hbeta : ZetaBetaConnectionStatement) {k l : ℝ}
    (hp : IsExponentPair k l) :
    zetaGrowthExponent (l - k) ≤ k := by
  by_cases hkl : 1 / 2 ≤ l - k
  · exact zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hp hkl
  · have hkl' : l - k < 1 / 2 := lt_of_not_ge hkl
    have hpB : IsExponentPair (l - 1 / 2) (k + 1 / 2) := hp.vanDerCorputB
    have hklB : 1 / 2 ≤ (k + 1 / 2) - (l - 1 / 2) := by linarith
    have hmuB := zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hpB hklB
    have hdiff : (k + 1 / 2) - (l - 1 / 2) = 1 - (l - k) := by ring
    rw [hdiff, hfunc (l - k)] at hmuB
    linarith

/-- The exponent-pair conjecture implies the Lindelöf hypothesis
(blueprint Lemma `exp-pair_implies_lindelof`). -/
theorem lindelofHypothesis_of_exponentPairConjecture
    (hconv : ZetaConvexityStatement)
    (hbeta : ZetaBetaConnectionStatement)
    (hepc : ExponentPairConjecture) :
    LindelofHypothesis := by
  unfold LindelofHypothesis
  apply le_antisymm
  · have h := zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hepc
      (by norm_num : (1 / 2 : ℝ) ≤ 1 / 2 - 0)
    simpa using h
  · exact zetaGrowthExponent_nonneg hconv (1 / 2)

/-- Equality `μ(σ) = max(0, 1 / 2 - σ)` holds for all `σ ∈ ℝ` if and only if the Lindelöf
hypothesis `μ(1 / 2) = 0` holds (blueprint Proposition `mu-conj`). -/
theorem zetaGrowthExponent_eq_max_iff_lindelofHypothesis
    (hconv : ZetaConvexityStatement)
    (hfunc : ZetaFunctionalEquationStatement) :
    (∀ σ : ℝ, zetaGrowthExponent σ = max 0 (1 / 2 - σ)) ↔ LindelofHypothesis := by
  constructor
  · intro hall
    unfold LindelofHypothesis
    have h := hall (1 / 2)
    norm_num at h
    exact h
  · intro hLH σ
    apply le_antisymm _ (max_le_zetaGrowthExponent hconv hfunc σ)
    by_cases hσ0 : σ ≤ 0
    · rw [zetaGrowthExponent_of_nonpos hconv hfunc hσ0]
      exact le_max_right _ _
    by_cases hσ1 : 1 ≤ σ
    · rw [zetaGrowthExponent_eq_zero_of_one_le hconv hσ1]
      exact le_max_left _ _
    have hσ0' : 0 < σ := lt_of_not_ge hσ0
    have hσ1' : σ < 1 := lt_of_not_ge hσ1
    by_cases hhalf : σ ≤ 1 / 2
    · let a : ℝ := 1 - 2 * σ
      let b : ℝ := 2 * σ
      have ha0 : 0 ≤ a := by dsimp [a]; linarith
      have hb0 : 0 ≤ b := by dsimp [b]; linarith
      have hab1 : a + b = 1 := by dsimp [a, b]; ring
      have hcomb : a * (0 : ℝ) + b * (1 / 2 : ℝ) = σ := by dsimp [a, b]; ring
      have hle := hconv.2 trivial trivial ha0 hb0 hab1 (x := (0 : ℝ)) (y := (1 / 2 : ℝ))
      unfold LindelofHypothesis at hLH
      simp only [smul_eq_mul] at hle
      rw [hcomb, zetaGrowthExponent_of_nonpos hconv hfunc (le_refl 0), hLH, mul_zero,
        add_zero] at hle
      have hval : a * (1 / 2 - 0 : ℝ) = 1 / 2 - σ := by dsimp [a]; ring
      rw [hval] at hle
      exact le_trans hle (le_max_right 0 (1 / 2 - σ))
    · have hhalf' : 1 / 2 < σ := lt_of_not_ge hhalf
      let a : ℝ := 2 * (1 - σ)
      let b : ℝ := 2 * σ - 1
      have ha0 : 0 ≤ a := by dsimp [a]; linarith
      have hb0 : 0 ≤ b := by dsimp [b]; linarith
      have hab1 : a + b = 1 := by dsimp [a, b]; ring
      have hcomb : a * (1 / 2 : ℝ) + b * (1 : ℝ) = σ := by dsimp [a, b]; ring
      have hle := hconv.2 trivial trivial ha0 hb0 hab1 (x := (1 / 2 : ℝ)) (y := (1 : ℝ))
      unfold LindelofHypothesis at hLH
      simp only [smul_eq_mul, hcomb, hLH,
        zetaGrowthExponent_eq_zero_of_one_le hconv (le_refl 1), mul_zero, add_zero] at hle
      exact le_trans hle (le_max_left 0 (1 / 2 - σ))

end Expdb

end
