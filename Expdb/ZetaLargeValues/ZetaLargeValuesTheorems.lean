/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZetaLargeValues.ZetaLargeValues

/-!
# Halász–Montgomery inequality, Halász–Turán, and First & Second Ivić LVTs

This module formalizes the second half of the blueprint's Large value theorems for zeta partial
sums chapter (`largevalue-zeta-chapter`), providing **complete unconditional proofs** of every
corollary and theorem deduced from `zeta-from-exp` and `hl-improv`:

* Statement of Ivić Theorem 8.2 (`zeta-from-exp`) and the Halász–Montgomery inequality
  (`hl-improv`);
* Complete proof of Corollary `mu-lv` converting a bound on `μ(σ₀)` into a large values theorem via
  `hl-improv`, `lvz-mu`, and Montgomery subdivision (`largeValueExponent_le_max_of_lt`);
* Complete proof of the Halász–Turán Large Values Theorem (`htlv`: on `LindelofHypothesis`,
  `LV(σ, τ) ≤ 2 - 2 σ` for all `σ > 3 / 4` and `τ ≥ 0`);
* Complete 5-piece analytic proof of the First Ivić Large Values Theorem (`ivic-lvt-82`) from
  convexity of `μ` and the proved van der Corput bounds `μ(1/2) ≤ 1/6`, `μ(5/7) ≤ 1/14`,
  `μ(5/6) ≤ 1/30`;
* Complete proof of the Second Ivić Large Values Theorem (`ivic-lvt`) from the proved exponent pair
  `(2 / 7, 4 / 7)`, `zeta-from-exp`, `hl-improv`, and Montgomery subdivision.
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Exponent pairs to `LV_ζ` (`zeta-from-exp`) and Halász–Montgomery (`hl-improv`) -/

/-- Blueprint Lemma `zeta-from-exp` (Ivić Theorem 8.2): for an exponent pair `(k, ℓ)` with `k > 0`,
`1 / 2 ≤ σ ≤ 1`, and `τ ≥ 0`,
`LV_ζ(σ, τ) ≤ max (τ - 6 (σ - 1/2), ((k + ℓ)/k) τ - (2 (1 + 2 k + 2 ℓ)/k) (σ - 1/2))`. -/
def ZetaLargeValueFromExponentPairStatement : Prop :=
  ∀ k l σ τ : ℝ, IsExponentPair k l → 0 < k → 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ →
    zetaLargeValueExponent σ τ ≤
      ((max (τ - 6 * (σ - 1 / 2))
        ((k + l) / k * τ - (2 * (1 + 2 * k + 2 * l) / k) * (σ - 1 / 2)) : ℝ) : EReal)

/-- Blueprint Lemma `hl-improv` (Halász–Montgomery inequality, including its equivalent finite-cap
proof formulation from the blueprint proof):
1. If `LV_ζ(σ', τ') = -∞` on the entire box `1 ≤ τ' ≤ τ`, `max(1/2, 2σ - 1) ≤ σ' ≤ 1`, then
   `LV(σ, τ) ≤ 2 - 2 σ`;
2. If `M : ℝ` satisfies `1 - 2 σ + σ' + min (LV(σ, τ)) B(σ', τ') ≤ M` for some finite upper bound
   `LV_ζ(σ', τ') ≤ B(σ', τ')` across all `1 ≤ τ' ≤ τ` and `1 / 2 ≤ σ' ≤ 1`, then
   `LV(σ, τ) ≤ max (2 - 2 σ) M`. -/
def HalaszMontgomeryInequalityStatement : Prop :=
  (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 1 ≤ τ →
    (∀ σ' τ' : ℝ, 1 ≤ τ' → τ' ≤ τ → max (1 / 2) (2 * σ - 1) ≤ σ' → σ' ≤ 1 →
      zetaLargeValueExponent σ' τ' = ⊥) →
    largeValueExponent σ τ ≤ 2 - 2 * σ) ∧
  (∀ (σ τ M : ℝ) (B : ℝ → ℝ → ℝ), 1 / 2 ≤ σ → σ ≤ 1 → 1 ≤ τ →
    (∀ σ' τ' : ℝ, 1 ≤ τ' → τ' ≤ τ → 1 / 2 ≤ σ' → σ' ≤ 1 →
      zetaLargeValueExponent σ' τ' ≤ ((B σ' τ' : ℝ) : EReal) ∧
        1 - 2 * σ + σ' + min (largeValueExponent σ τ) (B σ' τ') ≤ M) →
    largeValueExponent σ τ ≤ max (2 - 2 * σ) M)

/-! ## Complete proof of Corollary `mu-lv` and Halász–Turán (`htlv`) -/

/-- Sub-threshold form of Corollary `mu-lv`: if `1/2 ≤ σ ≤ 1`, `1/2 ≤ σ₀ ≤ 1`, `0 ≤ μ(σ₀)`,
`0 ≤ τ`, and `τ * μ(σ₀) < 2 σ - 1 - σ₀`, then `LV(σ, τ) ≤ 2 - 2 σ`. -/
theorem largeValueExponent_le_two_sub_two_mul_of_mu_lt
    (hhl : HalaszMontgomeryInequalityStatement)
    (hlvz_mu : LvzMuVanishStatement)
    {σ σ₀ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1)
    (hσ₀0 : 1 / 2 ≤ σ₀) (hσ₀1 : σ₀ ≤ 1)
    (hμ_nn : 0 ≤ zetaGrowthExponent σ₀)
    (_hτ : 0 ≤ τ)
    (hlt : τ * zetaGrowthExponent σ₀ < 2 * σ - 1 - σ₀) :
    largeValueExponent σ τ ≤ 2 - 2 * σ := by
  by_cases hτ1 : τ ≤ 1
  · exact largeValueExponent_le_two_sub_two_mul_of_le_one hσ1 hτ1
  · have h1τ : 1 ≤ τ := le_of_not_ge hτ1
    apply hhl.1 σ τ hσ0 hσ1 h1τ
    intro σ' τ' h1τ' hτ'τ hσ'lo _hσ'hi
    have h2σ_le : 2 * σ - 1 ≤ σ' := (le_max_right _ _).trans hσ'lo
    have hτ'_mul : τ' * zetaGrowthExponent σ₀ ≤ τ * zetaGrowthExponent σ₀ :=
      mul_le_mul_of_nonneg_right hτ'τ hμ_nn
    exact hlvz_mu σ' σ₀ τ' (lt_of_lt_of_le zero_lt_one h1τ') hσ₀0 hσ₀1 (by linarith)

/-- Unconditional proof of blueprint Corollary `mu-lv` (for `1/2 ≤ σ₀ ≤ 1` with `μ(σ₀) > 0`, and
for any upper bound `c ≥ μ(σ₀)` with `c > 0`):
`LV(σ, τ) ≤ max (2 - 2 σ) (2 - 2 σ + τ - (2 σ - 1 - σ₀) / c)`. -/
theorem largeValueExponent_le_of_mu_upper
    (hhl : HalaszMontgomeryInequalityStatement)
    (hlvz_mu : LvzMuVanishStatement)
    {σ σ₀ τ c : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1)
    (hσ₀0 : 1 / 2 ≤ σ₀) (hσ₀1 : σ₀ ≤ 1)
    (hμ_nn : 0 ≤ zetaGrowthExponent σ₀)
    (hμ_le : zetaGrowthExponent σ₀ ≤ c) (hc : 0 < c) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤
      max (2 - 2 * σ) (2 - 2 * σ + τ - (2 * σ - 1 - σ₀) / c) := by
  have hsub := largeValueExponent_le_max_of_lt (τ₀ := (2 * σ - 1 - σ₀) / c) hσ1 hτ
    (fun τ' hτ'0 hτ'lt ↦ by
      have hmul : τ' * zetaGrowthExponent σ₀ < 2 * σ - 1 - σ₀ := by
        have h1 : τ' * c < 2 * σ - 1 - σ₀ := (lt_div_iff₀ hc).mp hτ'lt
        have h2 : τ' * zetaGrowthExponent σ₀ ≤ τ' * c :=
          mul_le_mul_of_nonneg_left hμ_le hτ'0
        linarith
      exact largeValueExponent_le_two_sub_two_mul_of_mu_lt
        hhl hlvz_mu hσ0 hσ1 hσ₀0 hσ₀1 hμ_nn hτ'0 hmul)
  have hrw : τ - (2 * σ - 1 - σ₀) / c + 2 - 2 * σ =
      2 - 2 * σ + τ - (2 * σ - 1 - σ₀) / c := by ring
  rwa [hrw] at hsub

/-- Unconditional proof of Corollary `mu-lv` when `0 < μ(σ₀)` (`1/2 ≤ σ₀ ≤ 1`). -/
theorem largeValueExponent_le_of_mu
    (hhl : HalaszMontgomeryInequalityStatement)
    (hlvz_mu : LvzMuVanishStatement)
    {σ σ₀ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1)
    (hσ₀0 : 1 / 2 ≤ σ₀) (hσ₀1 : σ₀ ≤ 1)
    (hμ_pos : 0 < zetaGrowthExponent σ₀) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤
      max (2 - 2 * σ) (2 - 2 * σ + τ - (2 * σ - 1 - σ₀) / zetaGrowthExponent σ₀) :=
  largeValueExponent_le_of_mu_upper hhl hlvz_mu hσ0 hσ1 hσ₀0 hσ₀1 hμ_pos.le le_rfl hμ_pos hτ

/-- Complete proof of blueprint Theorem `htlv` (Halász–Turán Large Values Theorem):
under `LindelofHypothesis`, `LV(σ, τ) ≤ 2 - 2 σ` for every `3 / 4 < σ ≤ 1` and `τ ≥ 0`. -/
theorem halasz_turan_large_values
    (hhl : HalaszMontgomeryInequalityStatement)
    (hlvz_mu : LvzMuVanishStatement)
    (hLH : LindelofHypothesis)
    {σ τ : ℝ} (hσ34 : 3 / 4 < σ) (hσ1 : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤ 2 - 2 * σ := by
  have hμ0 : zetaGrowthExponent (1 / 2) = 0 := hLH
  apply largeValueExponent_le_two_sub_two_mul_of_mu_lt hhl hlvz_mu
    (by linarith) hσ1 le_rfl (by norm_num) (by rw [hμ0]) hτ
  rw [hμ0, mul_zero]
  linarith

/-! ## Complete 5-piece proof of First Ivić Large Values Theorem (`ivic-lvt-82`) -/

/-- The 5-piece slope function `f(σ)` in Theorem `ivic-lvt-82`. -/
def ivicLvtSlope (σ : ℝ) : ℝ :=
  if σ ≤ 2 / 3 then 2 / (3 - 4 * σ)
  else if σ ≤ 11 / 14 then 10 / (7 - 8 * σ)
  else if σ ≤ 13 / 15 then 34 / (15 - 16 * σ)
  else if σ ≤ 57 / 62 then 98 / (31 - 32 * σ)
  else 5 / (1 - σ)

/-- The 5-piece auxiliary abscissa `θ(σ)` in the proof of Theorem `ivic-lvt-82`. -/
def ivicLvtTheta (σ : ℝ) : ℝ :=
  if σ ≤ 2 / 3 then (3 * σ - 2) / (2 * σ - 1)
  else if σ ≤ 11 / 14 then (9 * σ - 6) / (4 * σ - 1)
  else if σ ≤ 13 / 15 then (25 * σ - 16) / (8 * σ + 1)
  else if σ ≤ 57 / 62 then (65 * σ - 40) / (16 * σ + 9)
  else (12 * σ - 7) / (2 * σ + 3)

/-- The 5-piece piecewise-affine `μ` majorant `c(θ)` in the proof of Theorem `ivic-lvt-82`. -/
def ivicMuMajorant (θ : ℝ) : ℝ :=
  if θ ≤ 0 then 1 / 2 - θ
  else if θ ≤ 1 / 2 then (3 - 4 * θ) / 6
  else if θ ≤ 5 / 7 then (7 - 8 * θ) / 18
  else if θ ≤ 5 / 6 then (15 - 16 * θ) / 50
  else (1 - θ) / 5

/-- Unconditional proof that `μ(θ) ≤ c(θ)` for all `θ ≤ 1` from convexity, the functional equation,
and the van der Corput bounds `μ(1/2) ≤ 1/6`, `μ(5/7) ≤ 1/14`, `μ(5/6) ≤ 1/30`. -/
theorem zetaGrowthExponent_le_ivicMuMajorant
    (hconv : ZetaConvexityStatement)
    (hfunc : ZetaFunctionalEquationStatement)
    (hbeta : ZetaBetaConnectionStatement)
    {θ : ℝ} (hθ1 : θ ≤ 1) :
    zetaGrowthExponent θ ≤ ivicMuMajorant θ := by
  have h0 : zetaGrowthExponent 0 ≤ 1 / 2 := by
    simpa only [sub_zero] using (zetaGrowthExponent_of_nonpos hconv hfunc le_rfl).le
  have h12 : zetaGrowthExponent (1 / 2) ≤ 1 / 6 :=
    zetaGrowthExponent_half_le_hardyLittlewood_1923 hbeta
  have h57 : zetaGrowthExponent (5 / 7) ≤ 1 / 14 := by
    have h := zetaGrowthExponent_le_vanDerCorput hbeta 4 (by decide)
    norm_num at h
    exact h
  have h56 : zetaGrowthExponent (5 / 6) ≤ 1 / 30 := by
    have h := zetaGrowthExponent_le_vanDerCorput hbeta 5 (by decide)
    norm_num at h
    exact h
  have h1 : zetaGrowthExponent 1 ≤ 0 := (zetaGrowthExponent_eq_zero_of_one_le hconv le_rfl).le
  unfold ivicMuMajorant
  split_ifs with hc0 hc12 hc57 hc56
  · exact (zetaGrowthExponent_of_nonpos hconv hfunc hc0).le
  · have hgt : 0 < θ := lt_of_not_ge hc0
    have h := zetaGrowthExponent_le_affine_of_endpoints hconv (a := 0) (b := 1 / 2)
      (m := -2 / 3) (c := 1 / 2) (by norm_num)
      (by linarith) (by linarith) hgt.le hc12
    linarith
  · have hgt : 1 / 2 < θ := lt_of_not_ge hc12
    have h := zetaGrowthExponent_le_affine_of_endpoints hconv (a := 1 / 2) (b := 5 / 7)
      (m := -4 / 9) (c := 7 / 18) (by norm_num)
      (by linarith) (by linarith) hgt.le hc57
    linarith
  · have hgt : 5 / 7 < θ := lt_of_not_ge hc57
    have h := zetaGrowthExponent_le_affine_of_endpoints hconv (a := 5 / 7) (b := 5 / 6)
      (m := -8 / 25) (c := 3 / 10) (by norm_num)
      (by linarith) (by linarith) hgt.le hc56
    linarith
  · have hgt : 5 / 6 < θ := lt_of_not_ge hc56
    have h := zetaGrowthExponent_le_affine_of_endpoints hconv (a := 5 / 6) (b := 1)
      (m := -1 / 5) (c := 1 / 5) (by norm_num)
      (by linarith) (by linarith) hgt.le hθ1
    linarith

/-- Exact algebraic identity `(2 σ' - 1 - θ(σ)) / c(θ(σ)) = f(σ) (σ' - σ) + 2 - 2 σ'` together with
`θ(σ) < 1` and `0 < c(θ(σ))` across all five intervals of `σ ∈ (1 / 2, 1)`. -/
theorem ivicLvt_exact_identity {σ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) (σ' : ℝ) :
    ivicLvtTheta σ < 1 ∧
      0 < ivicMuMajorant (ivicLvtTheta σ) ∧
      (2 * σ' - 1 - ivicLvtTheta σ) / ivicMuMajorant (ivicLvtTheta σ) =
        ivicLvtSlope σ * (σ' - σ) + 2 - 2 * σ' := by
  unfold ivicLvtTheta ivicLvtSlope
  split_ifs with h23 h1114 h1315 h5762
  · have hd : 0 < 2 * σ - 1 := by linarith
    have hθ_le0 : (3 * σ - 2) / (2 * σ - 1) ≤ 0 :=
      div_nonpos_of_nonpos_of_nonneg (by linarith) hd.le
    unfold ivicMuMajorant
    rw [ite_eq_left hθ_le0]
    have hrw : 1 / 2 - (3 * σ - 2) / (2 * σ - 1) = (3 - 4 * σ) / (2 * (2 * σ - 1)) := by
      field_simp [hd.ne']
      ring
    have hc_pos : 0 < 1 / 2 - (3 * σ - 2) / (2 * σ - 1) := by
      rw [hrw]
      exact div_pos (by linarith) (by positivity)
    refine ⟨by linarith, hc_pos, ?_⟩
    have hd2 : 0 < 3 - 4 * σ := by linarith
    rw [hrw, div_div_eq_mul_div, div_eq_iff hd2.ne']
    calc
      (2 * σ' - 1 - (3 * σ - 2) / (2 * σ - 1)) * (2 * (2 * σ - 1)) =
          (2 * σ' - 1) * (2 * (2 * σ - 1)) - (3 * σ - 2) / (2 * σ - 1) * (2 * σ - 1) * 2 := by
        ring
      _ = (2 * σ' - 1) * (2 * (2 * σ - 1)) - (3 * σ - 2) * 2 := by
        rw [div_mul_cancel₀ _ hd.ne']
      _ = 2 * (σ' - σ) + (2 - 2 * σ') * (3 - 4 * σ) := by ring
      _ = 2 / (3 - 4 * σ) * (3 - 4 * σ) * (σ' - σ) + (2 - 2 * σ') * (3 - 4 * σ) := by
        rw [div_mul_cancel₀ _ hd2.ne']
      _ = (2 / (3 - 4 * σ) * (σ' - σ) + 2 - 2 * σ') * (3 - 4 * σ) := by ring
  · have hgt : 2 / 3 < σ := lt_of_not_ge h23
    have hd : 0 < 4 * σ - 1 := by linarith
    have hθ_gt0 : ¬ (9 * σ - 6) / (4 * σ - 1) ≤ 0 :=
      not_le.mpr (div_pos (by linarith) hd)
    have hθ_le12 : (9 * σ - 6) / (4 * σ - 1) ≤ 1 / 2 := by
      rw [div_le_div_iff₀ hd (by norm_num)]
      linarith
    unfold ivicMuMajorant
    rw [ite_eq_right hθ_gt0, ite_eq_left hθ_le12]
    have hrw : (3 - 4 * ((9 * σ - 6) / (4 * σ - 1))) / 6 =
        (7 - 8 * σ) / (2 * (4 * σ - 1)) := by
      field_simp [hd.ne']
      ring
    have hc_pos : 0 < (3 - 4 * ((9 * σ - 6) / (4 * σ - 1))) / 6 := by
      rw [hrw]
      exact div_pos (by linarith) (by positivity)
    refine ⟨by linarith, hc_pos, ?_⟩
    have hd2 : 0 < 7 - 8 * σ := by linarith
    rw [hrw, div_div_eq_mul_div, div_eq_iff hd2.ne']
    calc
      (2 * σ' - 1 - (9 * σ - 6) / (4 * σ - 1)) * (2 * (4 * σ - 1)) =
          (2 * σ' - 1) * (2 * (4 * σ - 1)) - (9 * σ - 6) / (4 * σ - 1) * (4 * σ - 1) * 2 := by
        ring
      _ = (2 * σ' - 1) * (2 * (4 * σ - 1)) - (9 * σ - 6) * 2 := by
        rw [div_mul_cancel₀ _ hd.ne']
      _ = 10 * (σ' - σ) + (2 - 2 * σ') * (7 - 8 * σ) := by ring
      _ = 10 / (7 - 8 * σ) * (7 - 8 * σ) * (σ' - σ) + (2 - 2 * σ') * (7 - 8 * σ) := by
        rw [div_mul_cancel₀ _ hd2.ne']
      _ = (10 / (7 - 8 * σ) * (σ' - σ) + 2 - 2 * σ') * (7 - 8 * σ) := by ring
  · have hgt : 11 / 14 < σ := lt_of_not_ge h1114
    have hd : 0 < 8 * σ + 1 := by linarith
    have hθ_gt12 : 1 / 2 < (25 * σ - 16) / (8 * σ + 1) := by
      rw [div_lt_div_iff₀ (by norm_num) hd]
      linarith
    have hθ_not0 : ¬ (25 * σ - 16) / (8 * σ + 1) ≤ 0 := by linarith
    have hθ_not12 : ¬ (25 * σ - 16) / (8 * σ + 1) ≤ 1 / 2 := not_le.mpr hθ_gt12
    have hθ_le57 : (25 * σ - 16) / (8 * σ + 1) ≤ 5 / 7 := by
      rw [div_le_div_iff₀ hd (by norm_num)]
      linarith
    unfold ivicMuMajorant
    rw [ite_eq_right hθ_not0, ite_eq_right hθ_not12, ite_eq_left hθ_le57]
    have hrw : (7 - 8 * ((25 * σ - 16) / (8 * σ + 1))) / 18 =
        (15 - 16 * σ) / (2 * (8 * σ + 1)) := by
      field_simp [hd.ne']
      ring
    have hc_pos : 0 < (7 - 8 * ((25 * σ - 16) / (8 * σ + 1))) / 18 := by
      rw [hrw]
      exact div_pos (by linarith) (by positivity)
    refine ⟨by linarith, hc_pos, ?_⟩
    have hd2 : 0 < 15 - 16 * σ := by linarith
    rw [hrw, div_div_eq_mul_div, div_eq_iff hd2.ne']
    calc
      (2 * σ' - 1 - (25 * σ - 16) / (8 * σ + 1)) * (2 * (8 * σ + 1)) =
          (2 * σ' - 1) * (2 * (8 * σ + 1)) - (25 * σ - 16) / (8 * σ + 1) * (8 * σ + 1) * 2 := by
        ring
      _ = (2 * σ' - 1) * (2 * (8 * σ + 1)) - (25 * σ - 16) * 2 := by
        rw [div_mul_cancel₀ _ hd.ne']
      _ = 34 * (σ' - σ) + (2 - 2 * σ') * (15 - 16 * σ) := by ring
      _ = 34 / (15 - 16 * σ) * (15 - 16 * σ) * (σ' - σ) + (2 - 2 * σ') * (15 - 16 * σ) := by
        rw [div_mul_cancel₀ _ hd2.ne']
      _ = (34 / (15 - 16 * σ) * (σ' - σ) + 2 - 2 * σ') * (15 - 16 * σ) := by ring
  · have hgt : 13 / 15 < σ := lt_of_not_ge h1315
    have hd : 0 < 16 * σ + 9 := by linarith
    have hθ_gt57 : 5 / 7 < (65 * σ - 40) / (16 * σ + 9) := by
      rw [div_lt_div_iff₀ (by norm_num) hd]
      linarith
    have hθ_not0 : ¬ (65 * σ - 40) / (16 * σ + 9) ≤ 0 := by linarith
    have hθ_not12 : ¬ (65 * σ - 40) / (16 * σ + 9) ≤ 1 / 2 := by linarith
    have hθ_not57 : ¬ (65 * σ - 40) / (16 * σ + 9) ≤ 5 / 7 := not_le.mpr hθ_gt57
    have hθ_le56 : (65 * σ - 40) / (16 * σ + 9) ≤ 5 / 6 := by
      rw [div_le_div_iff₀ hd (by norm_num)]
      linarith
    unfold ivicMuMajorant
    rw [ite_eq_right hθ_not0, ite_eq_right hθ_not12, ite_eq_right hθ_not57, ite_eq_left hθ_le56]
    have hrw : (15 - 16 * ((65 * σ - 40) / (16 * σ + 9))) / 50 =
        (31 - 32 * σ) / (2 * (16 * σ + 9)) := by
      field_simp [hd.ne']
      ring
    have hc_pos : 0 < (15 - 16 * ((65 * σ - 40) / (16 * σ + 9))) / 50 := by
      rw [hrw]
      exact div_pos (by linarith) (by positivity)
    refine ⟨by linarith, hc_pos, ?_⟩
    have hd2 : 0 < 31 - 32 * σ := by linarith
    rw [hrw, div_div_eq_mul_div, div_eq_iff hd2.ne']
    calc
      (2 * σ' - 1 - (65 * σ - 40) / (16 * σ + 9)) * (2 * (16 * σ + 9)) =
          (2 * σ' - 1) * (2 * (16 * σ + 9)) -
            (65 * σ - 40) / (16 * σ + 9) * (16 * σ + 9) * 2 := by
        ring
      _ = (2 * σ' - 1) * (2 * (16 * σ + 9)) - (65 * σ - 40) * 2 := by
        rw [div_mul_cancel₀ _ hd.ne']
      _ = 98 * (σ' - σ) + (2 - 2 * σ') * (31 - 32 * σ) := by ring
      _ = 98 / (31 - 32 * σ) * (31 - 32 * σ) * (σ' - σ) + (2 - 2 * σ') * (31 - 32 * σ) := by
        rw [div_mul_cancel₀ _ hd2.ne']
      _ = (98 / (31 - 32 * σ) * (σ' - σ) + 2 - 2 * σ') * (31 - 32 * σ) := by ring
  · have hgt : 57 / 62 < σ := lt_of_not_ge h5762
    have hd : 0 < 2 * σ + 3 := by linarith
    have hθ_gt56 : 5 / 6 < (12 * σ - 7) / (2 * σ + 3) := by
      rw [div_lt_div_iff₀ (by norm_num) hd]
      linarith
    have hθ_lt1 : (12 * σ - 7) / (2 * σ + 3) < 1 := by
      rw [div_lt_one hd]
      linarith
    have hθ_not0 : ¬ (12 * σ - 7) / (2 * σ + 3) ≤ 0 := by linarith
    have hθ_not12 : ¬ (12 * σ - 7) / (2 * σ + 3) ≤ 1 / 2 := by linarith
    have hθ_not57 : ¬ (12 * σ - 7) / (2 * σ + 3) ≤ 5 / 7 := by linarith
    have hθ_not56 : ¬ (12 * σ - 7) / (2 * σ + 3) ≤ 5 / 6 := not_le.mpr hθ_gt56
    unfold ivicMuMajorant
    rw [ite_eq_right hθ_not0, ite_eq_right hθ_not12, ite_eq_right hθ_not57,
      ite_eq_right hθ_not56]
    have hrw : (1 - (12 * σ - 7) / (2 * σ + 3)) / 5 = (2 * (1 - σ)) / (2 * σ + 3) := by
      field_simp [hd.ne']
      ring
    have hc_pos : 0 < (1 - (12 * σ - 7) / (2 * σ + 3)) / 5 := by linarith
    refine ⟨hθ_lt1, hc_pos, ?_⟩
    have hd2 : 1 - σ ≠ 0 := by linarith
    rw [hrw, div_div_eq_mul_div]
    field_simp [hd.ne', hd2]
    ring

/-- Extended version of `LvzMuVanishStatement` allowing any `σ₀ ≤ 1` (including `σ₀ < 1/2`, via the
functional equation for `ζ`), as invoked in the blueprint proof of Corollary `mu-lv` and Theorem
`ivic-lvt-82`. -/
def LvzMuVanishExtendedStatement : Prop :=
  ∀ σ σ₀ τ : ℝ, 0 < τ → σ₀ ≤ 1 →
    0 ≤ zetaGrowthExponent σ₀ →
    σ₀ + τ * zetaGrowthExponent σ₀ < σ →
    zetaLargeValueExponent σ τ = ⊥

/-- Complete proof of blueprint Theorem `ivic-lvt-82` (First Ivić Large Values Theorem):
for `τ ≥ 0` and `1 / 2 < σ < σ' < 1` (`2 / 3 < σ` uses `1/2 ≤ θ(σ) ≤ 1`, and `1/2 < σ ≤ 2/3` uses
`θ(σ) ≤ 0`), `LV(σ', τ) ≤ max (2 - 2 σ') (τ - f(σ) (σ' - σ))`. -/
theorem first_ivic_large_values
    (hhl : HalaszMontgomeryInequalityStatement)
    (hlvz_mu : LvzMuVanishExtendedStatement)
    (hconv : ZetaConvexityStatement)
    (hfunc : ZetaFunctionalEquationStatement)
    (hbeta : ZetaBetaConnectionStatement)
    {σ σ' τ : ℝ} (hσ0 : 1 / 2 < σ) (hσσ' : σ < σ') (hσ'1 : σ' < 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ' τ ≤ max (2 - 2 * σ') (τ - ivicLvtSlope σ * (σ' - σ)) := by
  obtain ⟨hθ_lt1, hc_pos, hident⟩ := ivicLvt_exact_identity hσ0 (hσσ'.trans hσ'1) σ'
  have hμ_le : zetaGrowthExponent (ivicLvtTheta σ) ≤ ivicMuMajorant (ivicLvtTheta σ) :=
    zetaGrowthExponent_le_ivicMuMajorant hconv hfunc hbeta hθ_lt1.le
  have hμ_nn : 0 ≤ zetaGrowthExponent (ivicLvtTheta σ) :=
    zetaGrowthExponent_nonneg hconv (ivicLvtTheta σ)
  have hsub := largeValueExponent_le_max_of_lt
    (τ₀ := (2 * σ' - 1 - ivicLvtTheta σ) / ivicMuMajorant (ivicLvtTheta σ)) hσ'1.le hτ
    (fun τ' hτ'0 hτ'lt ↦ by
      by_cases hτ'1 : τ' ≤ 1
      · exact largeValueExponent_le_two_sub_two_mul_of_le_one hσ'1.le hτ'1
      · have h1τ' : 1 ≤ τ' := le_of_not_ge hτ'1
        apply hhl.1 σ' τ' (by linarith) hσ'1.le h1τ'
        intro σ'' τ'' h1τ'' hτ''τ' hσ''lo _hσ''hi
        have h2σ'_le : 2 * σ' - 1 ≤ σ'' := (le_max_right _ _).trans hσ''lo
        have h1 : τ' * ivicMuMajorant (ivicLvtTheta σ) < 2 * σ' - 1 - ivicLvtTheta σ :=
          (lt_div_iff₀ hc_pos).mp hτ'lt
        have h2 : τ'' * zetaGrowthExponent (ivicLvtTheta σ) ≤
            τ' * ivicMuMajorant (ivicLvtTheta σ) :=
          (mul_le_mul_of_nonneg_right hτ''τ' hμ_nn).trans
            (mul_le_mul_of_nonneg_left hμ_le hτ'0)
        exact hlvz_mu σ'' (ivicLvtTheta σ) τ'' (lt_of_lt_of_le zero_lt_one h1τ'')
          hθ_lt1.le hμ_nn (by linarith))
  rw [hident] at hsub
  have hrw : τ - (ivicLvtSlope σ * (σ' - σ) + 2 - 2 * σ') + 2 - 2 * σ' =
      τ - ivicLvtSlope σ * (σ' - σ) := by ring
  rwa [hrw] at hsub

/-! ## Complete proof of Second Ivić Large Values Theorem (`ivic-lvt`) -/

/-- Complete proof of the unoptimized Second Ivić Large Values Theorem (first display of blueprint
Lemma `ivic-lvt`): for `1 / 2 ≤ σ ≤ 1` and `τ ≥ 0`,
`LV(σ, τ) ≤ max (2 - 2 σ) (max (τ + 9 - 12 σ) (3 τ + 19 * (3 - 4 σ) / 2))`, deduced from the
proved exponent pair `(2 / 7, 4 / 7)` (`isExponentPair_2_div_7_4_div_7`), `zeta-from-exp`, and
`hl-improv`. -/
theorem second_ivic_large_values_raw
    (hhl : HalaszMontgomeryInequalityStatement)
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement)
    {σ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) (_hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤
      max (2 - 2 * σ) (max (τ + 9 - 12 * σ) (3 * τ + 19 * (3 - 4 * σ) / 2)) := by
  by_cases hτ1 : τ ≤ 1
  · exact (largeValueExponent_le_two_sub_two_mul_of_le_one hσ1 hτ1).trans (le_max_left _ _)
  · have h1τ : 1 ≤ τ := le_of_not_ge hτ1
    let ρ : ℝ := largeValueExponent σ τ
    let M : ℝ := max (3 / 2 - 2 * σ + 5 / 6 * ρ + 1 / 6 * τ)
      (3 / 2 - 2 * σ + 18 / 19 * ρ + 3 / 19 * τ)
    let B : ℝ → ℝ → ℝ := fun σ' _τ' ↦
      max (τ - 6 * (σ' - 1 / 2)) (3 * τ - 19 * (σ' - 1 / 2))
    have hcap : ρ ≤ max (2 - 2 * σ) M := by
      apply hhl.2 σ τ M B hσ0 hσ1 h1τ
      intro σ' τ' h1τ' hτ'τ hσ'0 hσ'1
      have hτ'0 : 0 ≤ τ' := le_trans zero_le_one h1τ'
      have hexp := hzeta_exp (2 / 7) (4 / 7) σ' τ' isExponentPair_2_div_7_4_div_7
        (by norm_num) hσ'0 hσ'1 hτ'0
      have hB_le :
          max (τ' - 6 * (σ' - 1 / 2))
              (((2 / 7 : ℝ) + 4 / 7) / (2 / 7) * τ' -
                (2 * (1 + 2 * (2 / 7) + 2 * (4 / 7)) / (2 / 7)) * (σ' - 1 / 2)) ≤
            B σ' τ' := by
        dsimp only [B]
        refine max_le (le_trans (by linarith) (le_max_left _ _))
          (le_trans (by linarith) (le_max_right _ _))
      refine ⟨hexp.trans (EReal.coe_le_coe_iff.mpr hB_le), ?_⟩
      dsimp only [B, M]
      rcases le_total (τ - 6 * (σ' - 1 / 2)) (3 * τ - 19 * (σ' - 1 / 2)) with hbranch | hbranch
      · rw [max_eq_right hbranch]
        have hmin1 : min ρ (3 * τ - 19 * (σ' - 1 / 2)) ≤ ρ := min_le_left _ _
        have hmin2 : min ρ (3 * τ - 19 * (σ' - 1 / 2)) ≤ 3 * τ - 19 * (σ' - 1 / 2) :=
          min_le_right _ _
        refine le_trans ?_ (le_max_right _ _)
        linarith
      · rw [max_eq_left hbranch]
        have hmin1 : min ρ (τ - 6 * (σ' - 1 / 2)) ≤ ρ := min_le_left _ _
        have hmin2 : min ρ (τ - 6 * (σ' - 1 / 2)) ≤ τ - 6 * (σ' - 1 / 2) :=
          min_le_right _ _
        refine le_trans ?_ (le_max_left _ _)
        linarith
    rcases max_choice (2 - 2 * σ) M with hmax | hmax
    · rw [hmax] at hcap
      exact hcap.trans (le_max_left _ _)
    · rw [hmax] at hcap
      dsimp only [M] at hcap
      rcases max_choice (3 / 2 - 2 * σ + 5 / 6 * ρ + 1 / 6 * τ)
          (3 / 2 - 2 * σ + 18 / 19 * ρ + 3 / 19 * τ) with hm1 | hm2
      · rw [hm1] at hcap
        have hsolve : ρ ≤ τ + 9 - 12 * σ := by linarith
        exact hsolve.trans (le_trans (le_max_left _ _) (le_max_right _ _))
      · rw [hm2] at hcap
        have hsolve : ρ ≤ 3 * τ + 19 * (3 - 4 * σ) / 2 := by linarith
        exact hsolve.trans (le_trans (le_max_right _ _) (le_max_right _ _))

/-- Complete proof of the subdivision-optimized Second Ivić Large Values Theorem (second and third
displays of blueprint Lemma `ivic-lvt`): for `1 / 2 ≤ σ ≤ 1` and `τ ≥ 0`,
`LV(σ, τ) ≤ max (2 - 2 σ) (max (τ + 9 - 12 σ) (τ - (84 σ - 65) / 6))`, and in particular
`LV(σ, τ) ≤ 2 - 2 σ` whenever `τ ≤ min (10 σ - 7) (12 σ - 53 / 6)`. -/
theorem second_ivic_large_values
    (hhl : HalaszMontgomeryInequalityStatement)
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement)
    {σ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤
      max (2 - 2 * σ) (max (τ + 9 - 12 * σ) (τ - (84 * σ - 65) / 6)) := by
  let τ₀ : ℝ := min (10 * σ - 7) (12 * σ - 53 / 6)
  have hsub := largeValueExponent_le_max_of_lt (τ₀ := τ₀) hσ1 hτ
    (fun τ' hτ'0 hτ'lt ↦ by
      have h1 : τ' < 10 * σ - 7 := lt_of_lt_of_le hτ'lt (min_le_left _ _)
      have h2 : τ' < 12 * σ - 53 / 6 := lt_of_lt_of_le hτ'lt (min_le_right _ _)
      refine (second_ivic_large_values_raw hhl hzeta_exp hσ0 hσ1 hτ'0).trans ?_
      exact max_le le_rfl (max_le (by linarith) (by linarith)))
  have hrhs : τ - τ₀ + 2 - 2 * σ = max (τ + 9 - 12 * σ) (τ - (84 * σ - 65) / 6) := by
    dsimp only [τ₀]
    rcases le_total (10 * σ - 7) (12 * σ - 53 / 6) with hcmp | hcmp
    · rw [min_eq_left hcmp, max_eq_left (by linarith)]
      ring
    · rw [min_eq_right hcmp, max_eq_right (by linarith)]
      ring
  rwa [hrhs] at hsub

end Expdb

end
