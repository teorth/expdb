/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZetaMoments.ZetaMoments

/-!
# Known zeta moment bounds, de Faveri–Pandey estimates, and mixed moments

This module formalizes Sections 3 and 4 of the blueprint's Moment growth for the zeta function
chapter (`zeta-moment-chapter`):

* Auxiliary Heath-Brown twelfth-moment variant (`hb-12-aux`), Ivić's table of `M(σ, A) = 1`
  thresholds (`ivic-moment`), Trudgian–Yang's 13-piece piecewise affine bounds on `M(1/2, A)`
  (`M_bound_larger_A`), and the 2026 de Faveri–Pandey sixth and twelfth moment and large-value
  theorems (`dfp-moments`, `dfp-large-values`);
* Mixed zeta moment exponents `M(σ, A, ≥ h)` and `M(σ, A, ≤ h)` (`zetaMixedMomentGe`,
  `zetaMixedMomentLe`, Definition `mixed-moment-def`) and Lemma `mad-variant`;
* **Complete unconditional proofs** of Corollary `ivic-split` (mixed moments from any exponent pair
  `(k, ℓ)` with `k > 0`) and Corollary `ivic-6-large` (`M(1/2, 6, ≥ 11/72) ≤ 1` and
  `M(1/2, 24, ≤ 11/72) ≤ 15/4` from `(4/18, 11/18)`, plus the `(2/7, 4/7)` specialization
  `(6, 1), (19, 3), h = 2/13`);
* Bourgain's mixed-moment large-value and zero-density lemmas (`bourgain-remark-1`,
  `bourgain-remark-2`) and the Chen–Debruyne–Vindas large values theorem (`cdv-lv`).
-/

@[expose] public section

open Complex Filter MeasureTheory Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Known moment growth bounds (Section 3) -/

/-- Blueprint Theorem `hb-12-aux` (auxiliary Heath-Brown estimate): for `τ ≥ 2` and
`1 / 2 ≤ σ ≤ 1`, `LV_ζ(σ, τ) ≤ min (τ - 6 (σ - 1/2), 5 τ - 32 (σ - 1/2))`. -/
def AuxiliaryHeathBrownLvzStatement : Prop :=
  ∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 2 ≤ τ →
    zetaLargeValueExponent σ τ ≤
      ((min (τ - 6 * (σ - 1 / 2)) (5 * τ - 32 * (σ - 1 / 2)) : ℝ) : EReal)

/-- Blueprint Lemma `ivic-moment` (Ivić Theorem 8.4): piecewise rational formulas for `A(σ)` such
that `M(σ, A(σ)) = 1`, together with the special points `σ = 7/10, A = 11` and
`σ = 5/7, A = 12`. -/
def IvicMomentTableStatement : Prop :=
  (∀ σ : ℝ, 1 / 2 < σ → σ ≤ 5 / 8 → zetaMomentExponent σ (4 / (3 - 4 * σ)) = 1) ∧
  (∀ σ : ℝ, 5 / 8 < σ → σ ≤ 35 / 54 → zetaMomentExponent σ (10 / (5 - 6 * σ)) = 1) ∧
  (∀ σ : ℝ, 35 / 54 < σ → σ ≤ 41 / 60 → zetaMomentExponent σ (19 / (6 - 6 * σ)) = 1) ∧
  (∀ σ : ℝ, 41 / 60 < σ → σ ≤ 3 / 4 → zetaMomentExponent σ (2112 / (859 - 948 * σ)) = 1) ∧
  (∀ σ : ℝ, 3 / 4 ≤ σ → σ ≤ 5 / 6 → zetaMomentExponent σ (12408 / (4537 - 4890 * σ)) = 1) ∧
  (∀ σ : ℝ, 5 / 6 ≤ σ → σ ≤ 7 / 8 → zetaMomentExponent σ (4324 / (1031 - 1044 * σ)) = 1) ∧
  (∃ σ_cut ∈ Set.Ioo (9159 / 10000 : ℝ) (9160 / 10000),
    (∀ σ : ℝ, 7 / 8 ≤ σ → σ ≤ σ_cut → zetaMomentExponent σ (98 / (31 - 32 * σ)) = 1) ∧
    (∀ σ : ℝ, σ_cut ≤ σ → σ < 1 →
      zetaMomentExponent σ ((24 * σ - 9) / ((4 * σ - 1) * (1 - σ))) = 1)) ∧
  zetaMomentExponent (7 / 10) 11 = 1 ∧
  zetaMomentExponent (5 / 7) 12 = 1

/-- Exact rational data `(slope, intercept, lower, upper)` for Trudgian–Yang's piecewise affine
upper bounds on `M(1/2, A)` over `[lower, upper)`. -/
structure AffineHalfMomentBound where
  /-- Slope multiplying `A`. -/
  slope : ℚ
  /-- Constant intercept. -/
  intercept : ℚ
  /-- Lower endpoint of `A`. -/
  lower : ℚ
  /-- Upper endpoint of `A`. -/
  upper : ℚ
  deriving DecidableEq, Repr

/-- The first 12 bounded intervals in Trudgian–Yang Theorem `M_bound_larger_A`. -/
def trudgianYangHalfMomentTable : List AffineHalfMomentBound :=
  [⟨16 / 114, 35 / 114, 866 / 65, 14⟩,
   ⟨176677 / 1246476, 358428 / 1246476, 14, 122304 / 7955⟩,
   ⟨779 / 5422, 1398 / 5422, 122304 / 7955, 910020 / 58699⟩,
   ⟨4983 / 34532, 8568 / 34532, 910020 / 58699, 9604 / 593⟩,
   ⟨405277 / 2800950, 677194 / 2800950, 9604 / 593, 629068 / 35731⟩,
   ⟨40726597 / 280113282, 64268678 / 280113282, 629068 / 35731, 13789 / 709⟩,
   ⟨138 / 926, 147 / 926, 13789 / 709, 204580 / 10333⟩,
   ⟨3475 / 23168, 3236 / 23168, 204580 / 10333, 4252 / 195⟩,
   ⟨279615 / 1857036, 235928 / 1857036, 4252 / 195, 812348 / 30267⟩,
   ⟨37 / 244, 24 / 244, 812348 / 30267, 440 / 13⟩,
   ⟨31 / 196, -24 / 196, 440 / 13, 203087 / 4742⟩,
   ⟨220633 / 1385180, -235928 / 1385180, 203087 / 4742, 3516129 / 65729⟩]

/-- Blueprint Theorem `M_bound_larger_A` (Trudgian–Yang Theorems 2.1, 2.2): all 13 pieces of
`M(1/2, A)` together with the near-`12` `δ^{3/2}` bound for `0 < δ ≤ 86 / 65`. -/
def TrudgianYangHalfMomentBoundsStatement : Prop :=
  (∀ b ∈ trudgianYangHalfMomentTable, ∀ A : ℝ,
    (b.lower : ℝ) ≤ A → A < (b.upper : ℝ) →
      zetaMomentExponent (1 / 2) A ≤ (b.slope : ℝ) * A + (b.intercept : ℝ)) ∧
  (∀ A : ℝ, (3516129 / 65729 : ℝ) ≤ A →
    zetaMomentExponent (1 / 2) A ≤ 1 + 13 * (A - 6) / 84) ∧
  (∀ δ : ℝ, 0 < δ → δ ≤ 86 / 65 →
    zetaMomentExponent (1 / 2) (12 + δ) ≤
      2 + δ / 8 + 3 * Real.sqrt 510 / 7568 * δ ^ (3 / 2 : ℝ))

/-- Blueprint Theorem `dfp-moments` (de Faveri–Pandey 2026):
`M(1/2, 6) ≤ 37 / 30` and `M(1/2, 12) ≤ 889722 / 445121`, together with the equivalent `LV_ζ`
estimates via Lemma `mad`. -/
def DeFaveriPandeyMomentsStatement : Prop :=
  zetaMomentExponent (1 / 2) 6 ≤ 37 / 30 ∧
  zetaMomentExponent (1 / 2) 12 ≤ 889722 / 445121

/-- Unconditional deduction of the `LV_ζ` bounds in Theorem `dfp-moments` from
`DeFaveriPandeyMomentsStatement` and Lemma `mad`. -/
theorem deFaveriPandey_lvz_of_moments
    (hmad : ZetaMomentLvzDualityStatement)
    (hdfp : DeFaveriPandeyMomentsStatement)
    {σ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) (hτ : 2 ≤ τ) :
    zetaLargeValueExponent σ τ ≤ ((37 / 30 * τ - 6 * (σ - 1 / 2) : ℝ) : EReal) ∧
      zetaLargeValueExponent σ τ ≤ ((889722 / 445121 * τ - 12 * (σ - 1 / 2) : ℝ) : EReal) := by
  have h6 := hmad.1 (1 / 2) 6 σ τ le_rfl (by norm_num) (by norm_num) hσ0 hσ1 hτ
  have h12 := hmad.1 (1 / 2) 12 σ τ le_rfl (by norm_num) (by norm_num) hσ0 hσ1 hτ
  have hτ_nn : 0 ≤ τ := by linarith
  refine ⟨h6.trans (EReal.coe_le_coe_iff.mpr ?_), h12.trans (EReal.coe_le_coe_iff.mpr ?_)⟩
  · have hm := mul_le_mul_of_nonneg_left hdfp.1 hτ_nn
    linarith
  · have hm := mul_le_mul_of_nonneg_left hdfp.2 hτ_nn
    linarith

/-- Blueprint Theorem `dfp-large-values` (de Faveri–Pandey 2026, Theorems 1.3 and 9.1):
critical-line zeta large-value estimates on `1`-separated subsets `W ⊆ [T, 2T]` where
`‖ζ(1/2 + i t)‖ ≥ T^h`. -/
def DeFaveriPandeyZetaLargeValuesStatement : Prop :=
  (∀ h : ℝ, 7 / 60 ≤ h → h ≤ 5 / 38 →
    ∀ (T : VariableObject ℝ) (W : VariableObject (Finset ℝ)),
      (∀ i, 1 ≤ T i) → T.IsUnbounded →
      (∀ i, IsOneSeparated (W i) ∧
        ∀ t ∈ W i, t ∈ Set.Icc (T i) (2 * T i) ∧
          T i ^ h ≤ ‖riemannZeta ((1 / 2 : ℂ) + (t : ℂ) * I)‖) →
      IsPowerBounded (fun i ↦ ((W i).card : ℝ)) T ((24 - 128 * h) / 17)) ∧
  (∀ k : ℕ, 3 ≤ k →
    ∀ h : ℝ,
      (16 * (k : ℝ) ^ 2 - 22 * (k : ℝ) + 7) /
          (8 * (16 * (k : ℝ) ^ 2 - 20 * (k : ℝ) + 5)) ≤ h →
      h ≤ (4 * (k : ℝ) - 3) / (30 * (k : ℝ) - 22) →
      ∀ (T : VariableObject ℝ) (W : VariableObject (Finset ℝ)),
        (∀ i, 1 ≤ T i) → T.IsUnbounded →
        (∀ i, IsOneSeparated (W i) ∧
          ∀ t ∈ W i, t ∈ Set.Icc (T i) (2 * T i) ∧
            T i ^ h ≤ ‖riemannZeta ((1 / 2 : ℂ) + (t : ℂ) * I)‖) →
        IsPowerBounded (fun i ↦ ((W i).card : ℝ)) T
          ((32 * (k : ℝ) ^ 2 - 12 * (k : ℝ) - 10 -
              (192 * (k : ℝ) ^ 2 - 120 * (k : ℝ) - 28) * h) /
            (16 * (k : ℝ) ^ 2 + 10 * (k : ℝ) - 17)))

/-! ## Mixed moments `M(σ, A, ≥ h)` and `M(σ, A, ≤ h)` (Section 4) -/

/-- Upper-truncated moment integral
`∫_{t ∈ [0, T], ‖ζ(σ + i t)‖ ≥ T^h} ‖ζ(σ + i t)‖^A dt` (Definition `mixed-moment-def`). -/
def zetaMixedMomentGeIntegral (σ A h T : ℝ) : ℝ :=
  ∫ t in {t ∈ Set.Icc 0 T | T ^ h ≤ ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖},
    ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ A

/-- Lower-truncated moment integral
`∫_{t ∈ [0, T], ‖ζ(σ + i t)‖ < T^h} ‖ζ(σ + i t)‖^A dt` (Definition `mixed-moment-def`). -/
def zetaMixedMomentLeIntegral (σ A h T : ℝ) : ℝ :=
  ∫ t in {t ∈ Set.Icc 0 T | ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ < T ^ h},
    ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ A

/-- Admissible exponent `M` for `M(σ, A, ≥ h)` (Definition `mixed-moment-def`). -/
def IsZetaMixedMomentGeBound (σ A h M : ℝ) : Prop :=
  ∀ T : VariableObject ℝ, (∀ i, 1 ≤ T i) → T.IsUnbounded →
    IsPowerBounded (fun i ↦ zetaMixedMomentGeIntegral σ A h (T i)) T M

/-- Admissible exponent `M` for `M(σ, A, ≤ h)` (Definition `mixed-moment-def`). -/
def IsZetaMixedMomentLeBound (σ A h M : ℝ) : Prop :=
  ∀ T : VariableObject ℝ, (∀ i, 1 ≤ T i) → T.IsUnbounded →
    IsPowerBounded (fun i ↦ zetaMixedMomentLeIntegral σ A h (T i)) T M

/-- The upper-truncated mixed moment exponent `M(σ, A, ≥ h)` (Definition `mixed-moment-def`). -/
def zetaMixedMomentGe (σ A h : ℝ) : ℝ :=
  sInf {M : ℝ | IsZetaMixedMomentGeBound σ A h M}

/-- The lower-truncated mixed moment exponent `M(σ, A, ≤ h)` (Definition `mixed-moment-def`). -/
def zetaMixedMomentLe (σ A h : ℝ) : ℝ :=
  sInf {M : ℝ | IsZetaMixedMomentLeBound σ A h M}

/-- Blueprint Lemma `mad-variant`: linear bounds on `LV_ζ(σ, τ)` above/below the ray
`σ - σ₀ = h τ` yield corresponding bounds on `M(σ₀, A, ≥ h)` and `M(σ₀, A, ≤ h)`. -/
def ZetaMixedMomentFromLvzStatement : Prop :=
  (∀ σ₀ A h M : ℝ, 1 / 2 ≤ σ₀ → σ₀ ≤ 1 → 1 ≤ A → 0 ≤ h →
    (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 2 ≤ τ → h * τ ≤ σ - σ₀ →
      zetaLargeValueExponent σ τ ≤ ((M * τ - A * (σ - σ₀) : ℝ) : EReal)) →
    zetaMixedMomentGe σ₀ A h ≤ M) ∧
  (∀ σ₀ A h M : ℝ, 1 / 2 ≤ σ₀ → σ₀ ≤ 1 → 1 ≤ A → 0 ≤ h →
    (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 2 ≤ τ → σ - σ₀ ≤ h * τ →
      zetaLargeValueExponent σ τ ≤ ((M * τ - A * (σ - σ₀) : ℝ) : EReal)) →
    zetaMixedMomentLe σ₀ A h ≤ M)

/-- Complete unconditional proof of blueprint Corollary `ivic-split`: for any exponent pair
`(k, ℓ)` with `k > 0`, setting `h = ℓ / (2 + 4 ℓ - 2 k)` gives
`M(1/2, 6, ≥ h) ≤ 1` and `M(1/2, 2 (1 + 2 k + 2 ℓ) / k, ≤ h) ≤ (k + ℓ) / k`. -/
theorem ivic_mixed_moment_split
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement)
    (hmad_var : ZetaMixedMomentFromLvzStatement)
    {k l : ℝ} (hp : IsExponentPair k l) (hk : 0 < k) :
    let h : ℝ := l / (2 + 4 * l - 2 * k)
    zetaMixedMomentGe (1 / 2) 6 h ≤ 1 ∧
      zetaMixedMomentLe (1 / 2) (2 * (1 + 2 * k + 2 * l) / k) h ≤ (k + l) / k := by
  intro h
  have hk_le : k ≤ 1 / 2 := hp.k_le_half
  have hl_ge : 1 / 2 ≤ l := hp.half_le_l
  have hden_pos : 0 < 2 + 4 * l - 2 * k := by linarith
  have hl_nn : 0 ≤ l := by linarith
  have hh_nn : 0 ≤ h := div_nonneg hl_nn hden_pos.le
  have hA2_ge1 : 1 ≤ 2 * (1 + 2 * k + 2 * l) / k := by
    rw [le_div_iff₀ hk]
    linarith
  have hdiff_branches : ∀ σ τ : ℝ,
      ((k + l) / k * τ - (2 * (1 + 2 * k + 2 * l) / k) * (σ - 1 / 2)) -
          (τ - 6 * (σ - 1 / 2)) =
        ((2 + 4 * l - 2 * k) / k) * (h * τ - (σ - 1 / 2)) := by
    intro σ τ
    have hht : ((2 + 4 * l - 2 * k) / k) * (h * τ) = l / k * τ := by
      change ((2 + 4 * l - 2 * k) / k) * ((l / (2 + 4 * l - 2 * k)) * τ) = l / k * τ
      calc
        ((2 + 4 * l - 2 * k) / k) * ((l / (2 + 4 * l - 2 * k)) * τ) =
            (l / (2 + 4 * l - 2 * k) * (2 + 4 * l - 2 * k)) * (1 / k) * τ := by ring
        _ = l * (1 / k) * τ := by rw [div_mul_cancel₀ _ hden_pos.ne']
        _ = l / k * τ := by ring
    calc
      ((k + l) / k * τ - (2 * (1 + 2 * k + 2 * l) / k) * (σ - 1 / 2)) -
          (τ - 6 * (σ - 1 / 2)) =
        (k / k * τ + l / k * τ - (2 + 4 * l - 2 * k) / k * (σ - 1 / 2) -
          6 * (k / k) * (σ - 1 / 2)) - (τ - 6 * (σ - 1 / 2)) := by ring
      _ = (1 * τ + l / k * τ - (2 + 4 * l - 2 * k) / k * (σ - 1 / 2) -
          6 * 1 * (σ - 1 / 2)) - (τ - 6 * (σ - 1 / 2)) := by rw [div_self hk.ne']
      _ = l / k * τ - ((2 + 4 * l - 2 * k) / k) * (σ - 1 / 2) := by ring
      _ = ((2 + 4 * l - 2 * k) / k) * (h * τ) -
          ((2 + 4 * l - 2 * k) / k) * (σ - 1 / 2) := by rw [← hht]
      _ = ((2 + 4 * l - 2 * k) / k) * (h * τ - (σ - 1 / 2)) := by ring
  have hfactor_pos : 0 < (2 + 4 * l - 2 * k) / k := div_pos hden_pos hk
  constructor
  · apply hmad_var.1 (1 / 2) 6 h 1 le_rfl (by norm_num) (by norm_num) hh_nn
    intro σ τ hσ0 hσ1 hτ hray
    have hexp := hzeta_exp k l σ τ hp hk hσ0 hσ1 (by linarith)
    have hle :
        (k + l) / k * τ - (2 * (1 + 2 * k + 2 * l) / k) * (σ - 1 / 2) ≤
          τ - 6 * (σ - 1 / 2) := by
      have hid := hdiff_branches σ τ
      have hnonpos : ((2 + 4 * l - 2 * k) / k) * (h * τ - (σ - 1 / 2)) ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos hfactor_pos.le (by linarith)
      linarith
    rw [max_eq_left hle] at hexp
    rwa [one_mul]
  · apply hmad_var.2 (1 / 2) (2 * (1 + 2 * k + 2 * l) / k) h ((k + l) / k)
      le_rfl (by norm_num) hA2_ge1 hh_nn
    intro σ τ hσ0 hσ1 hτ hray
    have hexp := hzeta_exp k l σ τ hp hk hσ0 hσ1 (by linarith)
    have hle :
        τ - 6 * (σ - 1 / 2) ≤
          (k + l) / k * τ - (2 * (1 + 2 * k + 2 * l) / k) * (σ - 1 / 2) := by
      have hid := hdiff_branches σ τ
      have hnn : 0 ≤ ((2 + 4 * l - 2 * k) / k) * (h * τ - (σ - 1 / 2)) :=
        mul_nonneg hfactor_pos.le (by linarith)
      linarith
    rw [max_eq_right hle] at hexp
    exact hexp

/-- Complete unconditional proof of blueprint Corollary `ivic-6-large`:
`M(1/2, 6, ≥ 11/72) ≤ 1` and `M(1/2, 24, ≤ 11/72) ≤ 15/4`, obtained by substituting the proved
exponent pair `(4 / 18, 11 / 18)` (`isExponentPair_4_div_18_11_div_18`) into Corollary
`ivic-split`. -/
theorem ivic_specific_mixed_moments
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement)
    (hmad_var : ZetaMixedMomentFromLvzStatement) :
    zetaMixedMomentGe (1 / 2) 6 (11 / 72) ≤ 1 ∧
      zetaMixedMomentLe (1 / 2) 24 (11 / 72) ≤ 15 / 4 := by
  have h := ivic_mixed_moment_split hzeta_exp hmad_var
    isExponentPair_4_div_18_11_div_18 (by norm_num)
  dsimp only at h
  have hh : (11 / 18 : ℝ) / (2 + 4 * (11 / 18) - 2 * (4 / 18)) = 11 / 72 := by norm_num
  have hA : 2 * (1 + 2 * (4 / 18 : ℝ) + 2 * (11 / 18)) / (4 / 18) = 24 := by norm_num
  have hM : ((4 / 18 : ℝ) + 11 / 18) / (4 / 18) = 15 / 4 := by norm_num
  rwa [hh, hA, hM] at h

/-- Unconditional verification of the Chen–Debruyne–Vindas specialization `(6, 1), (19, 3),
h = 2 / 13` from the proved exponent pair `(2 / 7, 4 / 7)` (`isExponentPair_2_div_7_4_div_7`). -/
theorem cdv_mixed_moments_from_2_7_4_7
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement)
    (hmad_var : ZetaMixedMomentFromLvzStatement) :
    zetaMixedMomentGe (1 / 2) 6 (2 / 13) ≤ 1 ∧
      zetaMixedMomentLe (1 / 2) 19 (2 / 13) ≤ 3 := by
  have h := ivic_mixed_moment_split hzeta_exp hmad_var
    isExponentPair_2_div_7_4_div_7 (by norm_num)
  dsimp only at h
  have hh : (4 / 7 : ℝ) / (2 + 4 * (4 / 7) - 2 * (2 / 7)) = 2 / 13 := by norm_num
  have hA : 2 * (1 + 2 * (2 / 7 : ℝ) + 2 * (4 / 7)) / (2 / 7) = 19 := by norm_num
  have hM : ((2 / 7 : ℝ) + 4 / 7) / (2 / 7) = 3 := by norm_num
  rwa [hh, hA, hM] at h

/-! ## Bourgain's mixed-moment remarks and Chen–Debruyne–Vindas LVT -/

/-- Blueprint Lemma `bourgain-remark-1` (Bourgain 1995, Proposition 2): large value theorems from
`M(1/2, A, ≥ h) ≤ 1` (`A ≥ 4, h ≥ 0`). -/
def BourgainMixedMomentLvtStatement : Prop :=
  ∀ A h σ τ α : ℝ,
    4 ≤ A → 0 ≤ h → zetaMixedMomentGe (1 / 2) A h ≤ 1 →
    1 / 2 ≤ σ → σ ≤ 1 → 0 < τ → 0 ≤ α → α ≤ 1 - σ →
    τ * h / 2 + 1 / 4 < σ - 1 / 2 →
    largeValueExponent σ τ ≤
      max (α + 2 - 2 * σ) (-α + τ + A / 2 - 2 * A * (σ - 1 / 2))

/-- Blueprint Lemma `bourgain-remark-2` (Bourgain 1995, Proposition 5): zero-density estimate on
`A₀(σ)` from `M(1/2, 6, ≥ h) ≤ 1`. -/
def BourgainMixedMomentZeroDensityStatement (A₀ : ℝ → ℝ) : Prop :=
  ∀ h α σ : ℝ,
    0 ≤ h → zetaMixedMomentGe (1 / 2) 6 h ≤ 1 →
    1 / 2 ≤ α → α < σ → σ < 1 →
    A₀ σ ≤ max (4 * zetaGrowthExponent α / (σ - α))
      (max (3 / (8 * σ - 5)) (6 * h / (4 * σ - 3)))

/-- Blueprint Lemma `cdv-lv` (Chen–Debruyne–Vindas 2024, Lemma A.1): six-branch large value bound
from a pair of mixed moment estimates `M(1/2, q₀, ≥ h) ≤ A₀` and `M(1/2, q₁, ≤ h) ≤ A₁`. -/
def ChenDebruyneVindasLvtStatement : Prop :=
  ∀ σ τ q₀ A₀ q₁ A₁ h ρ α₁ α₂ : ℝ,
    1 / 2 ≤ σ → σ ≤ 1 → (30 * σ - 11) / 8 ≤ τ →
    zetaMixedMomentGe (1 / 2) q₀ h ≤ A₀ →
    zetaMixedMomentLe (1 / 2) q₁ h ≤ A₁ →
    ρ ≤ largeValueExponent σ τ →
    24 * (1 - σ) / (30 * σ - 11) * τ ≤ ρ → ρ ≤ 1 →
    0 ≤ α₁ → 0 ≤ α₂ → α₂ ≤ τ →
    ρ ≤ max
      (max (2 - 2 * σ + α₂)
        (-2 * α₁ - (A₀ - 1) * α₂ + A₀ * τ + (3 - 4 * σ) * q₀ / 2))
      (max
        (max (-2 * α₁ + (A₁ - 1) * α₂ + A₁ * τ + (3 - 4 * σ) * q₁ / 2)
          (8 * α₁ / 7 + 4 * α₂ / 7 + 16 * (1 - σ) / 7 +
            6 * (10 * σ - 9) * τ / (7 * (30 * σ - 11))))
        (max
          (16 * α₁ / 3 + 4 * (3 - 4 * σ) / 3 +
            2 * (10 * σ - 9) * τ / (30 * σ - 11))
          (5 * α₁ / 3 + α₂ / 6 + 2 * (3 - 4 * σ) / 3 +
            (1 / 3 + (10 * σ - 9) / (30 * σ - 11)) * τ)))

end Expdb

end
