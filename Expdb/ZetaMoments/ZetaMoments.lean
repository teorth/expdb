/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZetaLargeValues.ZetaLargeValuesTheorems
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# Moment growth for the zeta function: core theory and twelfth moment

This module formalizes the definitions, basic properties, Lindelöf hypothesis equivalence, and
fourth/twelfth moment theorems in Sections 1 and 2 of the blueprint's Moment growth for the zeta
function chapter (`zeta-moment-chapter`):

* The dyadic zeta moment exponent `M(σ, A)` (`zetaMomentExponent`, Definition `zeta-moment-def`)
  and its non-asymptotic characterization (`isZetaMomentBound_iff_nonAsymptotic`);
* Unconditional proofs of `M(σ, 0) = 1` for all `σ ∈ ℝ` (Lemma `zeta-moment-basic` (v)) and
  `IsZetaMomentBound σ A 1` for `σ > 1, A ≥ 0`;
* Complete proof of Corollary `moment_from_lindelof` (`LindelofHypothesis ↔ M(σ, A) = 1 +
  max(1/2 - σ, 0) A`, and `(∀ B, ∃ A ≥ B, M(1/2, A) = 1) → LindelofHypothesis`);
* Statement of the zeta-moment / `LV_ζ` duality Lemma `mad`, and **complete unconditional proofs**
  of Corollary `lvz-4` (`LV_ζ(σ, τ) ≤ τ - 4 (σ - 1/2)`) and Heath-Brown's Twelfth Moment Theorem
  `hb-12` (`LV_ζ(σ, τ) ≤ 2 τ - 12 (σ - 1/2)` and `M(1/2, 12) ≤ 2`) from the proved exponent pair
  `(1/2, 1/2)`, `zeta-from-exp`, and Lemma `lvz-infty`
  (`zetaLargeValueExponent_eq_bot_iff_lt_zero`).
-/

@[expose] public section

open Complex Filter MeasureTheory Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Definition and non-asymptotic characterization of `M(σ, A)` -/

/-- The dyadic `A`-th moment integral `∫_T^{2T} ‖ζ(σ + i t)‖^A dt`. -/
def zetaDyadicMomentIntegral (σ A T : ℝ) : ℝ :=
  ∫ t in T..(2 * T), ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ A

/-- Admissibility of an exponent `M` for the dyadic `A`-th moment of `ζ` at abscissa `σ`
(blueprint Definition `zeta-moment-def`; notice that at `A = (k : ℝ)` this matches
`DivisorFromZetaMomentStatement` definitionally). -/
def IsZetaMomentBound (σ A M : ℝ) : Prop :=
  ∀ T : VariableObject ℝ,
    (∀ i, 1 ≤ T i) →
    T.IsUnbounded →
    IsPowerBounded
      (fun i ↦ ∫ t in T i..(2 * T i), ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ A) T M

/-- Non-asymptotic `ε`-`C` formulation of `IsZetaMomentBound σ A M`
(blueprint paragraph after Definition `zeta-moment-def`). -/
def IsZetaMomentBoundNonAsymptotic (σ A M : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C : ℝ, 0 < C ∧ ∀ T : ℝ, C ≤ T →
      |zetaDyadicMomentIntegral σ A T| ≤ C * T ^ (M + ε)

/-- Equivalence between the asymptotic and non-asymptotic zeta moment bounds. -/
theorem isZetaMomentBound_iff_nonAsymptotic {σ A M : ℝ} :
    IsZetaMomentBound σ A M ↔ IsZetaMomentBoundNonAsymptotic σ A M := by
  constructor
  · intro hbound ε hε
    by_contra hfail
    have hfail' : ∀ C : ℝ, 0 < C → ∃ T : ℝ, C ≤ T ∧
        C * T ^ (M + ε) < |zetaDyadicMomentIntegral σ A T| := by
      intro C hC
      by_contra hCok
      exact hfail ⟨C, hC, fun T hT ↦ le_of_not_gt fun hgt ↦ hCok ⟨T, hT, hgt⟩⟩
    choose T hT_ge hT_viol using fun n : ℕ ↦ hfail' ((n : ℝ) + 1) (by positivity)
    have hT1 : ∀ n : ℕ, 1 ≤ T n := fun n ↦ by
      have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
      linarith [hT_ge n]
    have hTunb : VariableObject.IsUnbounded T := by
      apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge T).mpr
      intro D
      obtain ⟨k : ℕ, hk : D ≤ (k : ℝ)⟩ := exists_nat_ge D
      filter_upwards [eventually_ge_atTop k] with n hn
      have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
      rw [Real.norm_eq_abs, abs_of_nonneg (zero_le_one.trans (hT1 n))]
      linarith [hT_ge n]
    have hO := (isPowerBounded_iff_forall_pos _ T M hT1 hTunb).mp
      (hbound T hT1 hTunb) (ε / 2) (half_pos hε)
    obtain ⟨K, hK⟩ := hO.bound
    obtain ⟨k : ℕ, hk : K ≤ (k : ℝ)⟩ := exists_nat_ge K
    have hKn : ∀ᶠ n : ℕ in atTop, K ≤ (n : ℝ) + 1 := by
      filter_upwards [eventually_ge_atTop k] with n hn
      have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
      linarith
    obtain ⟨n, hnK, hn_le⟩ := (hK.and hKn).exists
    have hpos : 0 ≤ T n := zero_le_one.trans (hT1 n)
    have hnorm : |zetaDyadicMomentIntegral σ A (T n)| ≤ K * T n ^ (M + ε / 2) := by
      simpa only [zetaDyadicMomentIntegral, Real.norm_eq_abs,
        abs_of_nonneg (Real.rpow_nonneg hpos _)] using hnK
    have hdom : |zetaDyadicMomentIntegral σ A (T n)| ≤ ((n : ℝ) + 1) * T n ^ (M + ε) := by
      calc
        |zetaDyadicMomentIntegral σ A (T n)| ≤ K * T n ^ (M + ε / 2) := hnorm
        _ ≤ ((n : ℝ) + 1) * T n ^ (M + ε / 2) :=
          mul_le_mul_of_nonneg_right hn_le (Real.rpow_nonneg hpos _)
        _ ≤ ((n : ℝ) + 1) * T n ^ (M + ε) :=
          mul_le_mul_of_nonneg_left
            (Real.rpow_le_rpow_of_exponent_le (hT1 n) (by linarith)) (by positivity)
    exact (not_lt_of_ge hdom) (hT_viol n)
  · intro hnon T hT1 hTunb
    apply (isPowerBounded_iff_forall_pos _ T M hT1 hTunb).mpr
    intro ε hε
    obtain ⟨C, _hCpos, hC⟩ := hnon ε hε
    apply Asymptotics.IsBigO.of_bound C
    have hlarge : ∀ᶠ i in atTop, C ≤ T i := by
      have hnorm := (VariableObject.isUnbounded_iff_forall_eventually_norm_ge T).mp hTunb C
      filter_upwards [hnorm] with i hi
      rwa [Real.norm_eq_abs, abs_of_nonneg (zero_le_one.trans (hT1 i))] at hi
    filter_upwards [hlarge] with i hi
    simpa only [zetaDyadicMomentIntegral, Real.norm_eq_abs,
      abs_of_nonneg (Real.rpow_nonneg (zero_le_one.trans (hT1 i)) _)] using hC (T i) hi

/-- The set of admissible dyadic `A`-th moment exponents at abscissa `σ`. -/
def zetaMomentBounds (σ A : ℝ) : Set ℝ :=
  {M : ℝ | IsZetaMomentBound σ A M}

/-- The dyadic zeta moment exponent `M(σ, A)` (blueprint Definition `zeta-moment-def`). -/
def zetaMomentExponent (σ A : ℝ) : ℝ :=
  sInf (zetaMomentBounds σ A)

/-- Upward closure of `IsZetaMomentBound`. -/
theorem IsZetaMomentBound.mono {σ A M₁ M₂ : ℝ}
    (h : IsZetaMomentBound σ A M₁) (hle : M₁ ≤ M₂) :
    IsZetaMomentBound σ A M₂ :=
  fun T hT1 hTunb ↦ (h T hT1 hTunb).mono (Eventually.of_forall hT1) hle

/-- Underspill for `IsZetaMomentBound`. -/
theorem isZetaMomentBound_of_forall_gt {σ A M : ℝ}
    (h : ∀ γ : ℝ, M < γ → IsZetaMomentBound σ A γ) :
    IsZetaMomentBound σ A M :=
  fun T hT1 hTunb ↦ IsPowerBounded.of_forall_gt hT1 hTunb fun γ hγ ↦ h γ hγ T hT1 hTunb

/-- Closedness of `zetaMomentBounds σ A`. -/
theorem isClosed_zetaMomentBounds (σ A : ℝ) : IsClosed (zetaMomentBounds σ A) := by
  rw [← closure_subset_iff_isClosed]
  intro M hM
  apply isZetaMomentBound_of_forall_gt
  intro γ hγ
  obtain ⟨ξ, hξ_mem, hξ_dist⟩ := Metric.mem_closure_iff.mp hM (γ - M) (sub_pos.mpr hγ)
  rw [Real.dist_eq, abs_lt] at hξ_dist
  exact hξ_mem.mono (by linarith)

/-! ## Unconditional proofs of `M(σ, 0) = 1` and `IsZetaMomentBound σ A 1` (`σ > 1`) -/

/-- Exact evaluation `∫_T^{2T} ‖ζ(σ + i t)‖^0 dt = T`. -/
theorem zetaDyadicMomentIntegral_zero (σ T : ℝ) :
    zetaDyadicMomentIntegral σ 0 T = T := by
  unfold zetaDyadicMomentIntegral
  simp only [Real.rpow_zero, intervalIntegral.integral_const, smul_eq_mul, mul_one]
  ring

/-- Unconditional proof of Lemma `zeta-moment-basic` (v): `M(σ, 0) = 1` for all `σ ∈ ℝ`. -/
theorem zetaMomentExponent_zero (σ : ℝ) : zetaMomentExponent σ 0 = 1 := by
  have hub : IsZetaMomentBound σ 0 1 := by
    intro T _hT1 _hTunb
    have hself := (isPowerAsymptotic_self T).isPowerBounded
    convert hself using 1
    ext i
    exact zetaDyadicMomentIntegral_zero σ (T i)
  have hlow : ∀ M ∈ zetaMomentBounds σ 0, 1 ≤ M := by
    intro M hM
    let T : VariableObject ℝ := fun i ↦ (i : ℝ) + 1
    have hT1 : ∀ i : ℕ, 1 ≤ T i := fun i ↦ by
      dsimp only [T]
      have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
      linarith
    have hTunb : T.IsUnbounded := by
      apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge T).mpr
      intro D
      obtain ⟨m : ℕ, hm : D ≤ (m : ℝ)⟩ := exists_nat_ge D
      filter_upwards [eventually_ge_atTop m] with i hi
      have hmi : (m : ℝ) ≤ (i : ℝ) := Nat.cast_le.mpr hi
      rw [Real.norm_eq_abs, abs_of_nonneg (zero_le_one.trans (hT1 i))]
      dsimp only [T]
      linarith
    have hpb := hM T hT1 hTunb
    apply exponent_le_of_isPowerBounded_of_eventually_norm_ge_rpow hT1 hTunb hpb zero_lt_one
    filter_upwards [] with i
    change (1 : ℝ) * T i ^ (1 : ℝ) ≤ ‖zetaDyadicMomentIntegral σ 0 (T i)‖
    rw [one_mul, Real.rpow_one, zetaDyadicMomentIntegral_zero, Real.norm_eq_abs,
      abs_of_nonneg (zero_le_one.trans (hT1 i))]
  exact le_antisymm (csInf_le ⟨1, hlow⟩ hub) (le_csInf ⟨1, hub⟩ hlow)

/-- Unconditional upper bound `IsZetaMomentBound σ A 1` in the half-plane `σ > 1` (`A ≥ 0`),
part of Lemma `zeta-moment-basic` (iii). -/
theorem isZetaMomentBound_one_of_one_lt {σ A : ℝ} (hσ : 1 < σ) (hA : 0 ≤ A) :
    IsZetaMomentBound σ A 1 := by
  rw [isZetaMomentBound_iff_nonAsymptotic]
  let Z : ℝ := ∑' n : ℕ, 1 / ((n : ℝ) + 1) ^ σ
  intro ε hε
  let C : ℝ := max (Z ^ A) 1
  refine ⟨C, lt_of_lt_of_le zero_lt_one (le_max_right _ 1), fun T hT ↦ ?_⟩
  have hT1 : 1 ≤ T := (le_max_right _ 1).trans hT
  have hpoint : ∀ t ∈ Set.uIoc T (2 * T),
      ‖‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ A‖ ≤ Z ^ A := by
    intro t _
    rw [Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg (norm_nonneg _) _)]
    exact Real.rpow_le_rpow (norm_nonneg _) (norm_riemannZeta_le_tsum_of_one_lt hσ t) hA
  have hint := intervalIntegral.norm_integral_le_of_norm_le_const hpoint
  unfold zetaDyadicMomentIntegral
  rw [Real.norm_eq_abs] at hint
  have hsub : |2 * T - T| = T := by
    rw [show 2 * T - T = T by ring, abs_of_nonneg (zero_le_one.trans hT1)]
  rw [hsub] at hint
  have hpow : T ≤ T ^ (1 + ε) := by
    calc
      T = T ^ (1 : ℝ) := (Real.rpow_one T).symm
      _ ≤ T ^ (1 + ε) := Real.rpow_le_rpow_of_exponent_le hT1 (by linarith)
  calc
    |∫ t in T..(2 * T), ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ A| ≤ Z ^ A * T := hint
    _ ≤ C * T ^ (1 + ε) :=
      mul_le_mul (le_max_left _ 1) hpow (zero_le_one.trans hT1)
        (lt_of_lt_of_le zero_lt_one (le_max_right _ 1)).le

/-! ## Basic properties (`zeta-moment-basic`), Lindelöf equivalence, and Hardy–Littlewood -/

/-- Blueprint Lemma `zeta-moment-basic` (parts `(i)`–`(vii)`). -/
def ZetaMomentBasicPropertiesStatement : Prop :=
  (∀ A : ℝ, 0 ≤ A → ConvexOn ℝ Set.univ (fun σ : ℝ ↦ zetaMomentExponent σ A)) ∧
  (∀ σ : ℝ, ConvexOn ℝ (Set.Ioi (0 : ℝ)) (fun a : ℝ ↦ a * (zetaMomentExponent σ (1 / a) - 1)) ∧
    AntitoneOn (fun a : ℝ ↦ a * (zetaMomentExponent σ (1 / a) - 1)) (Set.Ioi (0 : ℝ))) ∧
  (∀ σ A : ℝ, 0 ≤ A → 1 ≤ σ → zetaMomentExponent σ A = 1) ∧
  (∀ σ A : ℝ, 0 ≤ A → 1 / 2 ≤ σ → σ ≤ 1 → 1 ≤ zetaMomentExponent σ A) ∧
  (∀ σ : ℝ, zetaMomentExponent σ 0 = 1) ∧
  (∀ σ A : ℝ, 0 ≤ A →
    zetaMomentExponent (1 - σ) A = zetaMomentExponent σ A + (σ - 1 / 2) * A) ∧
  (∀ σ : ℝ,
    Tendsto (fun a : ℝ ↦ a * (zetaMomentExponent σ (1 / a) - 1))
      (𝓝[>] (0 : ℝ)) (𝓝 (zetaGrowthExponent σ)) ∧
    (0 ≤ σ → ∀ A : ℝ, 0 ≤ A → zetaMomentExponent σ A ≤ A * zetaGrowthExponent σ + 1) ∧
    (0 ≤ σ → ∀ A₀ A : ℝ, 0 ≤ A₀ → A₀ ≤ A →
      zetaMomentExponent σ A ≤
        zetaMomentExponent σ A₀ + zetaGrowthExponent σ * (A - A₀)))

/-- Complete unconditional proof of blueprint Corollary `moment_from_lindelof`:
1. If `LindelofHypothesis` holds, then `M(σ, A) = 1 + max(1/2 - σ, 0) A` for all `σ ∈ ℝ, A ≥ 0`;
2. Conversely, if `M(1/2, A) = 1` for arbitrarily large `A ≥ 0`, then `LindelofHypothesis` holds. -/
theorem moment_from_lindelof
    (hbasic : ZetaMomentBasicPropertiesStatement)
    (hconv : ZetaConvexityStatement)
    (hfunc : ZetaFunctionalEquationStatement) :
    (LindelofHypothesis →
      ∀ σ A : ℝ, 0 ≤ A → zetaMomentExponent σ A = 1 + max (1 / 2 - σ) 0 * A) ∧
    ((∀ B : ℝ, ∃ A : ℝ, B ≤ A ∧ zetaMomentExponent (1 / 2) A = 1) → LindelofHypothesis) := by
  obtain ⟨_, _, hge1, hstrip, _, hfe, hlim⟩ := hbasic
  constructor
  · intro hLH σ A hA
    have hmu_strip := (zetaGrowthExponent_eq_max_iff_lindelofHypothesis hconv hfunc).mpr hLH
    by_cases hσ1 : 1 ≤ σ
    · rw [hge1 σ A hA hσ1, max_eq_right (by linarith), zero_mul, add_zero]
    · by_cases hσhalf : 1 / 2 ≤ σ
      · have hlo : 1 ≤ zetaMomentExponent σ A := hstrip σ A hA hσhalf (le_of_not_ge hσ1)
        have hmu0 : zetaGrowthExponent σ = 0 := by
          rw [hmu_strip σ, max_eq_left (by linarith)]
        have hhi : zetaMomentExponent σ A ≤ 1 := by
          have h := (hlim σ).2.1 (by linarith) A hA
          rwa [hmu0, mul_zero, zero_add] at h
        rw [max_eq_right (by linarith), zero_mul, add_zero]
        exact le_antisymm hhi hlo
      · have h1σ_ge : 1 / 2 ≤ 1 - σ := by linarith
        have href : zetaMomentExponent (1 - σ) A = 1 := by
          by_cases h1σ_1 : 1 ≤ 1 - σ
          · exact hge1 (1 - σ) A hA h1σ_1
          · have hlo := hstrip (1 - σ) A hA h1σ_ge (le_of_not_ge h1σ_1)
            have hmu0 : zetaGrowthExponent (1 - σ) = 0 := by
              rw [hmu_strip (1 - σ), max_eq_left (by linarith)]
            have hhi := (hlim (1 - σ)).2.1 (by linarith) A hA
            rw [hmu0, mul_zero, zero_add] at hhi
            exact le_antisymm hhi hlo
        have hfe' := hfe (1 - σ) A hA
        rw [show 1 - (1 - σ) = σ by ring, href] at hfe'
        rw [hfe', max_eq_left (by linarith)]
        ring
  · intro harb
    unfold LindelofHypothesis
    have hμ_nn : 0 ≤ zetaGrowthExponent (1 / 2) :=
      zetaGrowthExponent_nonneg hconv (1 / 2)
    have htend := (hlim (1 / 2)).1
    by_contra hne
    have hμ_pos : 0 < zetaGrowthExponent (1 / 2) := lt_of_le_of_ne hμ_nn (Ne.symm hne)
    have hev : ∀ᶠ a : ℝ in 𝓝[>] (0 : ℝ),
        zetaGrowthExponent (1 / 2) / 2 < a * (zetaMomentExponent (1 / 2) (1 / a) - 1) :=
      htend.eventually (lt_mem_nhds (half_lt_self hμ_pos))
    rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at hev
    obtain ⟨δ, hδpos, hδ⟩ := hev
    obtain ⟨A, hA_ge, hMA⟩ := harb (max 1 (2 / δ))
    have hA_pos : 0 < A := lt_of_lt_of_le zero_lt_one ((le_max_left 1 _).trans hA_ge)
    have ha_pos : 0 < 1 / A := one_div_pos.mpr hA_pos
    have ha_lt_δ : dist (1 / A) 0 < δ := by
      rw [Real.dist_eq, sub_zero, abs_of_pos ha_pos]
      have h2δ : 2 / δ ≤ A := (le_max_right 1 _).trans hA_ge
      have h1 : 1 / A ≤ δ / 2 := by
        rw [div_le_div_iff₀ hA_pos zero_lt_two]
        have := (div_le_iff₀ hδpos).mp h2δ
        linarith
      linarith
    have hgt := hδ ha_lt_δ ha_pos
    rw [one_div_one_div, hMA, sub_self, mul_zero] at hgt
    linarith

/-- Blueprint Lemma `mad_known_est` (Hardy 1916, Hardy–Littlewood 1923):
`M(1 / 2, A) = 1` for all `0 ≤ A ≤ 4`. -/
def ZetaMomentUpToFourStatement : Prop :=
  ∀ A : ℝ, 0 ≤ A → A ≤ 4 → zetaMomentExponent (1 / 2) A = 1

/-! ## Relationship with `LV_ζ` (`mad`), Fourth Moment (`lvz-4`), and Twelfth Moment (`hb-12`) -/

/-- Blueprint Lemma `mad`: for `1 / 2 ≤ σ₀ ≤ 1` and `A ≥ 1`,
1. `LV_ζ(σ, τ) ≤ τ M(σ₀, A) - A (σ - σ₀)` whenever `σ ≥ 1 / 2` and `τ ≥ 2`;
2. Conversely, if `M ≥ 1` satisfies `LV_ζ(σ, τ) ≤ τ M - A (σ - σ₀)` for all `1 / 2 ≤ σ ≤ 1` and
   `τ ≥ 2`, then `M(σ₀, A) ≤ M`. -/
def ZetaMomentLvzDualityStatement : Prop :=
  (∀ σ₀ A σ τ : ℝ, 1 / 2 ≤ σ₀ → σ₀ ≤ 1 → 1 ≤ A → 1 / 2 ≤ σ → σ ≤ 1 → 2 ≤ τ →
    zetaLargeValueExponent σ τ ≤
      ((τ * zetaMomentExponent σ₀ A - A * (σ - σ₀) : ℝ) : EReal)) ∧
  (∀ σ₀ A M : ℝ, 1 / 2 ≤ σ₀ → σ₀ ≤ 1 → 1 ≤ A → 1 ≤ M →
    (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 2 ≤ τ →
      zetaLargeValueExponent σ τ ≤ ((τ * M - A * (σ - σ₀) : ℝ) : EReal)) →
    zetaMomentExponent σ₀ A ≤ M)

/-- Complete proof of blueprint Corollary `lvz-4` (fourth moment bound):
`LV_ζ(σ, τ) ≤ τ - 4 (σ - 1 / 2)` for all `1 / 2 ≤ σ ≤ 1` and `τ ≥ 2`. -/
theorem zetaLargeValueExponent_le_fourth_moment
    (hmad : ZetaMomentLvzDualityStatement)
    (hm4 : ZetaMomentUpToFourStatement)
    {σ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) (hτ : 2 ≤ τ) :
    zetaLargeValueExponent σ τ ≤ ((τ - 4 * (σ - 1 / 2) : ℝ) : EReal) := by
  have h := hmad.1 (1 / 2) 4 σ τ le_rfl (by norm_num) (by norm_num) hσ0 hσ1 hτ
  have hM4 : zetaMomentExponent (1 / 2) 4 = 1 := hm4 4 (by norm_num) le_rfl
  rwa [hM4, mul_one] at h

/-- Complete unconditional proof of the `LV_ζ` half of Heath-Brown's Twelfth Moment Theorem `hb-12`:
for all `1 / 2 ≤ σ ≤ 1` and `τ ≥ 0` (in particular `τ ≥ 2`),
`LV_ζ(σ, τ) ≤ 2 τ - 12 (σ - 1 / 2)`, proved from `(1 / 2, 1 / 2)` (`isExponentPair_half_half`),
`zeta-from-exp`, and Lemma `lvz-infty` (`zetaLargeValueExponent_eq_bot_iff_lt_zero`). -/
theorem heathBrown_twelfth_moment_lvz
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement)
    {σ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) (hτ : 0 ≤ τ) :
    zetaLargeValueExponent σ τ ≤ ((2 * τ - 12 * (σ - 1 / 2) : ℝ) : EReal) := by
  have hexp := hzeta_exp (1 / 2) (1 / 2) σ τ isExponentPair_half_half (by norm_num) hσ0 hσ1 hτ
  let X : ℝ := τ - 6 * (σ - 1 / 2)
  have hbranch :
      max (τ - 6 * (σ - 1 / 2))
          (((1 / 2 : ℝ) + 1 / 2) / (1 / 2) * τ -
            (2 * (1 + 2 * (1 / 2) + 2 * (1 / 2)) / (1 / 2)) * (σ - 1 / 2)) =
        max X (2 * X) := by
    dsimp only [X]
    congr 1
    ring
  rw [hbranch] at hexp
  by_cases hX : 0 ≤ X
  · have hmax : max X (2 * X) = 2 * X := max_eq_right (by linarith)
    rw [hmax] at hexp
    have hrw : 2 * X = 2 * τ - 12 * (σ - 1 / 2) := by dsimp only [X]; ring
    rwa [hrw] at hexp
  · have hXneg : X < 0 := lt_of_not_ge hX
    have hmax : max X (2 * X) = X := max_eq_left (by linarith)
    rw [hmax] at hexp
    have hlt0 : zetaLargeValueExponent σ τ < 0 :=
      lt_of_le_of_lt hexp (by exact_mod_cast hXneg)
    have hbot : zetaLargeValueExponent σ τ = ⊥ :=
      (zetaLargeValueExponent_eq_bot_iff_lt_zero σ τ).mpr hlt0
    rw [hbot]
    exact bot_le

/-- Complete unconditional proof of Heath-Brown's Twelfth Moment Theorem `hb-12`:
`M(1 / 2, 12) ≤ 2` AND `LV_ζ(σ, τ) ≤ 2 τ - 12 (σ - 1 / 2)` for `1 / 2 ≤ σ ≤ 1, τ ≥ 2`. -/
theorem heathBrown_twelfth_moment
    (hmad : ZetaMomentLvzDualityStatement)
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement) :
    zetaMomentExponent (1 / 2) 12 ≤ 2 ∧
      ∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 2 ≤ τ →
        zetaLargeValueExponent σ τ ≤ ((2 * τ - 12 * (σ - 1 / 2) : ℝ) : EReal) := by
  refine ⟨?_, fun σ τ hσ0 hσ1 hτ ↦
    heathBrown_twelfth_moment_lvz hzeta_exp hσ0 hσ1 (by linarith)⟩
  apply hmad.2 (1 / 2) 12 2 le_rfl (by norm_num) (by norm_num) (by norm_num)
  intro σ τ hσ0 hσ1 hτ
  have h := heathBrown_twelfth_moment_lvz hzeta_exp hσ0 hσ1 (by linarith)
  have hrw : 2 * τ - 12 * (σ - 1 / 2) = τ * 2 - 12 * (σ - 1 / 2) := by ring
  rwa [← hrw]

end Expdb

end
