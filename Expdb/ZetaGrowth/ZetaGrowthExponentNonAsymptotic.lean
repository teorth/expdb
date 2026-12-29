/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZetaGrowth.ZetaGrowthExponent

/-!
# Non-asymptotic and logarithmic characterizations of `μ(σ)`

This module establishes the equivalence between the asymptotic `VariableObject` definition
`IsZetaGrowthBound σ μ`, the non-asymptotic `ε`-`C` formulation
`IsZetaGrowthBoundNonAsymptotic σ μ`,
and the logarithmic ratio upper bound `log ‖ζ(σ + i t)‖ / log |t| ≤ μ + ε` from the paragraph
following Definition `zeta-grow-def` in the blueprint.
-/

@[expose] public section

open Complex Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-- Non-asymptotic formulation of `|\zeta(\sigma + i t)| \ll |t|^{\mu + o(1)}`
(blueprint paragraph after Definition `zeta-grow-def`). -/
def IsZetaGrowthBoundNonAsymptotic (σ μ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C : ℝ, 0 < C ∧
      ∀ t : ℝ, C ≤ |t| →
        ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ C * |t| ^ (μ + ε)

/-- Every asymptotic zeta growth bound yields the non-asymptotic `ε`-`C` bound. -/
theorem nonAsymptotic_of_isZetaGrowthBound {σ μ : ℝ}
    (hbound : IsZetaGrowthBound σ μ) :
    IsZetaGrowthBoundNonAsymptotic σ μ := by
  intro ε hε
  by_contra hfail
  have hfail' : ∀ C : ℝ, 0 < C → ∃ t : ℝ, C ≤ |t| ∧
      C * |t| ^ (μ + ε) < ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := by
    intro C hC
    by_contra hCok
    apply hfail
    refine ⟨C, hC, fun t ht ↦ le_of_not_gt fun hgt ↦ hCok ⟨t, ht, hgt⟩⟩
  choose t ht_abs ht_viol using fun n : ℕ ↦
    hfail' ((n : ℝ) + 1) (by positivity)
  have ht1 : ∀ n : ℕ, 1 ≤ |t n| := fun n ↦ by
    have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    linarith [ht_abs n]
  have htunb : VariableObject.IsUnbounded t := by
    apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge t).mpr
    intro D
    obtain ⟨k : ℕ, hk : D ≤ (k : ℝ)⟩ := exists_nat_ge D
    filter_upwards [eventually_ge_atTop k] with n hn
    rw [Real.norm_eq_abs]
    have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
    linarith [ht_abs n]
  have habs_unb : VariableObject.IsUnbounded (fun n ↦ |t n|) := by
    rw [VariableObject.IsUnbounded] at htunb ⊢
    simpa only [Real.norm_eq_abs, abs_abs] using htunb
  have hO := (isPowerBounded_iff_forall_pos
    (fun n ↦ riemannZeta ((σ : ℂ) + (t n : ℂ) * I)) (fun n ↦ |t n|) μ
    ht1 habs_unb).mp (hbound t ht1 htunb) (ε / 2) (half_pos hε)
  obtain ⟨K, hK⟩ := hO.bound
  obtain ⟨k : ℕ, hk : K ≤ (k : ℝ)⟩ := exists_nat_ge K
  have hKn : ∀ᶠ n : ℕ in atTop, K ≤ (n : ℝ) + 1 := by
    filter_upwards [eventually_ge_atTop k] with n hn
    have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
    linarith
  obtain ⟨n, hnK, hn_le⟩ := (hK.and hKn).exists
  have hnorm :
      ‖riemannZeta ((σ : ℂ) + (t n : ℂ) * I)‖ ≤ K * |t n| ^ (μ + ε / 2) := by
    simpa only [Real.norm_eq_abs,
      abs_of_nonneg (Real.rpow_nonneg (abs_nonneg _) _)] using hnK
  have hdom :
      ‖riemannZeta ((σ : ℂ) + (t n : ℂ) * I)‖ ≤ ((n : ℝ) + 1) * |t n| ^ (μ + ε) := by
    calc
      ‖riemannZeta ((σ : ℂ) + (t n : ℂ) * I)‖ ≤ K * |t n| ^ (μ + ε / 2) := hnorm
      _ ≤ ((n : ℝ) + 1) * |t n| ^ (μ + ε / 2) :=
          mul_le_mul_of_nonneg_right hn_le (Real.rpow_nonneg (abs_nonneg _) _)
      _ ≤ ((n : ℝ) + 1) * |t n| ^ (μ + ε) :=
          mul_le_mul_of_nonneg_left
            (Real.rpow_le_rpow_of_exponent_le (ht1 n) (by linarith)) (by positivity)
  exact (not_lt_of_ge hdom) (ht_viol n)

/-- Every non-asymptotic `ε`-`C` zeta growth bound yields the asymptotic `VariableObject` bound. -/
theorem isZetaGrowthBound_of_nonAsymptotic {σ μ : ℝ}
    (hnon : IsZetaGrowthBoundNonAsymptotic σ μ) :
    IsZetaGrowthBound σ μ := by
  intro t ht1 htunb
  have habs_unb : VariableObject.IsUnbounded (fun i ↦ |t i|) := by
    rw [VariableObject.IsUnbounded] at htunb ⊢
    simpa only [Real.norm_eq_abs, abs_abs] using htunb
  apply (isPowerBounded_iff_forall_pos _ (fun i ↦ |t i|) μ ht1 habs_unb).mpr
  intro ε hε
  obtain ⟨C, hCpos, hC⟩ := hnon ε hε
  apply Asymptotics.IsBigO.of_bound C
  have hlarge : ∀ᶠ i in atTop, C ≤ |t i| := by
    simpa only [Real.norm_eq_abs] using
      (VariableObject.isUnbounded_iff_forall_eventually_norm_ge t).mp htunb C
  filter_upwards [hlarge] with i hi
  rw [Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg (abs_nonneg _) _)]
  exact hC (t i) hi

/-- Equivalence between the asymptotic and non-asymptotic definitions of zeta growth bounds. -/
theorem isZetaGrowthBound_iff_nonAsymptotic {σ μ : ℝ} :
    IsZetaGrowthBound σ μ ↔ IsZetaGrowthBoundNonAsymptotic σ μ :=
  ⟨nonAsymptotic_of_isZetaGrowthBound, isZetaGrowthBound_of_nonAsymptotic⟩

/-- Characterization of `IsZetaGrowthBoundNonAsymptotic σ μ` (for `0 ≤ μ`) in terms of the
logarithmic ratio `log ‖ζ(σ + i t)‖ / log |t|` as `|t| → ∞`
(blueprint equation `μ(σ) = limsup_{|t| → ∞} log |ζ(σ + i t)| / log |t|`). -/
theorem isZetaGrowthBoundNonAsymptotic_iff_log_div_log {σ μ : ℝ} (hμ : 0 ≤ μ) :
    IsZetaGrowthBoundNonAsymptotic σ μ ↔
      ∀ ε : ℝ, 0 < ε →
        ∃ T₀ : ℝ, 2 ≤ T₀ ∧
          ∀ t : ℝ, T₀ ≤ |t| →
            Real.log ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ / Real.log |t| ≤ μ + ε := by
  constructor
  · intro h ε hε
    obtain ⟨C, hCpos, hC⟩ := h (ε / 2) (half_pos hε)
    let T₀ : ℝ := max (max C 2) (Real.exp (2 * |Real.log C| / ε))
    refine ⟨T₀, le_trans (le_max_right C 2) (le_max_left _ _), ?_⟩
    intro t ht
    have htC : C ≤ |t| := le_trans (le_trans (le_max_left C 2) (le_max_left _ _)) ht
    have ht2 : 2 ≤ |t| := le_trans (le_trans (le_max_right C 2) (le_max_left _ _)) ht
    have htexp : Real.exp (2 * |Real.log C| / ε) ≤ |t| := le_trans (le_max_right _ _) ht
    have hlogt_pos : 0 < Real.log |t| := Real.log_pos (by linarith)
    by_cases hle1 : ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ 1
    · have hlog_nonpos : Real.log ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ 0 := by
        rcases eq_or_lt_of_le (norm_nonneg (riemannZeta ((σ : ℂ) + (t : ℂ) * I))) with h0 | hpos
        · rw [← h0, Real.log_zero]
        · exact Real.log_nonpos hpos.le hle1
      exact le_trans (div_nonpos_of_nonpos_of_nonneg hlog_nonpos hlogt_pos.le) (by linarith)
    · have hle1' : 1 < ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := lt_of_not_ge hle1
      have hz_pos : 0 < ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := lt_trans zero_lt_one hle1'
      have hbound := hC t htC
      have ht_pos : 0 < |t| := by linarith
      have hlog_le :
          Real.log ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤
            Real.log C + (μ + ε / 2) * Real.log |t| := by
        have h1 := Real.log_le_log hz_pos hbound
        rwa [Real.log_mul hCpos.ne' (Real.rpow_pos_of_pos ht_pos _).ne',
          Real.log_rpow ht_pos] at h1
      have hlogC_div : Real.log C / Real.log |t| ≤ ε / 2 := by
        have hlogt_ge : 2 * |Real.log C| / ε ≤ Real.log |t| := by
          rw [← Real.log_exp (2 * |Real.log C| / ε)]
          exact Real.log_le_log (Real.exp_pos _) htexp
        rw [div_le_iff₀ hlogt_pos]
        have hmul : 2 * |Real.log C| ≤ ε * Real.log |t| := by
          have := (div_le_iff₀ hε).mp hlogt_ge
          linarith
        linarith [le_abs_self (Real.log C)]
      calc
        Real.log ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ / Real.log |t|
          ≤ (Real.log C + (μ + ε / 2) * Real.log |t|) / Real.log |t| :=
            div_le_div_of_nonneg_right hlog_le hlogt_pos.le
        _ = Real.log C / Real.log |t| + (μ + ε / 2) := by
            rw [add_div, mul_div_cancel_right₀ _ hlogt_pos.ne']
        _ ≤ ε / 2 + (μ + ε / 2) := by linarith
        _ = μ + ε := by ring
  · intro h ε hε
    obtain ⟨T₀, hT₀2, hT₀⟩ := h ε hε
    refine ⟨T₀, by linarith, ?_⟩
    intro t ht
    have ht2 : 2 ≤ |t| := le_trans hT₀2 ht
    have ht1 : 1 ≤ |t| := by linarith
    have ht_pos : 0 < |t| := by linarith
    have hlogt_pos : 0 < Real.log |t| := Real.log_pos (by linarith)
    have h1_le_pow : 1 ≤ |t| ^ (μ + ε) := Real.one_le_rpow ht1 (by linarith)
    have h1_le_rhs : 1 ≤ T₀ * |t| ^ (μ + ε) := by
      calc
        (1 : ℝ) = 1 * 1 := by ring
        _ ≤ T₀ * |t| ^ (μ + ε) := mul_le_mul (by linarith) h1_le_pow zero_le_one (by linarith)
    by_cases hle1 : ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ 1
    · exact le_trans hle1 h1_le_rhs
    · have hle1' : 1 < ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := lt_of_not_ge hle1
      have hz_pos : 0 < ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := lt_trans zero_lt_one hle1'
      have hratio := hT₀ t ht
      have hlog_le : Real.log ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤
          Real.log (|t| ^ (μ + ε)) := by
        rw [Real.log_rpow ht_pos]
        exact (div_le_iff₀ hlogt_pos).mp hratio
      have hpow_le : ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ |t| ^ (μ + ε) := by
        rw [← Real.exp_log hz_pos, ← Real.exp_log (Real.rpow_pos_of_pos ht_pos _)]
        exact Real.exp_le_exp.mpr hlog_le
      calc
        ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ 1 * |t| ^ (μ + ε) := by simpa using hpow_le
        _ ≤ T₀ * |t| ^ (μ + ε) :=
          mul_le_mul_of_nonneg_right (by linarith) (Real.rpow_nonneg ht_pos.le _)

end Expdb

end
