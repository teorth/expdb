/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.LargeValues.LargeValueExponent
public import Expdb.ExponentialSums.LogPhase
public import Expdb.Fourier.L2Integral
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# The `L²` mean value theorem for large values

This module formalizes Theorem `l2-mvt` from the blueprint's Large value estimates chapter
(`largevalue-chapter`): for `σ ≤ 1` and `τ ≥ 0`,
`LV(σ, τ) ≤ max (2 - 2 * σ) (1 + τ - 2 * σ)`,
and in particular `LV(σ, τ) ≤ 2 - 2 * σ` whenever `τ ≤ 1`.

The proof combines a one-dimensional Sobolev inequality on unit intervals `(t - 1/2, t + 1/2]`
with `Expdb.l2_integral_estimate` and logarithmic frequency separation `Expdb.log_div_separated`.
-/

@[expose] public section

open Filter Topology MeasureTheory
open scoped Expdb FourierTransform ContDiff

noncomputable section

namespace Expdb

/-! ## One-dimensional Sobolev inequality on unit intervals -/

private theorem norm_sq_le_integral_Ioc_two_norm_sq_add_deriv {F F' : ℝ → ℂ}
    (hF : Continuous F) (hF' : Continuous F')
    (hderiv : ∀ s : ℝ, HasDerivAt F (F' s) s) (t : ℝ) :
    ‖F t‖ ^ 2 ≤ ∫ s in Set.Ioc (t - 1 / 2) (t + 1 / 2), (2 * ‖F s‖ ^ 2 + 2 * ‖F' s‖ ^ 2) := by
  let a : ℝ := t - 1 / 2
  let b : ℝ := t + 1 / 2
  have hab : a ≤ b := by dsimp [a, b]; linarith
  have hba : b - a = 1 := by dsimp [a, b]; ring
  let c : ℝ := ∫ s in a..b, ‖F' s‖
  have hpointwise (u : ℝ) (hu : u ∈ Set.Icc a b) : ‖F t‖ ≤ ‖F u‖ + c := by
    have hftc : ∫ s in u..t, F' s = F t - F u :=
      intervalIntegral.integral_eq_sub_of_hasDerivAt
        (fun s _ ↦ hderiv s) (hF'.intervalIntegrable u t)
    have htri : ‖F t‖ ≤ ‖F u‖ + ‖∫ s in u..t, F' s‖ := by
      rw [hftc]
      calc
        ‖F t‖ = ‖F u + (F t - F u)‖ := by ring_nf
        _ ≤ ‖F u‖ + ‖F t - F u‖ := norm_add_le _ _
    have hint_le : ‖∫ s in u..t, F' s‖ ≤ c := by
      dsimp [c]
      rw [intervalIntegral.integral_of_le hab]
      rcases le_or_gt u t with hut | htu
      · calc
          ‖∫ s in u..t, F' s‖ ≤ ∫ s in u..t, ‖F' s‖ :=
            intervalIntegral.norm_integral_le_integral_norm hut
          _ = ∫ s in Set.Ioc u t, ‖F' s‖ := intervalIntegral.integral_of_le hut
          _ ≤ ∫ s in Set.Ioc a b, ‖F' s‖ :=
            setIntegral_mono_set hF'.norm.integrableOn_Ioc
              (ae_of_all _ fun s ↦ norm_nonneg (F' s))
              (ae_of_all _ (Set.Ioc_subset_Ioc hu.1 (by linarith : t ≤ b)))
      · rw [intervalIntegral.integral_symm t u, norm_neg]
        calc
          ‖∫ s in t..u, F' s‖ ≤ ∫ s in t..u, ‖F' s‖ :=
            intervalIntegral.norm_integral_le_integral_norm htu.le
          _ = ∫ s in Set.Ioc t u, ‖F' s‖ := intervalIntegral.integral_of_le htu.le
          _ ≤ ∫ s in Set.Ioc a b, ‖F' s‖ :=
            setIntegral_mono_set hF'.norm.integrableOn_Ioc
              (ae_of_all _ fun s ↦ norm_nonneg (F' s))
              (ae_of_all _ (Set.Ioc_subset_Ioc (by linarith : a ≤ t) hu.2))
    linarith
  have hc_sq : c ^ 2 ≤ ∫ s in a..b, ‖F' s‖ ^ 2 := by
    have hnonneg : 0 ≤ ∫ s in a..b, (‖F' s‖ - c) ^ 2 :=
      intervalIntegral.integral_nonneg hab (fun s _ ↦ sq_nonneg _)
    have hInt1 : IntervalIntegrable (fun s ↦ ‖F' s‖ ^ 2) volume a b :=
      (hF'.norm.pow 2).intervalIntegrable a b
    have hInt2 : IntervalIntegrable (fun s ↦ 2 * c * ‖F' s‖) volume a b :=
      (continuous_const.mul hF'.norm).intervalIntegrable a b
    have hInt3 : IntervalIntegrable (fun _ : ℝ ↦ c ^ 2) volume a b :=
      intervalIntegrable_const
    have hexpand : (∫ s in a..b, (‖F' s‖ - c) ^ 2) = (∫ s in a..b, ‖F' s‖ ^ 2) - c ^ 2 := by
      have hfun : (fun s : ℝ ↦ (‖F' s‖ - c) ^ 2) =
          fun s : ℝ ↦ (‖F' s‖ ^ 2 - 2 * c * ‖F' s‖) + c ^ 2 := by
        funext s; ring
      rw [hfun, intervalIntegral.integral_add (hInt1.sub hInt2) hInt3,
        intervalIntegral.integral_sub hInt1 hInt2,
        intervalIntegral.integral_const_mul (2 * c),
        intervalIntegral.integral_const, smul_eq_mul, hba, one_mul]
      change (∫ s in a..b, ‖F' s‖ ^ 2) - 2 * c * c + c ^ 2 = _
      ring
    linarith
  have hsq_bound (u : ℝ) (hu : u ∈ Set.Icc a b) :
      ‖F t‖ ^ 2 ≤ 2 * ‖F u‖ ^ 2 + 2 * (∫ s in a..b, ‖F' s‖ ^ 2) := by
    have hp := hpointwise u hu
    have h0 : 0 ≤ ‖F t‖ := norm_nonneg _
    have h2ab : (‖F u‖ + c) ^ 2 ≤ 2 * ‖F u‖ ^ 2 + 2 * c ^ 2 := by
      nlinarith [sq_nonneg (‖F u‖ - c)]
    have hFt_sq : ‖F t‖ ^ 2 ≤ (‖F u‖ + c) ^ 2 := by
      nlinarith [norm_nonneg (F u), show 0 ≤ ‖F u‖ + c by linarith]
    nlinarith
  have hIntF : IntervalIntegrable (fun u ↦ 2 * ‖F u‖ ^ 2) volume a b :=
    (continuous_const.mul (hF.norm.pow 2)).intervalIntegrable a b
  have hIntConst : IntervalIntegrable (fun _ : ℝ ↦ 2 * (∫ s in a..b, ‖F' s‖ ^ 2)) volume a b :=
    intervalIntegrable_const
  have hint_mono := intervalIntegral.integral_mono_on hab intervalIntegrable_const
    (hIntF.add hIntConst) hsq_bound
  rw [intervalIntegral.integral_const, smul_eq_mul, hba, one_mul,
    intervalIntegral.integral_add hIntF hIntConst,
    intervalIntegral.integral_const, smul_eq_mul, hba, one_mul] at hint_mono
  have hrhs_eq : (∫ u in a..b, 2 * ‖F u‖ ^ 2) + 2 * (∫ s in a..b, ‖F' s‖ ^ 2) =
      ∫ s in Set.Ioc a b, (2 * ‖F s‖ ^ 2 + 2 * ‖F' s‖ ^ 2) := by
    have hIntF' : IntervalIntegrable (fun s ↦ 2 * ‖F' s‖ ^ 2) volume a b :=
      (continuous_const.mul (hF'.norm.pow 2)).intervalIntegrable a b
    rw [← intervalIntegral.integral_const_mul (2 : ℝ) (fun s ↦ ‖F' s‖ ^ 2),
      ← intervalIntegral.integral_add hIntF hIntF',
      intervalIntegral.integral_of_le hab]
  linarith

/-! ## Derivative and frequency separation of Dirichlet exponential sums -/

/-- For `N > 0`, the dyadic Dirichlet polynomial is an exponential sum with frequencies
`-log n / (2π)`. -/
theorem dirichletPolySum_eq_expSum {N : ℝ} (hN : 0 < N) (a : ℕ → ℂ) (t : ℝ) :
    dirichletPolySum N a t =
      expSum (fun n : ↥(Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) ↦ a n)
        (fun n : ↥(Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) ↦ -(Real.log (n : ℝ) / (2 * Real.pi))) t := by
  rw [dirichletPolySum, expSum, ← Finset.sum_coe_sort (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊)]
  refine Finset.sum_congr rfl fun n _ ↦ ?_
  have hn_mem := Finset.mem_Icc.mp n.property
  have hnpos_real : 0 < ((n : ℕ) : ℝ) :=
    hN.trans_le ((Nat.le_ceil N).trans (by exact_mod_cast hn_mem.1))
  have hnpos : 0 < (n : ℕ) := by exact_mod_cast hnpos_real
  rw [natCast_cpow_neg_mul_I hnpos t]

private theorem hasDerivAt_expSum {ι : Type*} [Fintype ι] (c : ι → ℂ) (ξ : ι → ℝ) (t : ℝ) :
    HasDerivAt (expSum c ξ)
      (expSum (fun r ↦ c r * (((2 * Real.pi * ξ r : ℝ) : ℂ) * Complex.I)) ξ t) t := by
  unfold expSum
  refine HasDerivAt.fun_sum (u := Finset.univ) fun r _ ↦ ?_
  have hfc : HasDerivAt (𝐞 · : ℝ → ℂ)
      (((2 * Real.pi : ℂ) * Complex.I) * 𝐞 (ξ r * t)) (ξ r * t) := by
    simpa [mul_assoc] using Real.hasDerivAt_fourierChar (ξ r * t)
  have hlin : HasDerivAt (fun s : ℝ ↦ ξ r * s) (ξ r) t := by
    simpa using (hasDerivAt_id t).const_mul (ξ r)
  have hcomp := (hfc.scomp t hlin).const_mul (c r)
  have hd_eq : c r * ξ r • (((2 * Real.pi : ℂ) * Complex.I) * 𝐞 (ξ r * t)) =
      c r * (((2 * Real.pi * ξ r : ℝ) : ℂ) * Complex.I) * 𝐞 (ξ r * t) := by
    rw [Complex.real_smul]
    push_cast
    ring
  simpa only [Function.comp_def, hd_eq] using hcomp

private theorem dirichletFreq_separated {N : ℝ} (hN : 0 < N) :
    IsSeparatedFamily (1 / (4 * Real.pi * N))
      (fun n : ↥(Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) ↦ -(Real.log (n : ℝ) / (2 * Real.pi))) := by
  have hlog := log_div_separated hN (Nat.le_ceil N) (Nat.floor_le (by positivity))
  intro m n hmn
  have hdist := hlog hmn
  dsimp only at hdist ⊢
  rw [Real.dist_eq] at hdist ⊢
  have hm_pos : 0 < ((m : ℕ) : ℝ) :=
    hN.trans_le ((Nat.le_ceil N).trans (by exact_mod_cast (Finset.mem_Icc.mp m.property).1))
  have hn_pos : 0 < ((n : ℕ) : ℝ) :=
    hN.trans_le ((Nat.le_ceil N).trans (by exact_mod_cast (Finset.mem_Icc.mp n.property).1))
  have hdiff : -(Real.log ((m : ℕ) : ℝ) / (2 * Real.pi)) -
        -(Real.log ((n : ℕ) : ℝ) / (2 * Real.pi)) =
      -(Real.log (((m : ℕ) : ℝ) / N) - Real.log (((n : ℕ) : ℝ) / N)) / (2 * Real.pi) := by
    rw [Real.log_div hm_pos.ne' hN.ne', Real.log_div hn_pos.ne' hN.ne']
    ring
  rw [hdiff, abs_div, abs_neg, abs_of_pos Real.two_pi_pos]
  calc
    1 / (4 * Real.pi * N) = (1 / (2 * N)) / (2 * Real.pi) := by
      field_simp [hN.ne', Real.pi_ne_zero]
      ring
    _ ≤ |Real.log (((m : ℕ) : ℝ) / N) - Real.log (((n : ℕ) : ℝ) / N)| / (2 * Real.pi) :=
      div_le_div_of_nonneg_right hdist Real.two_pi_pos.le

/-! ## Non-asymptotic and asymptotic `L²` large value estimates -/

/-- Explicit non-asymptotic `L²` mean value inequality for large value patterns:
`|W| * V^2 ≤ C * (T + N) * N * (1 + (log (2N))^2)`. -/
theorem exists_card_mul_sq_le_l2 :
    ∃ C : ℝ, 1 ≤ C ∧ ∀ P : LargeValuePattern,
      (P.W.card : ℝ) * P.V ^ 2 ≤
        C * (P.T + P.N) * P.N * (1 + Real.log (2 * P.N) ^ 2) := by
  obtain ⟨C₀, hC₀, hest⟩ := l2_integral_estimate
  let C : ℝ := max 1 (6 * (2 + 4 * Real.pi * C₀))
  have hC1 : 1 ≤ C := le_max_left _ _
  have hCbound : 6 * (2 + 4 * Real.pi * C₀) ≤ C := le_max_right _ _
  refine ⟨C, hC1, ?_⟩
  intro P
  have hNpos : 0 < P.N := P.N_pos
  have hN1 : 1 ≤ P.N := P.one_le_N
  have hTpos : 0 < P.T := P.T_pos
  let S := Finset.Icc ⌈P.N⌉₊ ⌊2 * P.N⌋₊
  let c : ↥S → ℂ := fun n ↦ P.a n
  let ξ : ↥S → ℝ := fun n ↦ -(Real.log ((n : ℕ) : ℝ) / (2 * Real.pi))
  let c' : ↥S → ℂ := fun n ↦ c n * (((2 * Real.pi * ξ n : ℝ) : ℂ) * Complex.I)
  have hFcont : Continuous (expSum c ξ) := expSum_continuous c ξ
  have hF'cont : Continuous (expSum c' ξ) := expSum_continuous c' ξ
  have hderiv : ∀ s : ℝ, HasDerivAt (expSum c ξ) (expSum c' ξ s) s :=
    hasDerivAt_expSum c ξ
  let g : ℝ → ℝ := fun s ↦ 2 * ‖expSum c ξ s‖ ^ 2 + 2 * ‖expSum c' ξ s‖ ^ 2
  have hg_cont : Continuous g := by dsimp [g]; fun_prop
  have hg_nonneg : ∀ s : ℝ, 0 ≤ g s := fun s ↦ by dsimp [g]; positivity
  have hpoint (t : ℝ) (ht : t ∈ P.W) :
      P.V ^ 2 ≤ ∫ s in Set.Ioc (t - 1 / 2) (t + 1 / 2), g s := by
    calc
      P.V ^ 2 ≤ ‖dirichletPolySum P.N P.a t‖ ^ 2 :=
        pow_le_pow_left₀ P.V_pos.le (P.large_values t ht) 2
      _ = ‖expSum c ξ t‖ ^ 2 := by rw [dirichletPolySum_eq_expSum hNpos]
      _ ≤ ∫ s in Set.Ioc (t - 1 / 2) (t + 1 / 2), g s :=
        norm_sq_le_integral_Ioc_two_norm_sq_add_deriv hFcont hF'cont hderiv t
  have hdisj : Set.PairwiseDisjoint (P.W : Set ℝ)
      (fun t ↦ Set.Ioc (t - 1 / 2) (t + 1 / 2)) := by
    intro t₁ ht₁ t₂ ht₂ hne
    rw [Function.onFun, Set.disjoint_left]
    intro s hs₁ hs₂
    have hsep : 1 ≤ dist t₁ t₂ :=
      @P.oneSeparated_W ⟨t₁, ht₁⟩ ⟨t₂, ht₂⟩ (fun h ↦ hne (congrArg Subtype.val h))
    rw [Real.dist_eq] at hsep
    have hlt : |t₁ - t₂| < 1 :=
      abs_lt.mpr ⟨by linarith [hs₁.2, hs₂.1], by linarith [hs₁.1, hs₂.2]⟩
    linarith
  let left : ℝ := P.t₀ - 1
  let right : ℝ := P.t₀ + P.T + 1
  have hlr : left ≤ right := by dsimp [left, right]; linarith
  have hunion_sub : (⋃ t ∈ P.W, Set.Ioc (t - 1 / 2) (t + 1 / 2)) ⊆ Set.Icc left right := by
    intro s hs
    simp only [Set.mem_iUnion] at hs
    obtain ⟨t, ht, hst⟩ := hs
    have hmem := P.W_subset t ht
    exact ⟨by dsimp [left]; linarith [hmem.1, hst.1], by dsimp [right]; linarith [hmem.2, hst.2]⟩
  have hsum_int :
      (P.W.card : ℝ) * P.V ^ 2 ≤ ∫ s in Set.Icc left right, g s := by
    calc
      (P.W.card : ℝ) * P.V ^ 2 = ∑ _t ∈ P.W, P.V ^ 2 := by
        simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ t ∈ P.W, ∫ s in Set.Ioc (t - 1 / 2) (t + 1 / 2), g s :=
        Finset.sum_le_sum hpoint
      _ = ∫ s in (⋃ t ∈ P.W, Set.Ioc (t - 1 / 2) (t + 1 / 2)), g s :=
        (integral_biUnion_finset P.W (fun _ _ ↦ measurableSet_Ioc) hdisj
          (fun t ht ↦ hg_cont.integrableOn_Icc.mono_set
            (fun s hs ↦ hunion_sub (Set.mem_biUnion ht hs)))).symm
      _ ≤ ∫ s in Set.Icc left right, g s :=
        setIntegral_mono_set hg_cont.integrableOn_Icc
          (ae_of_all _ hg_nonneg) (ae_of_all _ hunion_sub)
  have hsep : IsSeparatedFamily (1 / (4 * Real.pi * P.N)) ξ := dirichletFreq_separated hNpos
  have hMsep_pos : 0 < 4 * Real.pi * P.N := by positivity
  obtain ⟨θ₁, hθ₁, hint₁⟩ :=
    hest c ξ (4 * Real.pi * P.N) hMsep_pos hsep left right (P.T + 2)
      (by dsimp [left, right]; ring) hlr
  obtain ⟨θ₂, hθ₂, hint₂⟩ :=
    hest c' ξ (4 * Real.pi * P.N) hMsep_pos hsep left right (P.T + 2)
      (by dsimp [left, right]; ring) hlr
  have hcardS : (S.card : ℝ) ≤ 3 * P.N :=
    IsDyadicSubinterval.card_le_three_mul
      ⟨Nat.le_ceil P.N, Nat.floor_le (by positivity)⟩ P.one_le_N
  have hsum_c : ∑ r : ↥S, ‖c r‖ ^ 2 ≤ 3 * P.N := by
    calc
      ∑ r : ↥S, ‖c r‖ ^ 2 ≤ ∑ _r : ↥S, (1 : ℝ) := by
        refine Finset.sum_le_sum fun r _ ↦ ?_
        have hle := P.oneBounded_a r
        nlinarith [norm_nonneg (c r)]
      _ = (S.card : ℝ) := by simp
      _ ≤ 3 * P.N := hcardS
  have hsum_c' : ∑ r : ↥S, ‖c' r‖ ^ 2 ≤ 3 * P.N * Real.log (2 * P.N) ^ 2 := by
    calc
      ∑ r : ↥S, ‖c' r‖ ^ 2 ≤ ∑ _r : ↥S, Real.log (2 * P.N) ^ 2 := by
        refine Finset.sum_le_sum fun r _ ↦ ?_
        have hr_mem := Finset.mem_Icc.mp r.property
        have hr_ge : 1 ≤ ((r : ℕ) : ℝ) :=
          hN1.trans ((Nat.le_ceil P.N).trans (by exact_mod_cast hr_mem.1))
        have hr_le : ((r : ℕ) : ℝ) ≤ 2 * P.N :=
          (by exact_mod_cast hr_mem.2 : ((r : ℕ) : ℝ) ≤ (⌊2 * P.N⌋₊ : ℝ)).trans
            (Nat.floor_le (by positivity))
        have hlog_nonneg : 0 ≤ Real.log ((r : ℕ) : ℝ) := Real.log_nonneg hr_ge
        have hlog_le : Real.log ((r : ℕ) : ℝ) ≤ Real.log (2 * P.N) :=
          Real.log_le_log (zero_lt_one.trans_le hr_ge) hr_le
        have hξeq : 2 * Real.pi * ξ r = -Real.log ((r : ℕ) : ℝ) := by
          dsimp [ξ]
          field_simp [Real.pi_ne_zero]
        have hnorm_c' : ‖c' r‖ ≤ Real.log (2 * P.N) := by
          dsimp [c']
          rw [norm_mul, norm_mul, Complex.norm_I, mul_one, hξeq, Complex.norm_real,
            Real.norm_eq_abs, abs_neg, abs_of_nonneg hlog_nonneg]
          have hle1 : ‖c r‖ ≤ 1 := P.oneBounded_a r
          nlinarith [norm_nonneg (c r)]
        exact pow_le_pow_left₀ (norm_nonneg _) hnorm_c' 2
      _ = (S.card : ℝ) * Real.log (2 * P.N) ^ 2 := by
        simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ 3 * P.N * Real.log (2 * P.N) ^ 2 :=
        mul_le_mul_of_nonneg_right hcardS (sq_nonneg _)
  have hLfactor (θ : ℝ) (hθ : |θ| ≤ C₀) :
      P.T + 2 + θ * (4 * Real.pi * P.N) ≤ (2 + 4 * Real.pi * C₀) * (P.T + P.N) := by
    have hθle : θ ≤ C₀ := (le_abs_self θ).trans hθ
    have hθmul : θ * (4 * Real.pi * P.N) ≤ C₀ * (4 * Real.pi * P.N) :=
      mul_le_mul_of_nonneg_right hθle hMsep_pos.le
    have hCT : 0 ≤ (4 * Real.pi * C₀) * P.T := by positivity
    linarith
  have hint_g :
      ∫ s in Set.Icc left right, g s =
        2 * (∫ s in Set.Icc left right, ‖expSum c ξ s‖ ^ 2) +
          2 * (∫ s in Set.Icc left right, ‖expSum c' ξ s‖ ^ 2) := by
    have h1 : IntegrableOn (fun s ↦ 2 * ‖expSum c ξ s‖ ^ 2) (Set.Icc left right) volume :=
      (by fun_prop : Continuous (fun s ↦ 2 * ‖expSum c ξ s‖ ^ 2)).integrableOn_Icc
    have h2 : IntegrableOn (fun s ↦ 2 * ‖expSum c' ξ s‖ ^ 2) (Set.Icc left right) volume :=
      (by fun_prop : Continuous (fun s ↦ 2 * ‖expSum c' ξ s‖ ^ 2)).integrableOn_Icc
    dsimp [g]
    rw [integral_add h1 h2, integral_const_mul, integral_const_mul]
  have hpart1 :
      ∫ s in Set.Icc left right, ‖expSum c ξ s‖ ^ 2 ≤
        (2 + 4 * Real.pi * C₀) * (P.T + P.N) * (3 * P.N) := by
    have hnn : 0 ≤ ∫ s in Set.Icc left right, ‖expSum c ξ s‖ ^ 2 :=
      setIntegral_nonneg measurableSet_Icc (fun _ _ ↦ sq_nonneg _)
    rw [show (∫ s in Set.Icc left right, ‖expSum c ξ s‖ ^ 2) =
        (P.T + 2 + θ₁ * (4 * Real.pi * P.N)) * ∑ r : ↥S, ‖c r‖ ^ 2 from hint₁] at hnn ⊢
    by_cases hsum0 : ∑ r : ↥S, ‖c r‖ ^ 2 = 0
    · rw [hsum0, mul_zero]; positivity
    · exact mul_le_mul (hLfactor θ₁ hθ₁) hsum_c (Finset.sum_nonneg fun _ _ ↦ sq_nonneg _)
        (by positivity)
  have hpart2 :
      ∫ s in Set.Icc left right, ‖expSum c' ξ s‖ ^ 2 ≤
        (2 + 4 * Real.pi * C₀) * (P.T + P.N) * (3 * P.N * Real.log (2 * P.N) ^ 2) := by
    have hnn : 0 ≤ ∫ s in Set.Icc left right, ‖expSum c' ξ s‖ ^ 2 :=
      setIntegral_nonneg measurableSet_Icc (fun _ _ ↦ sq_nonneg _)
    rw [show (∫ s in Set.Icc left right, ‖expSum c' ξ s‖ ^ 2) =
        (P.T + 2 + θ₂ * (4 * Real.pi * P.N)) * ∑ r : ↥S, ‖c' r‖ ^ 2 from hint₂] at hnn ⊢
    by_cases hsum0 : ∑ r : ↥S, ‖c' r‖ ^ 2 = 0
    · rw [hsum0, mul_zero]; positivity
    · exact mul_le_mul (hLfactor θ₂ hθ₂) hsum_c' (Finset.sum_nonneg fun _ _ ↦ sq_nonneg _)
        (by positivity)
  calc
    (P.W.card : ℝ) * P.V ^ 2 ≤ ∫ s in Set.Icc left right, g s := hsum_int
    _ = 2 * (∫ s in Set.Icc left right, ‖expSum c ξ s‖ ^ 2) +
          2 * (∫ s in Set.Icc left right, ‖expSum c' ξ s‖ ^ 2) := hint_g
    _ ≤ 2 * ((2 + 4 * Real.pi * C₀) * (P.T + P.N) * (3 * P.N)) +
          2 * ((2 + 4 * Real.pi * C₀) * (P.T + P.N) * (3 * P.N * Real.log (2 * P.N) ^ 2)) := by
      gcongr
    _ = (6 * (2 + 4 * Real.pi * C₀)) * (P.T + P.N) * P.N *
          (1 + Real.log (2 * P.N) ^ 2) := by
      ring
    _ ≤ C * (P.T + P.N) * P.N * (1 + Real.log (2 * P.N) ^ 2) := by
      have hpos_rhs : 0 ≤ (P.T + P.N) * P.N * (1 + Real.log (2 * P.N) ^ 2) := by positivity
      nlinarith

/-- **`L²` mean value theorem for large values** (blueprint Theorem `l2-mvt`):
for `σ ≤ 1`, `LV(σ, τ) ≤ max (2 - 2σ) (1 + τ - 2σ)`. -/
theorem largeValueExponent_le_l2 {σ τ : ℝ} (hσ : σ ≤ 1) :
    largeValueExponent σ τ ≤ max (2 - 2 * σ) (1 + τ - 2 * σ) := by
  rw [largeValueExponent_le_iff hσ]
  obtain ⟨C, _, hl2⟩ := exists_card_mul_sq_le_l2
  intro P hNunb hTasym hVasym
  let N : VariableObject ℝ := fun i ↦ (P i).N
  have hN1 : ∀ i, 1 ≤ N i := fun i ↦ (P i).one_le_N
  have hTN_pb : IsPowerBounded (fun i ↦ (P i).T + N i) N (max τ 1) :=
    hTasym.isPowerBounded.add (isPowerAsymptotic_self N).isPowerBounded hN1
  have hTNN_pb : IsPowerBounded (fun i ↦ ((P i).T + N i) * N i) N (max τ 1 + 1) :=
    hTN_pb.mul (isPowerAsymptotic_self N).isPowerBounded hN1
  have hlog_pb : IsPowerBounded (fun i ↦ Real.log (2 * N i)) N 0 :=
    isPowerBounded_log_of_le_const_rpow (C := 2) (p := 1) one_le_two zero_le_one hN1 hNunb
      (Eventually.of_forall fun i ↦ by linarith [hN1 i])
      (Eventually.of_forall fun i ↦ by rw [Real.rpow_one])
  have hlogFactor_pb : IsPowerBounded (fun i ↦ 1 + Real.log (2 * N i) ^ 2) N 0 := by
    have hsq := hlog_pb.mul hlog_pb hN1
    rw [zero_add] at hsq
    have hsq' : IsPowerBounded (fun i ↦ Real.log (2 * N i) ^ 2) N 0 := by
      convert hsq using 1
      ext i
      rw [Pi.mul_apply, sq]
    have hadd := (isPowerBounded_const N 1).add hsq' hN1
    rwa [max_self] at hadd
  have hVinv_asym : IsPowerAsymptotic (fun i ↦ ((P i).V ^ 2)⁻¹) N (-2 * σ) := by
    convert (hVasym.pow hN1 2).inv hN1 using 1
    ring
  have hrhs_pb0 :
      IsPowerBounded
        (fun i ↦ C * (((P i).T + N i) * N i * (1 + Real.log (2 * N i) ^ 2) * ((P i).V ^ 2)⁻¹))
        N ((max τ 1 + 1 + 0) + (-2 * σ)) :=
    ((hTNN_pb.mul hlogFactor_pb hN1).mul hVinv_asym.isPowerBounded hN1).const_mul C
  have hexp_eq : (max τ 1 + 1 + 0) + (-2 * σ) = max (2 - 2 * σ) (1 + τ - 2 * σ) := by
    rcases le_total τ 1 with h | h
    · rw [max_eq_right h, max_eq_left (by linarith)]
      ring
    · rw [max_eq_left h, max_eq_right (by linarith)]
      ring
  rw [hexp_eq] at hrhs_pb0
  refine hrhs_pb0.of_norm_le (Eventually.of_forall fun i ↦ ?_)
  rw [Real.norm_of_nonneg (Nat.cast_nonneg _)]
  have hVi_sq_pos : 0 < (P i).V ^ 2 := pow_pos (P i).V_pos 2
  have hmul := hl2 (P i)
  have hdiv := (le_div_iff₀ hVi_sq_pos).mpr hmul
  calc
    ((P i).W.card : ℝ) ≤
        (C * ((P i).T + N i) * N i * (1 + Real.log (2 * N i) ^ 2)) / (P i).V ^ 2 := hdiv
    _ = C * (((P i).T + N i) * N i * (1 + Real.log (2 * N i) ^ 2) * ((P i).V ^ 2)⁻¹) := by
      rw [div_eq_mul_inv]
      ring

/-- Corollary of the `L²` mean value theorem (blueprint Theorem `l2-mvt`):
the Montgomery bound `LV(σ, τ) ≤ 2 - 2σ` holds unconditionally for `τ ≤ 1`. -/
theorem largeValueExponent_le_two_sub_two_mul_of_le_one {σ τ : ℝ} (hσ : σ ≤ 1) (hτ : τ ≤ 1) :
    largeValueExponent σ τ ≤ 2 - 2 * σ := by
  refine (largeValueExponent_le_l2 hσ).trans ?_
  exact max_le le_rfl (by linarith)

end Expdb

end
