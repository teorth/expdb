/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZeroFreeRegion.ZeroFreeRegion
public import Mathlib.Analysis.Asymptotics.Lemmas
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

/-!
# Zero-free regions deduced from growth rates of the Riemann zeta function

This module formalizes Section 2 (`Relation to growth rates of zeta`) of the blueprint's Zero free
regions chapter (`zerofree-chapter`), recording Titchmarsh's Borel–Carathéodory reduction lemma
(`mu_to_zero_free`) and proving the deductions of the classical (`zfr-classical`), Littlewood
(`zfr-littlewood`), and Korobov–Vinogradov (`zfr-vk`) zero-free regions, together with the
statement of Chudakov's zero-free region (`zfr-chudakov`).
-/

@[expose] public section

open Complex Filter Topology

noncomputable section

namespace Expdb

/-! ## Titchmarsh's growth-to-zero-free-region reduction -/

/-- Statement of Titchmarsh's reduction from upper bounds on `ζ(σ + i t)` near `σ = 1` to a
zero-free region (1986, Theorem 3.10; blueprint Lemma `mu_to_zero_free`, with the asymptotic
condition `1 / g(t) = o(f(t))` corresponding to Titchmarsh's `1 / θ(t) = o(e^{φ(t)})`). -/
def MuToZeroFreeStatement : Prop :=
  ∀ (f g : ℝ → ℝ) (t₀ : ℝ),
    0 ≤ t₀ →
    (∀ t ≥ t₀, 0 < g t ∧ g t ≤ 1 ∧ 1 < f t) →
    MonotoneOn f (Set.Ici t₀) →
    Tendsto f atTop atTop →
    AntitoneOn g (Set.Ici t₀) →
    (fun t ↦ 1 / g t) =o[atTop] f →
    (∃ C : ℝ, 0 < C ∧ ∀ t ≥ t₀, ∀ σ : ℝ,
      1 - g t ≤ σ → σ ≤ 2 → ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ C * f t) →
    ∃ A T₁ : ℝ, 0 < A ∧ t₀ ≤ T₁ ∧
      ∀ t ≥ T₁, ∀ σ : ℝ,
        1 - A * (g (2 * t + 1) / Real.log (f (2 * t + 1))) ≤ σ →
          riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0

/-! ## Classical zero-free region -/

/-- Moderate polynomial growth hypothesis for `ζ(σ + i t)` on `1 / 2 ≤ σ ≤ 2` following from the
convexity bound `μ(σ) ≤ (1 - σ) / 2 ≤ 1 / 4 < 1 / 3`. -/
def ClassicalZetaStripGrowthHypothesis : Prop :=
  ∃ t₀ : ℝ, 2 ≤ t₀ ∧ ∃ C : ℝ, 1 < C ∧
    ∀ t ≥ t₀, ∀ σ : ℝ, 1 / 2 ≤ σ → σ ≤ 2 →
      ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ C * t ^ ((1 : ℝ) / 3)

/-- Statement of the classical de la Vallée Poussin zero-free region `σ ≥ 1 - A / log t`
(blueprint Theorem `zfr-classical`). -/
def ClassicalZeroFreeRegionStatement : Prop :=
  ∃ A T₀ : ℝ, 0 < A ∧ 2 ≤ T₀ ∧
    ∀ t ≥ T₀, ∀ σ : ℝ,
      1 - A / Real.log t ≤ σ →
        riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0

/-- Deduction of the classical zero-free region `zfr-classical` from `mu_to_zero_free` and the
convexity growth bound on `1 / 2 ≤ σ ≤ 2` (blueprint proof of Theorem `zfr-classical`). -/
theorem classicalZeroFreeRegion_of_muToZeroFree
    (hmu : MuToZeroFreeStatement)
    (hgrowth : ClassicalZetaStripGrowthHypothesis) :
    ClassicalZeroFreeRegionStatement := by
  obtain ⟨t₀, ht₀2, C, hC1, hzeta⟩ := hgrowth
  let f : ℝ → ℝ := fun t ↦ t ^ ((1 : ℝ) / 3)
  let g : ℝ → ℝ := fun _ ↦ (1 : ℝ) / 2
  have hfg : ∀ t ≥ t₀, 0 < g t ∧ g t ≤ 1 ∧ 1 < f t := by
    intro t ht
    have ht1 : 1 < t := by linarith
    refine ⟨by norm_num [g], by norm_num [g], ?_⟩
    dsimp [f]
    calc
      (1 : ℝ) = (1 : ℝ) ^ ((1 : ℝ) / 3) := by norm_num
      _ < t ^ ((1 : ℝ) / 3) := Real.rpow_lt_rpow zero_le_one ht1 (by norm_num)
  have hf_mono : MonotoneOn f (Set.Ici t₀) := by
    intro a ha b hb hab
    dsimp [f]
    have ha0 : 0 ≤ a := by linarith [Set.mem_Ici.mp ha]
    exact Real.rpow_le_rpow ha0 hab (by norm_num)
  have hf_top : Tendsto f atTop atTop :=
    tendsto_rpow_atTop (by norm_num : (0 : ℝ) < 1 / 3)
  have hg_anti : AntitoneOn g (Set.Ici t₀) := fun _ _ _ _ _ ↦ le_rfl
  have ho : (fun t ↦ 1 / g t) =o[atTop] f := by
    have hlim : Tendsto (fun t ↦ (1 / g t) / f t) atTop (𝓝 0) := by
      simp only [g, one_div_one_div]
      exact tendsto_const_nhds.div_atTop hf_top
    exact Asymptotics.isLittleO_iff_tendsto'
      (by
        filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht hft
        exact False.elim ((Real.rpow_pos_of_pos ht _).ne' hft)) |>.mpr hlim
  obtain ⟨A, T₁, hApos, ht₀T₁, hzfr⟩ :=
    hmu f g t₀ (by linarith) hfg hf_mono hf_top hg_anti ho
      ⟨C, by linarith, fun t ht σ hσ1 hσ2 ↦
        hzeta t ht σ (by dsimp [g] at hσ1; linarith) hσ2⟩
  refine ⟨3 * A / 4, max T₁ 3, by positivity, le_trans (by norm_num) (le_max_right T₁ 3), ?_⟩
  intro t ht σ hσ
  have htT₁ : T₁ ≤ t := le_trans (le_max_left T₁ 3) ht
  have ht3 : 3 ≤ t := le_trans (le_max_right T₁ 3) ht
  have ht_pos : 0 < t := by linarith
  have hlogt_pos : 0 < Real.log t := Real.log_pos (by linarith)
  have h2t1_pos : 0 < 2 * t + 1 := by linarith
  have h2t1_le_sq : 2 * t + 1 ≤ t ^ 2 := by nlinarith
  have hlog_2t1 : Real.log (f (2 * t + 1)) ≤ (2 / 3 : ℝ) * Real.log t := by
    dsimp [f]
    rw [Real.log_rpow h2t1_pos]
    have hle : Real.log (2 * t + 1) ≤ Real.log (t ^ 2) :=
      Real.log_le_log h2t1_pos h2t1_le_sq
    rw [Real.log_pow, Nat.cast_ofNat] at hle
    linarith
  have hlog_f_pos : 0 < Real.log (f (2 * t + 1)) := by
    dsimp [f]
    rw [Real.log_rpow h2t1_pos]
    have hlog2t1 : 0 < Real.log (2 * t + 1) := Real.log_pos (by linarith)
    linarith
  have hwidth :
      A * (g (2 * t + 1) / Real.log (f (2 * t + 1))) ≥ (3 * A / 4) / Real.log t := by
    dsimp [g]
    rw [ge_iff_le]
    have h1 : (3 * A / 4) / Real.log t = (A / 2) / ((2 / 3 : ℝ) * Real.log t) := by
      rw [div_eq_div_iff hlogt_pos.ne' (by positivity)]
      ring
    have h2 : A * ((1 : ℝ) / 2 / Real.log (f (2 * t + 1))) =
        (A / 2) / Real.log (f (2 * t + 1)) := by ring
    rw [h1, h2]
    exact div_le_div_of_nonneg_left (by positivity) hlog_f_pos hlog_2t1
  exact hzfr t htT₁ σ (by linarith)

/-! ## Littlewood zero-free region -/

private lemma antitoneOn_sq_mul_exp_neg :
    AntitoneOn (fun u : ℝ ↦ u ^ 2 * Real.exp (-u)) (Set.Ici 2) := by
  apply antitoneOn_of_deriv_nonpos (convex_Ici 2)
  · exact ((continuous_pow 2).mul (Real.continuous_exp.comp continuous_neg)).continuousOn
  · intro u _
    have hexp_d : DifferentiableAt ℝ (fun x : ℝ ↦ Real.exp (-x)) u :=
      Real.differentiable_exp.differentiableAt.comp u differentiableAt_id.neg
    exact ((differentiableAt_pow 2).mul hexp_d).differentiableWithinAt
  · intro u hu
    have hu2 : 2 < u := by simpa [interior_Ici] using hu
    have hd : HasDerivAt (fun x : ℝ ↦ x ^ 2 * Real.exp (-x))
        (2 * u * Real.exp (-u) + u ^ 2 * (Real.exp (-u) * (-1))) u := by
      have h1 : HasDerivAt (fun x : ℝ ↦ x ^ 2) (2 * u ^ 1) u := hasDerivAt_pow 2 u
      rw [pow_one] at h1
      have h2 : HasDerivAt (fun x : ℝ ↦ Real.exp (-x)) (Real.exp (-u) * (-1)) u :=
        (Real.hasDerivAt_exp (-u)).comp u (hasDerivAt_id u).neg
      exact h1.mul h2
    rw [hd.deriv]
    have hfac :
        2 * u * Real.exp (-u) + u ^ 2 * (Real.exp (-u) * (-1)) =
          (2 - u) * (u * Real.exp (-u)) := by
      ring
    rw [hfac]
    have hu_exp : 0 ≤ u * Real.exp (-u) := mul_nonneg (by linarith) (Real.exp_pos (-u)).le
    exact mul_nonpos_of_nonpos_of_nonneg (by linarith) hu_exp

/-- Polylogarithmic bound `ζ(σ + i t) ≪ (log t)^5` on `σ ≥ 1 - (log log t)^2 / log t` deduced
in the blueprint proof of Theorem `zfr-littlewood` from van der Corput's exponent pairs. -/
def LittlewoodZetaStripGrowthHypothesis : Prop :=
  ∃ t₀ : ℝ, Real.exp (Real.exp 2) ≤ t₀ ∧ ∃ C : ℝ, 1 < C ∧
    ∀ t ≥ t₀, ∀ σ : ℝ,
      1 - (Real.log (Real.log t)) ^ 2 / Real.log t ≤ σ → σ ≤ 2 →
        ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ C * (Real.log t) ^ (5 : ℕ)

/-- Statement of Littlewood's zero-free region `σ ≥ 1 - A log log t / log t`
(blueprint Theorem `zfr-littlewood`). -/
def LittlewoodZeroFreeRegionStatement : Prop :=
  ∃ A T₀ : ℝ, 0 < A ∧ 3 ≤ T₀ ∧
    ∀ t ≥ T₀, ∀ σ : ℝ,
      1 - A * Real.log (Real.log t) / Real.log t ≤ σ →
        riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0

/-- Deduction of Littlewood's zero-free region `zfr-littlewood` from `mu_to_zero_free` and the
polylogarithmic strip bound (blueprint proof of Theorem `zfr-littlewood`). -/
theorem littlewoodZeroFreeRegion_of_muToZeroFree
    (hmu : MuToZeroFreeStatement)
    (hgrowth : LittlewoodZetaStripGrowthHypothesis) :
    LittlewoodZeroFreeRegionStatement := by
  obtain ⟨t₀, ht₀e, C, hC1, hzeta⟩ := hgrowth
  have hexp2_gt_3 : (3 : ℝ) < Real.exp (Real.exp 2) := by
    have he2 : (2 : ℝ) < Real.exp 2 := by linarith [Real.add_one_le_exp (2 : ℝ)]
    have he_exp2 : (3 : ℝ) < Real.exp (Real.exp 2) := by
      linarith [Real.add_one_le_exp (Real.exp 2)]
    exact he_exp2
  let f : ℝ → ℝ := fun t ↦ (Real.log t) ^ (5 : ℕ)
  let g : ℝ → ℝ := fun t ↦ (Real.log (Real.log t)) ^ 2 / Real.log t
  have hu_ge_2 : ∀ t ≥ t₀, 2 ≤ Real.log (Real.log t) := by
    intro t ht
    have ht_ge : Real.exp (Real.exp 2) ≤ t := le_trans ht₀e ht
    have hlog_ge : Real.exp 2 ≤ Real.log t := by
      rw [← Real.log_exp (Real.exp 2)]
      exact Real.log_le_log (Real.exp_pos _) ht_ge
    rw [← Real.log_exp 2]
    exact Real.log_le_log (Real.exp_pos 2) hlog_ge
  have hg_eq_h : ∀ t ≥ t₀,
      g t = (Real.log (Real.log t)) ^ 2 * Real.exp (-Real.log (Real.log t)) := by
    intro t ht
    have ht_pos : 0 < t := lt_of_lt_of_le (by linarith) (le_trans ht₀e ht)
    have hlog_pos : 0 < Real.log t :=
      lt_of_lt_of_le (Real.exp_pos 2)
        (by
          rw [← Real.log_exp (Real.exp 2)]
          exact Real.log_le_log (Real.exp_pos _) (le_trans ht₀e ht))
    dsimp [g]
    rw [Real.exp_neg, Real.exp_log hlog_pos, div_eq_mul_inv]
  have hfg : ∀ t ≥ t₀, 0 < g t ∧ g t ≤ 1 ∧ 1 < f t := by
    intro t ht
    have hu := hu_ge_2 t ht
    have hlog_gt1 : 1 < Real.log t := by
      have h2 : (2 : ℝ) < Real.exp 2 := by linarith [Real.add_one_le_exp (2 : ℝ)]
      have hlog_ge : Real.exp 2 ≤ Real.log t := by
        rw [← Real.log_exp (Real.exp 2)]
        exact Real.log_le_log (Real.exp_pos _) (le_trans ht₀e ht)
      linarith
    refine ⟨?_, ?_, ?_⟩
    · dsimp [g]
      positivity
    · rw [hg_eq_h t ht]
      have hle := antitoneOn_sq_mul_exp_neg (Set.mem_Ici.mpr (le_refl 2))
        (Set.mem_Ici.mpr hu) hu
      have h4 : (2 : ℝ) ^ 2 * Real.exp (-(2 : ℝ)) ≤ 1 := by
        rw [Real.exp_neg]
        have h_exp1 : (2 : ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp (1 : ℝ)]
        have h_exp2 : (4 : ℝ) ≤ Real.exp 2 := by
          have hsq : (2 : ℝ) * 2 ≤ Real.exp 1 * Real.exp 1 :=
            mul_le_mul h_exp1 h_exp1 (by norm_num) (Real.exp_pos 1).le
          rw [← Real.exp_add] at hsq
          norm_num at hsq ⊢
          exact hsq
        exact (mul_inv_le_iff₀ (Real.exp_pos 2)).mpr (by norm_num; exact h_exp2)
      exact le_trans hle h4
    · dsimp [f]
      exact one_lt_pow₀ hlog_gt1 (by decide)
  have hf_mono : MonotoneOn f (Set.Ici t₀) := by
    intro a ha b hb hab
    have ha_pos : 0 < a := lt_of_lt_of_le (by linarith) (le_trans ht₀e (Set.mem_Ici.mp ha))
    have hloga_nonneg : 0 ≤ Real.log a :=
      (Real.log_pos (lt_of_lt_of_le (by linarith) (le_trans ht₀e (Set.mem_Ici.mp ha)))).le
    exact pow_le_pow_left₀ hloga_nonneg (Real.log_le_log ha_pos hab) 5
  have hf_top : Tendsto f atTop atTop :=
    (tendsto_pow_atTop (by decide : (5 : ℕ) ≠ 0)).comp Real.tendsto_log_atTop
  have hg_anti : AntitoneOn g (Set.Ici t₀) := by
    intro a ha b hb hab
    have ha' : t₀ ≤ a := Set.mem_Ici.mp ha
    have hb' : t₀ ≤ b := Set.mem_Ici.mp hb
    rw [hg_eq_h a ha', hg_eq_h b hb']
    apply antitoneOn_sq_mul_exp_neg (Set.mem_Ici.mpr (hu_ge_2 a ha'))
      (Set.mem_Ici.mpr (hu_ge_2 b hb'))
    have ha_pos : 0 < a := lt_of_lt_of_le (by linarith) (le_trans ht₀e ha')
    have hloga_pos : 0 < Real.log a :=
      Real.log_pos (lt_of_lt_of_le (by linarith) (le_trans ht₀e ha'))
    exact Real.log_le_log hloga_pos (Real.log_le_log ha_pos hab)
  have ho : (fun t ↦ 1 / g t) =o[atTop] f := by
    have hlim : Tendsto (fun t ↦ (1 / g t) / f t) atTop (𝓝 0) := by
      have hzero : Tendsto (fun t : ℝ ↦ 1 / (Real.log t) ^ (4 : ℕ)) atTop (𝓝 0) :=
        tendsto_const_nhds.div_atTop
          ((tendsto_pow_atTop (by decide : (4 : ℕ) ≠ 0)).comp Real.tendsto_log_atTop)
      refine squeeze_zero' ?_ ?_ hzero
      · filter_upwards [eventually_ge_atTop t₀] with t ht
        have hgpos := (hfg t ht).1
        have hfpos : 0 < f t := lt_trans zero_lt_one (hfg t ht).2.2
        positivity
      · filter_upwards [eventually_ge_atTop t₀] with t ht
        have hu := hu_ge_2 t ht
        have hlog_pos : 0 < Real.log t :=
          Real.log_pos (lt_of_lt_of_le (by linarith) (le_trans ht₀e ht))
        have hu_sq : (1 : ℝ) ≤ (Real.log (Real.log t)) ^ 2 := by nlinarith
        dsimp [f, g]
        rw [one_div_div, div_div, div_le_div_iff₀ (by positivity) (by positivity)]
        calc
          Real.log t * (Real.log t) ^ (4 : ℕ)
            = 1 * (Real.log t * (Real.log t) ^ (4 : ℕ)) := by ring
          _ ≤ (Real.log (Real.log t)) ^ 2 * (Real.log t * (Real.log t) ^ (4 : ℕ)) :=
              mul_le_mul_of_nonneg_right hu_sq (by positivity)
          _ = 1 * ((Real.log (Real.log t)) ^ 2 * (Real.log t) ^ (5 : ℕ)) := by ring
    exact Asymptotics.isLittleO_iff_tendsto'
      (by
        filter_upwards [eventually_ge_atTop t₀] with t ht hft
        exact False.elim ((lt_trans zero_lt_one (hfg t ht).2.2).ne' hft)) |>.mpr hlim
  obtain ⟨A, T₁, hApos, ht₀T₁, hzfr⟩ :=
    hmu f g t₀ (by linarith) hfg hf_mono hf_top hg_anti ho
      ⟨C, by linarith, fun t ht σ hσ1 hσ2 ↦ hzeta t ht σ hσ1 hσ2⟩
  refine ⟨A / 20, max T₁ 3, by positivity, le_max_right T₁ 3, ?_⟩
  intro t ht σ hσ
  have htT₁ : T₁ ≤ t := le_trans (le_max_left T₁ 3) ht
  have htt₀ : t₀ ≤ t := le_trans ht₀T₁ htT₁
  have ht3 : 3 ≤ t := le_trans (le_max_right T₁ 3) ht
  have hu := hu_ge_2 t htt₀
  have hlogt_ge2 : 2 ≤ Real.log t := by
    have h2 : (2 : ℝ) ≤ Real.exp 2 := by linarith [Real.add_one_le_exp (2 : ℝ)]
    have hlog_ge : Real.exp 2 ≤ Real.log t := by
      rw [← Real.log_exp (Real.exp 2)]
      exact Real.log_le_log (Real.exp_pos _) (le_trans ht₀e htt₀)
    linarith
  have hlogt_pos : 0 < Real.log t := by linarith
  have h2t1_ge_t : t ≤ 2 * t + 1 := by linarith
  have h2t1_le_sq : 2 * t + 1 ≤ t ^ 2 := by nlinarith
  have hlog_2t1_ge : Real.log t ≤ Real.log (2 * t + 1) :=
    Real.log_le_log (by linarith) h2t1_ge_t
  have hlog_2t1_le : Real.log (2 * t + 1) ≤ 2 * Real.log t := by
    have h1 := Real.log_le_log (by linarith) h2t1_le_sq
    rwa [Real.log_pow, Nat.cast_ofNat] at h1
  have hll_2t1_ge : Real.log (Real.log t) ≤ Real.log (Real.log (2 * t + 1)) :=
    Real.log_le_log hlogt_pos hlog_2t1_ge
  have hll_2t1_le : Real.log (Real.log (2 * t + 1)) ≤ 2 * Real.log (Real.log t) := by
    have h1 : Real.log (Real.log (2 * t + 1)) ≤ Real.log (2 * Real.log t) :=
      Real.log_le_log (by linarith) hlog_2t1_le
    have h2 : 2 * Real.log t ≤ (Real.log t) ^ 2 := by nlinarith
    have h3 : Real.log (2 * Real.log t) ≤ Real.log ((Real.log t) ^ 2) :=
      Real.log_le_log (by positivity) h2
    rw [Real.log_pow, Nat.cast_ofNat] at h3
    exact le_trans h1 h3
  have hg_2t1_ge :
      (Real.log (Real.log t)) ^ 2 / (2 * Real.log t) ≤ g (2 * t + 1) := by
    dsimp [g]
    have hnum : (Real.log (Real.log t)) ^ 2 ≤ (Real.log (Real.log (2 * t + 1))) ^ 2 :=
      pow_le_pow_left₀ (by linarith) hll_2t1_ge 2
    exact div_le_div₀ (by positivity) hnum (by linarith) hlog_2t1_le
  have hlogf_2t1_le :
      Real.log (f (2 * t + 1)) ≤ 10 * Real.log (Real.log t) := by
    dsimp [f]
    rw [Real.log_pow, Nat.cast_ofNat]
    linarith
  have hlogf_2t1_pos : 0 < Real.log (f (2 * t + 1)) :=
    Real.log_pos (hfg (2 * t + 1) (by linarith)).2.2
  have hwidth :
      (A / 20) * Real.log (Real.log t) / Real.log t ≤
        A * (g (2 * t + 1) / Real.log (f (2 * t + 1))) := by
    have hstep1 :
        ((Real.log (Real.log t)) ^ 2 / (2 * Real.log t)) / (10 * Real.log (Real.log t)) ≤
          g (2 * t + 1) / Real.log (f (2 * t + 1)) :=
      div_le_div₀ (g (2 * t + 1) |> fun _ ↦ (hfg (2 * t + 1) (by linarith)).1.le)
        hg_2t1_ge hlogf_2t1_pos hlogf_2t1_le
    have hll_pos : 0 < Real.log (Real.log t) := by linarith
    have hsimp :
        (A / 20) * Real.log (Real.log t) / Real.log t =
          A * (((Real.log (Real.log t)) ^ 2 / (2 * Real.log t)) /
            (10 * Real.log (Real.log t))) := by
      rw [div_div, mul_div_assoc', div_eq_div_iff hlogt_pos.ne' (by positivity)]
      ring
    rw [hsimp]
    exact mul_le_mul_of_nonneg_left hstep1 hApos.le
  exact hzfr t htT₁ σ (by linarith)

/-! ## Chudakov and Korobov–Vinogradov zero-free regions -/

/-- Statement of Chudakov's zero-free region `σ ≥ 1 - 1 / (log t)^{3/4 + o(1)}`
(blueprint Theorem `zfr-chudakov`). -/
def ChudakovZeroFreeRegionStatement : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ T₀ : ℝ, 2 ≤ T₀ ∧
      ∀ t ≥ T₀, ∀ σ : ℝ,
        1 - 1 / (Real.log t) ^ ((3 : ℝ) / 4 + ε) ≤ σ →
          riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0

private lemma antitoneOn_id_mul_exp_neg :
    AntitoneOn (fun u : ℝ ↦ u * Real.exp (-u)) (Set.Ici 1) := by
  apply antitoneOn_of_deriv_nonpos (convex_Ici 1)
  · exact (continuous_id.mul (Real.continuous_exp.comp continuous_neg)).continuousOn
  · intro u _
    have hexp_d : DifferentiableAt ℝ (fun x : ℝ ↦ Real.exp (-x)) u :=
      Real.differentiable_exp.differentiableAt.comp u differentiableAt_id.neg
    exact (differentiableAt_id.mul hexp_d).differentiableWithinAt
  · intro u hu
    have hu1 : 1 < u := by simpa [interior_Ici] using hu
    have hd : HasDerivAt (fun x : ℝ ↦ x * Real.exp (-x))
        (1 * Real.exp (-u) + u * (Real.exp (-u) * (-1))) u :=
      (hasDerivAt_id u).mul ((Real.hasDerivAt_exp (-u)).comp u (hasDerivAt_id u).neg)
    rw [hd.deriv]
    have hexp : 0 < Real.exp (-u) := Real.exp_pos (-u)
    have hfac : 1 * Real.exp (-u) + u * (Real.exp (-u) * (-1)) = (1 - u) * Real.exp (-u) := by
      ring
    rw [hfac]
    exact mul_nonpos_of_nonpos_of_nonneg (by linarith) hexp.le

/-- Richert–Vinogradov–Korobov polylogarithmic bound `ζ(σ + i t) ≪ (log t)^K` on
`σ ≥ 1 - (log log t / log t)^{2/3}` used in the blueprint proof of Theorem `zfr-vk`. -/
def VinogradovKorobovZetaStripGrowthHypothesis : Prop :=
  ∃ t₀ : ℝ, Real.exp (Real.exp 2) ≤ t₀ ∧ ∃ C : ℝ, 1 < C ∧ ∃ K : ℕ, 1 ≤ K ∧
    ∀ t ≥ t₀, ∀ σ : ℝ,
      1 - (Real.log (Real.log t) / Real.log t) ^ ((2 : ℝ) / 3) ≤ σ → σ ≤ 2 →
        ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ C * (Real.log t) ^ K

/-- Statement of the Korobov–Vinogradov zero-free region
`σ ≥ 1 - A / ((log t)^{2/3} (log log t)^{1/3})` (blueprint Theorem `zfr-vk`). -/
def VinogradovKorobovZeroFreeRegionStatement : Prop :=
  ∃ A T₀ : ℝ, 0 < A ∧ 3 ≤ T₀ ∧
    ∀ t ≥ T₀, ∀ σ : ℝ,
      1 - A / ((Real.log t) ^ ((2 : ℝ) / 3) * (Real.log (Real.log t)) ^ ((1 : ℝ) / 3)) ≤ σ →
        riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0

/-- Deduction of the Korobov–Vinogradov zero-free region `zfr-vk` from `mu_to_zero_free` and the
Richert–Vinogradov strip bound (blueprint proof of Theorem `zfr-vk`). -/
theorem vinogradovKorobovZeroFreeRegion_of_muToZeroFree
    (hmu : MuToZeroFreeStatement)
    (hgrowth : VinogradovKorobovZetaStripGrowthHypothesis) :
    VinogradovKorobovZeroFreeRegionStatement := by
  obtain ⟨t₀, ht₀e, C, hC1, K, hK1, hzeta⟩ := hgrowth
  have hexp2_gt_3 : (3 : ℝ) < Real.exp (Real.exp 2) := by
    have he2 : (2 : ℝ) < Real.exp 2 := by linarith [Real.add_one_le_exp (2 : ℝ)]
    linarith [Real.add_one_le_exp (Real.exp 2)]
  let f : ℝ → ℝ := fun t ↦ (Real.log t) ^ (K + 1)
  let g : ℝ → ℝ := fun t ↦ (Real.log (Real.log t) / Real.log t) ^ ((2 : ℝ) / 3)
  have hu_ge_2 : ∀ t ≥ t₀, 2 ≤ Real.log (Real.log t) := by
    intro t ht
    have hlog_ge : Real.exp 2 ≤ Real.log t := by
      rw [← Real.log_exp (Real.exp 2)]
      exact Real.log_le_log (Real.exp_pos _) (le_trans ht₀e ht)
    rw [← Real.log_exp 2]
    exact Real.log_le_log (Real.exp_pos 2) hlog_ge
  have hlog_gt_2 : ∀ t ≥ t₀, 2 < Real.log t := by
    intro t ht
    have h2 : (2 : ℝ) < Real.exp 2 := by linarith [Real.add_one_le_exp (2 : ℝ)]
    have hlog_ge : Real.exp 2 ≤ Real.log t := by
      rw [← Real.log_exp (Real.exp 2)]
      exact Real.log_le_log (Real.exp_pos _) (le_trans ht₀e ht)
    linarith
  have hratio_eq : ∀ t ≥ t₀,
      Real.log (Real.log t) / Real.log t =
        Real.log (Real.log t) * Real.exp (-Real.log (Real.log t)) := by
    intro t ht
    have hlog_pos : 0 < Real.log t := lt_trans (by norm_num) (hlog_gt_2 t ht)
    rw [Real.exp_neg, Real.exp_log hlog_pos, div_eq_mul_inv]
  have hfg : ∀ t ≥ t₀, 0 < g t ∧ g t ≤ 1 ∧ 1 < f t := by
    intro t ht
    have hu := hu_ge_2 t ht
    have hlog2 := hlog_gt_2 t ht
    have hratio_pos : 0 < Real.log (Real.log t) / Real.log t := by positivity
    have hratio_le1 : Real.log (Real.log t) / Real.log t ≤ 1 := by
      rw [hratio_eq t ht]
      have hle := antitoneOn_id_mul_exp_neg (Set.mem_Ici.mpr (le_refl 1))
        (Set.mem_Ici.mpr (by linarith : (1 : ℝ) ≤ Real.log (Real.log t))) (by linarith)
      have h1 : (1 : ℝ) * Real.exp (-(1 : ℝ)) ≤ 1 := by
        rw [one_mul, Real.exp_neg]
        exact inv_le_one_of_one_le₀ (by linarith [Real.add_one_le_exp (1 : ℝ)])
      exact le_trans hle h1
    refine ⟨Real.rpow_pos_of_pos hratio_pos _, ?_, ?_⟩
    · exact Real.rpow_le_one hratio_pos.le hratio_le1 (by norm_num)
    · dsimp [f]
      exact one_lt_pow₀ (by linarith) (by omega)
  have hf_mono : MonotoneOn f (Set.Ici t₀) := by
    intro a ha b hb hab
    have ha' : t₀ ≤ a := Set.mem_Ici.mp ha
    have ha_pos : 0 < a := lt_of_lt_of_le (by linarith) (le_trans ht₀e ha')
    have hloga_pos : 0 < Real.log a := lt_trans (by norm_num) (hlog_gt_2 a ha')
    exact pow_le_pow_left₀ hloga_pos.le (Real.log_le_log ha_pos hab) (K + 1)
  have hf_top : Tendsto f atTop atTop :=
    (tendsto_pow_atTop (by omega : K + 1 ≠ 0)).comp Real.tendsto_log_atTop
  have hg_anti : AntitoneOn g (Set.Ici t₀) := by
    intro a ha b hb hab
    have ha' : t₀ ≤ a := Set.mem_Ici.mp ha
    have hb' : t₀ ≤ b := Set.mem_Ici.mp hb
    have hub : 0 ≤ Real.log (Real.log b) := by linarith [hu_ge_2 b hb']
    have hlogb : 0 ≤ Real.log b := (lt_trans (by norm_num) (hlog_gt_2 b hb')).le
    dsimp [g]
    apply Real.rpow_le_rpow (div_nonneg hub hlogb) _ (by norm_num)
    rw [hratio_eq a ha', hratio_eq b hb']
    apply antitoneOn_id_mul_exp_neg
      (Set.mem_Ici.mpr (by linarith [hu_ge_2 a ha']))
      (Set.mem_Ici.mpr (by linarith [hu_ge_2 b hb']))
    have ha_pos : 0 < a := lt_of_lt_of_le (by linarith) (le_trans ht₀e ha')
    have hloga_pos : 0 < Real.log a := lt_trans (by norm_num) (hlog_gt_2 a ha')
    exact Real.log_le_log hloga_pos (Real.log_le_log ha_pos hab)
  have ho : (fun t ↦ 1 / g t) =o[atTop] f := by
    have hlim : Tendsto (fun t ↦ (1 / g t) / f t) atTop (𝓝 0) := by
      have hzero : Tendsto (fun t : ℝ ↦ 1 / (Real.log t) ^ K) atTop (𝓝 0) :=
        tendsto_const_nhds.div_atTop
          ((tendsto_pow_atTop (by omega : K ≠ 0)).comp Real.tendsto_log_atTop)
      refine squeeze_zero' ?_ ?_ hzero
      · filter_upwards [eventually_ge_atTop t₀] with t ht
        have hgpos := (hfg t ht).1
        have hfpos : 0 < f t := lt_trans zero_lt_one (hfg t ht).2.2
        positivity
      · filter_upwards [eventually_ge_atTop t₀] with t ht
        have hu := hu_ge_2 t ht
        have hlog2 := hlog_gt_2 t ht
        have hinv_g : 1 / g t ≤ Real.log t := by
          dsimp [g]
          rw [one_div, ← Real.inv_rpow (by positivity), inv_div]
          have h1 : Real.log t / Real.log (Real.log t) ≤ Real.log t :=
            div_le_self (by linarith) (by linarith)
          calc
            (Real.log t / Real.log (Real.log t)) ^ ((2 : ℝ) / 3)
              ≤ (Real.log t) ^ ((2 : ℝ) / 3) :=
                Real.rpow_le_rpow (by positivity) h1 (by norm_num)
            _ ≤ (Real.log t) ^ (1 : ℝ) :=
                Real.rpow_le_rpow_of_exponent_le (by linarith) (by norm_num)
            _ = Real.log t := Real.rpow_one _
        dsimp [f]
        calc
          (1 / g t) / (Real.log t) ^ (K + 1)
            ≤ Real.log t / ((Real.log t) ^ K * Real.log t) := by
              rw [pow_succ]
              exact div_le_div_of_nonneg_right hinv_g (by positivity)
          _ = 1 / (Real.log t) ^ K := by
              field_simp [(show Real.log t ≠ 0 by linarith)]
    exact Asymptotics.isLittleO_iff_tendsto'
      (by
        filter_upwards [eventually_ge_atTop t₀] with t ht hft
        exact False.elim ((lt_trans zero_lt_one (hfg t ht).2.2).ne' hft)) |>.mpr hlim
  have hzeta' : ∃ C' : ℝ, 0 < C' ∧ ∀ t ≥ t₀, ∀ σ : ℝ,
      1 - g t ≤ σ → σ ≤ 2 → ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ C' * f t := by
    refine ⟨C, by linarith, fun t ht σ hσ1 hσ2 ↦ ?_⟩
    have h1 := hzeta t ht σ hσ1 hσ2
    have hlog_ge1 : 1 ≤ Real.log t := by linarith [hlog_gt_2 t ht]
    dsimp [f]
    calc
      ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ C * (Real.log t) ^ K := h1
      _ ≤ C * (Real.log t) ^ (K + 1) :=
        mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hlog_ge1 (Nat.le_succ K)) (by linarith)
  obtain ⟨A, T₁, hApos, ht₀T₁, hzfr⟩ :=
    hmu f g t₀ (by linarith) hfg hf_mono hf_top hg_anti ho hzeta'
  let M : ℝ := 4 * ((K : ℝ) + 1)
  have hM_pos : 0 < M := by
    dsimp [M]
    positivity
  refine ⟨A / M, max T₁ 3, by positivity, le_max_right T₁ 3, ?_⟩
  intro t ht σ hσ
  have htT₁ : T₁ ≤ t := le_trans (le_max_left T₁ 3) ht
  have htt₀ : t₀ ≤ t := le_trans ht₀T₁ htT₁
  have ht3 : 3 ≤ t := le_trans (le_max_right T₁ 3) ht
  have hu := hu_ge_2 t htt₀
  have hlog2 := hlog_gt_2 t htt₀
  have hlogt_pos : 0 < Real.log t := by linarith
  have hll_pos : 0 < Real.log (Real.log t) := by linarith
  have h2t1_le_sq : 2 * t + 1 ≤ t ^ 2 := by nlinarith
  have hlog_2t1_ge : Real.log t ≤ Real.log (2 * t + 1) :=
    Real.log_le_log (by linarith) (by linarith : t ≤ 2 * t + 1)
  have hlog_2t1_le : Real.log (2 * t + 1) ≤ 2 * Real.log t := by
    have h1 := Real.log_le_log (by linarith) h2t1_le_sq
    rwa [Real.log_pow, Nat.cast_ofNat] at h1
  have hll_2t1_ge : Real.log (Real.log t) ≤ Real.log (Real.log (2 * t + 1)) :=
    Real.log_le_log hlogt_pos hlog_2t1_ge
  have hll_2t1_le : Real.log (Real.log (2 * t + 1)) ≤ 2 * Real.log (Real.log t) := by
    have h1 : Real.log (Real.log (2 * t + 1)) ≤ Real.log (2 * Real.log t) :=
      Real.log_le_log (by linarith) hlog_2t1_le
    have h2 : 2 * Real.log t ≤ (Real.log t) ^ 2 := by nlinarith
    have h3 : Real.log (2 * Real.log t) ≤ Real.log ((Real.log t) ^ 2) :=
      Real.log_le_log (by positivity) h2
    rw [Real.log_pow, Nat.cast_ofNat] at h3
    exact le_trans h1 h3
  have hg_2t1_ge :
      (1 / 2 : ℝ) * (Real.log (Real.log t) / Real.log t) ^ ((2 : ℝ) / 3) ≤ g (2 * t + 1) := by
    dsimp [g]
    have hfrac :
        Real.log (Real.log t) / (2 * Real.log t) ≤
          Real.log (Real.log (2 * t + 1)) / Real.log (2 * t + 1) :=
      div_le_div₀ (le_trans hll_pos.le hll_2t1_ge) hll_2t1_ge (by linarith) hlog_2t1_le
    have hrpow :
        (Real.log (Real.log t) / (2 * Real.log t)) ^ ((2 : ℝ) / 3) ≤
          (Real.log (Real.log (2 * t + 1)) / Real.log (2 * t + 1)) ^ ((2 : ℝ) / 3) :=
      Real.rpow_le_rpow (by positivity) hfrac (by norm_num)
    have hhalf_le : (1 / 2 : ℝ) ≤ (1 / 2 : ℝ) ^ ((2 : ℝ) / 3) := by
      have h1 : ((1 / 2 : ℝ) ^ (1 : ℝ)) ≤ (1 / 2 : ℝ) ^ ((2 : ℝ) / 3) :=
        Real.rpow_le_rpow_of_exponent_ge (by norm_num) (by norm_num) (by norm_num)
      simpa using h1
    have hsplit :
        (Real.log (Real.log t) / (2 * Real.log t)) ^ ((2 : ℝ) / 3) =
          (1 / 2 : ℝ) ^ ((2 : ℝ) / 3) *
            (Real.log (Real.log t) / Real.log t) ^ ((2 : ℝ) / 3) := by
      rw [← Real.mul_rpow (by norm_num) (by positivity)]
      congr 1
      ring
    rw [hsplit] at hrpow
    exact le_trans
      (mul_le_mul_of_nonneg_right hhalf_le (Real.rpow_nonneg (by positivity) _)) hrpow
  have hlogf_2t1_le :
      Real.log (f (2 * t + 1)) ≤ 2 * ((K : ℝ) + 1) * Real.log (Real.log t) := by
    dsimp [f]
    rw [Real.log_pow, Nat.cast_add, Nat.cast_one]
    nlinarith [ (Nat.cast_nonneg K : (0 : ℝ) ≤ K) ]
  have hlogf_2t1_pos : 0 < Real.log (f (2 * t + 1)) :=
    Real.log_pos (hfg (2 * t + 1) (by linarith)).2.2
  have hpow_combine :
      ((1 / 2 : ℝ) * (Real.log (Real.log t) / Real.log t) ^ ((2 : ℝ) / 3)) /
          (2 * ((K : ℝ) + 1) * Real.log (Real.log t)) =
        (1 / M) / ((Real.log t) ^ ((2 : ℝ) / 3) * (Real.log (Real.log t)) ^ ((1 : ℝ) / 3)) := by
    rw [Real.div_rpow hll_pos.le hlogt_pos.le]
    have hll_split :
        Real.log (Real.log t) =
          (Real.log (Real.log t)) ^ ((2 : ℝ) / 3) * (Real.log (Real.log t)) ^ ((1 : ℝ) / 3) := by
      rw [← Real.rpow_add hll_pos]
      norm_num
    have hll23_pos : 0 < (Real.log (Real.log t)) ^ ((2 : ℝ) / 3) :=
      Real.rpow_pos_of_pos hll_pos _
    have hll13_pos : 0 < (Real.log (Real.log t)) ^ ((1 : ℝ) / 3) :=
      Real.rpow_pos_of_pos hll_pos _
    have hlog23_pos : 0 < (Real.log t) ^ ((2 : ℝ) / 3) :=
      Real.rpow_pos_of_pos hlogt_pos _
    have hK_pos : (0 : ℝ) < (K : ℝ) + 1 := by positivity
    dsimp [M]
    conv_lhs =>
      rhs
      rw [hll_split]
    rw [mul_div_assoc', div_div, div_div,
      div_eq_div_iff (by positivity) (by positivity)]
    ring
  have hwidth :
      (A / M) / ((Real.log t) ^ ((2 : ℝ) / 3) * (Real.log (Real.log t)) ^ ((1 : ℝ) / 3)) ≤
        A * (g (2 * t + 1) / Real.log (f (2 * t + 1))) := by
    have hstep1 :
        ((1 / 2 : ℝ) * (Real.log (Real.log t) / Real.log t) ^ ((2 : ℝ) / 3)) /
            (2 * ((K : ℝ) + 1) * Real.log (Real.log t)) ≤
          g (2 * t + 1) / Real.log (f (2 * t + 1)) :=
      div_le_div₀ (hfg (2 * t + 1) (by linarith)).1.le hg_2t1_ge hlogf_2t1_pos hlogf_2t1_le
    rw [hpow_combine] at hstep1
    have hmul := mul_le_mul_of_nonneg_left hstep1 hApos.le
    calc
      (A / M) / ((Real.log t) ^ ((2 : ℝ) / 3) * (Real.log (Real.log t)) ^ ((1 : ℝ) / 3))
        = A * ((1 / M) /
            ((Real.log t) ^ ((2 : ℝ) / 3) * (Real.log (Real.log t)) ^ ((1 : ℝ) / 3))) := by
            ring
      _ ≤ A * (g (2 * t + 1) / Real.log (f (2 * t + 1))) := hmul
  exact hzfr t htT₁ σ (by linarith)

end Expdb

end
