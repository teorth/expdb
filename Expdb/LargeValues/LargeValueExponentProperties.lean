/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.LargeValues.LargeValueExponentNonAsymptotic
public import Mathlib.Topology.MetricSpace.Lipschitz
public import Mathlib.Topology.Semicontinuity.Basic

/-!
# Basic properties of the large value exponent

This module formalizes Lemma `lv-basic`, Conjecture `montgomery-conj`, and Lemma
`montgomery-subdivide` from the blueprint's Large value estimates chapter (`largevalue-chapter`):

- antitonicity and upper semicontinuity of `σ ↦ LV(σ, τ)`;
- monotonicity, Huxley subdivision `LV(σ, τ') ≤ LV(σ, τ) + τ' - τ`, and `1`-Lipschitz continuity
  of `τ ↦ LV(σ, τ)`;
- the endpoint evaluation `LV(σ, 0) = 0` and range `0 ≤ LV(σ, τ) ≤ τ`;
- the Montgomery large values conjecture and its subdivision consequence.
-/

@[expose] public section

open Filter Topology
open scoped Expdb NNReal

noncomputable section

namespace Expdb

/-! ## Elementary transformations of large value patterns -/

/-- Scaling the coefficients and threshold of a large value pattern by `c ∈ (0, 1]` yields a new
large value pattern with the same set `W`. -/
def LargeValuePattern.scale (P : LargeValuePattern) {c : ℝ} (hc0 : 0 < c) (hc1 : c ≤ 1) :
    LargeValuePattern where
  N := P.N
  T := P.T
  V := c * P.V
  a := fun n ↦ (c : ℂ) * P.a n
  t₀ := P.t₀
  W := P.W
  one_lt_N := P.one_lt_N
  T_pos := P.T_pos
  V_pos := mul_pos hc0 P.V_pos
  oneBounded_a := by
    intro n
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hc0.le]
    nlinarith [norm_nonneg (P.a n), P.oneBounded_a n]
  W_subset := P.W_subset
  oneSeparated_W := P.oneSeparated_W
  large_values := by
    intro t ht
    have hpull : dirichletPolySum P.N (fun n ↦ (c : ℂ) * P.a n) t =
        (c : ℂ) * dirichletPolySum P.N P.a t := by
      simp only [dirichletPolySum, Finset.mul_sum, mul_assoc]
    rw [hpull, norm_mul, Complex.norm_real, Real.norm_of_nonneg hc0.le]
    exact mul_le_mul_of_nonneg_left (P.large_values t ht) hc0.le

/-- Enlarging the interval length `T` to `T' ≥ T` preserves a large value pattern. -/
def LargeValuePattern.enlargeInterval (P : LargeValuePattern) {T' : ℝ} (hT : P.T ≤ T') :
    LargeValuePattern where
  N := P.N
  T := T'
  V := P.V
  a := P.a
  t₀ := P.t₀
  W := P.W
  one_lt_N := P.one_lt_N
  T_pos := P.T_pos.trans_le hT
  V_pos := P.V_pos
  oneBounded_a := P.oneBounded_a
  W_subset := fun t ht ↦ ⟨(P.W_subset t ht).1, (P.W_subset t ht).2.trans (by linarith)⟩
  oneSeparated_W := P.oneSeparated_W
  large_values := P.large_values

/-- Restricting `W` to a subset contained in `[t₀', t₀' + T']` yields a large value pattern of
interval length `T'`. -/
def LargeValuePattern.restrict (P : LargeValuePattern) (t₀' T' : ℝ) (hT' : 0 < T')
    (W' : Finset ℝ) (hW' : W' ⊆ P.W) (hsub : ∀ t ∈ W', t ∈ Set.Icc t₀' (t₀' + T')) :
    LargeValuePattern where
  N := P.N
  T := T'
  V := P.V
  a := P.a
  t₀ := t₀'
  W := W'
  one_lt_N := P.one_lt_N
  T_pos := hT'
  V_pos := P.V_pos
  oneBounded_a := P.oneBounded_a
  W_subset := hsub
  oneSeparated_W := by
    intro x y hxy
    exact @P.oneSeparated_W ⟨x.1, hW' x.2⟩ ⟨y.1, hW' y.2⟩
      (fun h ↦ hxy (Subtype.ext (Subtype.mk.inj h)))
  large_values := fun t ht ↦ P.large_values t (hW' ht)

/-! ## Monotonicity and upper semicontinuity in `σ` -/

/-- Admissible large value bounds propagate upward in `σ` by scaling coefficients downward. -/
theorem IsLargeValueBound.of_sigma_le {σ₁ σ₂ τ ρ : ℝ} (hσ : σ₁ ≤ σ₂)
    (h : IsLargeValueBound σ₁ τ ρ) : IsLargeValueBound σ₂ τ ρ := by
  intro P hNunb hT hV
  let c : VariableObject ℝ := fun i ↦ (P i).N ^ (σ₁ - σ₂)
  have hc0 : ∀ i, 0 < c i := fun i ↦ Real.rpow_pos_of_pos (P i).N_pos _
  have hc1 : ∀ i, c i ≤ 1 := fun i ↦
    Real.rpow_le_one_of_one_le_of_nonpos (P i).one_le_N (by linarith)
  let P' : VariableObject LargeValuePattern := fun i ↦ (P i).scale (hc0 i) (hc1 i)
  have hcAsym : IsPowerAsymptotic c (fun i ↦ (P i).N) (σ₁ - σ₂) :=
    ⟨VariableObject.fixed (σ₁ - σ₂), IsEqUpToInfinitesimal.refl _, Eventually.of_forall fun _ ↦ rfl⟩
  have hV' : IsPowerAsymptotic (fun i ↦ (P' i).V) (fun i ↦ (P' i).N) σ₁ := by
    have hmul := hcAsym.mul hV (fun i ↦ (P i).one_le_N)
    rw [sub_add_cancel] at hmul
    exact hmul
  exact h P' hNunb hT hV'

/-- The large value exponent is antitone in `σ` on `(-∞, 1]` (blueprint Lemma `lv-basic`(i)). -/
theorem largeValueExponent_anti_sigma {σ₁ σ₂ : ℝ} (hσ : σ₁ ≤ σ₂) (hσ₂ : σ₂ ≤ 1) (τ : ℝ) :
    largeValueExponent σ₂ τ ≤ largeValueExponent σ₁ τ :=
  (largeValueExponent_le_iff hσ₂).mpr
    ((isLargeValueBound_largeValueExponent σ₁ τ).of_sigma_le hσ)

/-- For any `τ`, `σ ↦ LV(σ, τ)` is antitone on `[1/2, 1]` (blueprint Lemma `lv-basic`(i)). -/
theorem antitoneOn_largeValueExponent_sigma (τ : ℝ) :
    AntitoneOn (fun σ ↦ largeValueExponent σ τ) (Set.Icc (1 / 2) 1) :=
  fun _ _ _ h₂ h₁₂ ↦ largeValueExponent_anti_sigma h₁₂ h₂.2 τ

/-- For any `τ`, `σ ↦ LV(σ, τ)` is upper semicontinuous on `(-∞, 1]`. -/
theorem upperSemicontinuousOn_largeValueExponent_Iic (τ : ℝ) :
    UpperSemicontinuousOn (fun σ ↦ largeValueExponent σ τ) (Set.Iic 1) := by
  intro σ₀ hσ₀ y hy
  let ρ := largeValueExponent σ₀ τ
  let ε := (y - ρ) / 2
  have hε : 0 < ε := by dsimp [ε, ρ]; linarith
  obtain ⟨C, hC, δ, hδ, hfixed⟩ :=
    (largeValueExponent_le_iff_nonAsymptotic hσ₀).mp (le_rfl : largeValueExponent σ₀ τ ≤ ρ)
      ε hε
  rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff]
  refine ⟨δ / 2, half_pos hδ, ?_⟩
  intro σ' hdist hσ'
  rw [Real.dist_eq] at hdist
  have hdist' := abs_lt.mp hdist
  have hle : largeValueExponent σ' τ ≤ ρ + ε := by
    rw [largeValueExponent_le_iff_nonAsymptotic hσ']
    intro ε' hε'
    refine ⟨C, hC, δ / 2, half_pos hδ, ?_⟩
    intro P hCN hTlow hThigh hVlow hVhigh
    have hN1 : 1 ≤ P.N := P.one_le_N
    have hTlow' : P.N ^ (τ - δ) ≤ P.T :=
      (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith)).trans hTlow
    have hThigh' : P.T ≤ P.N ^ (τ + δ) :=
      hThigh.trans (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith))
    have hVlow' : P.N ^ (σ₀ - δ) ≤ P.V :=
      (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith)).trans hVlow
    have hVhigh' : P.V ≤ P.N ^ (σ₀ + δ) :=
      hVhigh.trans (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith))
    calc
      (P.W.card : ℝ) ≤ C * P.N ^ (ρ + ε) :=
        hfixed P hCN hTlow' hThigh' hVlow' hVhigh'
      _ ≤ C * P.N ^ (ρ + ε + ε') :=
        mul_le_mul_of_nonneg_left
          (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith))
          (zero_le_one.trans hC)
  have hlt : ρ + ε < y := by dsimp [ε, ρ]; linarith
  exact hle.trans_lt hlt

/-- For any `τ`, `σ ↦ LV(σ, τ)` is upper semicontinuous on `[1/2, 1]`
(blueprint Lemma `lv-basic`(i)). -/
theorem upperSemicontinuousOn_largeValueExponent_sigma (τ : ℝ) :
    UpperSemicontinuousOn (fun σ ↦ largeValueExponent σ τ) (Set.Icc (1 / 2) 1) :=
  (upperSemicontinuousOn_largeValueExponent_Iic τ).mono fun _ h ↦ h.2

/-! ## Monotonicity, Huxley subdivision, and Lipschitz continuity in `τ` -/

/-- Admissible large value bounds propagate downward in `τ` by enlarging the interval length. -/
theorem IsLargeValueBound.of_tau_le {σ τ τ' ρ : ℝ} (hτ : τ ≤ τ')
    (h : IsLargeValueBound σ τ' ρ) : IsLargeValueBound σ τ ρ := by
  intro P hNunb hT hV
  let T' : VariableObject ℝ := fun i ↦ max (P i).T ((P i).N ^ τ')
  let P' : VariableObject LargeValuePattern := fun i ↦
    (P i).enlargeInterval (le_max_left (P i).T ((P i).N ^ τ'))
  obtain ⟨e, he, hTeq⟩ := hT
  have he_tendsto : Tendsto e atTop (𝓝 τ) := by
    rw [isEqUpToInfinitesimal_iff_tendsto_sub] at he
    simpa [tendsto_sub_nhds_zero_iff] using he
  have hmax_tendsto : Tendsto (fun i ↦ max (e i) τ') atTop (𝓝 (max τ τ')) :=
    he_tendsto.max tendsto_const_nhds
  rw [max_eq_right hτ] at hmax_tendsto
  have hT'asym : IsPowerAsymptotic (fun i ↦ (P' i).T) (fun i ↦ (P' i).N) τ' := by
    refine ⟨fun i ↦ max (e i) τ', ?_, ?_⟩
    · rw [isEqUpToInfinitesimal_iff_tendsto_sub]
      simpa [tendsto_sub_nhds_zero_iff] using hmax_tendsto
    · filter_upwards [hTeq] with i hi
      dsimp [P', LargeValuePattern.enlargeInterval]
      rw [hi]
      rcases le_total (e i) τ' with hle | hle
      · rw [max_eq_right hle, max_eq_right
          (Real.rpow_le_rpow_of_exponent_le (P i).one_le_N hle)]
      · rw [max_eq_left hle, max_eq_left
          (Real.rpow_le_rpow_of_exponent_le (P i).one_le_N hle)]
  exact h P' hNunb hT'asym hV

/-- For `σ ≤ 1`, `τ ↦ LV(σ, τ)` is monotone non-decreasing (blueprint Lemma `lv-basic`(ii)). -/
theorem largeValueExponent_mono_tau {σ τ τ' : ℝ} (hσ : σ ≤ 1) (hτ : τ ≤ τ') :
    largeValueExponent σ τ ≤ largeValueExponent σ τ' :=
  (largeValueExponent_le_iff hσ).mpr
    ((isLargeValueBound_largeValueExponent σ τ').of_tau_le hτ)

/-- **Huxley subdivision** (blueprint Lemma `lv-basic`(ii)): for `σ ≤ 1` and `τ ≤ τ'`,
`LV(σ, τ') ≤ LV(σ, τ) + τ' - τ`. -/
theorem largeValueExponent_le_add_sub {σ τ τ' : ℝ} (hσ : σ ≤ 1) (hτ : τ ≤ τ') :
    largeValueExponent σ τ' ≤ largeValueExponent σ τ + τ' - τ := by
  let ρ := largeValueExponent σ τ
  rw [largeValueExponent_le_iff_nonAsymptotic hσ]
  intro ε hε
  obtain ⟨C₁, hC₁, δ₁, hδ₁, hfixed⟩ :=
    (largeValueExponent_le_iff_nonAsymptotic hσ).mp (le_rfl : largeValueExponent σ τ ≤ ρ)
      (ε / 2) (half_pos hε)
  let δ := min δ₁ (ε / 2)
  have hδ : 0 < δ := lt_min hδ₁ (half_pos hε)
  have hδ₁_le : δ ≤ δ₁ := min_le_left _ _
  have hδε_le : δ ≤ ε / 2 := min_le_right _ _
  refine ⟨2 * C₁, by linarith, δ, hδ, ?_⟩
  intro P hCN hTlow hThigh hVlow hVhigh
  have hN1 : 1 ≤ P.N := P.one_le_N
  have hNpos : 0 < P.N := P.N_pos
  have hC₁N : C₁ ≤ P.N := (by linarith : C₁ ≤ 2 * C₁).trans hCN
  let L : ℝ := P.N ^ τ
  have hLpos : 0 < L := Real.rpow_pos_of_pos hNpos τ
  let K : ℕ := ⌊P.T / L⌋₊ + 1
  let Wsub : ℕ → Finset ℝ := fun j ↦
    P.W.filter (fun t ↦ P.t₀ + (j : ℝ) * L ≤ t ∧ t ≤ P.t₀ + ((j : ℝ) + 1) * L)
  have hcover : P.W ⊆ (Finset.range K).biUnion Wsub := by
    intro t ht
    have hmem := P.W_subset t ht
    let j : ℕ := ⌊(t - P.t₀) / L⌋₊
    have hj_nonneg : 0 ≤ (t - P.t₀) / L := div_nonneg (by linarith [hmem.1]) hLpos.le
    have hj_le : (t - P.t₀) / L ≤ P.T / L :=
      div_le_div_of_nonneg_right (by linarith [hmem.2]) hLpos.le
    have hjK : j ∈ Finset.range K := by
      simp only [Finset.mem_range, K, j]
      exact Nat.lt_succ_of_le (Nat.floor_mono hj_le)
    refine Finset.mem_biUnion.mpr ⟨j, hjK, Finset.mem_filter.mpr ⟨ht, ?_, ?_⟩⟩
    · have h1 : (j : ℝ) ≤ (t - P.t₀) / L := Nat.floor_le hj_nonneg
      have h2 : (j : ℝ) * L ≤ t - P.t₀ := (le_div_iff₀ hLpos).mp h1
      linarith
    · have h1 : (t - P.t₀) / L < (j : ℝ) + 1 := Nat.lt_floor_add_one _
      have h2 : t - P.t₀ < ((j : ℝ) + 1) * L := (div_lt_iff₀ hLpos).mp h1
      linarith
  have hcard_sum : (P.W.card : ℝ) ≤ ∑ j ∈ Finset.range K, ((Wsub j).card : ℝ) := by
    exact_mod_cast (Finset.card_le_card hcover).trans Finset.card_biUnion_le
  have hsub_bound : ∀ j ∈ Finset.range K, ((Wsub j).card : ℝ) ≤ C₁ * P.N ^ (ρ + ε / 2) := by
    intro j _
    let Q : LargeValuePattern := P.restrict (P.t₀ + (j : ℝ) * L) L hLpos (Wsub j)
      (Finset.filter_subset _ _) (fun t ht ↦ by
        have hf := (Finset.mem_filter.mp ht).2
        exact ⟨hf.1, by linarith [hf.2]⟩)
    have hQLlow : Q.N ^ (τ - δ₁) ≤ Q.T :=
      Real.rpow_le_rpow_of_exponent_le hN1 (by linarith)
    have hQLhigh : Q.T ≤ Q.N ^ (τ + δ₁) :=
      Real.rpow_le_rpow_of_exponent_le hN1 (by linarith)
    have hQVlow : Q.N ^ (σ - δ₁) ≤ Q.V :=
      (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith)).trans hVlow
    have hQVhigh : Q.V ≤ Q.N ^ (σ + δ₁) :=
      hVhigh.trans (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith))
    exact hfixed Q hC₁N hQLlow hQLhigh hQVlow hQVhigh
  have hK_le : (K : ℝ) ≤ 2 * P.N ^ (τ' - τ + δ) := by
    have hfloor : (⌊P.T / L⌋₊ : ℝ) ≤ P.T / L :=
      Nat.floor_le (div_nonneg P.T_pos.le hLpos.le)
    have hdiv : P.T / L ≤ P.N ^ (τ' - τ + δ) := by
      calc
        P.T / L ≤ P.N ^ (τ' + δ) / P.N ^ τ :=
          div_le_div_of_nonneg_right hThigh hLpos.le
        _ = P.N ^ (τ' + δ - τ) := (Real.rpow_sub hNpos (τ' + δ) τ).symm
        _ = P.N ^ (τ' - τ + δ) := by ring_nf
    have hone : 1 ≤ P.N ^ (τ' - τ + δ) :=
      Real.one_le_rpow hN1 (by linarith)
    have hKcast : (K : ℝ) = (⌊P.T / L⌋₊ : ℝ) + 1 := by simp [K]
    linarith
  calc
    (P.W.card : ℝ) ≤ ∑ j ∈ Finset.range K, ((Wsub j).card : ℝ) := hcard_sum
    _ ≤ ∑ _j ∈ Finset.range K, C₁ * P.N ^ (ρ + ε / 2) :=
      Finset.sum_le_sum hsub_bound
    _ = (K : ℝ) * (C₁ * P.N ^ (ρ + ε / 2)) := by
      simp [Finset.sum_const, nsmul_eq_mul]
    _ ≤ (2 * P.N ^ (τ' - τ + δ)) * (C₁ * P.N ^ (ρ + ε / 2)) :=
      mul_le_mul_of_nonneg_right hK_le
        (mul_nonneg (zero_le_one.trans hC₁) (Real.rpow_nonneg hNpos.le _))
    _ = (2 * C₁) * (P.N ^ (τ' - τ + δ) * P.N ^ (ρ + ε / 2)) := by ring
    _ = (2 * C₁) * P.N ^ (ρ + τ' - τ + δ + ε / 2) := by
      rw [← Real.rpow_add hNpos]
      congr 2
      ring
    _ ≤ (2 * C₁) * P.N ^ (ρ + τ' - τ + ε) :=
      mul_le_mul_of_nonneg_left
        (Real.rpow_le_rpow_of_exponent_le hN1 (by linarith))
        (by linarith)

/-- For `σ ≤ 1`, `τ ↦ LV(σ, τ)` is `1`-Lipschitz (blueprint Lemma `lv-basic`(ii)). -/
theorem lipschitzWith_largeValueExponent_tau {σ : ℝ} (hσ : σ ≤ 1) :
    LipschitzWith 1 (largeValueExponent σ) := by
  rw [lipschitzWith_iff_dist_le_mul]
  intro τ₁ τ₂
  simp only [NNReal.coe_one, one_mul, Real.dist_eq]
  wlog h₁₂ : τ₁ ≤ τ₂ generalizing τ₁ τ₂
  · rw [abs_sub_comm, abs_sub_comm τ₁ τ₂]
    exact this τ₂ τ₁ (le_of_not_ge h₁₂)
  have hmono := largeValueExponent_mono_tau hσ h₁₂
  have hsub := largeValueExponent_le_add_sub hσ h₁₂
  rw [abs_of_nonpos (sub_nonpos.mpr hmono), abs_of_nonpos (sub_nonpos.mpr h₁₂)]
  linarith

/-- For `σ ≤ 1`, `τ ↦ LV(σ, τ)` is `1`-Lipschitz on `[0, ∞)` (blueprint Lemma `lv-basic`(ii)). -/
theorem lipschitzOnWith_largeValueExponent_tau {σ : ℝ} (hσ : σ ≤ 1) :
    LipschitzOnWith 1 (largeValueExponent σ) (Set.Ici 0) :=
  (lipschitzWith_largeValueExponent_tau hσ).lipschitzOnWith

/-- For `σ ≤ 1`, `τ ↦ LV(σ, τ)` is continuous. -/
theorem continuous_largeValueExponent_tau {σ : ℝ} (hσ : σ ≤ 1) :
    Continuous (largeValueExponent σ) :=
  (lipschitzWith_largeValueExponent_tau hσ).continuous

/-! ## The `τ = 0` endpoint -/

/-- At `τ = 0`, `LV(σ, 0) = 0` whenever `σ ≤ 1` (blueprint Lemma `lv-basic`(iii)). -/
@[simp] theorem largeValueExponent_zero_right {σ : ℝ} (hσ : σ ≤ 1) :
    largeValueExponent σ 0 = 0 :=
  le_antisymm (largeValueExponent_le_tau hσ le_rfl) (largeValueExponent_nonneg hσ 0)

/-- For `σ ≤ 1` and `0 ≤ τ`, `LV(σ, τ) ∈ [0, τ]` (blueprint Lemma `lv-basic`(iii)). -/
theorem largeValueExponent_mem_Icc {σ τ : ℝ} (hσ : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ∈ Set.Icc 0 τ :=
  ⟨largeValueExponent_nonneg hσ τ, largeValueExponent_le_tau hσ hτ⟩

/-! ## The Montgomery conjecture and subdivision -/

/-- **Montgomery large values conjecture** (blueprint Conjecture `montgomery-conj`):
`LV(σ, τ) ≤ 2 - 2σ` for all `1/2 < σ ≤ 1` and `τ ≥ 0`. -/
def MontgomeryLargeValuesConjecture : Prop :=
  ∀ σ τ : ℝ, 1 / 2 < σ → σ ≤ 1 → 0 ≤ τ → largeValueExponent σ τ ≤ 2 - 2 * σ

/-- Under the Montgomery large values conjecture, `LV(σ, τ) ≤ min (2 - 2σ) τ` for all
`1/2 < σ ≤ 1` and `τ ≥ 0`. -/
theorem MontgomeryLargeValuesConjecture.le_min (h : MontgomeryLargeValuesConjecture)
    {σ τ : ℝ} (hσ1 : 1 / 2 < σ) (hσ2 : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤ min (2 - 2 * σ) τ :=
  le_min_iff.mpr ⟨h σ τ hσ1 hσ2 hτ, largeValueExponent_le_tau hσ2 hτ⟩

/-- **Subdivision and the Montgomery conjecture** (blueprint Lemma `montgomery-subdivide`):
if `LV(σ, τ') ≤ 2 - 2σ` holds for all `0 ≤ τ' < τ₀`, then
`LV(σ, τ) ≤ max (2 - 2σ) (τ - τ₀ + 2 - 2σ)` for all `τ ≥ 0`. -/
theorem largeValueExponent_le_max_of_lt {σ τ₀ τ : ℝ} (hσ : σ ≤ 1) (hτ : 0 ≤ τ)
    (h : ∀ τ' : ℝ, 0 ≤ τ' → τ' < τ₀ → largeValueExponent σ τ' ≤ 2 - 2 * σ) :
    largeValueExponent σ τ ≤ max (2 - 2 * σ) (τ - τ₀ + 2 - 2 * σ) := by
  rcases le_or_gt τ₀ 0 with hτ₀ | hτ₀
  · refine (largeValueExponent_le_tau hσ hτ).trans ?_
    refine le_trans ?_ (le_max_right _ _)
    linarith
  · rcases lt_or_ge τ τ₀ with hlt | hge
    · exact (h τ hτ hlt).trans (le_max_left _ _)
    · refine le_trans ?_ (le_max_right _ _)
      apply le_of_forall_pos_le_add
      intro ε hε
      let δ := min (ε / 2) (τ₀ / 2)
      have hδpos : 0 < δ := lt_min (half_pos hε) (half_pos hτ₀)
      have hδε : δ ≤ ε / 2 := min_le_left _ _
      have hδτ₀ : δ ≤ τ₀ / 2 := min_le_right _ _
      let τ' := τ₀ - δ
      have hτ'0 : 0 ≤ τ' := by dsimp [τ']; linarith
      have hτ'lt : τ' < τ₀ := by dsimp [τ']; linarith
      have hτ'le : τ' ≤ τ := by dsimp [τ']; linarith
      have hsub := largeValueExponent_le_add_sub hσ hτ'le
      have hbase := h τ' hτ'0 hτ'lt
      dsimp [τ'] at hsub
      linarith

end Expdb

end
