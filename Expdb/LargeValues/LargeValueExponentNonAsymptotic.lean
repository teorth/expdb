/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.LargeValues.LargeValueExponent

/-!
# Non-asymptotic characterization of the large value exponent

This module formalizes Lemma `lv-asymp` from the blueprint's Large value estimates chapter
(`largevalue-chapter`), proving the equivalence between `LV(σ, τ) ≤ ρ` and the uniform fixed-scale
`ε`–`δ` bound on large value patterns.
-/

@[expose] public section

open Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-- The fixed-parameter `ε`–`δ` large value bound from blueprint Lemma `lv-asymp`. -/
def IsLargeValueBoundNonAsymptotic (σ τ ρ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C : ℝ, 1 ≤ C ∧
      ∃ δ : ℝ, 0 < δ ∧
        ∀ P : LargeValuePattern,
          C ≤ P.N →
          P.N ^ (τ - δ) ≤ P.T → P.T ≤ P.N ^ (τ + δ) →
          P.N ^ (σ - δ) ≤ P.V → P.V ≤ P.N ^ (σ + δ) →
          (P.W.card : ℝ) ≤ C * P.N ^ (ρ + ε)

private theorem isLargeValueBound_of_nonAsymptotic {σ τ ρ : ℝ}
    (hbound : IsLargeValueBoundNonAsymptotic σ τ ρ) :
    IsLargeValueBound σ τ ρ := by
  intro P hNunb hT hV
  have hN1 : ∀ i, 1 ≤ (P i).N := fun i ↦ (P i).one_le_N
  apply (isPowerBounded_iff_forall_pos
    (fun i ↦ ((P i).W.card : ℝ)) (fun i ↦ (P i).N) ρ hN1 hNunb).2
  intro ε hε
  obtain ⟨C, _, δ, hδ, hfixed⟩ := hbound ε hε
  have hNC : ∀ᶠ i in atTop, C ≤ (P i).N := by
    have hnorm := (VariableObject.isUnbounded_iff_forall_eventually_norm_ge
      (fun i ↦ (P i).N)).1 hNunb C
    filter_upwards [hnorm] with i hi
    simpa [Real.norm_of_nonneg (zero_le_one.trans (hN1 i))] using hi
  have hTbetween := hT.eventually_between (Eventually.of_forall hN1) hδ
  have hVbetween := hV.eventually_between (Eventually.of_forall hN1) hδ
  refine Asymptotics.IsBigO.of_bound C ?_
  filter_upwards [hNC, hTbetween, hVbetween] with i hiN hiT hiV
  rw [Real.norm_of_nonneg (Nat.cast_nonneg _),
    Real.norm_of_nonneg (Real.rpow_nonneg (zero_le_one.trans (hN1 i)) _)]
  exact hfixed (P i) hiN hiT.1 hiT.2 hiV.1 hiV.2

private theorem nonAsymptotic_of_isLargeValueBound {σ τ ρ : ℝ}
    (hbound : IsLargeValueBound σ τ ρ) :
    IsLargeValueBoundNonAsymptotic σ τ ρ := by
  intro ε hε
  by_contra hfailure
  push Not at hfailure
  let C : VariableObject ℝ := fun i ↦ (i : ℝ) + 2
  let δ : VariableObject ℝ := fun i ↦ 1 / ((i : ℝ) + 1)
  have hCone : ∀ i, 1 ≤ C i := fun i ↦ by
    dsimp [C]
    have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    linarith
  have hδpos : ∀ i, 0 < δ i := fun i ↦ by
    dsimp [δ]
    positivity
  choose P hCN hTlow hThigh hVlow hVhigh hviolate using fun i ↦
    hfailure (C i) (hCone i) (δ i) (hδpos i)
  have hN1 : ∀ i, 1 ≤ (P i).N := fun i ↦ (P i).one_le_N
  have hNunb : VariableObject.IsUnbounded (fun i ↦ (P i).N) := by
    apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge (fun i ↦ (P i).N)).2
    intro D
    obtain ⟨k : ℕ, hk : D ≤ (k : ℝ)⟩ := exists_nat_ge D
    filter_upwards [eventually_ge_atTop k] with i hi
    rw [Real.norm_of_nonneg (zero_le_one.trans (hN1 i))]
    calc
      D ≤ (k : ℝ) := hk
      _ ≤ (i : ℝ) := by exact_mod_cast hi
      _ ≤ C i := by dsimp [C]; linarith
      _ ≤ (P i).N := hCN i
  have hδinf : δ.IsInfinitesimal := by
    rw [VariableObject.IsInfinitesimal]
    convert (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)) using 1
    ext i
    rw [Real.norm_of_nonneg (hδpos i).le]
  have hTasym : IsPowerAsymptotic (fun i ↦ (P i).T) (fun i ↦ (P i).N) τ :=
    isPowerAsymptotic_of_between_of_infinitesimal (fun i ↦ (P i).one_lt_N)
      (fun i ↦ (P i).T_pos) hδinf (fun i ↦ ⟨hTlow i, hThigh i⟩)
  have hVasym : IsPowerAsymptotic (fun i ↦ (P i).V) (fun i ↦ (P i).N) σ :=
    isPowerAsymptotic_of_between_of_infinitesimal (fun i ↦ (P i).one_lt_N)
      (fun i ↦ (P i).V_pos) hδinf (fun i ↦ ⟨hVlow i, hVhigh i⟩)
  have hpb := hbound P hNunb hTasym hVasym
  have hO := (isPowerBounded_iff_forall_pos
    (fun i ↦ ((P i).W.card : ℝ)) (fun i ↦ (P i).N) ρ hN1 hNunb).1
    hpb (ε / 2) (half_pos hε)
  obtain ⟨K, _, hK⟩ := hO.exists_pos
  have hCK : ∀ᶠ i in atTop, K ≤ C i := by
    obtain ⟨k : ℕ, hk : K ≤ (k : ℝ)⟩ := exists_nat_ge K
    filter_upwards [eventually_ge_atTop k] with i hi
    calc
      K ≤ (k : ℝ) := hk
      _ ≤ (i : ℝ) := by exact_mod_cast hi
      _ ≤ C i := by dsimp [C]; linarith
  obtain ⟨i, hiK, hiCK⟩ := (hK.bound.and hCK).exists
  have hcard : ((P i).W.card : ℝ) ≤ K * (P i).N ^ (ρ + ε / 2) := by
    simpa only [Real.norm_of_nonneg (Nat.cast_nonneg _),
      Real.norm_of_nonneg (Real.rpow_nonneg (zero_le_one.trans (hN1 i)) _)] using hiK
  have hdom : ((P i).W.card : ℝ) ≤ C i * (P i).N ^ (ρ + ε) := by
    calc
      ((P i).W.card : ℝ) ≤ K * (P i).N ^ (ρ + ε / 2) := hcard
      _ ≤ C i * (P i).N ^ (ρ + ε / 2) :=
        mul_le_mul_of_nonneg_right hiCK (Real.rpow_nonneg (zero_le_one.trans (hN1 i)) _)
      _ ≤ C i * (P i).N ^ (ρ + ε) :=
        mul_le_mul_of_nonneg_left
          (Real.rpow_le_rpow_of_exponent_le (hN1 i) (by linarith))
          (zero_le_one.trans (hCone i))
  exact (not_lt_of_ge hdom) (hviolate i)

/-- Equivalence between asymptotic and non-asymptotic admissibility of a large value bound. -/
theorem isLargeValueBound_iff_nonAsymptotic {σ τ ρ : ℝ} :
    IsLargeValueBound σ τ ρ ↔ IsLargeValueBoundNonAsymptotic σ τ ρ :=
  ⟨nonAsymptotic_of_isLargeValueBound, isLargeValueBound_of_nonAsymptotic⟩

/-- Non-asymptotic characterization of the large value exponent (blueprint Lemma `lv-asymp`). -/
theorem largeValueExponent_le_iff_nonAsymptotic {σ τ ρ : ℝ} (hσ : σ ≤ 1) :
    largeValueExponent σ τ ≤ ρ ↔ IsLargeValueBoundNonAsymptotic σ τ ρ := by
  rw [largeValueExponent_le_iff hσ, isLargeValueBound_iff_nonAsymptotic]

end Expdb

end
