/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Mathlib.NumberTheory.Harmonic.ZetaAsymp
public import Mathlib.NumberTheory.LSeries.Nonvanishing

/-!
# Zero-free regions for the Riemann zeta function

This module formalizes the basic definitions, symmetry properties, critical-strip formulation of
the Riemann hypothesis, and non-vanishing on the `1`-line from the blueprint's Zero free regions
chapter (`zerofree-chapter`).
-/

@[expose] public section

open Complex

noncomputable section

namespace Expdb

/-! ## Definition and basic symmetries -/

/-- A subset `D ⊆ ℂ` is a zero-free region for the Riemann zeta function if `ζ(s) ≠ 0` for all
`s ∈ D` (blueprint Definition `zeta-zero-free-def`). -/
def IsZeroFreeRegion (D : Set ℂ) : Prop :=
  ∀ s ∈ D, riemannZeta s ≠ 0

/-- Every point of a zero-free region has non-vanishing zeta value. -/
theorem mem_of_isZeroFreeRegion {D : Set ℂ} (hD : IsZeroFreeRegion D) {s : ℂ} (hs : s ∈ D) :
    riemannZeta s ≠ 0 :=
  hD s hs

/-- Non-vanishing of `ζ` is preserved under complex conjugation. -/
theorem riemannZeta_ne_zero_conj {s : ℂ} (h : riemannZeta s ≠ 0) :
    riemannZeta (starRingEnd ℂ s) ≠ 0 := by
  rw [riemannZeta_conj]
  exact (map_ne_zero (starRingEnd ℂ)).mpr h

/-- Symmetry about the real axis: if `ζ(σ + i t) ≠ 0`, then `ζ(σ - i t) ≠ 0`
(blueprint Lemma `zero-free-basic-lem` (i)). -/
theorem riemannZeta_ne_zero_sub_im {σ t : ℝ}
    (h : riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0) :
    riemannZeta ((σ : ℂ) - (t : ℂ) * I) ≠ 0 := by
  have hconj : starRingEnd ℂ ((σ : ℂ) + (t : ℂ) * I) = (σ : ℂ) - (t : ℂ) * I := by
    simp [sub_eq_add_neg]
  rw [← hconj]
  exact riemannZeta_ne_zero_conj h

/-- Symmetry about the critical line `Re s = 1 / 2`: for `0 ≤ σ ≤ 1`, if `ζ(σ + i t) ≠ 0`, then
`ζ(1 - σ + i t) ≠ 0` (blueprint Lemma `zero-free-basic-lem` (ii)). -/
theorem riemannZeta_ne_zero_one_sub_re {σ t : ℝ}
    (hσ0 : 0 ≤ σ) (hσ1 : σ ≤ 1)
    (h : riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0) :
    riemannZeta (((1 - σ : ℝ) : ℂ) + (t : ℂ) * I) ≠ 0 := by
  rcases eq_or_lt_of_le hσ0 with rfl | hσpos
  · apply riemannZeta_ne_zero_of_one_le_re
    simp
  rcases eq_or_lt_of_le hσ1 with rfl | hσlt1
  · intro hzero
    have hre : ((((1 - (1 : ℝ) : ℝ) : ℂ) + (t : ℂ) * I)).re ≤ 0 := by simp
    obtain ⟨n, hn⟩ := (riemannZeta_eq_zero_iff_of_re_nonpos hre).mp hzero
    have hre_eq : (0 : ℝ) = -2 * ((n : ℝ) + 1) := by
      have h1 := congr_arg Complex.re hn
      simp at h1
      linarith
    have hn_nonneg : (0 : ℝ) ≤ (n : ℝ) := Nat.cast_nonneg n
    linarith
  · intro hzero
    let s : ℂ := (σ : ℂ) + (t : ℂ) * I
    let w : ℂ := 1 - s
    have hw_eq : w = starRingEnd ℂ (((1 - σ : ℝ) : ℂ) + (t : ℂ) * I) := by
      dsimp [w, s]
      push_cast
      simp
      ring
    have hw_zero : riemannZeta w = 0 := by
      rw [hw_eq, riemannZeta_conj]
      exact (map_eq_zero (starRingEnd ℂ)).mpr hzero
    have hw_re : w.re = 1 - σ := by
      dsimp [w, s]
      simp
    have hw_not_neg_nat : ∀ n : ℕ, w ≠ -(n : ℂ) := by
      intro n hwn
      have hre_eq := congr_arg Complex.re hwn
      rw [hw_re] at hre_eq
      simp only [neg_re, natCast_re] at hre_eq
      have hn_nonneg : (0 : ℝ) ≤ (n : ℝ) := Nat.cast_nonneg n
      linarith
    have hw_ne_one : w ≠ 1 := by
      intro hw1
      have hre_eq := congr_arg Complex.re hw1
      rw [hw_re, one_re] at hre_eq
      linarith
    have hs_eq : 1 - w = s := by
      dsimp [w]
      ring
    have hs_zero : riemannZeta s = 0 := by
      rw [← hs_eq, riemannZeta_one_sub hw_not_neg_nat hw_ne_one, hw_zero, mul_zero]
    exact h hs_zero

/-- Non-vanishing of `ζ(s)` in the half-plane `Re s > 1`
(blueprint Lemma `zero-free-basic-lem` (iii)). -/
theorem riemannZeta_ne_zero_of_one_lt_re {s : ℂ} (hs : 1 < s.re) :
    riemannZeta s ≠ 0 :=
  riemannZeta_ne_zero_of_one_le_re hs.le

/-- Combined basic properties of zero-free regions for `ζ`
(blueprint Lemma `zero-free-basic-lem`). -/
theorem zeroFreeRegion_basic :
    (∀ σ t : ℝ,
      riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0 →
        riemannZeta ((σ : ℂ) - (t : ℂ) * I) ≠ 0) ∧
    (∀ σ t : ℝ, 0 ≤ σ → σ ≤ 1 →
      riemannZeta ((σ : ℂ) + (t : ℂ) * I) ≠ 0 →
        riemannZeta (((1 - σ : ℝ) : ℂ) + (t : ℂ) * I) ≠ 0) ∧
    (∀ s : ℂ, 1 < s.re → riemannZeta s ≠ 0) :=
  ⟨fun _ _ ↦ riemannZeta_ne_zero_sub_im,
    fun _ _ ↦ riemannZeta_ne_zero_one_sub_re,
    fun _ ↦ riemannZeta_ne_zero_of_one_lt_re⟩

/-! ## The Riemann hypothesis and non-vanishing on the `1`-line -/

/-- A complex number `ρ` is a non-trivial zero of `ζ` if `ζ(ρ) = 0` and `0 < Re ρ < 1`. -/
def IsNontrivialZetaZero (ρ : ℂ) : Prop :=
  riemannZeta ρ = 0 ∧ 0 < ρ.re ∧ ρ.re < 1

/-- The critical-strip formulation of the Riemann hypothesis: every non-trivial zero of `ζ` in
`0 < Re ρ < 1` satisfies `Re ρ = 1 / 2` (blueprint Conjecture `rh`). -/
def RiemannHypothesisStrip : Prop :=
  ∀ ρ : ℂ, IsNontrivialZetaZero ρ → ρ.re = 1 / 2

/-- Equivalence between the blueprint's critical-strip formulation `RiemannHypothesisStrip` and
Mathlib's `RiemannHypothesis`. -/
theorem riemannHypothesisStrip_iff_riemannHypothesis :
    RiemannHypothesisStrip ↔ RiemannHypothesis := by
  constructor
  · intro h s hzero hnot_triv hne1
    have hre_pos : 0 < s.re := by
      by_contra hle
      have hle' : s.re ≤ 0 := le_of_not_gt hle
      exact hnot_triv ((riemannZeta_eq_zero_iff_of_re_nonpos hle').mp hzero)
    have hre_lt1 : s.re < 1 := by
      by_contra hge
      have hge' : 1 ≤ s.re := le_of_not_gt hge
      exact riemannZeta_ne_zero_of_one_le_re hge' hzero
    exact h s ⟨hzero, hre_pos, hre_lt1⟩
  · intro h ρ ⟨hzero, hpos, hlt1⟩
    apply h ρ hzero
    · rintro ⟨n, rfl⟩
      have hpos' : (0 : ℝ) < -2 * ((n : ℝ) + 1) := by
        simpa using hpos
      have hn : (0 : ℝ) ≤ (n : ℝ) := Nat.cast_nonneg n
      linarith
    · intro h1
      rw [h1, one_re] at hlt1
      linarith

/-- De la Vallée Poussin and Hadamard's theorem on non-vanishing on the `1`-line:
`ζ(1 + i t) ≠ 0` for every real `t` (blueprint Theorem `zfr-one-line`). -/
theorem riemannZeta_ne_zero_one_add_mul_I (t : ℝ) :
    riemannZeta (1 + (t : ℂ) * I) ≠ 0 := by
  apply riemannZeta_ne_zero_of_one_le_re
  simp

/-- The closed half-plane `{s ∈ ℂ | 1 ≤ Re s}` is a zero-free region for `ζ`. -/
theorem isZeroFreeRegion_one_le_re :
    IsZeroFreeRegion {s : ℂ | 1 ≤ s.re} :=
  fun _ hs ↦ riemannZeta_ne_zero_of_one_le_re hs

end Expdb

end
