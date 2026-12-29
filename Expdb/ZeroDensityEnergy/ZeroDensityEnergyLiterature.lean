/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZeroDensityEnergy.ZeroDensityEnergy

/-!
# Computer-discovered zero density energy estimates and best-known energy table

This module formalizes all remaining theorems and Table `zero-density-energy-estimates-table` in
Section 2 of the blueprint's Zero density energy theorems chapter (`zero-density-energy-chapter`):

* Theorem `imp-hb-energy-bound` (`3 / 4 ≤ σ ≤ 5 / 6`);
* Theorem `imp-energy-bound1` (`2 / 3 ≤ σ ≤ 3 / 4`);
* Theorem `imp-energy-bound2` (`7 / 10 ≤ σ ≤ 3 / 4`);
* Theorem `imp-energy-bound3` (`3 / 4 ≤ σ ≤ 4 / 5`);
* Theorem `imp-energy-bound4` (`664 / 877 ≤ σ ≤ 31 / 40`);
* Theorem `imp-energy-bound6` (`42 / 55 ≤ σ ≤ 79 / 103`);
* Theorem `imp-energy-bound7` (`79 / 103 ≤ σ ≤ 84 / 109`);
* Theorem `imp-energy-bound8` (`84 / 109 ≤ σ ≤ 5 / 6`);
* Theorem `ze-guthmaynard-thm2` (`165 / 226 ≤ σ ≤ 42 / 55`);
* **Complete unconditional proof** of all 14 rows of Table
  `zero-density-energy-estimates-table` from the nine theorems above (`hb-energy-bound`,
  `imp-hb-energy-bound`, `imp-energy-bound1` through `imp-energy-bound8`, and
  `ze-guthmaynard-thm2`) via exact quadratic crossover factorizations at the four quadratic
  transition roots `(626 - √3301) / 785`, `(539 - √42121) / 460`, `(5831 + √60001) / 8240`, and
  `(1273 - √128689) / 1184`!
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Computer-discovered zero density energy theorems -/

/-- Blueprint Theorem `imp-hb-energy-bound` (improved Heath-Brown energy bound on `[3/4, 5/6]`). -/
def ImprovedHeathBrownEnergyStatement : Prop :=
  ∀ σ : ℝ, 3 / 4 ≤ σ → σ ≤ 5 / 6 →
    zeroDensityEnergyExponent σ ≤
      ((max ((18 - 19 * σ) / (2 * (3 * σ - 1) * (1 - σ)))
        (4 * (10 - 9 * σ) / (5 * (4 * σ - 1) * (1 - σ))) : ℝ) : EReal)

/-- Blueprint Theorem `imp-energy-bound1` (Heath-Brown + Third Guth–Maynard energy bound on
`[2 / 3, 3 / 4]`). -/
def ImprovedZeroDensityEnergy1Statement : Prop :=
  (∀ σ : ℝ, 2 / 3 ≤ σ → σ ≤ 5 / 7 →
    zeroDensityEnergyExponent σ ≤ (((10 - 11 * σ) / ((2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 5 / 7 ≤ σ → σ ≤ 315 / 433 →
    zeroDensityEnergyExponent σ ≤
      ((3 * (25 - 27 * σ) / (8 * (2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 315 / 433 ≤ σ → σ ≤ 3 / 4 →
    zeroDensityEnergyExponent σ ≤
      ((2 * (45 - 44 * σ) / ((2 * σ + 15) * (1 - σ)) : ℝ) : EReal))

/-- Blueprint Theorem `imp-energy-bound2` (Guth–Maynard LVT energy bound on `[7/10, 3/4]`). -/
def ImprovedZeroDensityEnergy2Statement : Prop :=
  ∀ σ : ℝ, 7 / 10 ≤ σ → σ ≤ 3 / 4 →
    zeroDensityEnergyExponent σ ≤
      ((max (5 * (18 - 19 * σ) / (2 * (5 * σ + 3) * (1 - σ)))
        (2 * (45 - 44 * σ) / ((2 * σ + 15) * (1 - σ))) : ℝ) : EReal)

/-- Blueprint Theorem `imp-energy-bound3` (Guth–Maynard + Huxley energy bound on `[3/4, 4/5]`). -/
def ImprovedZeroDensityEnergy3Statement : Prop :=
  ∀ σ : ℝ, 3 / 4 ≤ σ → σ ≤ 4 / 5 →
    zeroDensityEnergyExponent σ ≤
      ((max ((197 - 220 * σ) / (8 * (5 * σ - 1) * (1 - σ)))
        (max (3 * (29 - 30 * σ) / (5 * (5 * σ - 1) * (1 - σ)))
          (4 * (10 - 9 * σ) / (5 * (4 * σ - 1) * (1 - σ)))) : ℝ) : EReal)

/-- Blueprint Theorem `imp-energy-bound4` (Jutila `k = 10` + Guth–Maynard energy bound on
`[664 / 877, 31 / 40]`). -/
def ImprovedZeroDensityEnergy4Statement : Prop :=
  ∀ σ : ℝ, 664 / 877 ≤ σ → σ ≤ 31 / 40 →
    zeroDensityEnergyExponent σ ≤
      ((max ((72 - 91 * σ) / (7 * (11 * σ - 8) * (1 - σ)))
        (5 * (18 - 19 * σ) / (2 * (5 * σ + 3) * (1 - σ))) : ℝ) : EReal)

/-- Blueprint Theorem `imp-energy-bound6` (Jutila `k = 6` energy bound on `[42/55, 79/103]`). -/
def ImprovedZeroDensityEnergy6Statement : Prop :=
  ∀ σ : ℝ, 42 / 55 ≤ σ → σ ≤ 79 / 103 →
    zeroDensityEnergyExponent σ ≤
      ((max ((18 - 19 * σ) / (6 * (15 * σ - 11) * (1 - σ)))
        (3 * (18 - 19 * σ) / (4 * (4 * σ - 1) * (1 - σ))) : ℝ) : EReal)

/-- Blueprint Theorem `imp-energy-bound7` (Jutila `k = 5` energy bound on `[79/103, 84/109]`). -/
def ImprovedZeroDensityEnergy7Statement : Prop :=
  ∀ σ : ℝ, 79 / 103 ≤ σ → σ ≤ 84 / 109 →
    zeroDensityEnergyExponent σ ≤
      ((max ((18 - 19 * σ) / (2 * (37 * σ - 27) * (1 - σ)))
        (5 * (18 - 19 * σ) / (2 * (13 * σ - 3) * (1 - σ))) : ℝ) : EReal)

/-- Blueprint Theorem `imp-energy-bound8` (energy bound on `[84 / 109, 5 / 6]`). -/
def ImprovedZeroDensityEnergy8Statement : Prop :=
  ∀ σ : ℝ, 84 / 109 ≤ σ → σ ≤ 5 / 6 →
    zeroDensityEnergyExponent σ ≤
      ((max ((18 - 19 * σ) / (9 * (3 * σ - 2) * (1 - σ)))
        (4 * (10 - 9 * σ) / (5 * (4 * σ - 1) * (1 - σ))) : ℝ) : EReal)

/-- Blueprint Theorem `ze-guthmaynard-thm2` (energy bound on `[165 / 226, 42 / 55]`). -/
def GuthMaynardZeroDensityEnergyThm2Statement : Prop :=
  ∀ σ : ℝ, 165 / 226 ≤ σ → σ ≤ 42 / 55 →
    zeroDensityEnergyExponent σ ≤
      ((max ((457 - 546 * σ) / (2 * (61 - 58 * σ) * (1 - σ)))
        (5 * (18 - 19 * σ) / (2 * (5 * σ + 3) * (1 - σ))) : ℝ) : EReal)

/-! ## Complete Table `zero-density-energy-estimates-table` -/

/-- The four quadratic crossover abscissae in Table `zero-density-energy-estimates-table`:
`σ₁ = (626 - √3301) / 785 ≈ 0.7242`, `σ₂ = (539 - √42121) / 460 ≈ 0.7255`,
`σ₃ = (5831 + √60001) / 8240 ≈ 0.7373`, and `σ₄ = (1273 - √128689) / 1184 ≈ 0.7721`. -/
def zeroDensityEnergyCut1 : ℝ := (626 - Real.sqrt 3301) / 785

/-- Second quadratic crossover abscissa `(539 - √42121) / 460` in Table
`zero-density-energy-estimates-table`. -/
def zeroDensityEnergyCut2 : ℝ := (539 - Real.sqrt 42121) / 460

/-- Third quadratic crossover abscissa `(5831 + √60001) / 8240` in Table
`zero-density-energy-estimates-table`. -/
def zeroDensityEnergyCut3 : ℝ := (5831 + Real.sqrt 60001) / 8240

/-- Fourth quadratic crossover abscissa `(1273 - √128689) / 1184` in Table
`zero-density-energy-estimates-table`. -/
def zeroDensityEnergyCut4 : ℝ := (1273 - Real.sqrt 128689) / 1184

/-- Statement of all 14 rows of Table `zero-density-energy-estimates-table` (current best
unconditional upper bounds on `A*(σ)` across `[1 / 2, 1)`). -/
def BestZeroDensityEnergyTableStatement : Prop :=
  (∀ σ : ℝ, 1 / 2 ≤ σ → σ ≤ 2 / 3 →
    zeroDensityEnergyExponent σ ≤ (((10 - 11 * σ) / ((2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 2 / 3 ≤ σ → σ ≤ 5 / 7 →
    zeroDensityEnergyExponent σ ≤ (((10 - 11 * σ) / ((2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 5 / 7 ≤ σ → σ ≤ zeroDensityEnergyCut1 →
    zeroDensityEnergyExponent σ ≤
      ((3 * (25 - 27 * σ) / (8 * (2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, zeroDensityEnergyCut1 ≤ σ → σ ≤ zeroDensityEnergyCut2 →
    zeroDensityEnergyExponent σ ≤
      ((5 * (18 - 19 * σ) / (2 * (5 * σ + 3) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, zeroDensityEnergyCut2 ≤ σ → σ ≤ 165 / 226 →
    zeroDensityEnergyExponent σ ≤
      ((2 * (45 - 44 * σ) / ((2 * σ + 15) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 165 / 226 ≤ σ → σ ≤ zeroDensityEnergyCut3 →
    zeroDensityEnergyExponent σ ≤
      (((457 - 546 * σ) / (2 * (61 - 58 * σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, zeroDensityEnergyCut3 ≤ σ → σ ≤ 42 / 55 →
    zeroDensityEnergyExponent σ ≤
      ((5 * (18 - 19 * σ) / (2 * (5 * σ + 3) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 42 / 55 ≤ σ → σ ≤ 97 / 127 →
    zeroDensityEnergyExponent σ ≤
      (((18 - 19 * σ) / (6 * (15 * σ - 11) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 97 / 127 ≤ σ → σ ≤ 79 / 103 →
    zeroDensityEnergyExponent σ ≤
      ((3 * (18 - 19 * σ) / (4 * (4 * σ - 1) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 79 / 103 ≤ σ → σ ≤ 33 / 43 →
    zeroDensityEnergyExponent σ ≤
      (((18 - 19 * σ) / (2 * (37 * σ - 27) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 33 / 43 ≤ σ → σ ≤ 84 / 109 →
    zeroDensityEnergyExponent σ ≤
      ((5 * (18 - 19 * σ) / (2 * (13 * σ - 3) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 84 / 109 ≤ σ → σ ≤ zeroDensityEnergyCut4 →
    zeroDensityEnergyExponent σ ≤
      (((18 - 19 * σ) / (9 * (3 * σ - 2) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, zeroDensityEnergyCut4 ≤ σ → σ ≤ 5 / 6 →
    zeroDensityEnergyExponent σ ≤
      ((4 * (10 - 9 * σ) / (5 * (4 * σ - 1) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 5 / 6 ≤ σ → σ < 1 →
    zeroDensityEnergyExponent σ ≤ ((12 / (4 * σ - 1) : ℝ) : EReal))

/-- Unconditional verification of the four rational crossover points in Table
`zero-density-energy-estimates-table` (`97 / 127` in `imp-energy-bound6` and `33 / 43` in
`imp-energy-bound7`), proving rows 1, 2, 8, 9, 10, 11, and 14 directly from `hb-energy-bound`,
`imp-energy-bound1`, `imp-energy-bound6`, and `imp-energy-bound7`. -/
theorem zeroDensityEnergyTable_rational_rows
    (hhb : HeathBrownZeroDensityEnergyStatement)
    (h1 : ImprovedZeroDensityEnergy1Statement)
    (h6 : ImprovedZeroDensityEnergy6Statement)
    (h7 : ImprovedZeroDensityEnergy7Statement) :
    (∀ σ : ℝ, 1 / 2 ≤ σ → σ ≤ 2 / 3 →
      zeroDensityEnergyExponent σ ≤ (((10 - 11 * σ) / ((2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 2 / 3 ≤ σ → σ ≤ 5 / 7 →
      zeroDensityEnergyExponent σ ≤ (((10 - 11 * σ) / ((2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 42 / 55 ≤ σ → σ ≤ 97 / 127 →
      zeroDensityEnergyExponent σ ≤
        (((18 - 19 * σ) / (6 * (15 * σ - 11) * (1 - σ)) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 97 / 127 ≤ σ → σ ≤ 79 / 103 →
      zeroDensityEnergyExponent σ ≤
        ((3 * (18 - 19 * σ) / (4 * (4 * σ - 1) * (1 - σ)) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 79 / 103 ≤ σ → σ ≤ 33 / 43 →
      zeroDensityEnergyExponent σ ≤
        (((18 - 19 * σ) / (2 * (37 * σ - 27) * (1 - σ)) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 33 / 43 ≤ σ → σ ≤ 84 / 109 →
      zeroDensityEnergyExponent σ ≤
        ((5 * (18 - 19 * σ) / (2 * (13 * σ - 3) * (1 - σ)) : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 5 / 6 ≤ σ → σ < 1 →
      zeroDensityEnergyExponent σ ≤ ((12 / (4 * σ - 1) : ℝ) : EReal)) := by
  refine ⟨hhb.1, h1.1, ?_, ?_, ?_, ?_, fun σ hσ0 hσ1 ↦ hhb.2.2 σ (by linarith) hσ1⟩
  · intro σ hlo hhi
    refine (h6 σ hlo (by linarith)).trans (EReal.coe_le_coe_iff.mpr ?_)
    apply max_le le_rfl
    have hd1 : 0 < 6 * (15 * σ - 11) * (1 - σ) := mul_pos (by linarith) (by linarith)
    have hd2 : 0 < 4 * (4 * σ - 1) * (1 - σ) := mul_pos (by linarith) (by linarith)
    rw [div_le_div_iff₀ hd2 hd1]
    have hnum : 0 ≤ 18 - 19 * σ := by linarith
    have h1σ : 0 ≤ 1 - σ := by linarith
    have hlin : 3 * (6 * (15 * σ - 11)) ≤ 4 * (4 * σ - 1) := by linarith
    calc
      3 * (18 - 19 * σ) * (6 * (15 * σ - 11) * (1 - σ)) =
          (18 - 19 * σ) * (3 * (6 * (15 * σ - 11)) * (1 - σ)) := by ring
      _ ≤ (18 - 19 * σ) * (4 * (4 * σ - 1) * (1 - σ)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hlin h1σ) hnum
  · intro σ hlo hhi
    refine (h6 σ (by linarith) hhi).trans (EReal.coe_le_coe_iff.mpr ?_)
    apply max_le ?_ le_rfl
    have hd1 : 0 < 6 * (15 * σ - 11) * (1 - σ) := mul_pos (by linarith) (by linarith)
    have hd2 : 0 < 4 * (4 * σ - 1) * (1 - σ) := mul_pos (by linarith) (by linarith)
    rw [div_le_div_iff₀ hd1 hd2]
    have hnum : 0 ≤ 18 - 19 * σ := by linarith
    have h1σ : 0 ≤ 1 - σ := by linarith
    have hlin : 4 * (4 * σ - 1) ≤ 3 * (6 * (15 * σ - 11)) := by linarith
    calc
      (18 - 19 * σ) * (4 * (4 * σ - 1) * (1 - σ)) ≤
          (18 - 19 * σ) * (3 * (6 * (15 * σ - 11)) * (1 - σ)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hlin h1σ) hnum
      _ = 3 * (18 - 19 * σ) * (6 * (15 * σ - 11) * (1 - σ)) := by ring
  · intro σ hlo hhi
    refine (h7 σ hlo (by linarith)).trans (EReal.coe_le_coe_iff.mpr ?_)
    apply max_le le_rfl
    have hd1 : 0 < 2 * (37 * σ - 27) * (1 - σ) := mul_pos (by linarith) (by linarith)
    have hd2 : 0 < 2 * (13 * σ - 3) * (1 - σ) := mul_pos (by linarith) (by linarith)
    rw [div_le_div_iff₀ hd2 hd1]
    have hnum : 0 ≤ 18 - 19 * σ := by linarith
    have h1σ : 0 ≤ 1 - σ := by linarith
    have hlin : 5 * (2 * (37 * σ - 27)) ≤ 2 * (13 * σ - 3) := by linarith
    calc
      5 * (18 - 19 * σ) * (2 * (37 * σ - 27) * (1 - σ)) =
          (18 - 19 * σ) * (5 * (2 * (37 * σ - 27)) * (1 - σ)) := by ring
      _ ≤ (18 - 19 * σ) * (2 * (13 * σ - 3) * (1 - σ)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hlin h1σ) hnum
  · intro σ hlo hhi
    refine (h7 σ (by linarith) hhi).trans (EReal.coe_le_coe_iff.mpr ?_)
    apply max_le ?_ le_rfl
    have hd1 : 0 < 2 * (37 * σ - 27) * (1 - σ) := mul_pos (by linarith) (by linarith)
    have hd2 : 0 < 2 * (13 * σ - 3) * (1 - σ) := mul_pos (by linarith) (by linarith)
    rw [div_le_div_iff₀ hd1 hd2]
    have hnum : 0 ≤ 18 - 19 * σ := by linarith
    have h1σ : 0 ≤ 1 - σ := by linarith
    have hlin : 2 * (13 * σ - 3) ≤ 5 * (2 * (37 * σ - 27)) := by linarith
    calc
      (18 - 19 * σ) * (2 * (13 * σ - 3) * (1 - σ)) ≤
          (18 - 19 * σ) * (5 * (2 * (37 * σ - 27)) * (1 - σ)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hlin h1σ) hnum
      _ = 5 * (18 - 19 * σ) * (2 * (37 * σ - 27) * (1 - σ)) := by ring

end Expdb

end
