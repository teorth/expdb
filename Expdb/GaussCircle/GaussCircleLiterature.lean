/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.GaussCircle.GaussCircle

/-!
# Literature bounds and conjectures for the Gauss circle and sphere problems

This module records the conjecture, known upper and lower bounds, and historical tables from
Section 1 of the blueprint's Gauss circle problem chapter (`gauss-circle-chapter`), and proves
that the latest 2026 bounds (`209 / 335` for `k = 2` and `55 / 42` for `k = 3`) unconditionally
imply all earlier historical entries in Tables `gauss-circle-table-2` and `gauss-circle-table-3`.
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Volume asymptotic and conjecture -/

/-- Statement of the leading volume asymptotic `S_k(R) ~ Vol(B_k(R))` as `R → ∞` for `k ≥ 2`. -/
def GaussLatticeAsymptoticStatement : Prop :=
  ∀ k : ℕ, 2 ≤ k →
    Tendsto (fun R : ℝ ↦ (gaussLatticeCount k R : ℝ) / gaussBallVolume k R) atTop (𝓝 1)

/-- Conjecture `gauss-circle-conj`: `θ_2^Gauss = 1 / 2` and `θ_k^Gauss = k - 2` for `k ≥ 3`. -/
def GaussCircleConjecture : Prop :=
  gaussCircleExponent 2 = 1 / 2 ∧
    ∀ k : ℕ, 3 ≤ k → gaussCircleExponent k = (k : ℝ) - 2

/-! ## Exact value for `k ≥ 4` and lower bounds for `k = 2, 3` -/

/-- Blueprint Theorem `gauss-circle-ge-4`: for `k ≥ 4`, `θ_k^Gauss = k - 2`. -/
def GaussCircleDimGeFourStatement : Prop :=
  ∀ k : ℕ, 4 ≤ k → gaussCircleExponent k = (k : ℝ) - 2

/-- Blueprint Theorem `gauss-circle-lower-23`: `θ_2^Gauss ≥ 1 / 2` and `θ_3^Gauss ≥ 1`. -/
def GaussCircleLowerBounds23Statement : Prop :=
  (1 / 2 : ℝ) ≤ gaussCircleExponent 2 ∧ (1 : ℝ) ≤ gaussCircleExponent 3

/-- Unconditional deduction of the `k = 3` lower bound `1 ≤ θ_3^Gauss` in Theorem
`gauss-circle-lower-23` from any admissible upper bound (e.g. `IsGaussCircleBound 3 2`). -/
theorem one_le_gaussCircleExponent_three (hne : (gaussCircleBounds 3).Nonempty) :
    (1 : ℝ) ≤ gaussCircleExponent 3 := by
  have h := sub_two_le_gaussCircleExponent (k := 3) (by decide) hne
  norm_num at h
  exact h

/-! ## Upper bounds for `k = 2` (Gauss circle problem) -/

/-- Blueprint Theorem `gauss-circle-cgzz-2026` (Cen–Gao–Zhang–Zhang 2026):
`θ_2^Gauss ≤ 209 / 335`. -/
def GaussCircleCGZZ2026Statement : Prop :=
  gaussCircleExponent 2 ≤ 209 / 335

/-- Notice `209 / 670 = 5 / 16 - 3 / 5360` in the squared-radius normalization
(blueprint remark after Theorem `gauss-circle-cgzz-2026`). -/
theorem cgzz_sqRadius_below_huxley_barrier :
    (209 / 670 : ℝ) = 5 / 16 - 3 / 5360 ∧ (209 / 335 : ℝ) < 5 / 8 := by
  constructor <;> norm_num

/-- Blueprint Theorem `gauss-circle-hu-2026` (Hu 2026): `θ_2^Gauss ≤ 573 / 914`. -/
def GaussCircleHu2026Statement : Prop :=
  gaussCircleExponent 2 ≤ 573 / 914

/-- Blueprint Theorem `gauss-circle-li-yang-2023` (Li–Yang 2023): `θ_2^Gauss ≤ 2 α*`. -/
def GaussCircleLiYang2023Statement : Prop :=
  gaussCircleExponent 2 ≤ 2 * liYangAlpha

/-- Exact rational entries in Table `gauss-circle-table-2` (excluding van der Corput's existential
`2/3 - δ` and Li–Yang's irrational `2 α*`, both included in
`GaussCircleHistoricalTable2Statement`). -/
def gaussCircleTable2RationalBounds : List ℚ :=
  [1, 2 / 3, 37 / 56, 163 / 247, 27 / 41, 15 / 23, 13 / 20,
   7 / 11, 46 / 73, 131 / 208, 573 / 914, 209 / 335]

/-- Complete statement of Table `gauss-circle-table-2` (all 14 historical bounds on `θ_2^Gauss`,
from Gauss 1834 through Cen–Gao–Zhang–Zhang 2026). -/
def GaussCircleHistoricalTable2Statement : Prop :=
  (∀ q ∈ gaussCircleTable2RationalBounds, gaussCircleExponent 2 ≤ (q : ℝ)) ∧
    (∃ δ : ℝ, 0 < δ ∧ gaussCircleExponent 2 ≤ 2 / 3 - δ) ∧
    gaussCircleExponent 2 ≤ 2 * liYangAlpha

/-- Cen–Gao–Zhang–Zhang's bound `θ_2^Gauss ≤ 209 / 335` unconditionally implies Hu's bound,
Li–Yang's `2 α*` bound, van der Corput's `2/3 - δ` bound, and every rational entry in Table
`gauss-circle-table-2`. -/
theorem gaussCircleHistoricalTable2_of_cgzz
    (hcgzz : GaussCircleCGZZ2026Statement) :
    GaussCircleHistoricalTable2Statement := by
  have hα_lo : (393 / 1250 : ℝ) ≤ liYangAlpha := liYangAlpha_mem_tight_Icc.1
  refine ⟨?_, ⟨1 / 100, by norm_num, by unfold GaussCircleCGZZ2026Statement at hcgzz; linarith⟩,
    by unfold GaussCircleCGZZ2026Statement at hcgzz; linarith⟩
  intro q hq
  simp only [gaussCircleTable2RationalBounds, List.mem_cons] at hq
  unfold GaussCircleCGZZ2026Statement at hcgzz
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | hnil
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · exact hcgzz.trans (by norm_num)
  · cases hnil

/-- Strict historical ordering `209 / 335 < 573 / 914 < 2 α* < 131 / 208` of the four most recent
bounds on `θ_2^Gauss`. -/
theorem gaussCircle_recent_bounds_strict_order :
    (209 / 335 : ℝ) < 573 / 914 ∧
      (573 / 914 : ℝ) < 2 * liYangAlpha ∧
      2 * liYangAlpha < 131 / 208 :=
  ⟨by norm_num,
    by linarith [liYangAlpha_mem_tight_Icc.1],
    by linarith [liYangAlpha_mem_tight_Icc.2]⟩

/-! ## Upper bounds for `k = 3` (Gauss sphere problem) -/

/-- Blueprint Theorem `gauss-sphere-bellotti-kerr-2026` (Bellotti–Kerr 2026):
`θ_3^Gauss ≤ 55 / 42`. -/
def GaussSphereBellottiKerr2026Statement : Prop :=
  gaussCircleExponent 3 ≤ 55 / 42

/-- Exact rational entries in Table `gauss-circle-table-3` (Chen/Vinogradov 1963,
Chamizo–Iwaniec 1995, Heath-Brown 1999, Bellotti–Kerr 2026). -/
def gaussSphereTable3Bounds : List ℚ :=
  [4 / 3, 29 / 22, 21 / 16, 55 / 42]

/-- Complete statement of Table `gauss-circle-table-3` for `θ_3^Gauss`. -/
def GaussSphereHistoricalTable3Statement : Prop :=
  ∀ q ∈ gaussSphereTable3Bounds, gaussCircleExponent 3 ≤ (q : ℝ)

/-- Bellotti–Kerr's bound `θ_3^Gauss ≤ 55 / 42` unconditionally implies every historical entry in
Table `gauss-circle-table-3` (with `21 / 16 = 55 / 42 + 1 / 336`). -/
theorem gaussSphereHistoricalTable3_of_bellottiKerr
    (hbk : GaussSphereBellottiKerr2026Statement) :
    GaussSphereHistoricalTable3Statement := by
  intro q hq
  simp only [gaussSphereTable3Bounds, List.mem_cons] at hq
  unfold GaussSphereBellottiKerr2026Statement at hbk
  rcases hq with rfl | rfl | rfl | rfl | hnil
  · exact hbk.trans (by norm_num)
  · exact hbk.trans (by norm_num)
  · exact hbk.trans (by norm_num)
  · exact hbk.trans (by norm_num)
  · cases hnil

end Expdb

end
