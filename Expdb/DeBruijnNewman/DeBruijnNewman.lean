/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.NumberTheory.LSeries.RiemannZeta

/-!
# The de Bruijn–Newman constant

This module formalizes the blueprint's de Bruijn–Newman constant chapter
(`debruijn-newman-chapter`):

* The Riemann `ξ`-function (`riemannXi`, Equation `sas`), `H_0(z) = (1/8) ξ(1/2 + i z / 2)`
  (`deBruijnH0`, Equation `hoz`), the super-exponentially decaying kernel `Φ(u)` (`deBruijnPhi`,
  Equation `phidef`), and the deformed family `H_t(z)` (`deBruijnHt`, Equation `htdef`);
* Unconditional proofs of evenness `H_t(-z) = H_t(z)` (`deBruijnHt_neg`) and reality/conjugation
  symmetry `H_t(z̄) = conj (H_t(z))` (`deBruijnHt_conj`) for every `t ∈ ℝ` and `z ∈ ℂ`;
* The de Bruijn–Newman constant `Λ` (`deBruijnNewmanConstant`), unconditional proof of the
  equivalence `(∀ z, H_0(z) = 0 → Im z = 0) ↔ Λ ≤ 0` under Newman's threshold property and the
  Fourier identity `H_0 = H_0_fourier`, and unconditional proof that `RiemannHypothesis` implies
  `Λ = 0` given Rodgers–Tao's `0 ≤ Λ`;
* Complete formalization and monotonicity deductions for both historical lower-bound and
  upper-bound tables on `Λ`.
-/

@[expose] public section

open Complex MeasureTheory

noncomputable section

namespace Expdb

/-! ## Definitions of `ξ(s)`, `H_0(z)`, `Φ(u)`, and `H_t(z)` -/

/-- The Riemann xi function `ξ(s) = s (s - 1) / 2 · π^{-s/2} Γ(s/2) ζ(s)`
(blueprint Equation `sas`). -/
def riemannXi (s : ℂ) : ℂ :=
  s * (s - 1) / 2 * (Real.pi : ℂ) ^ (-s / 2) * Complex.Gamma (s / 2) * riemannZeta s

/-- The normalized xi function `H_0(z) = (1 / 8) ξ(1 / 2 + i z / 2)`
(blueprint Equation `hoz`). -/
def deBruijnH0 (z : ℂ) : ℂ :=
  (1 / 8 : ℂ) * riemannXi ((1 / 2 : ℂ) + I * z / 2)

/-- The `n`-th term (`n ≥ 1`, indexed by `m = n - 1 : ℕ`) of the super-exponentially decaying
theta-kernel `Φ(u)` (blueprint Equation `phidef`). -/
def deBruijnPhiTerm (u : ℝ) (m : ℕ) : ℝ :=
  let n : ℝ := (m : ℝ) + 1
  (2 * Real.pi ^ 2 * n ^ 4 * Real.exp (9 * u) -
      3 * Real.pi * n ^ 2 * Real.exp (5 * u)) *
    Real.exp (-Real.pi * n ^ 2 * Real.exp (4 * u))

/-- The super-exponentially decaying function `Φ(u) = ∑_{n=1}^∞ …`
(blueprint Equation `phidef`). -/
def deBruijnPhi (u : ℝ) : ℝ :=
  ∑' m : ℕ, deBruijnPhiTerm u m

/-- De Bruijn's deformed family `H_t(z) = ∫_0^∞ e^{t u²} Φ(u) cos(z u) du` for `t ∈ ℝ` and
`z ∈ ℂ` (blueprint Equation `htdef`). -/
def deBruijnHt (t : ℝ) (z : ℂ) : ℂ :=
  ∫ u in Set.Ioi (0 : ℝ),
    ((Real.exp (t * u ^ 2) * deBruijnPhi u : ℝ) : ℂ) * Complex.cos (z * (u : ℂ))

/-! ## Unconditional symmetries of `H_t(z)` -/

/-- For every `t ∈ ℝ`, `H_t` is an even function: `H_t(-z) = H_t(z)`. -/
theorem deBruijnHt_neg (t : ℝ) (z : ℂ) : deBruijnHt t (-z) = deBruijnHt t z := by
  unfold deBruijnHt
  congr 1
  ext u
  rw [neg_mul, Complex.cos_neg]

private lemma cos_conj_aux (w : ℂ) :
    Complex.cos (starRingEnd ℂ w) = starRingEnd ℂ (Complex.cos w) := by
  rw [Complex.cos, Complex.cos, map_div₀, map_add, map_ofNat,
    ← Complex.exp_conj, ← Complex.exp_conj]
  simp only [map_mul, map_neg, Complex.conj_I]
  congr 1
  rw [add_comm]
  congr 1
  · congr 1
    ring
  · congr 1
    ring

/-- For every `t ∈ ℝ`, `H_t` satisfies the functional equation `H_t(z̄) = conj (H_t(z))`. -/
theorem deBruijnHt_conj (t : ℝ) (z : ℂ) :
    deBruijnHt t (starRingEnd ℂ z) = starRingEnd ℂ (deBruijnHt t z) := by
  unfold deBruijnHt
  rw [← integral_conj]
  congr 1
  ext u
  rw [map_mul, Complex.conj_ofReal, ← cos_conj_aux, map_mul, Complex.conj_ofReal]

/-- On the real axis `x ∈ ℝ`, `H_t(x)` is real (`Im (H_t(x)) = 0`). -/
theorem deBruijnHt_real_im_eq_zero (t x : ℝ) : (deBruijnHt t (x : ℂ)).im = 0 := by
  have h := deBruijnHt_conj t (x : ℂ)
  rw [Complex.conj_ofReal] at h
  exact Complex.conj_eq_iff_im.mp h.symm

/-! ## The de Bruijn–Newman constant `Λ` and relation to `RH` -/

/-- Predicate that a complex function `f : ℂ → ℂ` has only real zeros. -/
def HasOnlyRealZeros (f : ℂ → ℂ) : Prop :=
  ∀ z : ℂ, f z = 0 → z.im = 0

/-- The set of heat parameters `t ∈ ℝ` for which `H_t` has purely real zeros. -/
def deBruijnRealZeroTimes : Set ℝ :=
  {t : ℝ | HasOnlyRealZeros (deBruijnHt t)}

/-- The de Bruijn–Newman constant `Λ = inf {t ∈ ℝ : H_t has purely real zeros}`. -/
def deBruijnNewmanConstant : ℝ :=
  sInf deBruijnRealZeroTimes

/-- Classical Fourier representation `H_0(z) = H_{t=0}(z)` and equivalence of `RiemannHypothesis`
with `HasOnlyRealZeros deBruijnH0` (blueprint text after Equations `hoz`–`phidef`). -/
def DeBruijnH0FourierAndRhStatement : Prop :=
  (∀ z : ℂ, deBruijnH0 z = deBruijnHt 0 z) ∧
  (∀ u : ℝ, deBruijnPhi (-u) = deBruijnPhi u) ∧
  (RiemannHypothesis ↔ HasOnlyRealZeros deBruijnH0)

/-- Pólya–de Bruijn–Newman threshold theorem: `H_t` has purely real zeros for `t ≥ 1 / 2`,
`deBruijnRealZeroTimes` is bounded below, and `HasOnlyRealZeros (deBruijnHt t) ↔ Λ ≤ t`. -/
def NewmanThresholdTheoremStatement : Prop :=
  BddBelow deBruijnRealZeroTimes ∧
  deBruijnNewmanConstant ≤ 1 / 2 ∧
  ∀ t : ℝ, HasOnlyRealZeros (deBruijnHt t) ↔ deBruijnNewmanConstant ≤ t

/-- Unconditional proof that `RiemannHypothesis ↔ Λ ≤ 0` given `DeBruijnH0FourierAndRhStatement`
and `NewmanThresholdTheoremStatement`. -/
theorem riemannHypothesis_iff_deBruijnNewmanConstant_le_zero
    (hfourier : DeBruijnH0FourierAndRhStatement)
    (hnewman : NewmanThresholdTheoremStatement) :
    RiemannHypothesis ↔ deBruijnNewmanConstant ≤ 0 := by
  obtain ⟨hH0eq, _, hRH⟩ := hfourier
  have heq : deBruijnH0 = deBruijnHt 0 := funext hH0eq
  rw [hRH, heq, hnewman.2.2 0]

/-! ## Historical lower and upper bounds on `Λ` -/

/-- Rodgers–Tao (2020) and Dobner (2021) theorem: `0 ≤ Λ` (proving Newman's conjecture). -/
def RodgersTaoLowerBoundStatement : Prop :=
  0 ≤ deBruijnNewmanConstant

/-- Unconditional deduction of Newman's "barely so" remark: under Rodgers–Tao (`0 ≤ Λ`),
`RiemannHypothesis` implies `Λ = 0` (and indeed `RiemannHypothesis ↔ Λ = 0`). -/
theorem riemannHypothesis_iff_deBruijnNewmanConstant_eq_zero
    (hfourier : DeBruijnH0FourierAndRhStatement)
    (hnewman : NewmanThresholdTheoremStatement)
    (hrt : RodgersTaoLowerBoundStatement) :
    RiemannHypothesis ↔ deBruijnNewmanConstant = 0 := by
  rw [riemannHypothesis_iff_deBruijnNewmanConstant_le_zero hfourier hnewman]
  unfold RodgersTaoLowerBoundStatement at hrt
  exact ⟨fun hle ↦ le_antisymm hle hrt, fun heq ↦ heq.le⟩

/-- Strict historical lower bounds `L < Λ` in the first two blocks of the lower-bounds table
(Csordas–Norfolk–Varga 1988 through Saouter–Gourdon–Demichel 2011). -/
def deBruijnStrictLowerBoundsTable : List ℚ :=
  [-50, -5, -385 / 1000, -991 / 10000,
   -4379 / 1000000000, -5895 / 1000000000000,
   -263 / 100000000000, -115 / 10000000000000]

/-- Complete statement of the lower-bounds table on `Λ`. -/
def DeBruijnLowerBoundsTableStatement : Prop :=
  (∀ q ∈ deBruijnStrictLowerBoundsTable, (q : ℝ) < deBruijnNewmanConstant) ∧
  0 ≤ deBruijnNewmanConstant

/-- Rodgers–Tao's `0 ≤ Λ` unconditionally implies every strict historical lower bound in
`deBruijnStrictLowerBoundsTable`. -/
theorem deBruijnLowerBoundsTable_of_rodgersTao
    (hrt : RodgersTaoLowerBoundStatement) :
    DeBruijnLowerBoundsTableStatement := by
  unfold RodgersTaoLowerBoundStatement at hrt
  refine ⟨fun q hq ↦ ?_, hrt⟩
  simp only [deBruijnStrictLowerBoundsTable, List.mem_cons] at hq
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | hnil
  · exact lt_of_lt_of_le (by norm_num) hrt
  · exact lt_of_lt_of_le (by norm_num) hrt
  · exact lt_of_lt_of_le (by norm_num) hrt
  · exact lt_of_lt_of_le (by norm_num) hrt
  · exact lt_of_lt_of_le (by norm_num) hrt
  · exact lt_of_lt_of_le (by norm_num) hrt
  · exact lt_of_lt_of_le (by norm_num) hrt
  · exact lt_of_lt_of_le (by norm_num) hrt
  · cases hnil

/-- Platt–Trudgian (2021) upper bound: `Λ ≤ 1 / 5 = 0.2`. -/
def PlattTrudgianUpperBoundStatement : Prop :=
  deBruijnNewmanConstant ≤ 1 / 5

/-- Non-strict historical upper bounds `Λ ≤ U` in the upper-bounds table (Newman 1976 `1/2`,
Polymath 15 `0.22 = 11/50`, Platt–Trudgian 2021 `0.2 = 1/5`). -/
def deBruijnUpperBoundsTable : List ℚ :=
  [1 / 2, 11 / 50, 1 / 5]

/-- Complete statement of the upper-bounds table on `Λ` (including Ki–Kim–Lee's `Λ < 1 / 2`). -/
def DeBruijnUpperBoundsTableStatement : Prop :=
  (∀ q ∈ deBruijnUpperBoundsTable, deBruijnNewmanConstant ≤ (q : ℝ)) ∧
  deBruijnNewmanConstant < 1 / 2

/-- Platt–Trudgian's `Λ ≤ 1 / 5` unconditionally implies every historical entry in the upper-bounds
table (including Ki–Kim–Lee's `Λ < 1 / 2` and Polymath 15's `Λ ≤ 0.22`). -/
theorem deBruijnUpperBoundsTable_of_plattTrudgian
    (hpt : PlattTrudgianUpperBoundStatement) :
    DeBruijnUpperBoundsTableStatement := by
  unfold PlattTrudgianUpperBoundStatement at hpt
  refine ⟨fun q hq ↦ ?_, lt_of_le_of_lt hpt (by norm_num)⟩
  simp only [deBruijnUpperBoundsTable, List.mem_cons] at hq
  rcases hq with rfl | rfl | rfl | hnil
  · exact hpt.trans (by norm_num)
  · exact hpt.trans (by norm_num)
  · exact hpt.trans (by norm_num)
  · cases hnil

end Expdb

end
