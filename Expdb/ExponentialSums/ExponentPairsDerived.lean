/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ExponentialSums.ExponentPairs

/-!
# Derived exponent pairs

This module formalizes unconditionally derived exponent pairs from the Known exponent pairs
section of the blueprint's Exponent pairs chapter (`exponent-pairs-chapter`):

* Classical van der Corput exponent pairs (`vdc-class`), obtained by iterating the `A`-process
  on `B(0, 1) = (1/2, 1/2)`;
* Additional exponent pairs (`add-exponential`), obtained from `(1/6, 2/3)` via the `A`- and
  `B`-processes and convexity.
-/

@[expose] public section

noncomputable section

namespace Expdb

/-! ## Classical van der Corput exponent pairs -/

/-- Iterating the van der Corput `A`-process preserves exponent pairs. -/
theorem IsExponentPair.vanDerCorputA_iterate {k l : ℝ} (hp : IsExponentPair k l) :
    ∀ n : ℕ, IsExponentPair (Expdb.vanDerCorputA^[n] (k, l)).1 (Expdb.vanDerCorputA^[n] (k, l)).2
  | 0 => hp
  | n + 1 => by
    rw [Function.iterate_succ_apply']
    exact (hp.vanDerCorputA_iterate n).vanDerCorputA

/-- Closed form for `A^{k-2} B(0, 1)` for every natural number `k ≥ 2`
(blueprint Proposition `vdc-class`). -/
theorem vanDerCorputA_iterate_vanDerCorputB_zero_one (k : ℕ) (hk : 2 ≤ k) :
    vanDerCorputA^[k - 2] (vanDerCorputB (0, 1)) =
      (1 / ((2 : ℝ) ^ k - 2), 1 - ((k : ℝ) - 1) / ((2 : ℝ) ^ k - 2)) := by
  induction k, hk using Nat.le_induction with
  | base =>
    simp [vanDerCorputB]
    norm_num
  | succ k hk ih =>
    have hsub : k + 1 - 2 = (k - 2) + 1 := by omega
    rw [hsub, Function.iterate_succ_apply', ih]
    have hpow : (4 : ℝ) ≤ (2 : ℝ) ^ k := by
      calc
        (4 : ℝ) = (2 : ℝ) ^ (2 : ℕ) := by norm_num
        _ ≤ (2 : ℝ) ^ k := by gcongr; norm_num
    have hD1 : (2 : ℝ) ^ k - 2 ≠ 0 := by linarith
    have hD2 : (2 : ℝ) ^ (k + 1) - 2 ≠ 0 := by
      rw [pow_succ]
      linarith
    have hden_eq : 2 * (1 / ((2 : ℝ) ^ k - 2)) + 2 =
        ((2 : ℝ) ^ (k + 1) - 2) / ((2 : ℝ) ^ k - 2) := by
      rw [pow_succ]
      field_simp [hD1]
      ring
    simp only [vanDerCorputA, Prod.mk.injEq, hden_eq]
    constructor
    · field_simp [hD1, hD2]
    · push_cast
      field_simp [hD1, hD2]
      rw [pow_succ]
      ring

/-- The classical van der Corput exponent pairs `(1 / (2^k - 2), 1 - (k - 1) / (2^k - 2))`
for `k ≥ 2` (blueprint Proposition `vdc-class`). -/
theorem isExponentPair_vanDerCorput (k : ℕ) (hk : 2 ≤ k) :
    IsExponentPair (1 / ((2 : ℝ) ^ k - 2)) (1 - ((k : ℝ) - 1) / ((2 : ℝ) ^ k - 2)) := by
  have h := isExponentPair_zero_one.vanDerCorputB.vanDerCorputA_iterate (k - 2)
  rw [vanDerCorputA_iterate_vanDerCorputB_zero_one k hk] at h
  exact h

/-- `(1/6, 2/3)` is an exponent pair (the `k = 3` case of blueprint Proposition `vdc-class`). -/
theorem isExponentPair_vanDerCorput_three : IsExponentPair (1 / 6) (2 / 3) := by
  have h := isExponentPair_vanDerCorput 3 (by decide)
  convert h using 1 <;> norm_num

/-- `(1/14, 11/14)` is an exponent pair (the `k = 4` case of blueprint Proposition `vdc-class`). -/
theorem isExponentPair_vanDerCorput_four : IsExponentPair (1 / 14) (11 / 14) := by
  have h := isExponentPair_vanDerCorput 4 (by decide)
  convert h using 1 <;> norm_num

/-! ## Additional exponent pairs -/

private theorem isExponentPair_convex_comb {k₁ l₁ k₂ l₂ t : ℝ}
    (hp₁ : IsExponentPair k₁ l₁) (hp₂ : IsExponentPair k₂ l₂)
    (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    IsExponentPair (t * k₁ + (1 - t) * k₂) (t * l₁ + (1 - t) * l₂) := by
  have hmem : t • (k₁, l₁) + (1 - t) • (k₂, l₂) ∈ exponentPairs :=
    convex_exponentPairs hp₁ hp₂ ht0 (sub_nonneg.mpr ht1) (add_sub_cancel t 1)
  simpa [mem_exponentPairs, smul_eq_mul] using hmem

/-- Additional exponent pairs obtained from `(1/6, 2/3)` via the van der Corput `A`- and
`B`-processes and convexity (blueprint Corollary `add-exponential`). -/
theorem isExponentPair_additional :
    IsExponentPair (13 / 31) (16 / 31) ∧
    IsExponentPair (4 / 11) (6 / 11) ∧
    IsExponentPair (2 / 7) (4 / 7) ∧
    IsExponentPair (5 / 24) (15 / 24) ∧
    IsExponentPair (4 / 18) (11 / 18) := by
  have h27 : IsExponentPair (2 / 7) (4 / 7) := by
    have h := isExponentPair_vanDerCorput_three.vanDerCorputA.vanDerCorputB
    dsimp [vanDerCorputA, vanDerCorputB] at h
    convert h using 1 <;> norm_num
  have h418 : IsExponentPair (4 / 18) (11 / 18) := by
    have h := h27.vanDerCorputA.vanDerCorputB
    dsimp [vanDerCorputA, vanDerCorputB] at h
    convert h using 1 <;> norm_num
  have h1331 : IsExponentPair (13 / 31) (16 / 31) := by
    have h := isExponentPair_vanDerCorput_four.vanDerCorputA.vanDerCorputA.vanDerCorputB
    dsimp [vanDerCorputA, vanDerCorputB] at h
    convert h using 1 <;> norm_num
  have h411 : IsExponentPair (4 / 11) (6 / 11) := by
    have h := isExponentPair_convex_comb isExponentPair_half_half h27 (t := 4 / 11)
      (by norm_num) (by norm_num)
    convert h using 1 <;> norm_num
  have h524 : IsExponentPair (5 / 24) (15 / 24) := by
    have h := isExponentPair_convex_comb isExponentPair_vanDerCorput_three h418 (t := 1 / 4)
      (by norm_num) (by norm_num)
    convert h using 1 <;> norm_num
  exact ⟨h1331, h411, h27, h524, h418⟩

end Expdb

end
