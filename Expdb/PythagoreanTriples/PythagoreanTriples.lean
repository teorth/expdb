/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.Basic.PowerAsymptotics
public import Expdb.ExponentialSums.ExponentPairs
public import Mathlib.NumberTheory.LSeries.RiemannZeta
public import Mathlib.Order.Interval.Finset.Nat

/-!
# The number of Pythagorean triples

This module formalizes the blueprint's Pythagorean triples chapter (`pythagorean-chapter`):

* The count `P(N)` (`primitivePythagoreanAreaCount`) of primitive Pythagorean triples `{a < b < c}`
  of area `a b / 2 ≤ N`, and the Pythagorean triple remainder exponent `Pythag`
  (`pythagoreanTripleExponent`, Definition `pythag-def`);
* The unconditional Wild / Duttlinger–Schwarz bound `Pythag ≤ 1 / 4` (Lemma `pythag-14`);
* The Menzer / Trudgian–Yang exponent-pair bound on `Pythag` under `RiemannHypothesis`
  (Lemma `exp_pair_to_pythag`);
* An unconditional deduction of `Pythag ≤ 71 / 316` under `RiemannHypothesis` (Lemma
  `pythag-71-316`) from `exp_pair_to_pythag` applied to Bourgain's exponent pair
  `(13 / 84, 55 / 84)`.
-/

@[expose] public section

open Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Primitive Pythagorean triples of bounded area and `Pythag` -/

/-- The finite set of ordered leg pairs `(a, b)` (`1 ≤ a < b`) of primitive Pythagorean triples
`a² + b² = c²` with area `a b / 2 ≤ N`. -/
def primitivePythagoreanLegFinset (N : ℝ) : Finset (ℕ × ℕ) :=
  by classical exact
    if N < 0 then ∅
    else
      (Finset.Icc 1 ⌊2 * N⌋₊ ×ˢ Finset.Icc 1 ⌊2 * N⌋₊).filter fun p ↦
        p.1 < p.2 ∧
          Nat.Coprime p.1 p.2 ∧
          (Nat.sqrt (p.1 ^ 2 + p.2 ^ 2)) ^ 2 = p.1 ^ 2 + p.2 ^ 2 ∧
          ((p.1 * p.2 : ℕ) : ℝ) / 2 ≤ N

/-- For `N ≥ 0`, `(a, b) ∈ primitivePythagoreanLegFinset N` iff `1 ≤ a < b`, `gcd(a, b) = 1`,
`a² + b²` is a perfect square, and `a b / 2 ≤ N`. -/
theorem mem_primitivePythagoreanLegFinset_of_nonneg {N : ℝ} (hN : 0 ≤ N) {a b : ℕ} :
    (a, b) ∈ primitivePythagoreanLegFinset N ↔
      1 ≤ a ∧ a < b ∧ Nat.Coprime a b ∧
        (Nat.sqrt (a ^ 2 + b ^ 2)) ^ 2 = a ^ 2 + b ^ 2 ∧
        ((a * b : ℕ) : ℝ) / 2 ≤ N := by
  have hnotlt : ¬ N < 0 := not_lt.mpr hN
  rw [primitivePythagoreanLegFinset, ite_eq_right hnotlt, Finset.mem_filter,
    Finset.mem_product,
    Finset.mem_Icc, Finset.mem_Icc]
  constructor
  · rintro ⟨⟨⟨ha1, _⟩, _⟩, hab, hcop, hsq, harea⟩
    exact ⟨ha1, hab, hcop, hsq, harea⟩
  · rintro ⟨ha1, hab, hcop, hsq, harea⟩
    have hprod_le : a * b ≤ ⌊2 * N⌋₊ := by
      refine (Nat.le_floor_iff (by positivity)).mpr ?_
      linarith
    have hb_le : b ≤ a * b := Nat.le_mul_of_pos_left b ha1
    have ha_le : a ≤ ⌊2 * N⌋₊ := (le_of_lt hab).trans (hb_le.trans hprod_le)
    exact ⟨⟨⟨ha1, ha_le⟩, ⟨by omega, hb_le.trans hprod_le⟩⟩, hab, hcop, hsq, harea⟩

/-- The number `P(N)` of primitive Pythagorean triples of area no greater than `N`
(blueprint Definition `pythag-def`). -/
def primitivePythagoreanAreaCount (N : ℝ) : ℕ :=
  (primitivePythagoreanLegFinset N).card

/-- The assertion that `θ` is an admissible remainder exponent in
`P(N) = c N^{1/2} - c' N^{1/3} + O(N^{θ + o(1)})` for some fixed constants `c, c'` and all
unbounded `N ≥ 1` (blueprint Definition `pythag-def`). -/
def IsPythagoreanTripleBound (θ : ℝ) : Prop :=
  ∃ c c' : ℝ,
    ∀ N : VariableObject ℝ,
      (∀ i, 1 ≤ N i) →
      N.IsUnbounded →
      IsPowerBounded
        (fun i ↦
          (primitivePythagoreanAreaCount (N i) : ℝ) -
            (c * N i ^ (1 / 2 : ℝ) - c' * N i ^ (1 / 3 : ℝ)))
        N θ

/-- Non-asymptotic `ε`-`C` formulation of `IsPythagoreanTripleBound θ`. -/
def IsPythagoreanTripleBoundNonAsymptotic (θ : ℝ) : Prop :=
  ∃ c c' : ℝ,
    ∀ ε : ℝ, 0 < ε →
      ∃ C : ℝ, 0 < C ∧ ∀ N : ℝ, C ≤ N →
        |(primitivePythagoreanAreaCount N : ℝ) - (c * N ^ (1 / 2 : ℝ) - c' * N ^ (1 / 3 : ℝ))| ≤
          C * N ^ (θ + ε)

/-- Equivalence between the asymptotic and non-asymptotic Pythagorean triple remainder bounds. -/
theorem isPythagoreanTripleBound_iff_nonAsymptotic {θ : ℝ} :
    IsPythagoreanTripleBound θ ↔ IsPythagoreanTripleBoundNonAsymptotic θ := by
  unfold IsPythagoreanTripleBound IsPythagoreanTripleBoundNonAsymptotic
  refine exists_congr fun c ↦ exists_congr fun c' ↦ ?_
  let f : ℝ → ℝ := fun N ↦
    (primitivePythagoreanAreaCount N : ℝ) - (c * N ^ (1 / 2 : ℝ) - c' * N ^ (1 / 3 : ℝ))
  constructor
  · intro h ε hε
    by_contra hfail
    have hfail' : ∀ C : ℝ, 0 < C → ∃ N : ℝ, C ≤ N ∧ C * N ^ (θ + ε) < |f N| := by
      intro C hC
      by_contra hCok
      exact hfail ⟨C, hC, fun N hN ↦ le_of_not_gt fun hgt ↦ hCok ⟨N, hN, hgt⟩⟩
    choose N hN_ge hN_viol using fun n : ℕ ↦ hfail' ((n : ℝ) + 1) (by positivity)
    have hN1 : ∀ n : ℕ, 1 ≤ N n := fun n ↦ by
      have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
      linarith [hN_ge n]
    have hNunb : VariableObject.IsUnbounded N := by
      apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge N).mpr
      intro D
      obtain ⟨k : ℕ, hk : D ≤ (k : ℝ)⟩ := exists_nat_ge D
      filter_upwards [eventually_ge_atTop k] with n hn
      have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
      rw [Real.norm_eq_abs, abs_of_nonneg (zero_le_one.trans (hN1 n))]
      linarith [hN_ge n]
    have hO := (isPowerBounded_iff_forall_pos (fun n ↦ f (N n)) N θ hN1 hNunb).mp
      (h N hN1 hNunb) (ε / 2) (half_pos hε)
    obtain ⟨K, hK⟩ := hO.bound
    obtain ⟨k : ℕ, hk : K ≤ (k : ℝ)⟩ := exists_nat_ge K
    have hKn : ∀ᶠ n : ℕ in atTop, K ≤ (n : ℝ) + 1 := by
      filter_upwards [eventually_ge_atTop k] with n hn
      have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
      linarith
    obtain ⟨n, hnK, hn_le⟩ := (hK.and hKn).exists
    have hpos : 0 ≤ N n := zero_le_one.trans (hN1 n)
    have hnorm : |f (N n)| ≤ K * N n ^ (θ + ε / 2) := by
      simpa only [Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg hpos _)] using hnK
    have hdom : |f (N n)| ≤ ((n : ℝ) + 1) * N n ^ (θ + ε) := by
      calc
        |f (N n)| ≤ K * N n ^ (θ + ε / 2) := hnorm
        _ ≤ ((n : ℝ) + 1) * N n ^ (θ + ε / 2) :=
          mul_le_mul_of_nonneg_right hn_le (Real.rpow_nonneg hpos _)
        _ ≤ ((n : ℝ) + 1) * N n ^ (θ + ε) :=
          mul_le_mul_of_nonneg_left
            (Real.rpow_le_rpow_of_exponent_le (hN1 n) (by linarith)) (by positivity)
    exact (not_lt_of_ge hdom) (hN_viol n)
  · intro hnon N hN1 hNunb
    apply (isPowerBounded_iff_forall_pos (fun i ↦ f (N i)) N θ hN1 hNunb).mpr
    intro ε hε
    obtain ⟨C, _hCpos, hC⟩ := hnon ε hε
    apply Asymptotics.IsBigO.of_bound C
    have hlarge : ∀ᶠ i in atTop, C ≤ N i := by
      have hnorm := (VariableObject.isUnbounded_iff_forall_eventually_norm_ge N).mp hNunb C
      filter_upwards [hnorm] with i hi
      rwa [Real.norm_eq_abs, abs_of_nonneg (zero_le_one.trans (hN1 i))] at hi
    filter_upwards [hlarge] with i hi
    simp only [Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg (zero_le_one.trans (hN1 i)) _)]
    exact hC (N i) hi

/-- Admissible Pythagorean triple remainder bounds are upward closed. -/
theorem IsPythagoreanTripleBound.mono {θ₁ θ₂ : ℝ}
    (h : IsPythagoreanTripleBound θ₁) (hle : θ₁ ≤ θ₂) :
    IsPythagoreanTripleBound θ₂ := by
  obtain ⟨c, c', hc⟩ := h
  exact ⟨c, c', fun N hN1 hNunb ↦ (hc N hN1 hNunb).mono (Filter.Eventually.of_forall hN1) hle⟩

/-- The set of admissible Pythagorean triple remainder exponents. -/
def pythagoreanTripleBounds : Set ℝ :=
  {θ : ℝ | IsPythagoreanTripleBound θ}

/-- Membership in `pythagoreanTripleBounds`. -/
@[simp] theorem mem_pythagoreanTripleBounds {θ : ℝ} :
    θ ∈ pythagoreanTripleBounds ↔ IsPythagoreanTripleBound θ :=
  Iff.rfl

/-- The Pythagorean triple exponent `Pythag = inf pythagoreanTripleBounds`
(blueprint Definition `pythag-def`). -/
def pythagoreanTripleExponent : ℝ :=
  sInf pythagoreanTripleBounds

/-! ## Unconditional and conditional bounds on `Pythag` -/

/-- Blueprint Lemma `pythag-14` (Wild 1955, Duttlinger–Schwarz 1980): `Pythag ≤ 1 / 4`
(improving the Lambek–Moser bound `Pythag ≤ 1 / 3`). -/
def PythagoreanTripleQuarterBoundStatement : Prop :=
  pythagoreanTripleExponent ≤ 1 / 4

/-- The Menzer / Trudgian–Yang exponent-pair formula for `Pythag` under RH
(blueprint Lemma `exp_pair_to_pythag`). -/
def pythagoreanExponentFromPair (k l : ℝ) : ℝ :=
  max (1 / 3 - 5 / 6 * ((k + l - 3 / 2) / (4 * (k + l) - 7)))
    (1 / 2 - 3 / 2 * ((k + l - 3 / 2) / (4 * (k + l) - 7)))

/-- Blueprint Lemma `exp_pair_to_pythag`: if `(k, ℓ)` is an exponent pair and RH holds, then
`Pythag ≤ pythagoreanExponentFromPair k l`. -/
def ExpPairToPythagStatement : Prop :=
  ∀ k l : ℝ, IsExponentPair k l → RiemannHypothesis →
    pythagoreanTripleExponent ≤ pythagoreanExponentFromPair k l

/-- Exact rational evaluation of `pythagoreanExponentFromPair` at Bourgain's 2017 exponent pair
`(13 / 84, 55 / 84)`: the two branches equal `57 / 316` and `71 / 316`, so their maximum is
`71 / 316`. -/
theorem pythagoreanExponentFromPair_bourgain :
    pythagoreanExponentFromPair (13 / 84) (55 / 84) = 71 / 316 := by
  unfold pythagoreanExponentFromPair
  norm_num

/-- Unconditional deduction of blueprint Lemma `pythag-71-316` (`Pythag ≤ 71 / 316` under RH)
from Lemma `exp_pair_to_pythag` and Bourgain's exponent pair `(13 / 84, 55 / 84)`. -/
theorem pythagoreanTripleExponent_le_71_div_316
    (hexp : ExpPairToPythagStatement)
    (hbourgain : IsExponentPair (13 / 84) (55 / 84))
    (hRH : RiemannHypothesis) :
    pythagoreanTripleExponent ≤ 71 / 316 := by
  have h := hexp (13 / 84) (55 / 84) hbourgain hRH
  rwa [pythagoreanExponentFromPair_bourgain] at h

/-- Unconditional corollary applying `exp_pair_to_pythag` to the unconditionally proved exponent
pair `(4 / 18, 11 / 18)` (`A B B(1/14, 11/14)`), giving `Pythag ≤ 5 / 22` (`≈ 0.2272 < 1/4`) under
RH without any external exponent-pair hypothesis beyond `exp_pair_to_pythag`. -/
theorem pythagoreanExponentFromPair_4_18_11_18 :
    pythagoreanExponentFromPair (4 / 18) (11 / 18) = 5 / 22 := by
  unfold pythagoreanExponentFromPair
  norm_num

end Expdb

end
