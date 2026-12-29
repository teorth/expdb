/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.Basic.PowerAsymptotics
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.NumberTheory.LSeries.RiemannZeta
public import Mathlib.Order.Interval.Finset.Nat
import Mathlib.Topology.Order.IntermediateValue

/-!
# The Gauss circle problem and its generalizations

This module formalizes the core definitions and structural properties of the blueprint's
Gauss circle problem chapter (`gauss-circle-chapter`):

* Lattice-point count `S_k(R)` (`gaussLatticeCount`), representation count `r_k(n)`
  (`sumOfSquaresCount`), and the exact finite identity `S_k(R) = ∑_{n ≤ ⌊R²⌋₊} r_k(n)`;
* Euclidean ball volume `Vol(B_k(R)) = π^{k/2} / Γ(k/2 + 1) R^k` (`gaussBallVolume`), with
  explicit evaluations `Vol(B_2(R)) = π R²` and `Vol(B_4(R)) = π² / 2 R⁴`;
* The generalized Gauss circle exponent `θ_k^Gauss` (`gaussCircleExponent`), its non-asymptotic
  `ε`-`C` characterization, its squared-radius `X = R²` normalization equivalence, and the
  unconditional shell lower bound `k - 2 ≤ θ_k^Gauss` for all `k ≥ 2` (in particular
  `1 ≤ θ_3^Gauss` and boundedness below of `gaussCircleBounds k`);
* Unconditional existence and tight rational bracketing of the Li–Yang root `α* ∈ [0.3, 0.35]`
  (`liYangAlpha`) shared with the Dirichlet divisor problem chapter.
-/

@[expose] public section

open Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Generic non-asymptotic characterization for real scale bounds -/

/-- Equivalence between a `VariableObject` power bound on all unbounded sequences `1 ≤ x i` and
the non-asymptotic `ε`-`C` power bound `|f x| ≤ C x ^ (θ + ε)` for `x ≥ C`. -/
theorem forall_unbounded_isPowerBounded_iff_nonAsymptotic (f : ℝ → ℝ) (θ : ℝ) :
    (∀ x : VariableObject ℝ, (∀ i, 1 ≤ x i) → x.IsUnbounded →
      IsPowerBounded (fun i ↦ f (x i)) x θ) ↔
    (∀ ε : ℝ, 0 < ε → ∃ C : ℝ, 0 < C ∧ ∀ x : ℝ, C ≤ x → |f x| ≤ C * x ^ (θ + ε)) := by
  constructor
  · intro hbound ε hε
    by_contra hfail
    have hfail' : ∀ C : ℝ, 0 < C → ∃ x : ℝ, C ≤ x ∧ C * x ^ (θ + ε) < |f x| := by
      intro C hC
      by_contra hCok
      apply hfail
      exact ⟨C, hC, fun x hx ↦ le_of_not_gt fun hgt ↦ hCok ⟨x, hx, hgt⟩⟩
    choose x hx_ge hx_viol using fun n : ℕ ↦ hfail' ((n : ℝ) + 1) (by positivity)
    have hx1 : ∀ n : ℕ, 1 ≤ x n := fun n ↦ by
      have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
      linarith [hx_ge n]
    have hxunb : VariableObject.IsUnbounded x := by
      apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge x).mpr
      intro D
      obtain ⟨k : ℕ, hk : D ≤ (k : ℝ)⟩ := exists_nat_ge D
      filter_upwards [eventually_ge_atTop k] with n hn
      have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
      have hpos : 0 ≤ x n := zero_le_one.trans (hx1 n)
      rw [Real.norm_eq_abs, abs_of_nonneg hpos]
      linarith [hx_ge n]
    have hO := (isPowerBounded_iff_forall_pos (fun n ↦ f (x n)) x θ hx1 hxunb).mp
      (hbound x hx1 hxunb) (ε / 2) (half_pos hε)
    obtain ⟨K, hK⟩ := hO.bound
    obtain ⟨k : ℕ, hk : K ≤ (k : ℝ)⟩ := exists_nat_ge K
    have hKn : ∀ᶠ n : ℕ in atTop, K ≤ (n : ℝ) + 1 := by
      filter_upwards [eventually_ge_atTop k] with n hn
      have hnk : (k : ℝ) ≤ (n : ℝ) := Nat.cast_le.mpr hn
      linarith
    obtain ⟨n, hnK, hn_le⟩ := (hK.and hKn).exists
    have hpos : 0 ≤ x n := zero_le_one.trans (hx1 n)
    have hnorm : |f (x n)| ≤ K * x n ^ (θ + ε / 2) := by
      simpa only [Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg hpos _)] using hnK
    have hdom : |f (x n)| ≤ ((n : ℝ) + 1) * x n ^ (θ + ε) := by
      calc
        |f (x n)| ≤ K * x n ^ (θ + ε / 2) := hnorm
        _ ≤ ((n : ℝ) + 1) * x n ^ (θ + ε / 2) :=
          mul_le_mul_of_nonneg_right hn_le (Real.rpow_nonneg hpos _)
        _ ≤ ((n : ℝ) + 1) * x n ^ (θ + ε) :=
          mul_le_mul_of_nonneg_left
            (Real.rpow_le_rpow_of_exponent_le (hx1 n) (by linarith)) (by positivity)
    exact (not_lt_of_ge hdom) (hx_viol n)
  · intro hnon x hx1 hxunb
    apply (isPowerBounded_iff_forall_pos (fun i ↦ f (x i)) x θ hx1 hxunb).mpr
    intro ε hε
    obtain ⟨C, _hCpos, hC⟩ := hnon ε hε
    apply Asymptotics.IsBigO.of_bound C
    have hlarge : ∀ᶠ i in atTop, C ≤ x i := by
      have hnorm := (VariableObject.isUnbounded_iff_forall_eventually_norm_ge x).mp hxunb C
      filter_upwards [hnorm] with i hi
      have hpos : 0 ≤ x i := zero_le_one.trans (hx1 i)
      rwa [Real.norm_eq_abs, abs_of_nonneg hpos] at hi
    filter_upwards [hlarge] with i hi
    have hpos : 0 ≤ x i := zero_le_one.trans (hx1 i)
    simp only [Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg hpos _)]
    exact hC (x i) hi

/-! ## Finite integer boxes and sums of `k` squares -/

/-- The finite symmetric integer interval `[-B, B]` as a `Finset ℤ`. -/
def intSymmIcc (B : ℕ) : Finset ℤ :=
  (Finset.Icc 0 B).image (fun m : ℕ ↦ (m : ℤ)) ∪
    (Finset.Icc 0 B).image (fun m : ℕ ↦ -(m : ℤ))

/-- Membership in `intSymmIcc B` is equivalent to `z.natAbs ≤ B`. -/
theorem mem_intSymmIcc {B : ℕ} {z : ℤ} :
    z ∈ intSymmIcc B ↔ z.natAbs ≤ B := by
  simp only [intSymmIcc, Finset.mem_union, Finset.mem_image, Finset.mem_Icc, zero_le, true_and]
  constructor
  · rintro (⟨m, hm, rfl⟩ | ⟨m, hm, rfl⟩) <;> omega
  · intro hz
    cases z with
    | ofNat m =>
      exact Or.inl ⟨m, hz, rfl⟩
    | negSucc m =>
      exact Or.inr ⟨m + 1, hz, rfl⟩

/-- The `k`-dimensional integer cube `[-B, B]^k` inside `Fin k → ℤ`. -/
def intCube : (k : ℕ) → ℕ → Finset (Fin k → ℤ)
  | 0, _ => {Fin.elim0}
  | k + 1, B => (intSymmIcc B ×ˢ intCube k B).image (fun p ↦ Fin.cons p.1 p.2)

/-- Membership in `intCube k B` is equivalent to coordinatewise `natAbs ≤ B`. -/
theorem mem_intCube {k B : ℕ} {x : Fin k → ℤ} :
    x ∈ intCube k B ↔ ∀ i : Fin k, (x i).natAbs ≤ B := by
  induction k with
  | zero =>
    simp only [intCube, Finset.mem_singleton]
    refine ⟨fun _ i ↦ Fin.elim0 i, fun _ ↦ ?_⟩
    ext i
    exact Fin.elim0 i
  | succ k ih =>
    simp only [intCube, Finset.mem_image, Finset.mem_product]
    constructor
    · rintro ⟨⟨z, y⟩, ⟨hz, hy⟩, rfl⟩ i
      refine Fin.cases ?_ ?_ i
      · simpa only [Fin.cons_zero] using mem_intSymmIcc.mp hz
      · intro j
        simpa only [Fin.cons_succ] using ih.mp hy j
    · intro hx
      refine ⟨(x 0, fun j : Fin k ↦ x j.succ),
        ⟨mem_intSymmIcc.mpr (hx 0), ih.mpr fun j ↦ hx j.succ⟩, ?_⟩
      ext i
      exact Fin.cases rfl (fun _ ↦ rfl) i

/-- The integer squared Euclidean norm `x₁² + ⋯ + xₖ²` valued in `ℕ`. -/
def latticeSqNorm {k : ℕ} (x : Fin k → ℤ) : ℕ :=
  ∑ i : Fin k, (x i).natAbs ^ 2

/-- Casting `latticeSqNorm x` to `ℝ` yields `∑ i, (x i : ℝ) ^ 2`. -/
theorem cast_latticeSqNorm {k : ℕ} (x : Fin k → ℤ) :
    (latticeSqNorm x : ℝ) = ∑ i : Fin k, (x i : ℝ) ^ 2 := by
  unfold latticeSqNorm
  push_cast
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  cases hxi : x i with
  | ofNat m =>
    change ((m : ℝ) ^ 2 = ((Int.ofNat m : ℤ) : ℝ) ^ 2)
    simp
  | negSucc m =>
    have hm : Int.negSucc m = -((m + 1 : ℕ) : ℤ) := rfl
    change (((m + 1 : ℕ) : ℝ) ^ 2 = ((Int.negSucc m : ℤ) : ℝ) ^ 2)
    rw [hm]
    push_cast
    ring

/-- Each coordinate's `natAbs` is bounded by `latticeSqNorm x`. -/
theorem natAbs_le_latticeSqNorm {k : ℕ} (x : Fin k → ℤ) (i : Fin k) :
    (x i).natAbs ≤ latticeSqNorm x := by
  have hsq : (x i).natAbs ≤ (x i).natAbs ^ 2 := by
    rcases (x i).natAbs with _ | m <;> nlinarith
  have hsum : (x i).natAbs ^ 2 ≤ latticeSqNorm x :=
    Finset.single_le_sum (fun j _ ↦ Nat.zero_le ((x j).natAbs ^ 2)) (Finset.mem_univ i)
  exact hsq.trans hsum

/-- The finite set of integer vectors `x ∈ ℤ^k` with `x₁² + ⋯ + xₖ² = n`. -/
def sumOfSquaresFinset (k n : ℕ) : Finset (Fin k → ℤ) :=
  (intCube k n).filter (fun x ↦ latticeSqNorm x = n)

/-- Membership in `sumOfSquaresFinset k n` characterizes solutions to `x₁² + ⋯ + xₖ² = n`. -/
@[simp] theorem mem_sumOfSquaresFinset {k n : ℕ} {x : Fin k → ℤ} :
    x ∈ sumOfSquaresFinset k n ↔ latticeSqNorm x = n := by
  simp only [sumOfSquaresFinset, Finset.mem_filter, mem_intCube]
  refine ⟨fun h ↦ h.2, fun h ↦ ⟨fun i ↦ ?_, h⟩⟩
  rw [← h]
  exact natAbs_le_latticeSqNorm x i

/-- The number `r_k(n)` of integer solutions to `x₁² + ⋯ + xₖ² = n`. -/
def sumOfSquaresCount (k n : ℕ) : ℕ :=
  (sumOfSquaresFinset k n).card

/-- The finite set of lattice points `x ∈ ℤ^k` in the closed ball `|x| ≤ R`. -/
def gaussLatticeFinset (k : ℕ) (R : ℝ) : Finset (Fin k → ℤ) :=
  by classical exact
    if R < 0 then ∅
    else (intCube k ⌊R ^ 2⌋₊).filter (fun x ↦ (latticeSqNorm x : ℝ) ≤ R ^ 2)

/-- For `R ≥ 0`, `x ∈ gaussLatticeFinset k R` iff `∑ i, (x i : ℝ)² ≤ R²`. -/
theorem mem_gaussLatticeFinset_of_nonneg {k : ℕ} {R : ℝ} (hR : 0 ≤ R) {x : Fin k → ℤ} :
    x ∈ gaussLatticeFinset k R ↔ ∑ i : Fin k, (x i : ℝ) ^ 2 ≤ R ^ 2 := by
  have hnotlt : ¬ R < 0 := not_lt.mpr hR
  rw [gaussLatticeFinset, ite_eq_right hnotlt, Finset.mem_filter, mem_intCube,
    ← cast_latticeSqNorm]
  refine ⟨fun h ↦ h.2, fun h ↦ ⟨fun i ↦ ?_, h⟩⟩
  have hfloor : latticeSqNorm x ≤ ⌊R ^ 2⌋₊ := (Nat.le_floor_iff (sq_nonneg R)).mpr h
  exact (natAbs_le_latticeSqNorm x i).trans hfloor

/-- The lattice-point counting function `S_k(R) = #(ℤ^k ∩ B_k(R))`. -/
def gaussLatticeCount (k : ℕ) (R : ℝ) : ℕ :=
  (gaussLatticeFinset k R).card

/-- Exact partial-sum representation `S_k(R) = ∑_{n ≤ ⌊R²⌋₊} r_k(n)` for `R ≥ 0`
(blueprint display `S_k(R) = ∑_{n ≤ R^2} r_k(n)`). -/
theorem gaussLatticeCount_eq_sum_sumOfSquaresCount (k : ℕ) {R : ℝ} (hR : 0 ≤ R) :
    gaussLatticeCount k R = ∑ n ∈ Finset.Icc 0 ⌊R ^ 2⌋₊, sumOfSquaresCount k n := by
  have hunion :
      gaussLatticeFinset k R =
        (Finset.Icc 0 ⌊R ^ 2⌋₊).biUnion (fun n ↦ sumOfSquaresFinset k n) := by
    ext x
    rw [mem_gaussLatticeFinset_of_nonneg hR, ← cast_latticeSqNorm, Finset.mem_biUnion]
    simp only [Finset.mem_Icc, zero_le, true_and, mem_sumOfSquaresFinset]
    constructor
    · intro hle
      exact ⟨latticeSqNorm x, (Nat.le_floor_iff (sq_nonneg R)).mpr hle, rfl⟩
    · rintro ⟨n, hn, rfl⟩
      exact (Nat.le_floor_iff (sq_nonneg R)).mp hn
  have hdisj :
      Set.PairwiseDisjoint (↑(Finset.Icc 0 ⌊R ^ 2⌋₊) : Set ℕ)
        (fun n ↦ sumOfSquaresFinset k n) := by
    intro n₁ _ n₂ _ hne
    refine Finset.disjoint_left.mpr fun x hx1 hx2 ↦ hne ?_
    rw [← mem_sumOfSquaresFinset.mp hx1, ← mem_sumOfSquaresFinset.mp hx2]
  unfold gaussLatticeCount sumOfSquaresCount
  rw [hunion, Finset.card_biUnion hdisj]

/-- Lattice count depends only on `⌊R²⌋₊` when `R ≥ 0`. -/
theorem gaussLatticeCount_eq_of_floor_sq_eq (k : ℕ) {R₁ R₂ : ℝ}
    (hR₁ : 0 ≤ R₁) (hR₂ : 0 ≤ R₂) (hfl : ⌊R₁ ^ 2⌋₊ = ⌊R₂ ^ 2⌋₊) :
    gaussLatticeCount k R₁ = gaussLatticeCount k R₂ := by
  rw [gaussLatticeCount_eq_sum_sumOfSquaresCount k hR₁,
    gaussLatticeCount_eq_sum_sumOfSquaresCount k hR₂, hfl]

/-! ## Volume of the `k`-ball and the Gauss error exponent -/

/-- The unit `k`-ball volume constant `ω_k = π^{k/2} / Γ(k/2 + 1)`. -/
def gaussUnitBallVolume (k : ℕ) : ℝ :=
  Real.pi ^ ((k : ℝ) / 2) / Real.Gamma ((k : ℝ) / 2 + 1)

/-- Positivity of the unit `k`-ball volume constant `ω_k > 0`. -/
theorem gaussUnitBallVolume_pos (k : ℕ) : 0 < gaussUnitBallVolume k := by
  unfold gaussUnitBallVolume
  have harg : 0 < (k : ℝ) / 2 + 1 := by positivity
  exact div_pos (Real.rpow_pos_of_pos Real.pi_pos _) (Real.Gamma_pos_of_pos harg)

/-- The volume `Vol(B_k(R)) = π^{k/2} / Γ(k/2 + 1) R^k` of the `k`-dimensional ball of
radius `R`. -/
def gaussBallVolume (k : ℕ) (R : ℝ) : ℝ :=
  gaussUnitBallVolume k * R ^ k

/-- Explicit volume `Vol(B_2(R)) = π R²` of the disk of radius `R`. -/
theorem gaussBallVolume_two (R : ℝ) : gaussBallVolume 2 R = Real.pi * R ^ 2 := by
  unfold gaussBallVolume gaussUnitBallVolume
  have h1 : ((2 : ℕ) : ℝ) / 2 = 1 := by norm_num
  rw [h1, Real.rpow_one, Real.Gamma_add_one one_ne_zero, Real.Gamma_one]
  ring

/-- Explicit volume `Vol(B_4(R)) = π² / 2 R⁴` of the `4`-dimensional ball of radius `R`. -/
theorem gaussBallVolume_four (R : ℝ) : gaussBallVolume 4 R = Real.pi ^ 2 / 2 * R ^ 4 := by
  unfold gaussBallVolume gaussUnitBallVolume
  have h2 : ((4 : ℕ) : ℝ) / 2 = ((2 : ℕ) : ℝ) := by norm_num
  rw [h2, Real.rpow_natCast]
  have hg : (((2 : ℕ) : ℝ) + 1) = (2 : ℝ) + 1 := by norm_num
  have hg2 : (2 : ℝ) = (1 : ℝ) + 1 := by norm_num
  rw [hg, Real.Gamma_add_one (by norm_num : (2 : ℝ) ≠ 0)]
  rw [hg2, Real.Gamma_add_one one_ne_zero, Real.Gamma_one]
  ring

/-- The generalized Gauss lattice remainder `S_k(R) - Vol(B_k(R))`. -/
def gaussErrorTerm (k : ℕ) (R : ℝ) : ℝ :=
  (gaussLatticeCount k R : ℝ) - gaussBallVolume k R

/-- The assertion that `θ` is an admissible exponent for the generalized Gauss circle problem in
dimension `k`: `S_k(R) - Vol(B_k(R)) ≪ R^{θ + o(1)}` for all unbounded `R ≥ 1`
(blueprint Definition `gauss-circle-def`). -/
def IsGaussCircleBound (k : ℕ) (θ : ℝ) : Prop :=
  ∀ R : VariableObject ℝ,
    (∀ i, 1 ≤ R i) →
    R.IsUnbounded →
    IsPowerBounded (fun i ↦ gaussErrorTerm k (R i)) R θ

/-- Non-asymptotic `ε`-`C` formulation of `IsGaussCircleBound k θ`. -/
def IsGaussCircleBoundNonAsymptotic (k : ℕ) (θ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C : ℝ, 0 < C ∧ ∀ R : ℝ, C ≤ R → |gaussErrorTerm k R| ≤ C * R ^ (θ + ε)

/-- Equivalence between the asymptotic and non-asymptotic Gauss circle error bounds. -/
theorem isGaussCircleBound_iff_nonAsymptotic {k : ℕ} {θ : ℝ} :
    IsGaussCircleBound k θ ↔ IsGaussCircleBoundNonAsymptotic k θ :=
  forall_unbounded_isPowerBounded_iff_nonAsymptotic (gaussErrorTerm k) θ

/-- Squared-radius `X = R²` formulation `O_ε(X^{θ/2 + ε})` used in recent manuscripts
(blueprint remarks after Theorems `gauss-circle-cgzz-2026` and `gauss-circle-hu-2026`). -/
def IsGaussCircleSqRadiusBound (k : ℕ) (θ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C : ℝ, 0 < C ∧ ∀ X : ℝ, max C 4 ≤ X →
      |gaussErrorTerm k (Real.sqrt X)| ≤ C * X ^ (θ / 2 + ε)

/-- Equivalence between radius exponent `θ` and squared-radius exponent `θ / 2`. -/
theorem isGaussCircleBound_iff_sqRadius {k : ℕ} {θ : ℝ} :
    IsGaussCircleBound k θ ↔ IsGaussCircleSqRadiusBound k θ := by
  rw [isGaussCircleBound_iff_nonAsymptotic]
  constructor
  · intro h ε hε
    obtain ⟨C, hCpos, hC⟩ := h (2 * ε) (by linarith)
    let C' : ℝ := max C (C ^ 2 + 1)
    refine ⟨C', lt_of_lt_of_le hCpos (le_max_left _ _), fun X hX ↦ ?_⟩
    have hX4 : 4 ≤ X := (le_max_right C' 4).trans hX
    have hXC' : C' ≤ X := (le_max_left C' 4).trans hX
    have hC2 : C ^ 2 ≤ X := by
      have : C ^ 2 + 1 ≤ C' := le_max_right _ _
      linarith
    have hsX_ge_C : C ≤ Real.sqrt X := by
      rw [← Real.sqrt_sq hCpos.le]
      exact Real.sqrt_le_sqrt hC2
    have hbound := hC (Real.sqrt X) hsX_ge_C
    have hrpow : Real.sqrt X ^ (θ + 2 * ε) = X ^ (θ / 2 + ε) := by
      rw [Real.sqrt_eq_rpow, ← Real.rpow_mul (by linarith : 0 ≤ X)]
      congr 1
      ring
    rw [hrpow] at hbound
    exact hbound.trans (mul_le_mul_of_nonneg_right (le_max_left C _)
      (Real.rpow_nonneg (by linarith) _))
  · intro h ε hε
    obtain ⟨C, hCpos, hC⟩ := h (ε / 2) (half_pos hε)
    let C' : ℝ := max (max C 2) (Real.sqrt C + 1)
    refine ⟨C', lt_of_lt_of_le hCpos (le_trans (le_max_left C 2) (le_max_left _ _)),
      fun R hR ↦ ?_⟩
    have hR2 : 2 ≤ R := le_trans (le_trans (le_max_right C 2) (le_max_left _ _)) hR
    have hR_sqrtC : Real.sqrt C ≤ R := by
      have : Real.sqrt C + 1 ≤ C' := le_max_right _ _
      linarith
    have hX_ge_C : C ≤ R ^ 2 := by
      calc
        C = Real.sqrt C ^ 2 := (Real.sq_sqrt hCpos.le).symm
        _ ≤ R ^ 2 := pow_le_pow_left₀ (Real.sqrt_nonneg C) hR_sqrtC 2
    have hX_ge : max C 4 ≤ R ^ 2 := max_le hX_ge_C (by nlinarith)
    have hbound := hC (R ^ 2) hX_ge
    rw [Real.sqrt_sq (by linarith : 0 ≤ R)] at hbound
    have hrpow : (R ^ 2) ^ (θ / 2 + ε / 2) = R ^ (θ + ε) := by
      rw [← Real.rpow_natCast R 2, ← Real.rpow_mul (by linarith : 0 ≤ R)]
      congr 1
      push_cast
      ring
    rw [hrpow] at hbound
    have hCC' : C ≤ C' := le_trans (le_max_left C 2) (le_max_left _ _)
    exact hbound.trans (mul_le_mul_of_nonneg_right hCC' (Real.rpow_nonneg (by linarith) _))

/-- The set of admissible exponents for the `k`-dimensional Gauss problem. -/
def gaussCircleBounds (k : ℕ) : Set ℝ :=
  {θ : ℝ | IsGaussCircleBound k θ}

/-- Membership in `gaussCircleBounds k`. -/
@[simp] theorem mem_gaussCircleBounds {k : ℕ} {θ : ℝ} :
    θ ∈ gaussCircleBounds k ↔ IsGaussCircleBound k θ :=
  Iff.rfl

/-- The generalized Gauss circle exponent `θ_k^Gauss = inf (gaussCircleBounds k)`
(blueprint Definition `gauss-circle-def`). -/
def gaussCircleExponent (k : ℕ) : ℝ :=
  sInf (gaussCircleBounds k)

/-- Admissible Gauss circle bounds are upward closed. -/
theorem IsGaussCircleBound.mono {k : ℕ} {θ₁ θ₂ : ℝ}
    (h : IsGaussCircleBound k θ₁) (hle : θ₁ ≤ θ₂) :
    IsGaussCircleBound k θ₂ :=
  fun R hR1 hRunb ↦ (h R hR1 hRunb).mono (Filter.Eventually.of_forall hR1) hle

/-- Underspill for Gauss circle bounds. -/
theorem isGaussCircleBound_of_forall_gt {k : ℕ} {θ : ℝ}
    (h : ∀ γ : ℝ, θ < γ → IsGaussCircleBound k γ) :
    IsGaussCircleBound k θ :=
  fun R hR1 hRunb ↦ IsPowerBounded.of_forall_gt hR1 hRunb fun γ hγ ↦ h γ hγ R hR1 hRunb

/-- The set `gaussCircleBounds k` is closed. -/
theorem isClosed_gaussCircleBounds (k : ℕ) : IsClosed (gaussCircleBounds k) := by
  rw [← closure_subset_iff_isClosed]
  intro θ hθ
  apply isGaussCircleBound_of_forall_gt
  intro γ hγ
  obtain ⟨ξ, hξ_mem, hξ_dist⟩ := Metric.mem_closure_iff.mp hθ (γ - θ) (sub_pos.mpr hγ)
  rw [Real.dist_eq, abs_lt] at hξ_dist
  exact hξ_mem.mono (by linarith)

/-! ## Unconditional spherical-shell lower bound `k - 2 ≤ θ_k^Gauss` (`k ≥ 2`) -/

private lemma sub_mul_pow_pred_le_pow_sub_pow :
    ∀ (k : ℕ), 1 ≤ k → ∀ (a b : ℝ), 0 ≤ a → a ≤ b → (b - a) * b ^ (k - 1) ≤ b ^ k - a ^ k
  | 0, hk, _, _, _, _ => absurd hk (by decide)
  | 1, _, _, _, _, _ => by simp
  | k + 2, _, a, b, ha, hab => by
    have ih := sub_mul_pow_pred_le_pow_sub_pow (k + 1) (by omega) a b ha hab
    simp only [Nat.add_sub_cancel] at ih ⊢
    have hident : b ^ (k + 2) - a ^ (k + 2) =
        b * (b ^ (k + 1) - a ^ (k + 1)) + (b - a) * a ^ (k + 1) := by ring
    have hnonneg : 0 ≤ (b - a) * a ^ (k + 1) :=
      mul_nonneg (sub_nonneg.mpr hab) (pow_nonneg ha _)
    have hmul : b * ((b - a) * b ^ k) ≤ b * (b ^ (k + 1) - a ^ (k + 1)) :=
      mul_le_mul_of_nonneg_left ih (ha.trans hab)
    calc
      (b - a) * b ^ (k + 1) = b * ((b - a) * b ^ k) := by ring
      _ ≤ b * (b ^ (k + 1) - a ^ (k + 1)) + (b - a) * a ^ (k + 1) := by linarith
      _ = b ^ (k + 2) - a ^ (k + 2) := hident.symm

/-- Every admissible Gauss exponent in dimension `k ≥ 2` satisfies `(k : ℝ) - 2 ≤ θ`,
proved unconditionally by comparing empty lattice shells `[√(m + 1/4), √(m + 3/4)]`. -/
theorem sub_two_le_of_isGaussCircleBound {k : ℕ} (hk : 2 ≤ k) {θ : ℝ}
    (hθ : IsGaussCircleBound k θ) : (k : ℝ) - 2 ≤ θ := by
  let r₁ : ℕ → ℝ := fun i ↦ Real.sqrt ((i : ℝ) + 1 + 1 / 4)
  let r₂ : ℕ → ℝ := fun i ↦ Real.sqrt ((i : ℝ) + 1 + 3 / 4)
  let R : VariableObject ℝ := fun i ↦
    by classical exact
      if |gaussErrorTerm k (r₁ i)| ≤ |gaussErrorTerm k (r₂ i)| then r₂ i else r₁ i
  have hr₁_ge1 : ∀ i : ℕ, 1 ≤ r₁ i := fun i ↦ by
    have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    rw [← Real.sqrt_one]
    exact Real.sqrt_le_sqrt (by linarith)
  have hr₁_le_r₂ : ∀ i : ℕ, r₁ i ≤ r₂ i := fun i ↦
    Real.sqrt_le_sqrt (by linarith)
  have hR1 : ∀ i : ℕ, 1 ≤ R i := fun i ↦ by
    dsimp only [R]
    split_ifs
    · exact (hr₁_ge1 i).trans (hr₁_le_r₂ i)
    · exact hr₁_ge1 i
  have hRunb : R.IsUnbounded := by
    apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge R).mpr
    intro D
    let M : ℝ := max D 1
    obtain ⟨m : ℕ, hm : M ^ 2 ≤ (m : ℝ)⟩ := exists_nat_ge (M ^ 2)
    filter_upwards [eventually_ge_atTop m] with i hi
    have hmi : (m : ℝ) ≤ (i : ℝ) := Nat.cast_le.mpr hi
    have hMr₁ : M ≤ r₁ i := by
      have hM0 : 0 ≤ M := le_trans zero_le_one (le_max_right D 1)
      rw [← Real.sqrt_sq hM0]
      exact Real.sqrt_le_sqrt (by linarith)
    have hr₁R : r₁ i ≤ R i := by
      dsimp only [R]
      split_ifs
      · exact hr₁_le_r₂ i
      · exact le_rfl
    have hRpos : 0 ≤ R i := zero_le_one.trans (hR1 i)
    rw [Real.norm_eq_abs, abs_of_nonneg hRpos]
    exact (le_max_left D 1).trans (hMr₁.trans hr₁R)
  have hlower : ∀ i : ℕ,
      gaussUnitBallVolume k / 8 * R i ^ ((k : ℝ) - 2) ≤ ‖gaussErrorTerm k (R i)‖ := by
    intro i
    have hi0 : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    have hsq1 : r₁ i ^ 2 = (i : ℝ) + 1 + 1 / 4 := Real.sq_sqrt (by linarith)
    have hsq2 : r₂ i ^ 2 = (i : ℝ) + 1 + 3 / 4 := Real.sq_sqrt (by linarith)
    have hfl1 : ⌊r₁ i ^ 2⌋₊ = i + 1 := by
      rw [hsq1]
      refine (Nat.floor_eq_iff (by linarith)).mpr ⟨by push_cast; linarith, by push_cast; linarith⟩
    have hfl2 : ⌊r₂ i ^ 2⌋₊ = i + 1 := by
      rw [hsq2]
      refine (Nat.floor_eq_iff (by linarith)).mpr ⟨by push_cast; linarith, by push_cast; linarith⟩
    have hcnt : gaussLatticeCount k (r₁ i) = gaussLatticeCount k (r₂ i) :=
      gaussLatticeCount_eq_of_floor_sq_eq k (zero_le_one.trans (hr₁_ge1 i))
        (zero_le_one.trans ((hr₁_ge1 i).trans (hr₁_le_r₂ i))) (hfl1.trans hfl2.symm)
    have hr₂_pos : 0 < r₂ i := lt_of_lt_of_le zero_lt_one ((hr₁_ge1 i).trans (hr₁_le_r₂ i))
    have hdiff_r : 1 / (4 * r₂ i) ≤ r₂ i - r₁ i := by
      rw [div_le_iff₀ (by positivity)]
      have hprod : (r₂ i - r₁ i) * (r₂ i + r₁ i) = 1 / 2 := by nlinarith [hsq1, hsq2]
      have hsum_le : r₂ i + r₁ i ≤ 2 * r₂ i := by linarith [hr₁_le_r₂ i]
      have hsub_nn : 0 ≤ r₂ i - r₁ i := sub_nonneg.mpr (hr₁_le_r₂ i)
      nlinarith [mul_le_mul_of_nonneg_left hsum_le hsub_nn]
    have hpow_diff : 1 / 4 * r₂ i ^ (k - 2) ≤ r₂ i ^ k - r₁ i ^ k := by
      have h1 := sub_mul_pow_pred_le_pow_sub_pow k (by omega)
        (r₁ i) (r₂ i) (zero_le_one.trans (hr₁_ge1 i)) (hr₁_le_r₂ i)
      have h2 : 1 / (4 * r₂ i) * r₂ i ^ (k - 1) ≤ (r₂ i - r₁ i) * r₂ i ^ (k - 1) :=
        mul_le_mul_of_nonneg_right hdiff_r (pow_nonneg hr₂_pos.le _)
      have h3 : 1 / (4 * r₂ i) * r₂ i ^ (k - 1) = 1 / 4 * r₂ i ^ (k - 2) := by
        have hk1 : k - 1 = (k - 2) + 1 := by omega
        rw [hk1, pow_succ]
        field_simp [hr₂_pos.ne']
      linarith
    have hvol_diff :
        gaussUnitBallVolume k / 4 * r₂ i ^ (k - 2) ≤
          gaussBallVolume k (r₂ i) - gaussBallVolume k (r₁ i) := by
      unfold gaussBallVolume
      have hc := (gaussUnitBallVolume_pos k).le
      calc
        gaussUnitBallVolume k / 4 * r₂ i ^ (k - 2) =
            gaussUnitBallVolume k * (1 / 4 * r₂ i ^ (k - 2)) := by ring
        _ ≤ gaussUnitBallVolume k * (r₂ i ^ k - r₁ i ^ k) := mul_le_mul_of_nonneg_left hpow_diff hc
        _ = gaussUnitBallVolume k * r₂ i ^ k - gaussUnitBallVolume k * r₁ i ^ k := by ring
    have herr_diff :
        gaussBallVolume k (r₂ i) - gaussBallVolume k (r₁ i) ≤
          |gaussErrorTerm k (r₁ i)| + |gaussErrorTerm k (r₂ i)| := by
      have hsub : gaussBallVolume k (r₂ i) - gaussBallVolume k (r₁ i) =
          gaussErrorTerm k (r₁ i) - gaussErrorTerm k (r₂ i) := by
        unfold gaussErrorTerm
        rw [hcnt]
        ring
      rw [hsub]
      exact (le_abs_self _).trans (abs_sub _ _)
    have hmax_err : gaussUnitBallVolume k / 8 * r₂ i ^ (k - 2) ≤ |gaussErrorTerm k (R i)| := by
      dsimp only [R]
      split_ifs with hcmp <;> linarith
    have hRr₂ : R i ≤ r₂ i := by
      dsimp only [R]
      split_ifs
      · exact le_rfl
      · exact hr₁_le_r₂ i
    have hrpow_le : R i ^ ((k : ℝ) - 2) ≤ r₂ i ^ (k - 2) := by
      have hcast : (k : ℝ) - 2 = ((k - 2 : ℕ) : ℝ) := by
        rw [Nat.cast_sub hk]
        norm_num
      rw [hcast, Real.rpow_natCast]
      exact pow_le_pow_left₀ (zero_le_one.trans (hR1 i)) hRr₂ (k - 2)
    rw [Real.norm_eq_abs]
    have hc_nn : 0 ≤ gaussUnitBallVolume k / 8 :=
      (div_pos (gaussUnitBallVolume_pos k) (by norm_num)).le
    exact (mul_le_mul_of_nonneg_left hrpow_le hc_nn).trans hmax_err
  exact exponent_le_of_isPowerBounded_of_eventually_norm_ge_rpow hR1 hRunb
    (hθ R hR1 hRunb) (div_pos (gaussUnitBallVolume_pos k) (by norm_num))
    (Filter.Eventually.of_forall hlower)

/-- `gaussCircleBounds k` is bounded below for every `k ≥ 2`. -/
theorem bddBelow_gaussCircleBounds {k : ℕ} (hk : 2 ≤ k) : BddBelow (gaussCircleBounds k) :=
  ⟨(k : ℝ) - 2, fun _ hθ ↦ sub_two_le_of_isGaussCircleBound hk hθ⟩

/-- When `gaussCircleBounds k` is nonempty (`k ≥ 2`), `θ_k^Gauss` is its least element and
satisfies `(k : ℝ) - 2 ≤ θ_k^Gauss`. -/
theorem isLeast_gaussCircleExponent {k : ℕ} (hk : 2 ≤ k)
    (hne : (gaussCircleBounds k).Nonempty) :
    IsLeast (gaussCircleBounds k) (gaussCircleExponent k) :=
  ⟨(isClosed_gaussCircleBounds k).csInf_mem hne (bddBelow_gaussCircleBounds hk),
    fun _ hθ ↦ csInf_le (bddBelow_gaussCircleBounds hk) hθ⟩

/-- Unconditional lower bound `(k : ℝ) - 2 ≤ θ_k^Gauss` whenever `gaussCircleBounds k` is nonempty
(`k ≥ 2`), yielding in particular `1 ≤ θ_3^Gauss` (half of blueprint Theorem
`gauss-circle-lower-23`). -/
theorem sub_two_le_gaussCircleExponent {k : ℕ} (hk : 2 ≤ k)
    (hne : (gaussCircleBounds k).Nonempty) :
    (k : ℝ) - 2 ≤ gaussCircleExponent k :=
  le_csInf hne fun _ hθ ↦ sub_two_le_of_isGaussCircleBound hk hθ

/-! ## Unconditional existence and bracketing of the Li–Yang root `α*` -/

/-- The Li–Yang residual function `(8/25) α - (√(2(1 + 14 α)) - 5 √(-1 + 8 α))² / 200 + 51/200 - α`
whose root on `[0.3, 0.35]` governs the 2023 bounds for `θ_2^Gauss` and `α_2`. -/
def liYangResidual (α : ℝ) : ℝ :=
  (8 / 25) * α - (Real.sqrt (2 * (1 + 14 * α)) - 5 * Real.sqrt (-1 + 8 * α)) ^ 2 / 200 +
    51 / 200 - α

/-- Continuity of `liYangResidual` on `ℝ`. -/
theorem continuous_liYangResidual : Continuous liYangResidual := by
  unfold liYangResidual
  have hu : Continuous (fun α : ℝ ↦ Real.sqrt (2 * (1 + 14 * α))) :=
    Real.continuous_sqrt.comp
      (continuous_const.mul (continuous_const.add (continuous_const.mul continuous_id)))
  have hv : Continuous (fun α : ℝ ↦ 5 * Real.sqrt (-1 + 8 * α)) :=
    continuous_const.mul
      (Real.continuous_sqrt.comp (continuous_const.add (continuous_const.mul continuous_id)))
  exact (((continuous_const.mul continuous_id).sub
    (((hu.sub hv).pow 2).div_const 200)).add continuous_const).sub continuous_id

/-- Strict positivity of `liYangResidual` at `α = 393 / 1250 = 0.3144`. -/
theorem liYangResidual_pos_at_lower : 0 < liYangResidual (393 / 1250) := by
  unfold liYangResidual
  have hu_eq : (2 : ℝ) * (1 + 14 * (393 / 1250)) = 6752 / 625 := by norm_num
  have hv_eq : (-1 : ℝ) + 8 * (393 / 1250) = 947 / 625 := by norm_num
  rw [hu_eq, hv_eq]
  have hsu_lo : (164341 / 50000 : ℝ) ≤ Real.sqrt (6752 / 625) := by
    rw [← Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 164341 / 50000)]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hsu_hi : Real.sqrt (6752 / 625) ≤ 4 := by
    rw [← Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 4)]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hsv_lo : (1 : ℝ) ≤ Real.sqrt (947 / 625) := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hsv_hi : Real.sqrt (947 / 625) ≤ 61547 / 50000 := by
    rw [← Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 61547 / 50000)]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hsq :
      (Real.sqrt (6752 / 625) - 5 * Real.sqrt (947 / 625)) ^ 2 ≤
        (5 * (61547 / 50000 : ℝ) - 164341 / 50000) ^ 2 := by
    nlinarith
  linarith

/-- Strict negativity of `liYangResidual` at `α = 1573 / 5000 = 0.3146`. -/
theorem liYangResidual_neg_at_upper : liYangResidual (1573 / 5000) < 0 := by
  unfold liYangResidual
  have hu_eq : (2 : ℝ) * (1 + 14 * (1573 / 5000)) = 13511 / 1250 := by norm_num
  have hv_eq : (-1 : ℝ) + 8 * (1573 / 5000) = 948 / 625 := by norm_num
  rw [hu_eq, hv_eq]
  have hsu_hi : Real.sqrt (13511 / 1250) ≤ 10274 / 3125 := by
    rw [← Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 10274 / 3125)]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hsv_lo : (61579 / 50000 : ℝ) ≤ Real.sqrt (948 / 625) := by
    rw [← Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 61579 / 50000)]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hsq :
      (5 * (61579 / 50000 : ℝ) - 10274 / 3125) ^ 2 ≤
        (Real.sqrt (13511 / 1250) - 5 * Real.sqrt (948 / 625)) ^ 2 := by
    nlinarith
  linarith

/-- Existence of a root of `liYangResidual` in `[393 / 1250, 1573 / 5000] ⊆ [0.3, 0.35]`. -/
theorem exists_liYangRoot :
    ∃ α ∈ Set.Icc (393 / 1250 : ℝ) (1573 / 5000), liYangResidual α = 0 := by
  let g : ℝ → ℝ := fun α ↦ -liYangResidual α
  have hg_cont : ContinuousOn g (Set.Icc (393 / 1250 : ℝ) (1573 / 5000)) :=
    continuous_liYangResidual.neg.continuousOn
  have h0_mem : (0 : ℝ) ∈ Set.Icc (g (393 / 1250)) (g (1573 / 5000)) := by
    dsimp only [g]
    exact ⟨by linarith [liYangResidual_pos_at_lower], by linarith [liYangResidual_neg_at_upper]⟩
  obtain ⟨α, hα_mem, hα_eq⟩ :=
    intermediate_value_Icc (by norm_num : (393 / 1250 : ℝ) ≤ 1573 / 5000) hg_cont h0_mem
  exact ⟨α, hα_mem, by dsimp only [g] at hα_eq; linarith⟩

/-- The Li–Yang exponent `α* = 0.314483… ∈ [0.3, 0.35]` solving the Li–Yang equation
(blueprint Theorems `gauss-circle-li-yang-2023` and `divisor-2-bound`). -/
def liYangAlpha : ℝ :=
  Classical.choose exists_liYangRoot

/-- Tight rational enclosure `393 / 1250 ≤ liYangAlpha ≤ 1573 / 5000` (`[0.3144, 0.3146]`). -/
theorem liYangAlpha_mem_tight_Icc :
    liYangAlpha ∈ Set.Icc (393 / 1250 : ℝ) (1573 / 5000) :=
  (Classical.choose_spec exists_liYangRoot).1

/-- Membership `liYangAlpha ∈ [0.3, 0.35]` as stated in the blueprint. -/
theorem liYangAlpha_mem_Icc :
    liYangAlpha ∈ Set.Icc (3 / 10 : ℝ) (7 / 20) :=
  ⟨by linarith [liYangAlpha_mem_tight_Icc.1], by linarith [liYangAlpha_mem_tight_Icc.2]⟩

/-- `liYangAlpha` satisfies the exact Li–Yang fixed-point equation. -/
theorem liYangAlpha_eq :
    (8 / 25) * liYangAlpha -
        (Real.sqrt (2 * (1 + 14 * liYangAlpha)) - 5 * Real.sqrt (-1 + 8 * liYangAlpha)) ^ 2 / 200 +
        51 / 200 =
      liYangAlpha := by
  have h0 : liYangResidual liYangAlpha = 0 := (Classical.choose_spec exists_liYangRoot).2
  unfold liYangResidual at h0
  linarith

end Expdb

end
