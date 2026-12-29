/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.GaussCircle.GaussCircle
public import Mathlib.Algebra.Polynomial.Eval.Defs
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# The generalized Dirichlet divisor problem

This module formalizes the core definitions and proved properties of the blueprint's generalized
Dirichlet divisor problem chapter (`divisor-chapter`):

* The `k`-fold divisor function `d_k(n)` (`divisorCountK`), partial sum `D_k(x)` (`divisorSum`),
  main-term polynomial `P_{k-1}` (`divisorMainPolynomial`), and remainder `Δ_k(x)`
  (`divisorErrorTerm`);
* The pointwise and mean-square divisor exponents `α_k` (`divisorAlpha`) and `β_k` (`divisorBeta`)
  together with their non-asymptotic `ε`-`C` characterizations (Definition `divisor-def`);
* A complete, unconditional proof of Lemma `divisor-1`: `α_1 = 0` and `β_1 = 0` (including the
  exact mean-square integral `∫_1^{m+1} Δ_1(t)² dt = m / 3`);
* A complete, unconditional proof of the pointwise-to-mean-square comparison `β_k ≤ α_k` (for
  `α_k ≥ 0`, the first inequality of Lemma `divisor-lower`).
-/

@[expose] public section

open Filter Topology MeasureTheory
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## The `k`-fold divisor function `d_k(n)` and divisor sum `D_k(x)` -/

/-- The `k`-dimensional positive integer cube `[1, B]^k` inside `Fin k → ℕ`. -/
def natPosCube : (k : ℕ) → ℕ → Finset (Fin k → ℕ)
  | 0, _ => {Fin.elim0}
  | k + 1, B => (Finset.Icc 1 B ×ˢ natPosCube k B).image (fun p ↦ Fin.cons p.1 p.2)

/-- Membership in `natPosCube k B` is equivalent to `1 ≤ x i ≤ B` for every `i : Fin k`. -/
theorem mem_natPosCube {k B : ℕ} {x : Fin k → ℕ} :
    x ∈ natPosCube k B ↔ ∀ i : Fin k, 1 ≤ x i ∧ x i ≤ B := by
  induction k with
  | zero =>
    simp only [natPosCube, Finset.mem_singleton]
    refine ⟨fun _ i ↦ Fin.elim0 i, fun _ ↦ ?_⟩
    ext i
    exact Fin.elim0 i
  | succ k ih =>
    simp only [natPosCube, Finset.mem_image, Finset.mem_product, Finset.mem_Icc]
    constructor
    · rintro ⟨⟨a, y⟩, ⟨ha, hy⟩, rfl⟩ i
      refine Fin.cases ?_ ?_ i
      · simpa only [Fin.cons_zero] using ha
      · intro j
        simpa only [Fin.cons_succ] using ih.mp hy j
    · intro hx
      refine ⟨(x 0, fun j : Fin k ↦ x j.succ), ⟨hx 0, ih.mpr fun j ↦ hx j.succ⟩, ?_⟩
      ext i
      exact Fin.cases rfl (fun _ ↦ rfl) i

/-- The finite set of factorizations `(n₁, …, nₖ)` of `n` into `k` positive integers. -/
def divisorTupleFinset (k n : ℕ) : Finset (Fin k → ℕ) :=
  if n = 0 then ∅
  else (natPosCube k n).filter (fun x ↦ (∏ i : Fin k, x i) = n)

/-- For `n ≥ 1`, `x ∈ divisorTupleFinset k n` iff `∏ i, x i = n`. -/
theorem mem_divisorTupleFinset {k n : ℕ} (hn : 1 ≤ n) {x : Fin k → ℕ} :
    x ∈ divisorTupleFinset k n ↔ (∏ i : Fin k, x i) = n := by
  have hn0 : n ≠ 0 := by omega
  rw [divisorTupleFinset, ite_eq_right hn0, Finset.mem_filter, mem_natPosCube]
  refine ⟨fun h ↦ h.2, fun hprod ↦ ⟨fun i ↦ ?_, hprod⟩⟩
  have hdvd : x i ∣ n := by
    rw [← hprod]
    exact Finset.dvd_prod_of_mem _ (Finset.mem_univ i)
  have hxpos : 0 < x i := Nat.pos_of_dvd_of_pos hdvd hn
  exact ⟨hxpos, Nat.le_of_dvd hn hdvd⟩

/-- The `k`-fold divisor function `d_k(n) = #{(n₁, …, nₖ) ∈ (ℕ₊)^k : n₁ ⋯ nₖ = n}`. -/
def divisorCountK (k n : ℕ) : ℕ :=
  (divisorTupleFinset k n).card

/-- For `n ≥ 1`, `d_1(n) = 1`. -/
theorem divisorCountK_one {n : ℕ} (hn : 1 ≤ n) : divisorCountK 1 n = 1 := by
  have heq : divisorTupleFinset 1 n = {fun _ : Fin 1 ↦ n} := by
    ext x
    rw [mem_divisorTupleFinset hn, Finset.mem_singleton, Fin.prod_univ_one]
    refine ⟨fun h ↦ ?_, fun h ↦ by rw [h]⟩
    ext i
    rw [Fin.eq_zero i]
    exact h
  unfold divisorCountK
  rw [heq, Finset.card_singleton]

/-- The divisor summatory function `D_k(x) = ∑_{1 ≤ n ≤ x} d_k(n)`. -/
def divisorSum (k : ℕ) (x : ℝ) : ℕ :=
  if x < 1 then 0 else ∑ n ∈ Finset.Icc 1 ⌊x⌋₊, divisorCountK k n

/-- Monotonicity of `divisorSum k` on `ℝ`. -/
theorem divisorSum_mono (k : ℕ) {x y : ℝ} (hxy : x ≤ y) :
    divisorSum k x ≤ divisorSum k y := by
  unfold divisorSum
  split_ifs with hx hy hy
  · exact le_rfl
  · exact Nat.zero_le _
  · linarith
  · refine Finset.sum_le_sum_of_subset fun n hn ↦ ?_
    rw [Finset.mem_Icc] at hn ⊢
    exact ⟨hn.1, hn.2.trans (Nat.floor_mono hxy)⟩

/-- Explicit evaluation `D_1(x) = ⌊x⌋₊` for `x ≥ 1`. -/
theorem divisorSum_one_of_one_le {x : ℝ} (hx : 1 ≤ x) :
    divisorSum 1 x = ⌊x⌋₊ := by
  have hnotlt : ¬ x < 1 := not_lt.mpr hx
  rw [divisorSum, ite_eq_right hnotlt]
  have hsum : ∑ n ∈ Finset.Icc 1 ⌊x⌋₊, divisorCountK 1 n = ∑ _n ∈ Finset.Icc 1 ⌊x⌋₊, 1 :=
    Finset.sum_congr rfl fun n hn ↦ divisorCountK_one (Finset.mem_Icc.mp hn).1
  rw [hsum, Finset.sum_const, Nat.card_Icc, smul_eq_mul, mul_one, Nat.add_sub_cancel]

/-! ## Main-term polynomial `P_{k-1}` and remainder `Δ_k(x)` -/

/-- A polynomial `P` is a main-term polynomial for `D_k(x)` if `D_k(x) - x P(log x) = o(x)`. -/
def IsDivisorMainPolynomial (k : ℕ) (P : Polynomial ℝ) : Prop :=
  (fun x : ℝ ↦ (divisorSum k x : ℝ) - x * P.eval (Real.log x)) =o[atTop] (fun x : ℝ ↦ x)

/-- The main-term polynomial `P_{k-1}` of degree `< k` in `D_k(x) = x P_{k-1}(log x) + Δ_k(x)`
(normalized so `P_0 = 1` for `k = 1`). -/
def divisorMainPolynomial (k : ℕ) : Polynomial ℝ :=
  by classical exact
    if k = 1 then 1
    else if h : ∃ P : Polynomial ℝ, P.natDegree < k ∧ IsDivisorMainPolynomial k P
      then Classical.choose h
      else 0

/-- For `k = 1`, `P_0 = 1`. -/
@[simp] theorem divisorMainPolynomial_one : divisorMainPolynomial 1 = 1 := by
  simp [divisorMainPolynomial]

/-- The generalized Dirichlet divisor error term `Δ_k(x) = D_k(x) - x P_{k-1}(log x)`. -/
def divisorErrorTerm (k : ℕ) (x : ℝ) : ℝ :=
  (divisorSum k x : ℝ) - x * (divisorMainPolynomial k).eval (Real.log x)

/-- Explicit formula `Δ_1(x) = ⌊x⌋₊ - x` for `x ≥ 1`. -/
theorem divisorErrorTerm_one_of_one_le {x : ℝ} (hx : 1 ≤ x) :
    divisorErrorTerm 1 x = (⌊x⌋₊ : ℝ) - x := by
  unfold divisorErrorTerm
  rw [divisorSum_one_of_one_le hx, divisorMainPolynomial_one, Polynomial.eval_one, mul_one]

/-- Uniform bound `|Δ_1(x)| ≤ 1` for `x ≥ 1`. -/
theorem abs_divisorErrorTerm_one_le_one {x : ℝ} (hx : 1 ≤ x) :
    |divisorErrorTerm 1 x| ≤ 1 := by
  rw [divisorErrorTerm_one_of_one_le hx, abs_le]
  have h1 : (⌊x⌋₊ : ℝ) ≤ x := Nat.floor_le (zero_le_one.trans hx)
  have h2 : x < (⌊x⌋₊ : ℝ) + 1 := Nat.lt_floor_add_one x
  exact ⟨by linarith, by linarith⟩

/-- `P_0 = 1` satisfies `D_1(x) - x P_0(log x) = o(x)` as `x → ∞`. -/
theorem isDivisorMainPolynomial_one : IsDivisorMainPolynomial 1 (divisorMainPolynomial 1) := by
  unfold IsDivisorMainPolynomial
  have hzero : ∀ᶠ x : ℝ in atTop, x = 0 →
      (divisorSum 1 x : ℝ) - x * (divisorMainPolynomial 1).eval (Real.log x) = 0 := by
    filter_upwards [eventually_ge_atTop (1 : ℝ)] with x hx hx0
    linarith
  rw [Asymptotics.isLittleO_iff_tendsto' hzero]
  apply squeeze_zero_norm' (a := fun x : ℝ ↦ 1 / x)
  · filter_upwards [eventually_ge_atTop (1 : ℝ)] with x hx
    have hpos : 0 < x := lt_of_lt_of_le zero_lt_one hx
    change ‖divisorErrorTerm 1 x / x‖ ≤ 1 / x
    rw [norm_div, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos hpos]
    exact div_le_div_of_nonneg_right (abs_divisorErrorTerm_one_le_one hx) hpos.le
  · simpa only [one_div] using tendsto_inv_atTop_zero

/-! ## Pointwise (`α_k`) and mean-square (`β_k`) divisor exponents -/

/-- The root-mean-square error `(|(1 / x) ∫_1^x Δ_k(t)² dt|)^{1/2}` appearing in the definition of
`β_k` (blueprint Definition `divisor-def`). -/
def divisorMeanSquare (k : ℕ) (x : ℝ) : ℝ :=
  |1 / x * ∫ t in (1 : ℝ)..x, divisorErrorTerm k t ^ 2| ^ (1 / 2 : ℝ)

/-- Admissible pointwise exponent `Δ_k(x) ≪ x^{α + o(1)}` on unbounded `x ≥ 1`
(blueprint Definition `divisor-def`). -/
def IsDivisorAlphaBound (k : ℕ) (α : ℝ) : Prop :=
  ∀ x : VariableObject ℝ,
    (∀ i, 1 ≤ x i) →
    x.IsUnbounded →
    IsPowerBounded (fun i ↦ divisorErrorTerm k (x i)) x α

/-- Admissible mean-square exponent `((1 / x) ∫_1^x Δ_k(t)² dt)^{1/2} ≪ x^{β + o(1)}` on unbounded
`x ≥ 1` (blueprint Definition `divisor-def`). -/
def IsDivisorBetaBound (k : ℕ) (β : ℝ) : Prop :=
  ∀ x : VariableObject ℝ,
    (∀ i, 1 ≤ x i) →
    x.IsUnbounded →
    IsPowerBounded (fun i ↦ divisorMeanSquare k (x i)) x β

/-- Non-asymptotic `ε`-`C` formulation of `IsDivisorAlphaBound k α`
(blueprint paragraph after Definition `divisor-def`). -/
def IsDivisorAlphaBoundNonAsymptotic (k : ℕ) (α : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C : ℝ, 0 < C ∧ ∀ x : ℝ, C ≤ x → |divisorErrorTerm k x| ≤ C * x ^ (α + ε)

/-- Non-asymptotic `ε`-`C` formulation of `IsDivisorBetaBound k β`
(blueprint paragraph after Definition `divisor-def`). -/
def IsDivisorBetaBoundNonAsymptotic (k : ℕ) (β : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C : ℝ, 0 < C ∧ ∀ x : ℝ, C ≤ x → divisorMeanSquare k x ≤ C * x ^ (β + ε)

/-- Equivalence between asymptotic and non-asymptotic definitions of `α_k` bounds. -/
theorem isDivisorAlphaBound_iff_nonAsymptotic {k : ℕ} {α : ℝ} :
    IsDivisorAlphaBound k α ↔ IsDivisorAlphaBoundNonAsymptotic k α :=
  forall_unbounded_isPowerBounded_iff_nonAsymptotic (divisorErrorTerm k) α

/-- Equivalence between asymptotic and non-asymptotic definitions of `β_k` bounds. -/
theorem isDivisorBetaBound_iff_nonAsymptotic {k : ℕ} {β : ℝ} :
    IsDivisorBetaBound k β ↔ IsDivisorBetaBoundNonAsymptotic k β := by
  rw [IsDivisorBetaBound, forall_unbounded_isPowerBounded_iff_nonAsymptotic]
  unfold IsDivisorBetaBoundNonAsymptotic divisorMeanSquare
  refine forall_congr' fun ε ↦ imp_congr_right fun _ ↦ exists_congr fun C ↦
    and_congr_right fun _ ↦ forall_congr' fun x ↦ imp_congr_right fun _ ↦ ?_
  rw [abs_of_nonneg (Real.rpow_nonneg (abs_nonneg _) _)]

/-- The sets of admissible `α_k` and `β_k` bounds. -/
def divisorAlphaBounds (k : ℕ) : Set ℝ := {α : ℝ | IsDivisorAlphaBound k α}

/-- The set of admissible `β_k` bounds. -/
def divisorBetaBounds (k : ℕ) : Set ℝ := {β : ℝ | IsDivisorBetaBound k β}

/-- The pointwise divisor error exponent `α_k` (blueprint Definition `divisor-def`). -/
def divisorAlpha (k : ℕ) : ℝ := sInf (divisorAlphaBounds k)

/-- The mean-square divisor error exponent `β_k` (blueprint Definition `divisor-def`). -/
def divisorBeta (k : ℕ) : ℝ := sInf (divisorBetaBounds k)

/-- Upward closure of `IsDivisorAlphaBound`. -/
theorem IsDivisorAlphaBound.mono {k : ℕ} {α₁ α₂ : ℝ}
    (h : IsDivisorAlphaBound k α₁) (hle : α₁ ≤ α₂) : IsDivisorAlphaBound k α₂ :=
  fun x hx1 hxunb ↦ (h x hx1 hxunb).mono (Filter.Eventually.of_forall hx1) hle

/-- Upward closure of `IsDivisorBetaBound`. -/
theorem IsDivisorBetaBound.mono {k : ℕ} {β₁ β₂ : ℝ}
    (h : IsDivisorBetaBound k β₁) (hle : β₁ ≤ β₂) : IsDivisorBetaBound k β₂ :=
  fun x hx1 hxunb ↦ (h x hx1 hxunb).mono (Filter.Eventually.of_forall hx1) hle

/-- Underspill for `IsDivisorAlphaBound`. -/
theorem isDivisorAlphaBound_of_forall_gt {k : ℕ} {α : ℝ}
    (h : ∀ γ : ℝ, α < γ → IsDivisorAlphaBound k γ) : IsDivisorAlphaBound k α :=
  fun x hx1 hxunb ↦ IsPowerBounded.of_forall_gt hx1 hxunb fun γ hγ ↦ h γ hγ x hx1 hxunb

/-- Underspill for `IsDivisorBetaBound`. -/
theorem isDivisorBetaBound_of_forall_gt {k : ℕ} {β : ℝ}
    (h : ∀ γ : ℝ, β < γ → IsDivisorBetaBound k γ) : IsDivisorBetaBound k β :=
  fun x hx1 hxunb ↦ IsPowerBounded.of_forall_gt hx1 hxunb fun γ hγ ↦ h γ hγ x hx1 hxunb

/-- Closedness of `divisorAlphaBounds k`. -/
theorem isClosed_divisorAlphaBounds (k : ℕ) : IsClosed (divisorAlphaBounds k) := by
  rw [← closure_subset_iff_isClosed]
  intro α hα
  apply isDivisorAlphaBound_of_forall_gt
  intro γ hγ
  obtain ⟨ξ, hξ_mem, hξ_dist⟩ := Metric.mem_closure_iff.mp hα (γ - α) (sub_pos.mpr hγ)
  rw [Real.dist_eq, abs_lt] at hξ_dist
  exact hξ_mem.mono (by linarith)

/-- Closedness of `divisorBetaBounds k`. -/
theorem isClosed_divisorBetaBounds (k : ℕ) : IsClosed (divisorBetaBounds k) := by
  rw [← closure_subset_iff_isClosed]
  intro β hβ
  apply isDivisorBetaBound_of_forall_gt
  intro γ hγ
  obtain ⟨ξ, hξ_mem, hξ_dist⟩ := Metric.mem_closure_iff.mp hβ (γ - β) (sub_pos.mpr hγ)
  rw [Real.dist_eq, abs_lt] at hξ_dist
  exact hξ_mem.mono (by linarith)

/-! ## Unconditional proof of `β_k ≤ α_k` (first inequality of Lemma `divisor-lower`) -/

/-- Inserting a nonnegative pointwise bound `Δ_k(t) ≪ t^{α + o(1)}` into the mean-square integral
yields `IsDivisorBetaBound k α` (first half of blueprint Lemma `divisor-lower`). -/
theorem IsDivisorAlphaBound.isDivisorBetaBound {k : ℕ} {α : ℝ}
    (hα0 : 0 ≤ α) (hα : IsDivisorAlphaBound k α) :
    IsDivisorBetaBound k α := by
  rw [isDivisorBetaBound_iff_nonAsymptotic]
  rw [isDivisorAlphaBound_iff_nonAsymptotic] at hα
  intro ε hε
  obtain ⟨C₀, hC₀pos, hC₀⟩ := hα (ε / 2) (half_pos hε)
  let M : ℝ := max C₀ 1
  have hM1 : 1 ≤ M := le_max_right C₀ 1
  have hpoly_cont :
      ContinuousOn (fun t : ℝ ↦ t * (divisorMainPolynomial k).eval (Real.log t)) (Set.Icc 1 M) := by
    refine continuousOn_id.mul ?_
    exact (divisorMainPolynomial k).continuous.comp_continuousOn
      (Real.continuousOn_log.mono fun t ht ↦
        Set.mem_compl_singleton_iff.mpr (by linarith [ht.1]))
  obtain ⟨Bₚ, hBₚ⟩ := isCompact_Icc.exists_bound_of_continuousOn hpoly_cont
  let B₁ : ℝ := (divisorSum k M : ℝ) + max Bₚ 0
  let K : ℝ := max (max B₁ C₀) 1
  have hK1 : 1 ≤ K := le_max_right _ 1
  have hKpos : 0 < K := lt_of_lt_of_le zero_lt_one hK1
  refine ⟨max K M, lt_of_lt_of_le hKpos (le_max_left K M), fun x hx ↦ ?_⟩
  have hxM : M ≤ x := (le_max_right K M).trans hx
  have hx1 : 1 ≤ x := hM1.trans hxM
  have hxpos : 0 < x := lt_of_lt_of_le zero_lt_one hx1
  have hpoint : ∀ t ∈ Set.uIoc (1 : ℝ) x,
      ‖divisorErrorTerm k t ^ 2‖ ≤ (K * x ^ (α + ε / 2)) ^ 2 := by
    intro t ht
    rw [Set.uIoc_of_le hx1, Set.mem_Ioc] at ht
    have ht1 : 1 ≤ t := ht.1.le
    have htx : t ≤ x := ht.2
    have habs_t : |divisorErrorTerm k t| ≤ K * x ^ (α + ε / 2) := by
      by_cases htM : t ≤ M
      · have hsum_le : (divisorSum k t : ℝ) ≤ (divisorSum k M : ℝ) :=
          Nat.cast_le.mpr (divisorSum_mono k htM)
        have hpoly_le : |t * (divisorMainPolynomial k).eval (Real.log t)| ≤ max Bₚ 0 := by
          have hb := hBₚ t ⟨ht1, htM⟩
          rw [Real.norm_eq_abs] at hb
          exact hb.trans (le_max_left Bₚ 0)
        have hle_B₁ : |divisorErrorTerm k t| ≤ B₁ := by
          unfold divisorErrorTerm B₁
          have h1 : |(divisorSum k t : ℝ) - t * (divisorMainPolynomial k).eval (Real.log t)| ≤
              |(divisorSum k t : ℝ)| + |t * (divisorMainPolynomial k).eval (Real.log t)| :=
            abs_sub _ _
          have habs : |(divisorSum k t : ℝ)| = (divisorSum k t : ℝ) :=
            abs_of_nonneg (Nat.cast_nonneg _)
          linarith
        have hB₁K : B₁ ≤ K := le_trans (le_max_left B₁ C₀) (le_max_left _ 1)
        have h1pow : 1 ≤ x ^ (α + ε / 2) := Real.one_le_rpow hx1 (by linarith)
        calc
          |divisorErrorTerm k t| ≤ K * 1 := by linarith
          _ ≤ K * x ^ (α + ε / 2) := mul_le_mul_of_nonneg_left h1pow hKpos.le
      · have htC₀ : C₀ ≤ t := le_trans (le_max_left C₀ 1) (le_of_not_ge htM)
        have hle_C₀ := hC₀ t htC₀
        have hC₀K : C₀ ≤ K := le_trans (le_max_right B₁ C₀) (le_max_left _ 1)
        have htpow : t ^ (α + ε / 2) ≤ x ^ (α + ε / 2) :=
          Real.rpow_le_rpow (zero_le_one.trans ht1) htx (by linarith)
        calc
          |divisorErrorTerm k t| ≤ C₀ * t ^ (α + ε / 2) := hle_C₀
          _ ≤ K * x ^ (α + ε / 2) :=
            mul_le_mul hC₀K htpow (Real.rpow_nonneg (zero_le_one.trans ht1) _) hKpos.le
    rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _), ← sq_abs (divisorErrorTerm k t)]
    exact pow_le_pow_left₀ (abs_nonneg _) habs_t 2
  have hint := intervalIntegral.norm_integral_le_of_norm_le_const hpoint
  rw [Real.norm_eq_abs, abs_of_nonneg (sub_nonneg.mpr hx1)] at hint
  have hsub_le : x - 1 ≤ x := by linarith
  have hmean_le :
      |1 / x * ∫ t in (1 : ℝ)..x, divisorErrorTerm k t ^ 2| ≤ (K * x ^ (α + ε / 2)) ^ 2 := by
    rw [abs_mul, abs_of_pos (one_div_pos.mpr hxpos), one_div]
    have hmul : |∫ t in (1 : ℝ)..x, divisorErrorTerm k t ^ 2| ≤
        (K * x ^ (α + ε / 2)) ^ 2 * x :=
      hint.trans (mul_le_mul_of_nonneg_left hsub_le (sq_nonneg _))
    calc
      x⁻¹ * |∫ t in (1 : ℝ)..x, divisorErrorTerm k t ^ 2| ≤
          x⁻¹ * ((K * x ^ (α + ε / 2)) ^ 2 * x) :=
        mul_le_mul_of_nonneg_left hmul (inv_nonneg.mpr hxpos.le)
      _ = (K * x ^ (α + ε / 2)) ^ 2 := by field_simp [hxpos.ne']
  unfold divisorMeanSquare
  have hrhs_nn : 0 ≤ K * x ^ (α + ε / 2) := mul_nonneg hKpos.le (Real.rpow_nonneg hxpos.le _)
  calc
    |1 / x * ∫ t in (1 : ℝ)..x, divisorErrorTerm k t ^ 2| ^ (1 / 2 : ℝ) ≤
        ((K * x ^ (α + ε / 2)) ^ 2) ^ (1 / 2 : ℝ) :=
      Real.rpow_le_rpow (abs_nonneg _) hmean_le (by norm_num)
    _ = K * x ^ (α + ε / 2) := by
      rw [← Real.rpow_natCast (K * x ^ (α + ε / 2)) 2, ← Real.rpow_mul hrhs_nn]
      norm_num
    _ ≤ max K M * x ^ (α + ε) :=
      mul_le_mul (le_max_left K M)
        (Real.rpow_le_rpow_of_exponent_le hx1 (by linarith))
        (Real.rpow_nonneg hxpos.le _) (lt_of_lt_of_le hKpos (le_max_left K M)).le

/-- First inequality of blueprint Lemma `divisor-lower`: `β_k ≤ α_k` whenever `0 ≤ α_k`,
`divisorAlphaBounds k` is nonempty and bounded below, and `divisorBetaBounds k` is bounded below. -/
theorem divisorBeta_le_divisorAlpha {k : ℕ}
    (hne : (divisorAlphaBounds k).Nonempty)
    (hbddα : BddBelow (divisorAlphaBounds k))
    (hbddβ : BddBelow (divisorBetaBounds k))
    (hα0 : 0 ≤ divisorAlpha k) :
    divisorBeta k ≤ divisorAlpha k := by
  have hmem : IsDivisorAlphaBound k (divisorAlpha k) :=
    (isClosed_divisorAlphaBounds k).csInf_mem hne hbddα
  exact csInf_le hbddβ (hmem.isDivisorBetaBound hα0)

/-! ## Complete unconditional proof of Lemma `divisor-1`: `α_1 = β_1 = 0` -/

/-- `0` is an admissible pointwise exponent for `Δ_1`. -/
theorem isDivisorAlphaBound_one_zero : IsDivisorAlphaBound 1 0 := by
  rw [isDivisorAlphaBound_iff_nonAsymptotic]
  intro ε hε
  refine ⟨1, zero_lt_one, fun x hx ↦ ?_⟩
  rw [one_mul, zero_add]
  exact (abs_divisorErrorTerm_one_le_one hx).trans (Real.one_le_rpow hx hε.le)

/-- Every admissible pointwise exponent for `Δ_1` is nonnegative, proved by sampling at
`x_i = i + 1 + 3 / 4`. -/
theorem nonneg_of_isDivisorAlphaBound_one {α : ℝ} (hα : IsDivisorAlphaBound 1 α) :
    0 ≤ α := by
  let x : VariableObject ℝ := fun i ↦ (i : ℝ) + 1 + 3 / 4
  have hx1 : ∀ i : ℕ, 1 ≤ x i := fun i ↦ by
    have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    dsimp only [x]
    linarith
  have hxunb : x.IsUnbounded := by
    apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge x).mpr
    intro D
    obtain ⟨m : ℕ, hm : D ≤ (m : ℝ)⟩ := exists_nat_ge D
    filter_upwards [eventually_ge_atTop m] with i hi
    have hmi : (m : ℝ) ≤ (i : ℝ) := Nat.cast_le.mpr hi
    rw [Real.norm_eq_abs, abs_of_nonneg (zero_le_one.trans (hx1 i))]
    dsimp only [x]
    linarith
  have hlower : ∀ i : ℕ, (3 / 4 : ℝ) * x i ^ (0 : ℝ) ≤ ‖divisorErrorTerm 1 (x i)‖ := by
    intro i
    have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    have hfl : ⌊x i⌋₊ = i + 1 := by
      refine (Nat.floor_eq_iff (zero_le_one.trans (hx1 i))).mpr ?_
      dsimp only [x]
      exact ⟨by push_cast; linarith, by push_cast; linarith⟩
    rw [Real.rpow_zero, mul_one, Real.norm_eq_abs, divisorErrorTerm_one_of_one_le (hx1 i), hfl]
    dsimp only [x]
    push_cast
    rw [show (i : ℝ) + 1 - ((i : ℝ) + 1 + 3 / 4) = -(3 / 4) by ring]
    norm_num
  exact exponent_le_of_isPowerBounded_of_eventually_norm_ge_rpow hx1 hxunb
    (hα x hx1 hxunb) (by norm_num) (Filter.Eventually.of_forall hlower)

/-- Unconditional proof of `α_1 = 0` (first part of blueprint Lemma `divisor-1`). -/
theorem divisorAlpha_one : divisorAlpha 1 = 0 := by
  have hbdd : BddBelow (divisorAlphaBounds 1) := ⟨0, fun _ h ↦ nonneg_of_isDivisorAlphaBound_one h⟩
  exact le_antisymm (csInf_le hbdd isDivisorAlphaBound_one_zero)
    (le_csInf ⟨0, isDivisorAlphaBound_one_zero⟩ fun _ h ↦ nonneg_of_isDivisorAlphaBound_one h)

private lemma intervalIntegrable_divisorErrorTerm_one_sq_unit (n : ℕ) (hn : 1 ≤ n) :
    IntervalIntegrable (fun t : ℝ ↦ divisorErrorTerm 1 t ^ 2) volume (n : ℝ) ((n : ℝ) + 1) := by
  have hpoly : IntervalIntegrable (fun t : ℝ ↦ ((n : ℝ) - t) ^ 2) volume (n : ℝ) ((n : ℝ) + 1) :=
    ((continuous_const.sub continuous_id).pow 2).intervalIntegrable _ _
  simp only [intervalIntegrable_iff, Set.uIoc_of_le (by linarith : (n : ℝ) ≤ (n : ℝ) + 1)]
    at hpoly ⊢
  apply hpoly.congr
  simp only [Filter.EventuallyEq, MeasureTheory.ae_restrict_iff' measurableSet_Ioc]
  filter_upwards [MeasureTheory.Measure.ae_ne volume ((n : ℝ) + 1)] with t hne ht
  rw [Set.mem_Ioc] at ht
  have hlt : t < (n : ℝ) + 1 := lt_of_le_of_ne ht.2 hne
  have hn1 : (1 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
  have ht1 : 1 ≤ t := hn1.trans ht.1.le
  have hfl : ⌊t⌋₊ = n :=
    (Nat.floor_eq_iff (zero_le_one.trans ht1)).mpr ⟨ht.1.le, hlt⟩
  rw [divisorErrorTerm_one_of_one_le ht1, hfl]

private lemma integral_divisorErrorTerm_one_sq_unit (n : ℕ) (hn : 1 ≤ n) :
    ∫ t in (n : ℝ)..((n : ℝ) + 1), divisorErrorTerm 1 t ^ 2 = 1 / 3 := by
  have hcongr :
      ∫ t in (n : ℝ)..((n : ℝ) + 1), divisorErrorTerm 1 t ^ 2 =
        ∫ t in (n : ℝ)..((n : ℝ) + 1), (t - (n : ℝ)) ^ 2 := by
    apply intervalIntegral.integral_congr_Ioo_of_le (by linarith)
    intro t ht
    rw [Set.mem_Ioo] at ht
    have hn1 : (1 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
    have ht1 : 1 ≤ t := hn1.trans ht.1.le
    have hfl : ⌊t⌋₊ = n :=
      (Nat.floor_eq_iff (zero_le_one.trans ht1)).mpr ⟨ht.1.le, ht.2⟩
    dsimp only
    rw [divisorErrorTerm_one_of_one_le ht1, hfl]
    ring
  rw [hcongr]
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun t : ℝ ↦ (t - (n : ℝ)) ^ 3 / 3)
    (f' := fun t : ℝ ↦ (t - (n : ℝ)) ^ 2)
    (a := (n : ℝ)) (b := (n : ℝ) + 1)
    (fun t _ ↦ by
      have hd := (((hasDerivAt_id t).sub_const (n : ℝ)).pow 3).div_const 3
      have hfn : (fun u : ℝ ↦ ((fun v : ℝ ↦ id v - (n : ℝ)) ^ 3) u / 3) =
          (fun u : ℝ ↦ (u - (n : ℝ)) ^ 3 / 3) := by
        ext u
        simp only [Pi.pow_apply, id]
      have hder : ((3 : ℕ) : ℝ) * (id t - (n : ℝ)) ^ (3 - 1) * 1 / 3 = (t - (n : ℝ)) ^ 2 := by
        simp only [id]
        ring
      rwa [hfn, hder] at hd)
    (((continuous_id.sub continuous_const).pow 2).intervalIntegrable _ _)
  rw [hftc]
  ring

private lemma intervalIntegrable_and_integral_divisorErrorTerm_one_sq :
    ∀ m : ℕ,
      IntervalIntegrable (fun t : ℝ ↦ divisorErrorTerm 1 t ^ 2) volume 1 ((m : ℝ) + 1) ∧
        ∫ t in (1 : ℝ)..((m : ℝ) + 1), divisorErrorTerm 1 t ^ 2 = (m : ℝ) / 3
  | 0 => by simp
  | m + 1 => by
    obtain ⟨hint_m, hval_m⟩ := intervalIntegrable_and_integral_divisorErrorTerm_one_sq m
    have hint_step := intervalIntegrable_divisorErrorTerm_one_sq_unit (m + 1) (by omega)
    have hval_step := integral_divisorErrorTerm_one_sq_unit (m + 1) (by omega)
    have hcast1 : (((m + 1 : ℕ) : ℝ)) = (m : ℝ) + 1 := by push_cast; ring
    rw [hcast1] at hint_step hval_step
    refine ⟨?_, ?_⟩
    · rw [hcast1]
      exact hint_m.trans hint_step
    · rw [hcast1, ← intervalIntegral.integral_add_adjacent_intervals hint_m hint_step,
        hval_m, hval_step]
      ring

/-- `0` is an admissible mean-square exponent for `Δ_1`. -/
theorem isDivisorBetaBound_one_zero : IsDivisorBetaBound 1 0 :=
  isDivisorAlphaBound_one_zero.isDivisorBetaBound le_rfl

/-- Every admissible mean-square exponent for `Δ_1` is nonnegative, proved from the exact
integral evaluation `∫_1^{i+2} Δ_1(t)² dt = (i + 1) / 3`. -/
theorem nonneg_of_isDivisorBetaBound_one {β : ℝ} (hβ : IsDivisorBetaBound 1 β) :
    0 ≤ β := by
  let x : VariableObject ℝ := fun i ↦ ((i + 1 : ℕ) : ℝ) + 1
  have hx1 : ∀ i : ℕ, 1 ≤ x i := fun i ↦ by
    have hi0 : (0 : ℝ) ≤ ((i + 1 : ℕ) : ℝ) := Nat.cast_nonneg _
    dsimp only [x]
    linarith
  have hxunb : x.IsUnbounded := by
    apply (VariableObject.isUnbounded_iff_forall_eventually_norm_ge x).mpr
    intro D
    obtain ⟨m : ℕ, hm : D ≤ (m : ℝ)⟩ := exists_nat_ge D
    filter_upwards [eventually_ge_atTop m] with i hi
    have hmi : (m : ℝ) ≤ (i : ℝ) := Nat.cast_le.mpr hi
    rw [Real.norm_eq_abs, abs_of_nonneg (zero_le_one.trans (hx1 i))]
    dsimp only [x]
    push_cast
    linarith
  have hlower : ∀ i : ℕ,
      (1 / 6 : ℝ) ^ (1 / 2 : ℝ) * x i ^ (0 : ℝ) ≤ ‖divisorMeanSquare 1 (x i)‖ := by
    intro i
    have hval := (intervalIntegrable_and_integral_divisorErrorTerm_one_sq (i + 1)).2
    rw [Real.rpow_zero, mul_one, Real.norm_eq_abs]
    unfold divisorMeanSquare
    rw [abs_of_nonneg (Real.rpow_nonneg (abs_nonneg _) _)]
    change (1 / 6 : ℝ) ^ (1 / 2 : ℝ) ≤
      |1 / (((i + 1 : ℕ) : ℝ) + 1) *
        ∫ t in (1 : ℝ)..(((i + 1 : ℕ) : ℝ) + 1), divisorErrorTerm 1 t ^ 2| ^ (1 / 2 : ℝ)
    rw [hval]
    refine Real.rpow_le_rpow (by norm_num) ?_ (by norm_num)
    have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    have hpos : 0 < 1 / (((i + 1 : ℕ) : ℝ) + 1) * (((i + 1 : ℕ) : ℝ) / 3) := by positivity
    rw [abs_of_pos hpos]
    have hden : 0 < (((i + 1 : ℕ) : ℝ) + 1) * 3 := by positivity
    have hrew : 1 / (((i + 1 : ℕ) : ℝ) + 1) * (((i + 1 : ℕ) : ℝ) / 3) =
        ((i + 1 : ℕ) : ℝ) / ((((i + 1 : ℕ) : ℝ) + 1) * 3) := by
      rw [div_mul_div_comm, one_mul]
    rw [hrew, div_le_div_iff₀ (by norm_num) hden]
    push_cast
    linarith
  exact exponent_le_of_isPowerBounded_of_eventually_norm_ge_rpow hx1 hxunb
    (hβ x hx1 hxunb) (Real.rpow_pos_of_pos (by norm_num) _)
    (Filter.Eventually.of_forall hlower)

/-- Unconditional proof of `β_1 = 0` (second part of blueprint Lemma `divisor-1`). -/
theorem divisorBeta_one : divisorBeta 1 = 0 := by
  have hbdd : BddBelow (divisorBetaBounds 1) := ⟨0, fun _ h ↦ nonneg_of_isDivisorBetaBound_one h⟩
  exact le_antisymm (csInf_le hbdd isDivisorBetaBound_one_zero)
    (le_csInf ⟨0, isDivisorBetaBound_one_zero⟩ fun _ h ↦ nonneg_of_isDivisorBetaBound_one h)

/-- Blueprint Lemma `divisor-1`: `α_1 = 0` and `β_1 = 0`, proved unconditionally. -/
theorem divisorExponents_one : divisorAlpha 1 = 0 ∧ divisorBeta 1 = 0 :=
  ⟨divisorAlpha_one, divisorBeta_one⟩

end Expdb

end
