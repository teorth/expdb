/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.Basic.Definitions
public import Expdb.Basic.PowerAsymptotics
public import Expdb.ExponentialSums.FixedExponentialSum
public import Expdb.Fourier.L2Integral
public import Mathlib.Analysis.SpecialFunctions.Pow.Complex
public import Mathlib.Order.Interval.Finset.Nat

/-!
# Large value patterns and the large value exponent

This module formalizes Definitions `large-pattern-def` and `lv-def` from the blueprint's
Large value estimates chapter (`largevalue-chapter`).

## Main definitions

- `Expdb.dirichletPolySum`: the dyadic Dirichlet polynomial `∑ n ∈ [N, 2N], a n * n ^ (-i t)`.
- `Expdb.LargeValuePattern`: a fixed-parameter large value pattern `(N, T, V, a, t₀, W)`.
- `Expdb.IsZetaLargeValuePattern`: a large value pattern with `J = [T, 2T]` and `a` the indicator
  of a subinterval of `[N, 2N]`.
- `Expdb.IsLargeValueBound`: admissibility of an exponent `ρ` for large value patterns at
  parameters `(σ, τ)`.
- `Expdb.largeValueBounds`: the set of admissible exponents at `(σ, τ)`.
- `Expdb.largeValueExponent`: the least admissible exponent `LV(σ, τ)`.
-/

@[expose] public section

open Filter Topology
open scoped Expdb FourierTransform

noncomputable section

namespace Expdb

/-! ## Dirichlet polynomials and large value patterns -/

/-- Rewrite `n ^ (-i t)` for a positive natural number `n` as a real Fourier character at
frequency `-log n / (2π)`. -/
theorem natCast_cpow_neg_mul_I {n : ℕ} (hn : 0 < n) (t : ℝ) :
    (n : ℂ) ^ (-((t : ℂ) * Complex.I)) =
      (𝐞 (-(Real.log (n : ℝ) / (2 * Real.pi)) * t) : ℂ) := by
  have hnC : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hn.ne'
  rw [Complex.cpow_def_of_ne_zero hnC, Real.fourierChar_apply]
  congr 1
  have hlog : Complex.log (n : ℂ) = ((Real.log (n : ℝ) : ℝ) : ℂ) := by
    rw [← Complex.ofReal_natCast, Complex.ofReal_log (Nat.cast_nonneg n)]
  rw [hlog]
  push_cast
  field_simp [Real.pi_ne_zero]

/-- For a positive natural number `n` and real `t`, `n ^ (-i t)` has unit norm. -/
@[simp] theorem norm_natCast_cpow_neg_mul_I {n : ℕ} (hn : 0 < n) (t : ℝ) :
    ‖(n : ℂ) ^ (-((t : ℂ) * Complex.I))‖ = 1 := by
  rw [natCast_cpow_neg_mul_I hn t]
  simp

/-- The dyadic Dirichlet polynomial `∑ n ∈ [N, 2N], a_n n ^ (-i t)`. -/
def dirichletPolySum (N : ℝ) (a : ℕ → ℂ) (t : ℝ) : ℂ :=
  ∑ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, a n * (n : ℂ) ^ (-((t : ℂ) * Complex.I))

/-- For `N > 0`, the dyadic Dirichlet polynomial is an exponential sum with frequencies
`-log n / (2π)`. -/
theorem dirichletPolySum_eq_expSum {N : ℝ} (hN : 0 < N) (a : ℕ → ℂ) (t : ℝ) :
    dirichletPolySum N a t =
      expSum (fun n : ↥(Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) ↦ a n)
        (fun n : ↥(Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) ↦ -(Real.log (n : ℝ) / (2 * Real.pi))) t := by
  rw [dirichletPolySum, expSum, ← Finset.sum_coe_sort (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊)]
  refine Finset.sum_congr rfl fun n _ ↦ ?_
  have hn_mem := Finset.mem_Icc.mp n.property
  have hnpos_real : 0 < ((n : ℕ) : ℝ) :=
    hN.trans_le ((Nat.le_ceil N).trans (by exact_mod_cast hn_mem.1))
  have hnpos : 0 < (n : ℕ) := by exact_mod_cast hnpos_real
  rw [natCast_cpow_neg_mul_I hnpos t]

/-- A fixed-parameter large value pattern `(N, T, V, a, t₀, W)` on the interval `[t₀, t₀ + T]` of
length `T`, formalizing blueprint Definition `large-pattern-def`. -/
structure LargeValuePattern where
  /-- The dyadic summation scale `N > 1`. -/
  N : ℝ
  /-- The length `T > 0` of the frequency interval `[t₀, t₀ + T]`. -/
  T : ℝ
  /-- The lower bound `V > 0` on the magnitude of the Dirichlet polynomial. -/
  V : ℝ
  /-- The complex coefficients `a_n`. -/
  a : ℕ → ℂ
  /-- The left endpoint `t₀` of the frequency interval `[t₀, t₀ + T]`. -/
  t₀ : ℝ
  /-- The finite `1`-separated set `W` of large-value points. -/
  W : Finset ℝ
  /-- The scale satisfies `1 < N`. -/
  one_lt_N : 1 < N
  /-- The interval length satisfies `0 < T`. -/
  T_pos : 0 < T
  /-- The threshold satisfies `0 < V`. -/
  V_pos : 0 < V
  /-- The coefficients are `1`-bounded on `[N, 2N]`. -/
  oneBounded_a : IsOneBounded (fun n : ↥(Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) ↦ a n)
  /-- Every point of `W` lies in `[t₀, t₀ + T]`. -/
  W_subset : ∀ t ∈ W, t ∈ Set.Icc t₀ (t₀ + T)
  /-- The set `W` is `1`-separated. -/
  oneSeparated_W : IsOneSeparated W
  /-- The Dirichlet polynomial has magnitude at least `V` on `W`. -/
  large_values : ∀ t ∈ W, V ≤ ‖dirichletPolySum N a t‖

/-- In any large value pattern, `1 ≤ N`. -/
theorem LargeValuePattern.one_le_N (P : LargeValuePattern) : 1 ≤ P.N :=
  P.one_lt_N.le

/-- In any large value pattern, `0 < N`. -/
theorem LargeValuePattern.N_pos (P : LargeValuePattern) : 0 < P.N :=
  zero_lt_one.trans P.one_lt_N

/-- Each active coefficient of a large value pattern has norm at most one. -/
theorem LargeValuePattern.norm_a_le_one (P : LargeValuePattern) {n : ℕ}
    (hn : n ∈ Finset.Icc ⌈P.N⌉₊ ⌊2 * P.N⌋₊) : ‖P.a n‖ ≤ 1 :=
  P.oneBounded_a ⟨n, hn⟩

/-- A zeta large value pattern is a large value pattern on `[T, 2T]` whose coefficients are the
indicator of an interval inside `[N, 2N]` (blueprint Definition `large-pattern-def`). -/
def IsZetaLargeValuePattern (P : LargeValuePattern) : Prop :=
  P.t₀ = P.T ∧
    ∃ n₁ n₂ : ℕ, IsDyadicSubinterval P.N n₁ n₂ ∧
      ∀ n ∈ Finset.Icc ⌈P.N⌉₊ ⌊2 * P.N⌋₊,
        P.a n = (Set.Icc n₁ n₂).indicator 1 n

/-! ## Elementary cardinality bound for `1`-separated sets -/

/-- A `1`-separated finite subset of `[t₀, t₀ + T]` has at most `⌊T⌋₊ + 1` elements. -/
theorem card_le_of_isOneSeparated_of_subset_Icc {W : Finset ℝ} {t₀ T : ℝ}
    (hsep : IsOneSeparated W) (hsub : ∀ t ∈ W, t ∈ Set.Icc t₀ (t₀ + T)) :
    W.card ≤ ⌊T⌋₊ + 1 := by
  calc
    W.card ≤ (Finset.range (⌊T⌋₊ + 1)).card := by
      refine Finset.card_le_card_of_injOn (fun t : ℝ ↦ ⌊t - t₀⌋₊) ?_ ?_
      · intro t ht
        have hmem := hsub t ht
        simp only [Finset.coe_range, Set.mem_Iio]
        exact Nat.lt_succ_of_le (Nat.floor_mono (by linarith [hmem.2]))
      · intro x hx y hy hxy
        by_contra hne
        have hdist : 1 ≤ dist x y :=
          @hsep ⟨x, hx⟩ ⟨y, hy⟩ (fun hsubeq ↦ hne (congrArg Subtype.val hsubeq))
        have hx0 : 0 ≤ x - t₀ := by linarith [(hsub x hx).1]
        have hy0 : 0 ≤ y - t₀ := by linarith [(hsub y hy).1]
        have hx1 : (⌊x - t₀⌋₊ : ℝ) ≤ x - t₀ := Nat.floor_le hx0
        have hx2 : x - t₀ < (⌊x - t₀⌋₊ : ℝ) + 1 := Nat.lt_floor_add_one (x - t₀)
        have hy1 : (⌊y - t₀⌋₊ : ℝ) ≤ y - t₀ := Nat.floor_le hy0
        have hy2 : y - t₀ < (⌊y - t₀⌋₊ : ℝ) + 1 := Nat.lt_floor_add_one (y - t₀)
        dsimp only at hxy
        rw [hxy] at hx1 hx2
        rw [Real.dist_eq] at hdist
        have hlt : |x - y| < 1 := abs_lt.mpr ⟨by linarith, by linarith⟩
        linarith
    _ = ⌊T⌋₊ + 1 := Finset.card_range _

/-- In any large value pattern, the cardinality of `W` is at most `T + 1`. -/
theorem LargeValuePattern.card_W_le (P : LargeValuePattern) :
    (P.W.card : ℝ) ≤ P.T + 1 := by
  have hnat : P.W.card ≤ ⌊P.T⌋₊ + 1 :=
    card_le_of_isOneSeparated_of_subset_Icc P.oneSeparated_W P.W_subset
  have hcast : (P.W.card : ℝ) ≤ (⌊P.T⌋₊ : ℝ) + 1 := by exact_mod_cast hnat
  have hfloor : (⌊P.T⌋₊ : ℝ) ≤ P.T := Nat.floor_le P.T_pos.le
  linarith

/-! ## The large value exponent -/

/-- The assertion that `ρ` is an admissible large value bound at parameters `(σ, τ)`
(blueprint Definition `lv-def`). -/
def IsLargeValueBound (σ τ ρ : ℝ) : Prop :=
  ∀ P : VariableObject LargeValuePattern,
    VariableObject.IsUnbounded (fun i ↦ (P i).N) →
    IsPowerAsymptotic (fun i ↦ (P i).T) (fun i ↦ (P i).N) τ →
    IsPowerAsymptotic (fun i ↦ (P i).V) (fun i ↦ (P i).N) σ →
    IsPowerBounded (fun i ↦ ((P i).W.card : ℝ)) (fun i ↦ (P i).N) ρ

/-- The set of admissible large value bounds at parameters `(σ, τ)`. -/
def largeValueBounds (σ τ : ℝ) : Set ℝ :=
  {ρ : ℝ | IsLargeValueBound σ τ ρ}

/-- Membership in the set of admissible large value bounds. -/
@[simp] theorem mem_largeValueBounds {σ τ ρ : ℝ} :
    ρ ∈ largeValueBounds σ τ ↔ IsLargeValueBound σ τ ρ :=
  Iff.rfl

/-- The large value exponent `LV(σ, τ)` from blueprint Definition `lv-def`. -/
def largeValueExponent (σ τ : ℝ) : ℝ :=
  sInf (largeValueBounds σ τ)

/-! ## Admissible exponents -/

/-- Admissible large value bounds are upward closed in `ρ`. -/
theorem IsLargeValueBound.mono {σ τ ρ₁ ρ₂ : ℝ}
    (h : IsLargeValueBound σ τ ρ₁) (hρ : ρ₁ ≤ ρ₂) :
    IsLargeValueBound σ τ ρ₂ := by
  intro P hNunb hT hV
  exact (h P hNunb hT hV).mono (Eventually.of_forall fun i ↦ (P i).one_le_N) hρ

/-- Underspill for large value bounds: admissibility at every strictly larger exponent implies
admissibility at the limiting exponent. -/
theorem isLargeValueBound_of_forall_gt {σ τ ρ : ℝ}
    (h : ∀ γ : ℝ, ρ < γ → IsLargeValueBound σ τ γ) :
    IsLargeValueBound σ τ ρ := by
  intro P hNunb hT hV
  exact IsPowerBounded.of_forall_gt (fun i ↦ (P i).one_le_N) hNunb
    (fun γ hγ ↦ h γ hγ P hNunb hT hV)

/-- One-separation gives the trivial admissible exponent `max τ 0`. -/
theorem isLargeValueBound_max_zero (σ τ : ℝ) :
    IsLargeValueBound σ τ (max τ 0) := by
  intro P _ hT _
  have hbound : IsPowerBounded (fun i ↦ (P i).T + 1) (fun i ↦ (P i).N) (max τ 0) :=
    hT.isPowerBounded.add (isPowerBounded_const (fun i ↦ (P i).N) 1)
      (fun i ↦ (P i).one_le_N)
  refine hbound.of_norm_le (Eventually.of_forall fun i ↦ ?_)
  rw [Real.norm_of_nonneg (Nat.cast_nonneg _)]
  exact (P i).card_W_le

/-- For `0 ≤ τ`, `τ` is an admissible large value bound. -/
theorem isLargeValueBound_tau (σ : ℝ) {τ : ℝ} (hτ : 0 ≤ τ) :
    IsLargeValueBound σ τ τ := by
  simpa [max_eq_left hτ] using isLargeValueBound_max_zero σ τ

private theorem largeValueBounds_nonempty (σ τ : ℝ) :
    (largeValueBounds σ τ).Nonempty :=
  ⟨max τ 0, isLargeValueBound_max_zero σ τ⟩

/-- Every admissible large value bound for `σ ≤ 1` is nonnegative, witnessed by a singleton set
`W = {0}` and constant real coefficients `N ^ (σ - 1)`. -/
theorem IsLargeValueBound.nonneg {σ τ ρ : ℝ} (hσ : σ ≤ 1)
    (h : IsLargeValueBound σ τ ρ) : 0 ≤ ρ := by
  let n : VariableObject ℕ := fun i ↦ i + 2
  let N : VariableObject ℝ := fun i ↦ (n i : ℝ)
  have hNgt : ∀ i, 1 < N i := fun i ↦ by
    dsimp [N, n]
    have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    push_cast
    linarith
  have hNpos : ∀ i, 0 < N i := fun i ↦ zero_lt_one.trans (hNgt i)
  have hN1 : ∀ i, 1 ≤ N i := fun i ↦ (hNgt i).le
  let P : VariableObject LargeValuePattern := fun i ↦
    { N := N i
      T := N i ^ τ
      V := N i ^ σ
      a := fun _ ↦ ((N i ^ (σ - 1) : ℝ) : ℂ)
      t₀ := 0
      W := {0}
      one_lt_N := hNgt i
      T_pos := Real.rpow_pos_of_pos (hNpos i) τ
      V_pos := Real.rpow_pos_of_pos (hNpos i) σ
      oneBounded_a := by
        intro m
        rw [Complex.norm_real, Real.norm_of_nonneg (Real.rpow_nonneg (hNpos i).le _)]
        exact Real.rpow_le_one_of_one_le_of_nonpos (hN1 i) (by linarith)
      W_subset := by
        intro t ht
        rw [Finset.mem_singleton.mp ht]
        exact ⟨le_rfl, by linarith [Real.rpow_pos_of_pos (hNpos i) τ]⟩
      oneSeparated_W := by
        intro x y hxy
        exact (hxy (Subsingleton.elim x y)).elim
      large_values := by
        intro t ht
        rw [Finset.mem_singleton.mp ht]
        have hceil : ⌈N i⌉₊ = n i := Nat.ceil_natCast (n i)
        have hfloor : ⌊2 * N i⌋₊ = 2 * n i := by
          rw [show 2 * N i = ((2 * n i : ℕ) : ℝ) by dsimp [N]; push_cast; ring]
          exact Nat.floor_natCast _
        have hsum : dirichletPolySum (N i) (fun _ ↦ ((N i ^ (σ - 1) : ℝ) : ℂ)) 0 =
            ((((Finset.Icc (n i) (2 * n i)).card : ℝ) * N i ^ (σ - 1) : ℝ) : ℂ) := by
          simp [dirichletPolySum, hceil, hfloor]
        rw [hsum, Complex.norm_real,
          Real.norm_of_nonneg (mul_nonneg (Nat.cast_nonneg _)
            (Real.rpow_nonneg (hNpos i).le _))]
        have hcardNat : n i ≤ (Finset.Icc (n i) (2 * n i)).card := by
          rw [Nat.card_Icc]
          omega
        have hcard : N i ≤ ((Finset.Icc (n i) (2 * n i)).card : ℝ) := by
          dsimp [N]
          exact_mod_cast hcardNat
        calc
          N i ^ σ = N i ^ (1 : ℝ) * N i ^ (σ - 1) := by
            rw [← Real.rpow_add (hNpos i)]
            congr 1
            ring
          _ = N i * N i ^ (σ - 1) := by rw [Real.rpow_one]
          _ ≤ ((Finset.Icc (n i) (2 * n i)).card : ℝ) * N i ^ (σ - 1) :=
            mul_le_mul_of_nonneg_right hcard (Real.rpow_nonneg (hNpos i).le _) }
  have hNunb : VariableObject.IsUnbounded (fun i ↦ (P i).N) := by
    apply (VariableObject.isUnbounded_iff_tendsto_atTop fun i ↦ (hNpos i).le).2
    dsimp [P, N, n]
    simpa only [Nat.cast_add, Nat.cast_ofNat] using
      tendsto_atTop_add_const_right atTop (2 : ℝ) tendsto_natCast_atTop_atTop
  have hTasym : IsPowerAsymptotic (fun i ↦ (P i).T) (fun i ↦ (P i).N) τ :=
    ⟨VariableObject.fixed τ, IsEqUpToInfinitesimal.refl _, Eventually.of_forall fun _ ↦ rfl⟩
  have hVasym : IsPowerAsymptotic (fun i ↦ (P i).V) (fun i ↦ (P i).N) σ :=
    ⟨VariableObject.fixed σ, IsEqUpToInfinitesimal.refl _, Eventually.of_forall fun _ ↦ rfl⟩
  have hpb := h P hNunb hTasym hVasym
  apply exponent_le_of_isPowerBounded_of_eventually_norm_ge_rpow
    (fun i ↦ (P i).one_le_N) hNunb hpb zero_lt_one
  exact Eventually.of_forall fun i ↦ by simp [P]

private theorem largeValueBounds_bddBelow {σ : ℝ} (hσ : σ ≤ 1) (τ : ℝ) :
    BddBelow (largeValueBounds σ τ) :=
  ⟨0, fun _ hρ ↦ hρ.nonneg hσ⟩

/-! ## The least admissible exponent -/

/-- By underspill, the infimum `LV(σ, τ)` is itself an admissible large value bound. -/
theorem isLargeValueBound_largeValueExponent (σ τ : ℝ) :
    IsLargeValueBound σ τ (largeValueExponent σ τ) := by
  apply isLargeValueBound_of_forall_gt
  intro γ hγ
  obtain ⟨ρ, hρ, hργ⟩ := exists_lt_of_csInf_lt (largeValueBounds_nonempty σ τ) hγ
  exact hρ.mono hργ.le

/-- Universal property of the large value exponent `LV(σ, τ)`. -/
theorem largeValueExponent_le_iff {σ τ ρ : ℝ} (hσ : σ ≤ 1) :
    largeValueExponent σ τ ≤ ρ ↔ IsLargeValueBound σ τ ρ := by
  constructor
  · exact fun h ↦ (isLargeValueBound_largeValueExponent σ τ).mono h
  · exact fun h ↦ csInf_le (largeValueBounds_bddBelow hσ τ) h

/-- For `σ ≤ 1`, `LV(σ, τ)` is the least admissible large value bound. -/
theorem isLeast_largeValueExponent {σ : ℝ} (hσ : σ ≤ 1) (τ : ℝ) :
    IsLeast (largeValueBounds σ τ) (largeValueExponent σ τ) :=
  ⟨isLargeValueBound_largeValueExponent σ τ,
    fun _ hρ ↦ (largeValueExponent_le_iff hσ).mpr hρ⟩

/-- For `σ ≤ 1`, the set of admissible large value bounds is `[LV(σ, τ), ∞)`. -/
theorem largeValueBounds_eq_Ici {σ : ℝ} (hσ : σ ≤ 1) (τ : ℝ) :
    largeValueBounds σ τ = Set.Ici (largeValueExponent σ τ) := by
  ext ρ
  exact (largeValueExponent_le_iff hσ).symm

/-- For `σ ≤ 1`, the set of admissible large value bounds is closed. -/
theorem isClosed_largeValueBounds {σ : ℝ} (hσ : σ ≤ 1) (τ : ℝ) :
    IsClosed (largeValueBounds σ τ) := by
  rw [largeValueBounds_eq_Ici hσ τ]
  exact isClosed_Ici

/-- For `σ ≤ 1`, the large value exponent is nonnegative. -/
theorem largeValueExponent_nonneg {σ : ℝ} (hσ : σ ≤ 1) (τ : ℝ) :
    0 ≤ largeValueExponent σ τ :=
  (isLargeValueBound_largeValueExponent σ τ).nonneg hσ

/-- For `σ ≤ 1` and `0 ≤ τ`, the large value exponent is at most `τ`. -/
theorem largeValueExponent_le_tau {σ τ : ℝ} (hσ : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤ τ :=
  (largeValueExponent_le_iff hσ).mpr (isLargeValueBound_tau σ hτ)

end Expdb

end
