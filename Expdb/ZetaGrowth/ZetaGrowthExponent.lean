/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.Basic.PowerAsymptotics
public import Mathlib.NumberTheory.LSeries.Nonvanishing
public import Mathlib.NumberTheory.LSeries.RiemannZeta

/-!
# Growth exponents for the Riemann zeta function

This module formalizes the asymptotic definition of the Lindelöf growth exponent `μ(σ)` from the
blueprint's Growth exponents for the Riemann zeta function chapter (`zeta-growth-chapter`), proves
closedness of the set of admissible exponents via underspill, proves unconditionally that
`μ(σ) = 0` for all `σ > 1`, and states the Lindelöf hypothesis `μ(1 / 2) = 0`.
-/

@[expose] public section

open Complex Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Definition of `μ(σ)` -/

/-- The assertion that `μ` is an admissible growth exponent for `ζ(σ + i t)` on unbounded `t`:
for every unbounded variable real parameter `t` with `1 ≤ |t i|`, `ζ(σ + i t)` is power-bounded
by `|t|` with exponent `μ` (blueprint Definition `zeta-grow-def`). -/
def IsZetaGrowthBound (σ μ : ℝ) : Prop :=
  ∀ t : VariableObject ℝ,
    (∀ i, 1 ≤ |t i|) →
    t.IsUnbounded →
    IsPowerBounded (fun i ↦ riemannZeta ((σ : ℂ) + (t i : ℂ) * I)) (fun i ↦ |t i|) μ

/-- The set of admissible growth exponents for `ζ(σ + i t)` at abscissa `σ`. -/
def zetaGrowthBounds (σ : ℝ) : Set ℝ :=
  {μ : ℝ | IsZetaGrowthBound σ μ}

/-- Membership in `zetaGrowthBounds σ`. -/
@[simp] theorem mem_zetaGrowthBounds {σ μ : ℝ} :
    μ ∈ zetaGrowthBounds σ ↔ IsZetaGrowthBound σ μ :=
  Iff.rfl

/-- The Lindelöf growth exponent `μ(σ)` of the Riemann zeta function
(blueprint Definition `zeta-grow-def`). -/
def zetaGrowthExponent (σ : ℝ) : ℝ :=
  sInf (zetaGrowthBounds σ)

/-- The Lindelöf hypothesis `μ(1 / 2) = 0` (blueprint Conjecture `LH`). -/
def LindelofHypothesis : Prop :=
  zetaGrowthExponent (1 / 2) = 0

/-! ## Monotonicity, underspill, and closedness -/

private lemma isUnbounded_abs {t : VariableObject ℝ} (ht : t.IsUnbounded) :
    VariableObject.IsUnbounded (fun i ↦ |t i|) := by
  rw [VariableObject.IsUnbounded] at ht ⊢
  simpa only [Real.norm_eq_abs, abs_abs] using ht

/-- Admissible zeta growth bounds are upward closed in the exponent. -/
theorem IsZetaGrowthBound.mono {σ μ ν : ℝ}
    (hμ : IsZetaGrowthBound σ μ) (hμν : μ ≤ ν) :
    IsZetaGrowthBound σ ν :=
  fun t ht1 htunb ↦ (hμ t ht1 htunb).mono (Filter.Eventually.of_forall ht1) hμν

/-- Underspill for zeta growth bounds: bounds at every strictly larger exponent imply a bound at
the limiting exponent. -/
theorem isZetaGrowthBound_of_forall_gt {σ μ : ℝ}
    (h : ∀ ν : ℝ, μ < ν → IsZetaGrowthBound σ ν) :
    IsZetaGrowthBound σ μ :=
  fun t ht1 htunb ↦
    IsPowerBounded.of_forall_gt ht1 (isUnbounded_abs htunb)
      (fun ν hν ↦ h ν hν t ht1 htunb)

/-- The set of admissible zeta growth exponents `zetaGrowthBounds σ` is closed. -/
theorem isClosed_zetaGrowthBounds (σ : ℝ) :
    IsClosed (zetaGrowthBounds σ) := by
  rw [← closure_subset_iff_isClosed]
  intro μ hμ
  apply isZetaGrowthBound_of_forall_gt
  intro ν hν
  obtain ⟨ξ, hξ_mem, hξ_dist⟩ := Metric.mem_closure_iff.mp hμ (ν - μ) (sub_pos.mpr hν)
  have hξ_le : ξ ≤ ν := by
    rw [Real.dist_eq, abs_lt] at hξ_dist
    linarith
  exact hξ_mem.mono hξ_le

/-- When `zetaGrowthBounds σ` is nonempty and bounded below, `zetaGrowthExponent σ` is its least
element. -/
theorem isLeast_zetaGrowthExponent_of_nonempty_bddBelow {σ : ℝ}
    (hne : (zetaGrowthBounds σ).Nonempty) (hbdd : BddBelow (zetaGrowthBounds σ)) :
    IsLeast (zetaGrowthBounds σ) (zetaGrowthExponent σ) := by
  refine ⟨?_, fun _ hμ ↦ csInf_le hbdd hμ⟩
  exact (isClosed_zetaGrowthBounds σ).csInf_mem hne hbdd

/-- Characterization of `zetaGrowthExponent σ ≤ μ` when `zetaGrowthBounds σ` is nonempty and
bounded below. -/
theorem zetaGrowthExponent_le_iff_of_nonempty_bddBelow {σ μ : ℝ}
    (hne : (zetaGrowthBounds σ).Nonempty) (hbdd : BddBelow (zetaGrowthBounds σ)) :
    zetaGrowthExponent σ ≤ μ ↔ IsZetaGrowthBound σ μ := by
  have hleast := isLeast_zetaGrowthExponent_of_nonempty_bddBelow hne hbdd
  exact ⟨fun hle ↦ hleast.1.mono hle, fun hμ ↦ hleast.2 hμ⟩

/-! ## Unconditional proof that `μ(σ) = 0` for `σ > 1` -/

/-- Uniform upper bound `‖ζ(σ + i t)‖ ≤ ∑' n : ℕ, 1 / (n + 1) ^ σ` in the half-plane `σ > 1`. -/
theorem norm_riemannZeta_le_tsum_of_one_lt {σ : ℝ} (hσ : 1 < σ) (t : ℝ) :
    ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ≤ ∑' n : ℕ, 1 / ((n : ℝ) + 1) ^ σ := by
  have hs_re : 1 < (((σ : ℂ) + (t : ℂ) * I)).re := by simp [hσ]
  rw [zeta_eq_tsum_one_div_nat_add_one_cpow hs_re]
  have hsum_real : Summable (fun n : ℕ ↦ 1 / ((n : ℝ) + 1) ^ σ) := by
    have h1 : Summable (fun n : ℕ ↦ 1 / (n : ℝ) ^ σ) :=
      (Real.summable_one_div_nat_rpow (p := σ)).mpr hσ
    simpa [Nat.cast_add, Nat.cast_one] using (summable_nat_add_iff 1).mpr h1
  have hterm_eq : ∀ n : ℕ,
      ‖(1 : ℂ) / ((n : ℂ) + 1) ^ ((σ : ℂ) + (t : ℂ) * I)‖ = 1 / ((n : ℝ) + 1) ^ σ := by
    intro n
    rw [norm_div, norm_one]
    have hcast : ((n : ℂ) + 1) = (((n + 1 : ℕ) : ℝ) : ℂ) := by push_cast; ring
    have hcast_r : ((n : ℝ) + 1) = ((n + 1 : ℕ) : ℝ) := by push_cast; ring
    rw [hcast, hcast_r,
      Complex.norm_cpow_eq_rpow_re_of_pos (Nat.cast_pos.mpr (Nat.succ_pos n))]
    simp
  have hsum_norm :
      Summable (fun n : ℕ ↦ ‖(1 : ℂ) / ((n : ℂ) + 1) ^ ((σ : ℂ) + (t : ℂ) * I)‖) := by
    simp only [hterm_eq]
    exact hsum_real
  have hle := norm_tsum_le_tsum_norm hsum_norm
  simpa only [hterm_eq] using hle

/-- Uniform positive lower bound `(∑' n : ℕ, 1 / (n + 1) ^ σ)⁻¹ ≤ ‖ζ(σ + i t)‖` in the half-plane
`σ > 1`, deduced from the `3 + 4 cos θ + cos 2θ ≥ 0` Euler product inequality. -/
theorem inv_tsum_le_norm_riemannZeta_of_one_lt {σ : ℝ} (hσ : 1 < σ) (t : ℝ) :
    (∑' n : ℕ, 1 / ((n : ℝ) + 1) ^ σ)⁻¹ ≤ ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := by
  let Z : ℝ := ∑' n : ℕ, 1 / ((n : ℝ) + 1) ^ σ
  have hsum_real : Summable (fun n : ℕ ↦ 1 / ((n : ℝ) + 1) ^ σ) := by
    have h1 : Summable (fun n : ℕ ↦ 1 / (n : ℝ) ^ σ) :=
      (Real.summable_one_div_nat_rpow (p := σ)).mpr hσ
    simpa [Nat.cast_add, Nat.cast_one] using (summable_nat_add_iff 1).mpr h1
  have hZ_ge1 : 1 ≤ Z := by
    have h0 : 1 / (((0 : ℕ) : ℝ) + 1) ^ σ ≤ Z :=
      hsum_real.le_tsum 0 (fun k _ ↦ by positivity)
    simpa only [Nat.cast_zero, zero_add, Real.one_rpow, div_one] using h0
  have hZ_pos : 0 < Z := lt_of_lt_of_le zero_lt_one hZ_ge1
  let χ : DirichletCharacter ℂ 1 := 1
  have hx : 0 < σ - 1 := sub_pos.mpr hσ
  have hprod := DirichletCharacter.norm_LFunction_product_ge_one (χ := χ) hx t
  simp only [DirichletCharacter.LFunctionTrivChar, DirichletCharacter.LFunction_modOne_eq] at hprod
  have harg0 : ((1 : ℂ) + ((σ - 1 : ℝ) : ℂ)) = (σ : ℂ) + ((0 : ℝ) : ℂ) * I := by
    push_cast
    ring
  have harg1 : ((1 : ℂ) + ((σ - 1 : ℝ) : ℂ) + I * (t : ℂ)) = (σ : ℂ) + (t : ℂ) * I := by
    push_cast
    ring
  have harg2 : ((1 : ℂ) + ((σ - 1 : ℝ) : ℂ) + 2 * I * (t : ℂ)) =
      (σ : ℂ) + ((2 * t : ℝ) : ℂ) * I := by
    push_cast
    ring
  rw [harg2, harg1, harg0, norm_mul, norm_mul, norm_pow, norm_pow] at hprod
  have hub0 : ‖riemannZeta ((σ : ℂ) + ((0 : ℝ) : ℂ) * I)‖ ≤ Z :=
    norm_riemannZeta_le_tsum_of_one_lt hσ 0
  have hub2 : ‖riemannZeta ((σ : ℂ) + ((2 * t : ℝ) : ℂ) * I)‖ ≤ Z :=
    norm_riemannZeta_le_tsum_of_one_lt hσ (2 * t)
  have hpow4 : 1 ≤ (Z * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖) ^ (4 : ℕ) := by
    have hle :
        ‖riemannZeta ((σ : ℂ) + ((0 : ℝ) : ℂ) * I)‖ ^ 3 *
            ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ 4 *
            ‖riemannZeta ((σ : ℂ) + ((2 * t : ℝ) : ℂ) * I)‖ ≤
          Z ^ 3 * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ 4 * Z := by
      have h3 : ‖riemannZeta ((σ : ℂ) + ((0 : ℝ) : ℂ) * I)‖ ^ 3 ≤ Z ^ 3 :=
        pow_le_pow_left₀ (norm_nonneg _) hub0 3
      have h34 :
          ‖riemannZeta ((σ : ℂ) + ((0 : ℝ) : ℂ) * I)‖ ^ 3 *
              ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ 4 ≤
            Z ^ 3 * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ 4 :=
        mul_le_mul_of_nonneg_right h3 (by positivity)
      exact mul_le_mul h34 hub2 (norm_nonneg _) (by positivity)
    have hring : Z ^ 3 * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ 4 * Z =
        (Z * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖) ^ 4 := by ring
    linarith
  have hbase_nonneg : 0 ≤ Z * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := by positivity
  have hone_le : 1 ≤ Z * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ := by
    by_contra hlt_not
    have hlt : Z * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ < 1 := lt_of_not_ge hlt_not
    have hlt4 : (Z * ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖) ^ (4 : ℕ) < 1 ^ (4 : ℕ) :=
      pow_lt_pow_left₀ hlt hbase_nonneg (by decide)
    norm_num at hlt4
    linarith
  rwa [inv_le_iff_one_le_mul₀' hZ_pos]

/-- Zero is an admissible growth exponent for `ζ(σ + i t)` whenever `σ > 1`. -/
theorem isZetaGrowthBound_zero_of_one_lt {σ : ℝ} (hσ : 1 < σ) :
    IsZetaGrowthBound σ 0 := by
  intro t _ _
  apply IsPowerBounded.of_norm_le (isPowerBounded_const (fun i ↦ |t i|)
    (∑' n : ℕ, 1 / ((n : ℝ) + 1) ^ σ))
  exact Filter.Eventually.of_forall fun i ↦ norm_riemannZeta_le_tsum_of_one_lt hσ (t i)

/-- Every admissible growth exponent for `ζ(σ + i t)` at `σ > 1` is nonnegative. -/
theorem nonneg_of_isZetaGrowthBound_of_one_lt {σ μ : ℝ}
    (hσ : 1 < σ) (hμ : IsZetaGrowthBound σ μ) :
    0 ≤ μ := by
  let t : VariableObject ℝ := fun i ↦ (i : ℝ) + 2
  have ht1 : ∀ i, 1 ≤ |t i| := by
    intro i
    dsimp [t]
    have hi : (0 : ℝ) ≤ i := Nat.cast_nonneg i
    rw [abs_of_nonneg (by linarith)]
    linarith
  have htunb : t.IsUnbounded := by
    apply (VariableObject.isUnbounded_iff_tendsto_atTop
      (fun i ↦ by dsimp [t]; positivity)).mpr
    exact tendsto_atTop_add_const_right atTop 2 tendsto_natCast_atTop_atTop
  have hbound := hμ t ht1 htunb
  let Z : ℝ := ∑' n : ℕ, 1 / ((n : ℝ) + 1) ^ σ
  have hsum_real : Summable (fun n : ℕ ↦ 1 / ((n : ℝ) + 1) ^ σ) := by
    have h1 : Summable (fun n : ℕ ↦ 1 / (n : ℝ) ^ σ) :=
      (Real.summable_one_div_nat_rpow (p := σ)).mpr hσ
    simpa [Nat.cast_add, Nat.cast_one] using (summable_nat_add_iff 1).mpr h1
  have hZ_pos : 0 < Z := lt_of_lt_of_le zero_lt_one
    (by
      have h0 : 1 / (((0 : ℕ) : ℝ) + 1) ^ σ ≤ Z :=
        hsum_real.le_tsum 0 (fun k _ ↦ by positivity)
      simpa only [Nat.cast_zero, zero_add, Real.one_rpow, div_one] using h0)
  exact exponent_le_of_isPowerBounded_of_eventually_norm_ge_rpow
    ht1 (isUnbounded_abs htunb) hbound (inv_pos.mpr hZ_pos)
    (Filter.Eventually.of_forall fun i ↦ by
      rw [Real.rpow_zero, mul_one]
      exact inv_tsum_le_norm_riemannZeta_of_one_lt hσ (t i))

/-- For `σ > 1`, the set of admissible growth exponents is `[0, ∞)`. -/
theorem zetaGrowthBounds_eq_Ici_zero_of_one_lt {σ : ℝ} (hσ : 1 < σ) :
    zetaGrowthBounds σ = Set.Ici 0 := by
  ext μ
  simp only [mem_zetaGrowthBounds, Set.mem_Ici]
  exact ⟨nonneg_of_isZetaGrowthBound_of_one_lt hσ,
    fun h0 ↦ (isZetaGrowthBound_zero_of_one_lt hσ).mono h0⟩

/-- Unconditional proof that `μ(σ) = 0` for all `σ > 1`
(open half-plane part of blueprint Lemma `zeta-grow-triv`). -/
theorem zetaGrowthExponent_of_one_lt {σ : ℝ} (hσ : 1 < σ) :
    zetaGrowthExponent σ = 0 := by
  rw [zetaGrowthExponent, zetaGrowthBounds_eq_Ici_zero_of_one_lt hσ, csInf_Ici]

end Expdb

end
