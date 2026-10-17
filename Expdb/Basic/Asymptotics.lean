/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.Basic.Definitions
public import Mathlib.Analysis.Asymptotics.Theta
public import Mathlib.Analysis.SpecificLimits.Basic
public import Mathlib.Order.Filter.Basic
public import Mathlib.Topology.MetricSpace.Sequences

/-!
# Project-specific asymptotic notation

This module formalizes the infinitesimal equality and comparison relations and the underspill
principle from the blueprint's Basic notation chapter (`notation-chapter`). The notations
`X =o Y` and `X ≤o Y` are
available after `open scoped Expdb`. The blueprint notation `X \asymp Y` is represented by
Mathlib's `X =Θ[atTop] Y`.

The blueprint also uses non-standard objects indexed by an ambient natural-number parameter.
These are represented by `VariableObject`. Their asymptotic properties are encoded in the
`VariableObject` namespace.

Variable functions whose domain type may depend on the ambient parameter are represented by
`VariableFunction`. Their choicewise asymptotic properties are encoded in the
`VariableFunction` namespace.
-/

@[expose] public section

open Filter Topology

namespace Expdb

universe u v

/-- A family indexed by the ambient natural-number parameter. -/
abbrev VariableObject (α : Type u) := ℕ → α

/-- A family of functions whose domain may depend on the ambient natural-number parameter. -/
abbrev VariableFunction (domain : VariableObject (Type u)) (codomain : Type v) :=
  ∀ i, domain i → codomain

namespace VariableObject

/-- The constant variable object with value `x`. -/
abbrev fixed {α : Type u} (x : α) : VariableObject α := fun _ ↦ x

variable {α : Type u} [SeminormedAddCommGroup α]

/-- A variable object whose norm is eventually bounded by a fixed constant. -/
def IsBounded (X : VariableObject α) : Prop :=
  ∃ C : ℝ, ∀ᶠ i in atTop, ‖X i‖ ≤ C

/-- A variable object whose norm tends to infinity. -/
def IsUnbounded (X : VariableObject α) : Prop :=
  Tendsto (fun i ↦ ‖X i‖) atTop atTop

/-- A variable object is unbounded iff its norm eventually exceeds every fixed threshold. -/
theorem isUnbounded_iff_forall_eventually_norm_ge (X : VariableObject α) :
    X.IsUnbounded ↔ ∀ C : ℝ, ∀ᶠ i in atTop, C ≤ ‖X i‖ := by
  rw [IsUnbounded, tendsto_atTop]

/-- For a nonnegative real variable object, being unbounded is the same as tending to
infinity. -/
theorem isUnbounded_iff_tendsto_atTop {X : VariableObject ℝ} (hX : ∀ i, 0 ≤ X i) :
    X.IsUnbounded ↔ Tendsto X atTop atTop := by
  rw [IsUnbounded]
  exact tendsto_congr fun i ↦ by rw [Real.norm_eq_abs, abs_of_nonneg (hX i)]

/-- A variable object whose norm tends to zero. -/
def IsInfinitesimal (X : VariableObject α) : Prop :=
  Tendsto (fun i ↦ ‖X i‖) atTop (nhds 0)

/-- A variable object is infinitesimal iff its norm is eventually below every positive
tolerance. -/
theorem isInfinitesimal_iff_forall_pos (X : VariableObject α) :
    X.IsInfinitesimal ↔
    ∀ δ : ℝ, 0 < δ → ∀ᶠ i in atTop, ‖X i‖ < δ := by
  rw [IsInfinitesimal, Metric.tendsto_nhds]
  simp only [dist_zero_right, norm_norm]

end VariableObject

namespace VariableFunction

variable {domain : VariableObject (Type u)}
variable {α : Type v} [SeminormedAddCommGroup α]

/-- A variable function that is bounded along every variable choice.
The choice may vary with the ambient index; it is not a fixed point of the domain. -/
def IsChoicewiseBounded (f : VariableFunction domain α) : Prop :=
  ∀ x : ∀ i, domain i, VariableObject.IsBounded (fun i ↦ f i (x i))

/-- A variable function that is infinitesimal along every variable choice.
The choice may vary with the ambient index; it is not a fixed point of the domain. -/
def IsChoicewiseInfinitesimal (f : VariableFunction domain α) : Prop :=
  ∀ x : ∀ i, domain i, VariableObject.IsInfinitesimal (fun i ↦ f i (x i))

/-! An example from the blueprint that shows why choices must be allowed to vary.
For `fᵢ(x) = x / (i + 1)`, every fixed input gives an infinitesimal variable object, but the
variable choice `xᵢ = i + 1` makes `fᵢ(xᵢ) = 1`. -/

example :
    (∀ x : ℝ, VariableObject.IsInfinitesimal
      (fun i : ℕ ↦ x / ((i : ℝ) + 1))) ∧
    ¬ IsChoicewiseInfinitesimal
      ((fun i (x : ℝ) ↦ x / ((i : ℝ) + 1)) :
        VariableFunction (VariableObject.fixed ℝ) ℝ) := by
  constructor
  · intro x
    rw [VariableObject.IsInfinitesimal]
    have h := (tendsto_const_nhds (x := x)).mul
      (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ))
    simpa [div_eq_mul_inv] using h.norm
  · intro h
    have hx := h (fun i : ℕ ↦ (i : ℝ) + 1)
    have hsmall :=
      (VariableObject.isInfinitesimal_iff_forall_pos _).1 hx 1 zero_lt_one
    rw [Filter.eventually_atTop] at hsmall
    obtain ⟨N, hN⟩ := hsmall
    have hcontra := hN N le_rfl
    have hdenom : (N : ℝ) + 1 ≠ 0 := by positivity
    change ‖((N : ℝ) + 1) / ((N : ℝ) + 1)‖ < 1 at hcontra
    rw [div_self hdenom, norm_one] at hcontra
    exact (lt_irrefl (1 : ℝ)) hcontra

end VariableFunction

section InfinitesimalRelations

variable {E : Type u} [SeminormedAddCommGroup E]

/-- The relation `X = Y + o(1)`, meaning that `X - Y` is infinitesimal. -/
def IsEqUpToInfinitesimal (X Y : VariableObject E) : Prop :=
  (X - Y).IsInfinitesimal

/-- The relation `X ≤ Y + o(1)`, meaning that the positive part of `X - Y` is
infinitesimal. -/
def IsLEUpToInfinitesimal (X Y : VariableObject ℝ) : Prop :=
  VariableObject.IsInfinitesimal (fun i ↦ max (X i - Y i) 0)

/-- `X =o Y` denotes `X = Y + o(1)`, not the little-o relation `X = o(Y)`. -/
scoped[Expdb] infix:50 " =o " => Expdb.IsEqUpToInfinitesimal

/-- `X ≤o Y` denotes `X ≤ Y + o(1)`. -/
scoped[Expdb] infix:50 " ≤o " => Expdb.IsLEUpToInfinitesimal

open scoped Expdb

/-- Infinitesimal equality means that the difference tends to zero. -/
theorem isEqUpToInfinitesimal_iff_tendsto_sub
    (X Y : VariableObject E) :
    (X =o Y) ↔ Tendsto (fun i ↦ X i - Y i) atTop (nhds 0) := by
  rw [IsEqUpToInfinitesimal, VariableObject.IsInfinitesimal]
  change Tendsto (fun i ↦ ‖X i - Y i‖) atTop (nhds 0) ↔
    Tendsto (fun i ↦ X i - Y i) atTop (nhds 0)
  exact tendsto_zero_iff_norm_tendsto_zero.symm

/-- The relation `=o` is reflexive. -/
theorem IsEqUpToInfinitesimal.refl (X : VariableObject E) :
    X =o X := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub]
  simpa only [Pi.sub_apply, sub_self] using
    (tendsto_const_nhds : Tendsto (fun _ : ℕ ↦ (0 : E)) atTop (nhds 0))

/-- The relation `=o` is symmetric. -/
theorem IsEqUpToInfinitesimal.symm
    {X Y : VariableObject E} (h : X =o Y) :
    Y =o X := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub] at h ⊢
  simpa only [Pi.sub_apply, neg_sub, neg_zero] using h.neg

/-- The relation `=o` is transitive. -/
theorem IsEqUpToInfinitesimal.trans
    {X Y Z : VariableObject E} (hXY : X =o Y) (hYZ : Y =o Z) :
    X =o Z := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub] at hXY hYZ ⊢
  simpa only [sub_add_sub_cancel, zero_add] using hXY.add hYZ

/-- The relation `=o` is preserved by negation. -/
theorem IsEqUpToInfinitesimal.neg
    {X Y : VariableObject E} (h : X =o Y) :
    -X =o -Y := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub] at h ⊢
  simpa [sub_eq_add_neg, add_comm] using h.neg

/-- The relation `=o` is preserved by addition. -/
theorem IsEqUpToInfinitesimal.add
    {X₁ X₂ Y₁ Y₂ : VariableObject E}
    (h₁ : X₁ =o Y₁) (h₂ : X₂ =o Y₂) :
    X₁ + X₂ =o Y₁ + Y₂ := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub] at h₁ h₂ ⊢
  simpa only [Pi.add_apply, add_sub_add_comm, zero_add] using h₁.add h₂

/-- The relation `=o` is preserved by subtraction. -/
theorem IsEqUpToInfinitesimal.sub
    {X₁ X₂ Y₁ Y₂ : VariableObject E}
    (h₁ : X₁ =o Y₁) (h₂ : X₂ =o Y₂) :
    X₁ - X₂ =o Y₁ - Y₂ := by
  simpa only [sub_eq_add_neg] using h₁.add h₂.neg

/-- The relation `=o` is preserved by multiplication by a fixed scalar. -/
theorem IsEqUpToInfinitesimal.const_smul
    {𝕜 : Type u} {F : Type v}
    [NormedField 𝕜] [SeminormedAddCommGroup F] [NormedSpace 𝕜 F]
    {X Y : VariableObject F} (h : X =o Y) (c : 𝕜) :
    c • X =o c • Y := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub] at h ⊢
  simpa only [Pi.sub_apply, Pi.smul_apply, smul_sub, smul_zero] using h.const_smul c

/-- `X =o Y` iff `X` and `Y` are eventually within every positive tolerance. -/
theorem isEqUpToInfinitesimal_iff_forall_pos
    (X Y : VariableObject E) :
    (X =o Y) ↔
    ∀ δ : ℝ, 0 < δ → ∀ᶠ i in atTop, ‖X i - Y i‖ < δ := by
  rw [IsEqUpToInfinitesimal, VariableObject.isInfinitesimal_iff_forall_pos]
  simp only [Pi.sub_apply]

/-- A continuous function on a compact set preserves equality up to an infinitesimal
for sequences of points in that set. -/
theorem IsEqUpToInfinitesimal.comp_of_isCompact {s : Set ℝ} {f : ℝ → ℝ}
    (hs : IsCompact s) (hf : ContinuousOn f s) {x y : VariableObject ℝ}
    (hxy : x =o y) (hx : ∀ i, x i ∈ s) (hy : ∀ i, y i ∈ s) :
    (fun i ↦ f (x i)) =o (fun i ↦ f (y i)) := by
  have hu := hs.uniformContinuousOn_of_continuous hf
  have hclose := (isEqUpToInfinitesimal_iff_tendsto_sub x y).1 hxy
  rw [isEqUpToInfinitesimal_iff_tendsto_sub, Metric.tendsto_nhds]
  rw [Metric.uniformContinuousOn_iff] at hu
  intro ε hε
  obtain ⟨δ, hδ, hdist⟩ := hu ε hε
  filter_upwards [(Metric.tendsto_nhds.1 hclose) δ hδ] with i hi
  simpa [dist_eq_norm] using hdist (x i) (hx i) (y i) (hy i)
    (by simpa [Real.dist_eq] using hi)

end InfinitesimalRelations

/-! ## Bounded variable objects -/

namespace VariableObject

/-- Boundedness of a variable object is the usual bound by a constant function. -/
theorem isBounded_iff_isBigO_one {E : Type*} [SeminormedAddCommGroup E]
    (X : VariableObject E) : X.IsBounded ↔ X =O[atTop] (fun _ ↦ (1 : ℝ)) := by
  rw [Asymptotics.isBigO_one_iff ℝ]
  rfl

/-- A constant variable object is bounded. -/
theorem IsBounded.const {E : Type*} [SeminormedAddCommGroup E] (c : E) :
    IsBounded (fixed c) := ⟨‖c‖, Eventually.of_forall fun _ ↦ le_rfl⟩

/-- Subtracting bounded variable objects preserves boundedness. -/
theorem IsBounded.sub {E : Type*} [SeminormedAddCommGroup E] {X Y : VariableObject E}
    (hX : X.IsBounded) (hY : Y.IsBounded) : (X - Y).IsBounded := by
  rw [isBounded_iff_isBigO_one] at hX hY ⊢
  exact hX.sub hY

/-- Products of bounded real variable objects are bounded. -/
theorem IsBounded.mul {X Y : VariableObject ℝ} (hX : X.IsBounded) (hY : Y.IsBounded) :
    (X * Y).IsBounded := by
  rw [isBounded_iff_isBigO_one] at hX hY ⊢
  change (fun i ↦ X i * Y i) =O[atTop] (fun _ ↦ (1 : ℝ))
  simpa only [one_mul] using hX.mul hY

/-- A fixed finite sum of bounded variable objects is bounded. -/
theorem IsBounded.sum {ι E : Type*} [SeminormedAddCommGroup E] (s : Finset ι)
    {X : ι → VariableObject E} (hX : ∀ j ∈ s, (X j).IsBounded) :
    IsBounded (fun i ↦ ∑ j ∈ s, X j i) := by
  rw [isBounded_iff_isBigO_one]
  exact Asymptotics.IsBigO.fun_sum fun j hj ↦ (isBounded_iff_isBigO_one _).1 (hX j hj)

/-- Reciprocals are bounded when their denominators stay away from zero. -/
theorem isBounded_inv_of_norm_ge {X : VariableObject ℝ} {c : ℝ} (hc : 0 < c)
    (hX : ∀ᶠ i in atTop, c ≤ ‖X i‖) : IsBounded (fun i ↦ (X i)⁻¹) := by
  refine ⟨c⁻¹, hX.mono fun i hi ↦ ?_⟩
  rw [norm_inv]
  exact inv_anti₀ hc hi

end VariableObject

/-- Infinitesimal equality transfers boundedness from the comparison object. -/
theorem IsEqUpToInfinitesimal.isBounded_left {E : Type*} [SeminormedAddCommGroup E]
    {X Y : VariableObject E} (h : X =o Y) (hY : Y.IsBounded) : X.IsBounded := by
  obtain ⟨C, hC⟩ := hY
  have hsmall := (isEqUpToInfinitesimal_iff_forall_pos X Y).1 h 1 zero_lt_one
  refine ⟨1 + C, ?_⟩
  filter_upwards [hsmall, hC] with i hi hYi
  calc
    ‖X i‖ = ‖X i - Y i + Y i‖ := by rw [sub_add_cancel]
    _ ≤ ‖X i - Y i‖ + ‖Y i‖ := norm_add_le _ _
    _ ≤ 1 + C := add_le_add hi.le hYi

/-- Infinitesimal equality respects eventual equality on either side. -/
theorem IsEqUpToInfinitesimal.congr {E : Type*} [SeminormedAddCommGroup E]
    {X Y X' Y' : VariableObject E} (h : X =o Y)
    (hX : X =ᶠ[atTop] X') (hY : Y =ᶠ[atTop] Y') : X' =o Y' := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub] at h ⊢
  apply h.congr'
  filter_upwards [hX, hY] with i hiX hiY
  rw [hiX, hiY]

/-- A fixed finite sum preserves infinitesimal equality. -/
theorem IsEqUpToInfinitesimal.sum {ι E : Type*} [SeminormedAddCommGroup E] (s : Finset ι)
    {X Y : ι → VariableObject E} (h : ∀ j ∈ s, X j =o Y j) :
    (fun i ↦ ∑ j ∈ s, X j i) =o (fun i ↦ ∑ j ∈ s, Y j i) := by
  rw [isEqUpToInfinitesimal_iff_tendsto_sub]
  simpa only [Finset.sum_sub_distrib, Finset.sum_const_zero] using
    tendsto_finsetSum s fun j hj ↦ (isEqUpToInfinitesimal_iff_tendsto_sub _ _).1 (h j hj)

/-- Multiplication preserves infinitesimal equality when the comparison factors are bounded. -/
theorem IsEqUpToInfinitesimal.mul {X Y X' Y' : VariableObject ℝ}
    (hX : X =o X') (hY : Y =o Y') (hX' : X'.IsBounded) (hY' : Y'.IsBounded) :
    X * Y =o X' * Y' := by
  have hYbdd : IsBoundedUnder (· ≤ ·) atTop (fun i ↦ ‖Y i‖) :=
    (Asymptotics.isBigO_one_iff ℝ).1
      ((VariableObject.isBounded_iff_isBigO_one _).1 (hY.isBounded_left hY'))
  have hX'bdd : IsBoundedUnder (· ≤ ·) atTop (fun i ↦ ‖X' i‖) :=
    (Asymptotics.isBigO_one_iff ℝ).1 ((VariableObject.isBounded_iff_isBigO_one _).1 hX')
  rw [isEqUpToInfinitesimal_iff_tendsto_sub] at hX hY ⊢
  have hsum := (hX.zero_mul_isBoundedUnder_le hYbdd).add
    (hY.zero_mul_isBoundedUnder_le hX'bdd)
  convert hsum using 1
  · ext i
    simp only [Pi.mul_apply]
    ring
  · simp

/-- Reciprocals preserve infinitesimal equality when the comparison stays away from zero. -/
theorem IsEqUpToInfinitesimal.inv {X Y : VariableObject ℝ} (h : X =o Y) {c : ℝ}
    (hc : 0 < c) (hY : ∀ᶠ i in atTop, c ≤ ‖Y i‖) :
    (fun i ↦ (X i)⁻¹) =o (fun i ↦ (Y i)⁻¹) := by
  have hsmall := (isEqUpToInfinitesimal_iff_forall_pos X Y).1 h (c / 2) (half_pos hc)
  have hX : ∀ᶠ i in atTop, c / 2 ≤ ‖X i‖ := by
    filter_upwards [hsmall, hY] with i hi hYi
    have := norm_sub_norm_le (Y i) (X i)
    rw [norm_sub_rev] at this
    linarith
  have hprod : IsBoundedUnder (· ≤ ·) atTop (fun i ↦ ‖(X i)⁻¹ * (Y i)⁻¹‖) :=
    (Asymptotics.isBigO_one_iff ℝ).1
      ((VariableObject.isBounded_iff_isBigO_one _).1
        ((VariableObject.isBounded_inv_of_norm_ge (half_pos hc) hX).mul
          (VariableObject.isBounded_inv_of_norm_ge hc hY)))
  have hneg := ((isEqUpToInfinitesimal_iff_tendsto_sub X Y).1 h).neg
  rw [isEqUpToInfinitesimal_iff_tendsto_sub]
  have hzero : Tendsto (fun i ↦ -(X i - Y i)) atTop (𝓝 0) := by simpa using hneg
  refine (hzero.zero_mul_isBoundedUnder_le hprod).congr' ?_
  filter_upwards [hX, hY] with i hXi hYi
  have hXne := norm_pos_iff.1 (lt_of_lt_of_le (half_pos hc) hXi)
  have hYne := norm_pos_iff.1 (lt_of_lt_of_le hc hYi)
  rw [inv_sub_inv' hXne hYne]
  ring

/-- `X ≤o Y` iff `X i ≤ Y i + δ` eventually for every `δ > 0`. -/
theorem isLEUpToInfinitesimal_iff_forall_pos (X Y : VariableObject ℝ) :
    (X ≤o Y) ↔
    ∀ δ : ℝ, 0 < δ → ∀ᶠ i in atTop, X i ≤ Y i + δ := by
  rw [IsLEUpToInfinitesimal, VariableObject.isInfinitesimal_iff_forall_pos]
  constructor
  · intro h δ hδ
    filter_upwards [h δ hδ] with i hi
    rw [Real.norm_eq_abs, abs_of_nonneg (le_max_right _ _)] at hi
    linarith [le_max_left (X i - Y i) 0]
  · intro h δ hδ
    have hδ2 : 0 < δ / 2 := by linarith
    filter_upwards [h (δ / 2) hδ2] with i hi
    rw [Real.norm_eq_abs, abs_of_nonneg (le_max_right _ _)]
    exact max_lt (by linarith) hδ

/-- For real variable objects, `X =o Y` iff `X ≤o Y` and `Y ≤o X`. -/
theorem isEqUpToInfinitesimal_iff_leUpToInfinitesimal
    (X Y : VariableObject ℝ) :
    (X =o Y) ↔ (X ≤o Y ∧ Y ≤o X) := by
  rw [isEqUpToInfinitesimal_iff_forall_pos,
    isLEUpToInfinitesimal_iff_forall_pos,
    isLEUpToInfinitesimal_iff_forall_pos]
  constructor
  · intro h
    constructor
    · intro δ hδ
      filter_upwards [h δ hδ] with i hi
      rw [Real.norm_eq_abs] at hi
      linarith [lt_of_le_of_lt (le_abs_self (X i - Y i)) hi]
    · intro δ hδ
      filter_upwards [h δ hδ] with i hi
      rw [Real.norm_eq_abs] at hi
      linarith [lt_of_le_of_lt (neg_le_abs (X i - Y i)) hi]
  · rintro ⟨hXY, hYX⟩ δ hδ
    have hδ2 : 0 < δ / 2 := by linarith
    filter_upwards [hXY (δ / 2) hδ2, hYX (δ / 2) hδ2] with i hiXY hiYX
    rw [Real.norm_eq_abs]
    rw [abs_lt]
    constructor <;> linarith

/-- **Underspill principle.** The relation `X ≤ Y + o(1)` holds if and only if
`X ≤ Y + ε + o(1)` for every fixed `ε > 0`. -/
theorem underspill (X Y : VariableObject ℝ) :
    (X ≤o Y) ↔
    (∀ ε : ℝ, ε > 0 → X ≤o (fun i => Y i + ε)) := by
  constructor
  · intro h ε hε
    apply (isLEUpToInfinitesimal_iff_forall_pos X (fun i => Y i + ε)).2
    intro δ hδ
    filter_upwards [(isLEUpToInfinitesimal_iff_forall_pos X Y).1 h δ hδ] with i hi
    linarith
  · intro h
    apply (isLEUpToInfinitesimal_iff_forall_pos X Y).2
    intro ε hε
    have hε2 : 0 < ε / 2 := by linarith
    have hbound := (isLEUpToInfinitesimal_iff_forall_pos
      X (fun i => Y i + ε / 2)).1 (h (ε / 2) hε2) (ε / 2) hε2
    filter_upwards [hbound] with i hi
    linarith


end Expdb
