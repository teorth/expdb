/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.LargeValues.LargeValueExponentProperties
public import Expdb.LargeValues.MeanValue
public import Expdb.ZetaGrowth.ZetaGrowthDerived

/-!
# Large value theorems for zeta partial sums: core theory

This module formalizes the definitions, basic properties, and negative-infinity characterizations
in the first half of the blueprint's Large value theorems for zeta partial sums chapter
(`largevalue-zeta-chapter`):

* The zeta large value exponent `LV_ζ(σ, τ) ∈ [-∞, +∞)` (`zetaLargeValueExponent`, valued in
  `EReal`, Definition `lvz-def`) and its non-asymptotic characterization (Lemma `lvz-asymp`);
* Unconditional proofs of anti-monotonicity in `σ`, domination `LV_ζ(σ, τ) ≤ LV(σ, τ)`, trivial
  bound `LV_ζ(σ, τ) ≤ τ`, and statement of the approximate-functional-equation reflection identity
  (Lemma `lvz-basic`);
* Unconditional proof of the negative-infinity threshold equivalence `LV_ζ(σ, τ) = -∞ ↔
  LV_ζ(σ, τ) < 0` and uniform sub-threshold vanishing `‖∑_{n ∈ I} n^{-i t}‖ ≪ N^{σ - ε + o(1)} ⟹
  LV_ζ(σ, τ) = -∞` (Lemma `lvz-infty`);
* Unconditional deductions of `LV_ζ(σ, τ) = -∞` from exponent pairs (`lvz-exp`) and from the
  Lindelöf hypothesis (`lh-vanish`), plus `lvz-2` and `lvz-small-tau`.
-/

@[expose] public section

open Complex Filter Topology
open scoped Expdb NNReal

noncomputable section

namespace Expdb

/-! ## Definition of `LV_ζ(σ, τ)` -/

/-- Admissibility of a real exponent `ρ` for zeta large value patterns at parameters `(σ, τ)`
(blueprint Definition `lvz-def`). -/
def IsZetaLargeValueBound (σ τ ρ : ℝ) : Prop :=
  ∀ P : VariableObject LargeValuePattern,
    (∀ i, IsZetaLargeValuePattern (P i)) →
    VariableObject.IsUnbounded (fun i ↦ (P i).N) →
    IsPowerAsymptotic (fun i ↦ (P i).T) (fun i ↦ (P i).N) τ →
    IsPowerAsymptotic (fun i ↦ (P i).V) (fun i ↦ (P i).N) σ →
    IsPowerBounded (fun i ↦ ((P i).W.card : ℝ)) (fun i ↦ (P i).N) ρ

/-- The set of finite admissible exponents `ρ ∈ ℝ` for zeta large value patterns at `(σ, τ)`. -/
def zetaLargeValueBounds (σ τ : ℝ) : Set ℝ :=
  {ρ : ℝ | IsZetaLargeValueBound σ τ ρ}

/-- Membership in `zetaLargeValueBounds σ τ`. -/
@[simp] theorem mem_zetaLargeValueBounds {σ τ ρ : ℝ} :
    ρ ∈ zetaLargeValueBounds σ τ ↔ IsZetaLargeValueBound σ τ ρ :=
  Iff.rfl

/-- The large value zeta exponent `LV_ζ(σ, τ) ∈ [-∞, +∞)` valued in `EReal`
(blueprint Definition `lvz-def`). -/
def zetaLargeValueExponent (σ τ : ℝ) : EReal :=
  sInf (((↑) : ℝ → EReal) '' zetaLargeValueBounds σ τ)

/-- Non-asymptotic `ε`-`C`-`δ` formulation of `LV_ζ(σ, τ) ≤ ρ` (blueprint Lemma `lvz-asymp`). -/
def IsZetaLargeValueBoundNonAsymptotic (σ τ ρ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C δ : ℝ, 0 < C ∧ 0 < δ ∧
      ∀ P : LargeValuePattern,
        IsZetaLargeValuePattern P →
        C < P.N →
        P.N ^ (τ - δ) ≤ P.T ∧ P.T ≤ P.N ^ (τ + δ) →
        P.N ^ (σ - δ) ≤ P.V ∧ P.V ≤ P.N ^ (σ + δ) →
        (P.W.card : ℝ) ≤ C * P.N ^ (ρ + ε)

/-- Statement of blueprint Lemma `lvz-asymp` (`LV_ζ(σ, τ) ≤ ρ ↔ non-asymptotic bound` for
`1/2 ≤ σ ≤ 1`, `τ ≥ 0`, `ρ ≥ 0`). -/
def ZetaLargeValueAsymptoticEquivalenceStatement : Prop :=
  ∀ σ τ ρ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ → 0 ≤ ρ →
    (zetaLargeValueExponent σ τ ≤ (ρ : EReal) ↔ IsZetaLargeValueBoundNonAsymptotic σ τ ρ)

/-! ## Basic properties (Lemma `lvz-basic`) -/

/-- Every general large value bound is a zeta large value bound. -/
theorem IsLargeValueBound.isZetaLargeValueBound {σ τ ρ : ℝ}
    (h : IsLargeValueBound σ τ ρ) : IsZetaLargeValueBound σ τ ρ :=
  fun P _ hN hT hV ↦ h P hN hT hV

/-- Upward closure of `IsZetaLargeValueBound` in `ρ`. -/
theorem IsZetaLargeValueBound.mono {σ τ ρ₁ ρ₂ : ℝ}
    (h : IsZetaLargeValueBound σ τ ρ₁) (hle : ρ₁ ≤ ρ₂) :
    IsZetaLargeValueBound σ τ ρ₂ :=
  fun P hP hN hT hV ↦ (h P hP hN hT hV).mono (Eventually.of_forall fun i ↦ (P i).one_le_N) hle

/-- Underspill for `IsZetaLargeValueBound`. -/
theorem isZetaLargeValueBound_of_forall_gt {σ τ ρ : ℝ}
    (h : ∀ γ : ℝ, ρ < γ → IsZetaLargeValueBound σ τ γ) :
    IsZetaLargeValueBound σ τ ρ :=
  fun P hP hN hT hV ↦
    IsPowerBounded.of_forall_gt (fun i ↦ (P i).one_le_N) hN
      (fun γ hγ ↦ h γ hγ P hP hN hT hV)

/-- An admissible real bound gives `LV_ζ(σ, τ) ≤ ρ`. -/
theorem zetaLargeValueExponent_le_of_bound {σ τ ρ : ℝ}
    (h : IsZetaLargeValueBound σ τ ρ) :
    zetaLargeValueExponent σ τ ≤ (ρ : EReal) :=
  sInf_le ⟨ρ, h, rfl⟩

/-- Conversely, for any `ρ : ℝ`, `LV_ζ(σ, τ) ≤ ρ` implies `IsZetaLargeValueBound σ τ ρ` by
underspill. -/
theorem isZetaLargeValueBound_of_zetaLargeValueExponent_le {σ τ ρ : ℝ}
    (h : zetaLargeValueExponent σ τ ≤ (ρ : EReal)) :
    IsZetaLargeValueBound σ τ ρ := by
  apply isZetaLargeValueBound_of_forall_gt
  intro γ hγ
  have hlt : zetaLargeValueExponent σ τ < (γ : EReal) :=
    lt_of_le_of_lt h (EReal.coe_lt_coe_iff.mpr hγ)
  obtain ⟨x, ⟨ρ', hρ', rfl⟩, hxlt⟩ := sInf_lt_iff.mp hlt
  exact hρ'.mono (EReal.coe_lt_coe_iff.mp hxlt).le

/-- Exact characterization `LV_ζ(σ, τ) ≤ (ρ : EReal) ↔ IsZetaLargeValueBound σ τ ρ`. -/
theorem zetaLargeValueExponent_le_coe_iff {σ τ ρ : ℝ} :
    zetaLargeValueExponent σ τ ≤ (ρ : EReal) ↔ IsZetaLargeValueBound σ τ ρ :=
  ⟨isZetaLargeValueBound_of_zetaLargeValueExponent_le, zetaLargeValueExponent_le_of_bound⟩

/-- Blueprint Lemma `lvz-basic` (ii) (trivial bound): for `τ ≥ 0`, `LV_ζ(σ, τ) ≤ τ`. -/
theorem zetaLargeValueExponent_le_tau (σ : ℝ) {τ : ℝ} (hτ : 0 ≤ τ) :
    zetaLargeValueExponent σ τ ≤ (τ : EReal) :=
  zetaLargeValueExponent_le_of_bound (isLargeValueBound_tau σ hτ).isZetaLargeValueBound

/-- `LV_ζ(σ, τ) < +∞` for every `σ, τ ∈ ℝ`. -/
theorem zetaLargeValueExponent_lt_top (σ τ : ℝ) :
    zetaLargeValueExponent σ τ < ⊤ := by
  have hle : zetaLargeValueExponent σ τ ≤ ((max τ 0 : ℝ) : EReal) :=
    zetaLargeValueExponent_le_of_bound (isLargeValueBound_max_zero σ τ).isZetaLargeValueBound
  exact lt_of_le_of_lt hle (EReal.coe_lt_top _)

/-- Blueprint Lemma `lvz-basic` (iii) (domination by `LV`): for `σ ≤ 1` and `τ ≥ 0`,
`LV_ζ(σ, τ) ≤ LV(σ, τ)`. -/
theorem zetaLargeValueExponent_le_largeValueExponent {σ τ : ℝ} (hσ : σ ≤ 1) (hτ : 0 ≤ τ) :
    zetaLargeValueExponent σ τ ≤ ((largeValueExponent σ τ : ℝ) : EReal) := by
  rw [zetaLargeValueExponent_le_coe_iff]
  apply isZetaLargeValueBound_of_forall_gt
  intro γ hγ
  have hlt : sInf (largeValueBounds σ τ) < γ := hγ
  have hne : (largeValueBounds σ τ).Nonempty := ⟨τ, isLargeValueBound_tau σ hτ⟩
  obtain ⟨ρ, hρ, hργ⟩ := (csInf_lt_iff ⟨0, fun _ h ↦ IsLargeValueBound.nonneg hσ h⟩ hne).mp hlt
  exact (hρ.mono hργ.le).isZetaLargeValueBound

/-- Anti-monotonicity of `IsZetaLargeValueBound` in `σ` via scaling `V` down inside a pattern
(blueprint Lemma `lvz-basic` (i)). -/
theorem IsZetaLargeValueBound.of_sigma_le {σ₁ σ₂ τ ρ : ℝ} (hσ : σ₁ ≤ σ₂)
    (h : IsZetaLargeValueBound σ₁ τ ρ) : IsZetaLargeValueBound σ₂ τ ρ := by
  intro P hP hNunb hT hV
  obtain ⟨e, he, hVeq⟩ := hV
  have hN1 : ∀ i, 1 ≤ (P i).N := fun i ↦ (P i).one_le_N
  let V₁ : VariableObject ℝ := fun i ↦ (P i).V * (P i).N ^ (σ₁ - σ₂)
  let Q : VariableObject LargeValuePattern := fun i ↦
    { N := (P i).N
      T := (P i).T
      V := V₁ i
      a := (P i).a
      t₀ := (P i).t₀
      W := (P i).W
      one_lt_N := (P i).one_lt_N
      T_pos := (P i).T_pos
      V_pos := mul_pos (P i).V_pos (Real.rpow_pos_of_pos (P i).N_pos _)
      oneBounded_a := (P i).oneBounded_a
      W_subset := (P i).W_subset
      oneSeparated_W := (P i).oneSeparated_W
      large_values := fun t ht ↦ by
        have h1 : (P i).N ^ (σ₁ - σ₂) ≤ 1 :=
          Real.rpow_le_one_of_one_le_of_nonpos (hN1 i) (by linarith)
        have h2 : V₁ i ≤ (P i).V := by
          dsimp only [V₁]
          nlinarith [(P i).V_pos]
        exact h2.trans ((P i).large_values t ht) }
  have hQzeta : ∀ i, IsZetaLargeValuePattern (Q i) := hP
  have hQV : IsPowerAsymptotic (fun i ↦ (Q i).V) (fun i ↦ (Q i).N) σ₁ := by
    refine ⟨fun i ↦ e i + (σ₁ - σ₂), ?_, ?_⟩
    · have hshift := he.add (IsEqUpToInfinitesimal.refl (VariableObject.fixed (σ₁ - σ₂)))
      convert hshift using 1
      ext i
      dsimp only [Pi.add_apply, VariableObject.fixed]
      ring
    · filter_upwards [hVeq] with i hi
      dsimp only [Q, V₁]
      rw [hi, ← Real.rpow_add (P i).N_pos]
  exact h Q hQzeta hNunb hT hQV

/-- Blueprint Lemma `lvz-basic` (i): `σ ↦ LV_ζ(σ, τ)` is monotone non-increasing. -/
theorem zetaLargeValueExponent_anti_sigma {σ₁ σ₂ : ℝ} (hσ : σ₁ ≤ σ₂) (τ : ℝ) :
    zetaLargeValueExponent σ₂ τ ≤ zetaLargeValueExponent σ₁ τ := by
  unfold zetaLargeValueExponent
  refine sInf_le_sInf fun x hx ↦ ?_
  rcases hx with ⟨ρ, hρ, rfl⟩
  exact ⟨ρ, hρ.of_sigma_le hσ, rfl⟩

/-- Statement of Lemma `lvz-basic` (i) (upper semicontinuity) and (iv) (reflection identity). -/
def ZetaLargeValueReflectionAndUscStatement : Prop :=
  (∀ τ : ℝ, 0 ≤ τ →
    UpperSemicontinuousOn (fun σ : ℝ ↦ zetaLargeValueExponent σ τ) (Set.Icc (1 / 2) 1)) ∧
  (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 1 < τ →
    sSup ((fun σ' : ℝ ↦
      zetaLargeValueExponent (1 / 2 + (σ' - 1 / 2) / (τ - 1)) (τ / (τ - 1)) +
        (((σ' - σ) / (τ - 1) : ℝ) : EReal)) '' Set.Icc σ 1) =
    sSup ((fun σ' : ℝ ↦
      (((1 / (τ - 1) : ℝ) : EReal)) *
        (zetaLargeValueExponent σ' τ + (((σ' - σ : ℝ) : EReal)))) '' Set.Icc σ 1))

/-! ## Negative-infinity characterization (Lemma `lvz-infty`) and corollaries -/

/-- Unconditional proof of `(i) ↔ (ii)` in blueprint Lemma `lvz-infty`:
`LV_ζ(σ, τ) = -∞ ↔ LV_ζ(σ, τ) < 0`. -/
theorem zetaLargeValueExponent_eq_bot_iff_lt_zero (σ τ : ℝ) :
    zetaLargeValueExponent σ τ = ⊥ ↔ zetaLargeValueExponent σ τ < 0 := by
  constructor
  · intro hbot
    rw [hbot]
    exact EReal.bot_lt_zero
  · intro hlt
    obtain ⟨x, ⟨ρ₀, hρ₀, rfl⟩, hxlt⟩ := sInf_lt_iff.mp hlt
    have hρ₀_neg : ρ₀ < 0 := by
      have h0 : ((0 : ℝ) : EReal) = 0 := rfl
      rw [← h0] at hxlt
      exact EReal.coe_lt_coe_iff.mp hxlt
    have hall : ∀ ρ : ℝ, IsZetaLargeValueBound σ τ ρ := by
      intro ρ P hP hNunb hT hV
      have hN1 : ∀ i, 1 ≤ (P i).N := fun i ↦ (P i).one_le_N
      have hpb₀ := hρ₀ P hP hNunb hT hV
      let ε : ℝ := -ρ₀ / 2
      have hε : 0 < ε := by dsimp only [ε]; linarith
      have hO := (isPowerBounded_iff_forall_pos _ _ ρ₀ hN1 hNunb).mp hpb₀ ε hε
      obtain ⟨C, _hCpos, hC⟩ := hO.exists_pos
      have hNtop : Tendsto (fun i ↦ (P i).N) atTop atTop :=
        (VariableObject.isUnbounded_iff_tendsto_atTop
          fun i ↦ zero_le_one.trans (hN1 i)).mp hNunb
      have hpow_zero : Tendsto (fun i ↦ C * (P i).N ^ (ρ₀ + ε)) atTop (𝓝 0) := by
        have hneg : 0 < -(ρ₀ + ε) := by dsimp only [ε]; linarith
        have hr := (tendsto_rpow_neg_atTop hneg).comp hNtop
        have hmul := hr.const_mul C
        simpa only [Function.comp_def, neg_neg, mul_zero] using hmul
      have hlt_one : ∀ᶠ i in atTop, C * (P i).N ^ (ρ₀ + ε) < 1 :=
        hpow_zero.eventually (gt_mem_nhds zero_lt_one)
      have hcard_zero : ∀ᶠ i in atTop, ((P i).W.card : ℝ) = 0 := by
        filter_upwards [hC.bound, hlt_one] with i hi h1
        have hNpos : 0 ≤ (P i).N := zero_le_one.trans (hN1 i)
        have hcard_nn : (0 : ℝ) ≤ ((P i).W.card : ℝ) := Nat.cast_nonneg _
        simp only [Real.norm_eq_abs, abs_of_nonneg hcard_nn,
          abs_of_nonneg (Real.rpow_nonneg hNpos _)] at hi
        have hlt_card : ((P i).W.card : ℝ) < 1 := lt_of_le_of_lt hi h1
        have hnat_lt : (P i).W.card < 1 := by exact_mod_cast hlt_card
        have hnat0 : (P i).W.card = 0 := by omega
        simp [hnat0]
      refine ⟨VariableObject.fixed ρ, IsEqUpToInfinitesimal.refl _, ?_⟩
      apply Asymptotics.IsBigO.of_bound 1
      filter_upwards [hcard_zero] with i hi
      simp [hi]
    rw [eq_bot_iff]
    refine le_of_forall_gt_imp_ge_of_dense fun y hy ↦ ?_
    induction y using EReal.rec with
    | bot => exact absurd hy (lt_irrefl ⊥)
    | top => exact le_top
    | coe r =>
      exact zetaLargeValueExponent_le_of_bound (hall r)

/-- Dyadiczeta partial sum condition `(iii)` of Lemma `lvz-infty`: there exists `ε > 0` such that
every dyadic subinterval sum `∑_{n ∈ [n₁, n₂]} n^{-i t}` with `|t| = N^{τ + o(1)}` is
`≪ N^{σ - ε + o(1)}`. -/
def UniformZetaSumSubThreshold (σ τ : ℝ) : Prop :=
  ∃ ε : ℝ, 0 < ε ∧
    ∀ (N t : VariableObject ℝ) (n₁ n₂ : VariableObject ℕ),
      (∀ i, 1 < N i) →
      N.IsUnbounded →
      (∀ i, IsDyadicSubinterval (N i) (n₁ i) (n₂ i)) →
      IsPowerAsymptotic (fun i ↦ |t i|) N τ →
      IsPowerBounded
        (fun i ↦ ∑ n ∈ Finset.Icc (n₁ i) (n₂ i), (n : ℂ) ^ (-((t i : ℂ) * I)))
        N (σ - ε)

/-- Statement of the full three-way equivalence of blueprint Lemma `lvz-infty`. -/
def ZetaLargeValueNegInftyCharacterizationStatement : Prop :=
  ∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ →
    ((zetaLargeValueExponent σ τ = ⊥ ↔ zetaLargeValueExponent σ τ < 0) ∧
     (zetaLargeValueExponent σ τ = ⊥ ↔ UniformZetaSumSubThreshold σ τ))

/-- Blueprint Corollary `beta-zeta-vanish`: for `τ > 0` and `σ > τ β(1 / τ)`,
`LV_ζ(σ, τ) = -∞` (and in particular `LV_ζ(σ, 1) = -∞` for `σ > 1 / 2`). -/
def BetaZetaVanishStatement : Prop :=
  (∀ (σ τ : ℝ) (hτ : 0 < τ),
    τ * exponentSumGrowthExponent (⟨1 / τ, (one_div_pos.mpr hτ).le⟩ : ℝ≥0) < σ →
    zetaLargeValueExponent σ τ = ⊥) ∧
  (∀ σ : ℝ, 1 / 2 < σ → zetaLargeValueExponent σ 1 = ⊥)

/-- Blueprint Corollary `lvz-mu`: if `τ > 0` and `1 / 2 ≤ σ₀ ≤ 1`, then `LV_ζ(σ, τ) = -∞` whenever
`σ > σ₀ + τ μ(σ₀)`. -/
def LvzMuVanishStatement : Prop :=
  ∀ σ σ₀ τ : ℝ, 0 < τ → 1 / 2 ≤ σ₀ → σ₀ ≤ 1 →
    σ₀ + τ * zetaGrowthExponent σ₀ < σ →
    zetaLargeValueExponent σ τ = ⊥

/-- Unconditional deduction of blueprint Corollary `lvz-exp` (for `τ ≥ 1`): if `(k, ℓ)` is an
exponent pair and `σ > k τ + ℓ - k`, then `LV_ζ(σ, τ) = -∞`, proved from `BetaZetaVanishStatement`
and `IsExponentPair.exponentSumGrowthExponent_le`. -/
theorem zetaLargeValueExponent_eq_bot_of_isExponentPair
    (hbeta : BetaZetaVanishStatement) {k l σ τ : ℝ}
    (hp : IsExponentPair k l) (hτ : 1 ≤ τ) (hσ : k * τ + l - k < σ) :
    zetaLargeValueExponent σ τ = ⊥ := by
  have hτ_pos : 0 < τ := lt_of_lt_of_le zero_lt_one hτ
  let α : ℝ≥0 := ⟨1 / τ, by positivity⟩
  have hα_le1 : α ≤ 1 := by
    rw [← NNReal.coe_le_coe, NNReal.coe_one]
    change 1 / τ ≤ 1
    exact div_le_one_of_le₀ hτ hτ_pos.le
  have hduality := hp.exponentSumGrowthExponent_le hα_le1
  have hmul : τ * exponentSumGrowthExponent α ≤ k * τ + l - k := by
    have h1 := mul_le_mul_of_nonneg_left hduality hτ_pos.le
    have hrhs : τ * (k + (l - k) * (α : ℝ)) = k * τ + l - k := by
      change τ * (k + (l - k) * (1 / τ)) = k * τ + l - k
      field_simp [hτ_pos.ne']
      ring
    rwa [hrhs] at h1
  exact hbeta.1 σ τ hτ_pos (lt_of_le_of_lt hmul hσ)

/-- Full statement of blueprint Corollary `lvz-exp` across all `τ ≥ 0`. -/
def LvzExponentPairVanishStatement : Prop :=
  ∀ k l σ τ : ℝ, IsExponentPair k l → 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ →
    k * τ + l - k < σ → zetaLargeValueExponent σ τ = ⊥

/-- Unconditional proof of blueprint Corollary `lh-vanish`: assuming `LindelofHypothesis`,
`LV_ζ(σ, τ) = -∞` whenever `σ > 1 / 2` and `τ ≥ 1` (in fact for all `τ > 0`). -/
theorem zetaLargeValueExponent_eq_bot_of_lindelofHypothesis
    (hlvz_mu : LvzMuVanishStatement) (hLH : LindelofHypothesis)
    {σ τ : ℝ} (hσ : 1 / 2 < σ) (hτ : 1 ≤ τ) :
    zetaLargeValueExponent σ τ = ⊥ := by
  unfold LindelofHypothesis at hLH
  apply hlvz_mu σ (1 / 2) τ (lt_of_lt_of_le zero_lt_one hτ) le_rfl (by norm_num)
  rw [hLH, mul_zero, add_zero]
  exact hσ

/-- Blueprint Lemma `lvz-2`: `LV_ζ(1 / 2, τ) = τ` for all `τ ≥ 1`. -/
def ZetaLargeValueAtHalfStatement : Prop :=
  ∀ τ : ℝ, 1 ≤ τ → zetaLargeValueExponent (1 / 2) τ = (τ : EReal)

/-- Blueprint Lemma `lvz-small-tau`: for `0 ≤ τ < 1`, `LV_ζ(σ, τ) = -∞` if `σ > 1 - τ` and
`LV_ζ(σ, τ) = τ` if `σ ≤ 1 - τ`. -/
def ZetaLargeValueSmallTauStatement : Prop :=
  ∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ → τ < 1 →
    (1 - τ < σ → zetaLargeValueExponent σ τ = ⊥) ∧
    (σ ≤ 1 - τ → zetaLargeValueExponent σ τ = (τ : EReal))

end Expdb

end
