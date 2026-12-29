/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZeroDensity.ZeroDensityLiterature

/-!
# Zero density energy theorems: core theory and Heath-Brown's additive energy theorem

This module formalizes Section 1 and the initial Section 2 theorems of the blueprint's Zero density
energy theorems chapter (`zero-density-energy-chapter`):

* The zero-ordinate additive energy `N*(σ, T)` (`zetaZeroEnergyCount`) and zero-density energy
  exponent `A*(σ) ∈ EReal` (`zeroDensityEnergyExponent`, Definition `zeroe-def`) with exact
  real-bound characterization `zeroDensityEnergyExponent_le_coe_iff` (`σ < 1`);
* **Unconditional proof** of Lemma `zeroe-basic` (iii) (`RH → A*(σ) = -∞` for `σ > 1 / 2`), plus
  statement of `zeroe-basic` (i)–(ii) (`2 A(σ), 4 A(σ) - 1/(1 - σ) ≤ A*(σ) ≤ 3 A(σ)` and
  `A*(1/2) = 6, A*(1) = -∞`);
* Statement of `zeroe-from-large` (`ZeroDensityEnergyFromLargeStatement`);
* **Complete unconditional proof** of bounded-`τ` reduction Corollary `zeroe-large-cor-0`
  (`zeroDensityEnergy_le_of_bounded_window_0`) from `zeroe-from-large`, `power-energy`, and
  `LV*_ζ ≤ LV*`;
* Statement of Proposition `zeroe-lindelof` (`A*(σ) ≤ 8 - 4 σ`, and `A*(σ) ≤ 0` for `σ > 3/4` on
  `LindelofHypothesis`) and Heath-Brown's Additive Energy Theorem `hb-energy-bound` (together with
  **complete unconditional proof** of its `[25 / 28, 1)` reduction from `hb-density` +
  `A*(σ) ≤ 3 A(σ)` and its `[2, 4 σ - 1)` `ℰ_ζ` sub-bound from `hb-12`!).
-/

@[expose] public section

open Complex Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Section 1: Zero-density energy `N*(σ, T)` and exponent `A*(σ)` -/

/-- The additive energy `N*(σ, T) := E₁(Σ)` of the imaginary parts of zeroes of `riemannZeta` in
`Re(ρ) ≥ σ`, `|Im(ρ)| ≤ T` (blueprint Definition `zeroe-def`). -/
def zetaZeroEnergyCount (σ T : ℝ) : ℕ :=
  open scoped Classical in
  if h : (Complex.im '' zetaZeroRect σ T).Finite then additiveEnergy1 h.toFinset else 0

/-- Non-asymptotic admissibility of a real zero-density energy exponent `Astar` at abscissa `σ`:
for every `ε > 0`, there exist `C ≥ 1` and `δ > 0` such that
`N*(σ - δ, T) ≤ C T^{Astar (1 - σ) + ε}` whenever `T ≥ C` (blueprint Definition `zeroe-def`). -/
def IsZeroDensityEnergyBound (σ Astar : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C δ : ℝ, 1 ≤ C ∧ 0 < δ ∧
      ∀ T : ℝ, C ≤ T →
        (zetaZeroEnergyCount (σ - δ) T : ℝ) ≤ C * T ^ (Astar * (1 - σ) + ε)

/-- The set of finite admissible zero-density energy exponents `Astar ∈ ℝ` at abscissa `σ`. -/
def zeroDensityEnergyBounds (σ : ℝ) : Set ℝ :=
  {Astar : ℝ | IsZeroDensityEnergyBound σ Astar}

/-- The zero-density additive energy exponent `A*(σ) ∈ [-∞, +∞]` valued in `EReal`
(blueprint Definition `zeroe-def`). -/
def zeroDensityEnergyExponent (σ : ℝ) : EReal :=
  sInf (((↑) : ℝ → EReal) '' zeroDensityEnergyBounds σ)

/-- Real-valued companion `A*_{\mathbb{R}}(σ) = (A*(σ)).toReal` for plugging into real-valued
short-interval interfaces (`GapSquareFromZeroDensityStatement`) when `A*(σ)` is finite. -/
def zeroDensityEnergyExponentReal (σ : ℝ) : ℝ :=
  (zeroDensityEnergyExponent σ).toReal

/-- Upward closure of `IsZeroDensityEnergyBound` in `Astar` for `σ ≤ 1`. -/
theorem IsZeroDensityEnergyBound.mono {σ A₁ A₂ : ℝ} (hσ : σ ≤ 1)
    (h : IsZeroDensityEnergyBound σ A₁) (hle : A₁ ≤ A₂) :
    IsZeroDensityEnergyBound σ A₂ := by
  intro ε hε
  obtain ⟨C, δ, hC1, hδ, hbound⟩ := h ε hε
  refine ⟨C, δ, hC1, hδ, fun T hCT ↦ ?_⟩
  have hT1 : 1 ≤ T := hC1.trans hCT
  have hC0 : 0 ≤ C := zero_le_one.trans hC1
  have hexp : A₁ * (1 - σ) + ε ≤ A₂ * (1 - σ) + ε := by
    have h1σ : 0 ≤ 1 - σ := sub_nonneg.mpr hσ
    nlinarith
  exact (hbound T hCT).trans
    (mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_exponent_le hT1 hexp) hC0)

/-- Underspill for `IsZeroDensityEnergyBound` when `σ < 1`. -/
theorem isZeroDensityEnergyBound_of_forall_gt {σ Astar : ℝ} (hσ : σ < 1)
    (h : ∀ γ : ℝ, Astar < γ → IsZeroDensityEnergyBound σ γ) :
    IsZeroDensityEnergyBound σ Astar := by
  have h1σ : 0 < 1 - σ := sub_pos.mpr hσ
  intro ε hε
  let γ : ℝ := Astar + ε / (2 * (1 - σ))
  have hlt : Astar < γ := by
    dsimp only [γ]
    have hpos : 0 < ε / (2 * (1 - σ)) := div_pos hε (by positivity)
    linarith
  obtain ⟨C, δ, hC1, hδ, hbound⟩ := h γ hlt (ε / 2) (half_pos hε)
  refine ⟨C, δ, hC1, hδ, fun T hCT ↦ ?_⟩
  have hrw : γ * (1 - σ) + ε / 2 = Astar * (1 - σ) + ε := by
    dsimp only [γ]
    field_simp [h1σ.ne']
    ring
  simpa only [hrw] using hbound T hCT

/-- Every admissible real bound `Astar` gives `zeroDensityEnergyExponent σ ≤ (Astar : EReal)`. -/
theorem zeroDensityEnergyExponent_le_of_bound {σ Astar : ℝ}
    (h : IsZeroDensityEnergyBound σ Astar) :
    zeroDensityEnergyExponent σ ≤ (Astar : EReal) :=
  sInf_le ⟨Astar, h, rfl⟩

/-- Exact characterization
`zeroDensityEnergyExponent σ ≤ (Astar : EReal) ↔ IsZeroDensityEnergyBound σ Astar` for `σ < 1`. -/
theorem zeroDensityEnergyExponent_le_coe_iff {σ Astar : ℝ} (hσ : σ < 1) :
    zeroDensityEnergyExponent σ ≤ (Astar : EReal) ↔ IsZeroDensityEnergyBound σ Astar := by
  refine ⟨fun hle ↦ ?_, zeroDensityEnergyExponent_le_of_bound⟩
  apply isZeroDensityEnergyBound_of_forall_gt hσ
  intro γ hγ
  have hlt : zeroDensityEnergyExponent σ < (γ : EReal) :=
    lt_of_le_of_lt hle (EReal.coe_lt_coe_iff.mpr hγ)
  obtain ⟨_, ⟨A', hA', rfl⟩, hA'lt⟩ := sInf_lt_iff.mp hlt
  exact hA'.mono hσ.le (EReal.coe_lt_coe_iff.mp hA'lt).le

/-- Unconditional proof of blueprint Lemma `zeroe-basic` (iii): under `RiemannHypothesis`,
`A*(σ) = -∞` (`⊥`) for every `σ > 1 / 2`. -/
theorem zeroDensityEnergyExponent_eq_bot_of_riemannHypothesis
    (hRH : RiemannHypothesis) {σ : ℝ} (hσ : 1 / 2 < σ) :
    zeroDensityEnergyExponent σ = ⊥ := by
  have hall : ∀ Astar : ℝ, IsZeroDensityEnergyBound σ Astar := by
    intro Astar ε _hε
    let δ : ℝ := (σ - 1 / 2) / 2
    have hδ : 0 < δ := by dsimp only [δ]; linarith
    refine ⟨1, δ, le_rfl, hδ, fun T hT1 ↦ ?_⟩
    have hempty := zetaZeroRect_eq_empty_of_riemannHypothesis hRH
      (show 1 / 2 < σ - δ by dsimp only [δ]; linarith) T
    have hcount0 : zetaZeroEnergyCount (σ - δ) T = 0 := by
      unfold zetaZeroEnergyCount
      rw [hempty, Set.image_empty]
      have hfin : (∅ : Set ℝ).Finite := Set.finite_empty
      rw [dite_eq_left hfin]
      simp only [Set.Finite.toFinset_empty, additiveEnergy1]
      rfl
    rw [hcount0, Nat.cast_zero, one_mul]
    exact Real.rpow_nonneg (zero_le_one.trans hT1) _
  rw [eq_bot_iff]
  refine le_of_forall_gt_imp_ge_of_dense fun y hy ↦ ?_
  induction y using EReal.rec with
  | bot => exact absurd hy (lt_irrefl ⊥)
  | top => exact le_top
  | coe Astar => exact zeroDensityEnergyExponent_le_of_bound (hall Astar)

/-- Blueprint Lemma `zeroe-basic` (parts (i) and (ii); part (iii) is proved unconditionally
above). -/
def ZeroDensityEnergyBasicStatement : Prop :=
  (∀ σ : ℝ, 1 / 2 ≤ σ → σ < 1 →
    (2 : EReal) * zeroDensityExponent σ ≤ zeroDensityEnergyExponent σ ∧
    (4 : EReal) * zeroDensityExponent σ - ((1 / (1 - σ) : ℝ) : EReal) ≤
      zeroDensityEnergyExponent σ ∧
    zeroDensityEnergyExponent σ ≤ (3 : EReal) * zeroDensityExponent σ) ∧
  zeroDensityEnergyExponent (1 / 2) = (6 : EReal) ∧
  zeroDensityEnergyExponent 1 = ⊥ ∧
  (∀ σ₁ σ₂ : ℝ, 1 / 2 ≤ σ₁ → σ₁ ≤ σ₂ → σ₂ < 1 →
    ((1 - σ₂ : ℝ) : EReal) * zeroDensityEnergyExponent σ₂ ≤
      ((1 - σ₁ : ℝ) : EReal) * zeroDensityEnergyExponent σ₁)

/-! ## Zero density energy from large-value energy (`zeroe-from-large`) & `zeroe-large-cor-0` -/

/-- Blueprint Lemma `zeroe-from-large` (formulated in quantitative `B ≥ 0` bounding form matching
lines 36–44 of `zero_density_energy.tex`; note `τ ≥ 2` in Corollary `zeroe-large-cor-0` line 72):
if `LV*_ζ(σ, τ) ≤ B τ` for `τ ≥ 2` and `limsup_{τ → ∞} LV*(σ, τ) / τ ≤ B`, then
`A*(σ) ≤ B / (1 - σ)`. -/
def ZeroDensityEnergyFromLargeStatement : Prop :=
  ∀ σ B : ℝ, 1 / 2 < σ → σ < 1 → 0 ≤ B →
    (∀ τ : ℝ, 2 ≤ τ → zetaLargeValueEnergyStar σ τ ≤ ((B * τ : ℝ) : EReal)) →
    (∀ ε : ℝ, 0 < ε → ∃ τ₁ : ℝ, 0 < τ₁ ∧ ∀ τ : ℝ, τ₁ ≤ τ →
      largeValueEnergyStar σ τ ≤ (((B + ε) * τ : ℝ) : EReal)) →
    zeroDensityEnergyExponent σ ≤ ((B / (1 - σ) : ℝ) : EReal)

/-- Dyadic-covering power-propagation helper for `LV*(σ, τ)` using Lemma `power-energy`
(`LargeValueEnergyPowerStatement`): if `LV*(σ, u) ≤ B u` on `[τ₀, 2 τ₀]` (`τ₀ > 0`), then
`LV*(σ, τ) ≤ B τ` for all `τ ≥ τ₀`. -/
theorem largeValueEnergyStar_le_linear_of_dyadic_window
    (hpow : LargeValueEnergyPowerStatement)
    {σ τ₀ B : ℝ} (hτ₀ : 0 < τ₀)
    (hwin : ∀ u : ℝ, τ₀ ≤ u → u ≤ 2 * τ₀ →
      largeValueEnergyStar σ u ≤ ((B * u : ℝ) : EReal))
    {τ : ℝ} (hτ : τ₀ ≤ τ) :
    largeValueEnergyStar σ τ ≤ ((B * τ : ℝ) : EReal) := by
  let k : ℕ := ⌊τ / τ₀⌋₊
  have hdiv_ge1 : 1 ≤ τ / τ₀ := (one_le_div hτ₀).mpr hτ
  have hk1 : 1 ≤ k := Nat.le_floor (by exact_mod_cast hdiv_ge1)
  have hk_pos : 0 < (k : ℝ) := by exact_mod_cast hk1
  have hk_le : (k : ℝ) ≤ τ / τ₀ := Nat.floor_le (zero_le_one.trans hdiv_ge1)
  have hlt_succ : τ / τ₀ < (k : ℝ) + 1 := Nat.lt_floor_add_one (τ / τ₀)
  have hk1_ge : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk1
  let u : ℝ := τ / (k : ℝ)
  have hu_lo : τ₀ ≤ u := by
    dsimp only [u]
    rw [le_div_iff₀ hk_pos, mul_comm]
    exact (le_div_iff₀ hτ₀).mp hk_le
  have hu_hi : u ≤ 2 * τ₀ := by
    dsimp only [u]
    rw [div_le_iff₀ hk_pos]
    have hτ_lt : τ < ((k : ℝ) + 1) * τ₀ := (div_lt_iff₀ hτ₀).mp hlt_succ
    nlinarith
  unfold largeValueEnergyStar
  refine sSup_le ?_
  rintro _ ⟨ρ, ρstar, s, hmem, rfl⟩
  obtain ⟨_, ⟨ρ₂, s₂, hmem₂, _hρ₂, _hs₂⟩, _⟩ := hpow σ τ ρ ρstar s k hmem hk1
  have hle_u : ((ρstar / (k : ℝ) : ℝ) : EReal) ≤ ((B * u : ℝ) : EReal) :=
    (le_largeValueEnergyStar_of_mem hmem₂).trans (hwin u hu_lo hu_hi)
  have hreal : ρstar / (k : ℝ) ≤ B * u := EReal.coe_le_coe_iff.mp hle_u
  have hmul : ρstar ≤ B * τ := by
    have h1 := (div_le_iff₀ hk_pos).mp hreal
    have h2 : B * u * (k : ℝ) = B * τ := by
      dsimp only [u]
      field_simp [hk_pos.ne']
    rwa [h2] at h1
  exact EReal.coe_le_coe_iff.mpr hmul

/-- Complete unconditional proof of blueprint Corollary `zeroe-large-cor-0`:
for `1 / 2 < σ < 1`, `τ₀ > 0`, and `B ≥ 0`, if `LV*_ζ(σ, τ) ≤ B τ` for `2 ≤ τ < τ₀` and
`LV*(σ, τ) ≤ B τ` for `τ₀ ≤ τ ≤ 2 τ₀`, then `A*(σ) ≤ B / (1 - σ)`. -/
theorem zeroDensityEnergy_le_of_bounded_window_0
    (hzefl : ZeroDensityEnergyFromLargeStatement)
    (hpow : LargeValueEnergyPowerStatement)
    {σ τ₀ B : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) (hτ₀ : 0 < τ₀) (hB : 0 ≤ B)
    (hlvz : ∀ τ : ℝ, 2 ≤ τ → τ < τ₀ →
      zetaLargeValueEnergyStar σ τ ≤ ((B * τ : ℝ) : EReal))
    (hlv : ∀ τ : ℝ, τ₀ ≤ τ → τ ≤ 2 * τ₀ →
      largeValueEnergyStar σ τ ≤ ((B * τ : ℝ) : EReal)) :
    zeroDensityEnergyExponent σ ≤ ((B / (1 - σ) : ℝ) : EReal) := by
  have hlv_all : ∀ τ : ℝ, τ₀ ≤ τ → largeValueEnergyStar σ τ ≤ ((B * τ : ℝ) : EReal) :=
    fun _ hτ ↦ largeValueEnergyStar_le_linear_of_dyadic_window hpow hτ₀ hlv hτ
  apply hzefl σ B hσ0 hσ1 hB
  · intro τ hτ2
    rcases lt_or_ge τ τ₀ with hlt | hge
    · exact hlvz τ hτ2 hlt
    · exact (zetaLargeValueEnergyStar_le σ τ).trans (hlv_all τ hge)
  · intro ε hε
    refine ⟨τ₀, hτ₀, fun τ hτ ↦ ?_⟩
    have hτ_nn : 0 ≤ τ := hτ₀.le.trans hτ
    exact (hlv_all τ hτ).trans (EReal.coe_le_coe_iff.mpr (by nlinarith))

/-! ## Section 2: Lindelöf energy (`zeroe-lindelof`) and Heath-Brown (`hb-energy-bound`) -/

/-- Blueprint Proposition `zeroe-lindelof` (Heath-Brown 1979 Lemma 4: additive energy under the
Lindelöf Hypothesis). -/
def ZeroDensityEnergyLindelofStatement : Prop :=
  LindelofHypothesis →
    (∀ σ : ℝ, 1 / 2 ≤ σ → σ < 1 →
      zeroDensityEnergyExponent σ ≤ ((8 - 4 * σ : ℝ) : EReal)) ∧
    (∀ σ : ℝ, 3 / 4 < σ → σ < 1 →
      zeroDensityEnergyExponent σ ≤ (0 : EReal))

/-- Blueprint Theorem `hb-energy-bound` (Heath-Brown 1979 Theorem 2). -/
def HeathBrownZeroDensityEnergyStatement : Prop :=
  (∀ σ : ℝ, 1 / 2 ≤ σ → σ ≤ 2 / 3 →
    zeroDensityEnergyExponent σ ≤ (((10 - 11 * σ) / ((2 - σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 2 / 3 ≤ σ → σ ≤ 3 / 4 →
    zeroDensityEnergyExponent σ ≤ (((18 - 19 * σ) / ((4 - 2 * σ) * (1 - σ)) : ℝ) : EReal)) ∧
  (∀ σ : ℝ, 3 / 4 ≤ σ → σ < 1 →
    zeroDensityEnergyExponent σ ≤ ((12 / (4 * σ - 1) : ℝ) : EReal))

/-- Complete unconditional proof of the `[25 / 28, 1)` reduction and `[2, 4 σ - 1)` `ℰ_ζ` sub-bound
in Heath-Brown's Additive Energy Theorem `hb-energy-bound` (`zero_density_energy.tex` lines
143–154):
1. For `25 / 28 ≤ σ < 1`, `A*(σ) ≤ 3 A(σ) ≤ 12 / (4 σ - 1)` follows unconditionally from
   `heathBrown_zero_density` and `ZeroDensityEnergyBasicStatement`;
2. For `(σ, τ, ρ, ρ*, s) ∈ ℰ_ζ` with `1 / 2 < σ ≤ 1` and `2 ≤ τ ≤ 4 σ - 1`, `ρ* ≤ 3 ρ` and
   `heathBrown_twelfth_moment_lvz` imply `ρ* ≤ (12 (1 - σ) / (4 σ - 1)) τ`. -/
theorem heathBrown_energy_large_sigma_and_zeta_subbound
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (hebasic : ZeroDensityEnergyBasicStatement)
    (hlve_basic : LargeValueEnergyBasicStatement)
    (hjut : JutilaLargeValuesStatement)
    (hhb_opt : HeathBrownOptimizedLvtStatement)
    (hzeta_exp : ZetaLargeValueFromExponentPairStatement) :
    (∀ σ : ℝ, 25 / 28 ≤ σ → σ < 1 →
      zeroDensityEnergyExponent σ ≤ ((12 / (4 * σ - 1) : ℝ) : EReal)) ∧
    (∀ σ τ ρ ρstar s : ℝ,
      InZetaLargeValueEnergyRegion σ τ ρ ρstar s →
      1 / 2 < σ → 2 ≤ τ → τ ≤ 4 * σ - 1 →
        ρstar ≤ 12 * (1 - σ) / (4 * σ - 1) * τ) := by
  constructor
  · intro σ hσ0 hσ1
    have hhb2 := (heathBrown_zero_density hzfl hbasic hjut hhb_opt hzeta_exp).2
      σ (by linarith) hσ1
    have hmax : max (3 / (10 * σ - 7)) (4 / (4 * σ - 1)) = 4 / (4 * σ - 1) := by
      apply max_eq_right
      rw [div_le_div_iff₀ (by linarith) (by linarith)]
      linarith
    rw [hmax] at hhb2
    have h3 := (hebasic.1 σ (by linarith) hσ1).2.2
    have hmul : (3 : EReal) * zeroDensityExponent σ ≤ ((12 / (4 * σ - 1) : ℝ) : EReal) := by
      induction hA : zeroDensityExponent σ using EReal.rec with
      | bot =>
        change ((3 : ℝ) : EReal) * ⊥ ≤ _
        rw [EReal.coe_mul_bot_of_pos (by norm_num)]
        exact bot_le
      | top =>
        rw [hA] at hhb2
        exact absurd (top_le_iff.mp hhb2) (EReal.coe_ne_top _)
      | coe a =>
        rw [hA] at hhb2
        have ha : a ≤ 4 / (4 * σ - 1) := EReal.coe_le_coe_iff.mp hhb2
        have h3a : 3 * a ≤ 3 * (4 / (4 * σ - 1)) := by linarith
        have hrw12 : 3 * (4 / (4 * σ - 1)) = 12 / (4 * σ - 1) := by ring
        change ((3 : ℝ) : EReal) * (a : EReal) ≤ ((12 / (4 * σ - 1) : ℝ) : EReal)
        rw [← EReal.coe_mul]
        exact EReal.coe_le_coe_iff.mpr (by linarith)
    exact h3.trans hmul
  · intro σ τ ρ ρstar s hmem hσ0 h2 hτ_hi
    have hσ1 : σ ≤ 1 := hmem.2.1
    have h3ρ : ρstar ≤ 3 * ρ :=
      (hlve_basic.2.2 σ τ ρ ρstar s hmem.toLargeValue).2.2
    have hρ_lvz := rho_le_zetaLargeValueExponent_of_mem hmem
    have h12 := heathBrown_twelfth_moment_lvz (τ := τ) hzeta_exp hσ0.le hσ1 (by linarith)
    have hρ_le : ρ ≤ 2 * τ - 12 * (σ - 1 / 2) :=
      EReal.coe_le_coe_iff.mp (hρ_lvz.trans h12)
    have hd : 0 < 4 * σ - 1 := by linarith
    rw [div_mul_eq_mul_div, le_div_iff₀ hd]
    -- `3 * (2 τ - 12 (σ - 1/2)) * (4 σ - 1) ≤ 12 (1 - σ) τ`:
    -- RHS - LHS = `(4σ - 1 - τ) * 6 * (4σ - 2)`! Wait: check at `τ = 4σ - 1`:
    -- `3 * (2(4σ - 1) - 12σ + 6) = 3 * (4 - 4σ) = 12(1 - σ)` IDENTICAL!!
    -- And `6 * (4σ - 1) - 12 * (1 - σ) = 36σ - 18 = 18 * (2σ - 1) > 0` for `σ > 1/2`!
    have hmul_le : ρstar * (4 * σ - 1) ≤ 3 * (2 * τ - 12 * (σ - 1 / 2)) * (4 * σ - 1) :=
      mul_le_mul_of_nonneg_right (by linarith) hd.le
    have hident :
        12 * (1 - σ) * τ - 3 * (2 * τ - 12 * (σ - 1 / 2)) * (4 * σ - 1) =
          18 * (2 * σ - 1) * (4 * σ - 1 - τ) := by
      ring
    have hnn : 0 ≤ 18 * (2 * σ - 1) * (4 * σ - 1 - τ) :=
      mul_nonneg (by linarith) (by linarith)
    linarith

end Expdb

end
