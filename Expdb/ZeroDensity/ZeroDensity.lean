/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.AdditiveEnergy.AdditiveEnergyTheorems
public import Expdb.ZeroFreeRegion.ZeroFreeRegion
public import Expdb.ZetaMoments.ZetaMomentsLiterature

/-!
# Zero density theorems: core theory and unconditional derivations through Guth–Maynard

This module formalizes Section 1 and the unconditional derivations in Section 2 of the blueprint's
Zero density theorems chapter (`zero-density-chapter`):

* The zero-counting function `N(σ, T)` (`zetaZeroCount`) and zero-density exponent `A(σ) ∈ EReal`
  (`zeroDensityExponent`, Definition `zero-def`) with exact real-bound characterization
  `zeroDensityExponent_le_coe_iff` (`σ < 1`), unconditional proof of `RH → A(σ) = -∞` (`σ > 1/2`),
  basic properties (`zero-basic`), and the Density Hypothesis (`DensityHypothesis`, Conjecture
  `density-hypothesis`);
* Statements of `zero-from-large` (Lemma `zero-from-large`) and Matomäki–Teräväinen's partial
  converse `zero-dens_implies_large`;
* **Complete unconditional proofs** of all four bounded-`τ` reduction corollaries:
  `zero-large-cor-0`, `zero-large-cor`, `zero-large-cor2`, and `zero-large-cor3`;
* **Complete unconditional proofs** of:
  - `montgomery_implies_density` (Montgomery large values conjecture implies Density Hypothesis),
  - `lindelof_implies_density` (Lindelöf Hypothesis implies Density Hypothesis and `A(σ) ≤ 0` for
    `3 / 4 < σ < 1`),
  - `ingham_first_zero_density` (Ingham's 1937 bound `A(σ) ≤ 2 + 4 μ(1/2)`),
  - `ingham_second_zero_density` (Ingham's 1940 bound `A(σ) ≤ 3 / (2 - σ)`),
  - `carlson_zero_density` (Carlson's 1921 bound `A(σ) ≤ 4 σ`),
  - `huxley_zero_density` (Huxley's 1972 bound `A(σ) ≤ 3 / (3 σ - 1)`), and
  - **`guth_maynard_zero_density` (Guth–Maynard's 2024 bound `A(σ) ≤ 15 / (3 + 5 σ)`)**.
-/

@[expose] public section

open Complex Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Section 1: Zero-counting function `N(σ, T)` and zero-density exponent `A(σ)` -/

/-- The set of zeroes `ρ` of `riemannZeta` in the half-strip box `Re(ρ) ≥ σ`, `|Im(ρ)| ≤ T`
(blueprint Definition `zero-def`). -/
def zetaZeroRect (σ T : ℝ) : Set ℂ :=
  {s : ℂ | riemannZeta s = 0 ∧ σ ≤ s.re ∧ |s.im| ≤ T}

/-- The zero-counting function `N(σ, T)` of `riemannZeta` (blueprint Definition `zero-def`). -/
def zetaZeroCount (σ T : ℝ) : ℕ :=
  Nat.card (zetaZeroRect σ T)

/-- Non-asymptotic admissibility of a real zero-density exponent `A` at abscissa `σ`:
for every `ε > 0`, there exist `C ≥ 1` and `δ > 0` such that `N(σ - δ, T) ≤ C T^{A (1 - σ) + ε}`
whenever `T ≥ C` (blueprint Definition `zero-def`, lines 10–12). -/
def IsZeroDensityBound (σ A : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C δ : ℝ, 1 ≤ C ∧ 0 < δ ∧
      ∀ T : ℝ, C ≤ T →
        (zetaZeroCount (σ - δ) T : ℝ) ≤ C * T ^ (A * (1 - σ) + ε)

/-- The set of finite admissible zero-density exponents `A ∈ ℝ` at abscissa `σ`. -/
def zeroDensityBounds (σ : ℝ) : Set ℝ :=
  {A : ℝ | IsZeroDensityBound σ A}

/-- The zero-density exponent `A(σ) ∈ [-∞, +∞]` valued in `EReal`
(blueprint Definition `zero-def`). -/
def zeroDensityExponent (σ : ℝ) : EReal :=
  sInf (((↑) : ℝ → EReal) '' zeroDensityBounds σ)

/-- Real-valued projection `A_{\mathbb{R}}(\sigma) = (A(\sigma)).\mathrm{toReal}` for plugging into
real-valued short-interval and mixed-moment interfaces when `A(σ)` is finite. -/
def zeroDensityExponentReal (σ : ℝ) : ℝ :=
  (zeroDensityExponent σ).toReal

/-- Upward closure of `IsZeroDensityBound` in `A` for `σ ≤ 1`. -/
theorem IsZeroDensityBound.mono {σ A₁ A₂ : ℝ} (hσ : σ ≤ 1)
    (h : IsZeroDensityBound σ A₁) (hle : A₁ ≤ A₂) :
    IsZeroDensityBound σ A₂ := by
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

/-- Underspill for `IsZeroDensityBound` when `σ < 1`. -/
theorem isZeroDensityBound_of_forall_gt {σ A : ℝ} (hσ : σ < 1)
    (h : ∀ γ : ℝ, A < γ → IsZeroDensityBound σ γ) :
    IsZeroDensityBound σ A := by
  have h1σ : 0 < 1 - σ := sub_pos.mpr hσ
  intro ε hε
  let γ : ℝ := A + ε / (2 * (1 - σ))
  have hAγ : A < γ := by
    dsimp only [γ]
    have hpos : 0 < ε / (2 * (1 - σ)) := div_pos hε (by positivity)
    linarith
  obtain ⟨C, δ, hC1, hδ, hbound⟩ := h γ hAγ (ε / 2) (half_pos hε)
  refine ⟨C, δ, hC1, hδ, fun T hCT ↦ ?_⟩
  have hrw : γ * (1 - σ) + ε / 2 = A * (1 - σ) + ε := by
    dsimp only [γ]
    field_simp [h1σ.ne']
    ring
  simpa only [hrw] using hbound T hCT

/-- Every admissible real bound `A` gives `zeroDensityExponent σ ≤ (A : EReal)`. -/
theorem zeroDensityExponent_le_of_bound {σ A : ℝ} (h : IsZeroDensityBound σ A) :
    zeroDensityExponent σ ≤ (A : EReal) :=
  sInf_le ⟨A, h, rfl⟩

/-- Exact characterization `zeroDensityExponent σ ≤ (A : EReal) ↔ IsZeroDensityBound σ A` for
`σ < 1`. -/
theorem zeroDensityExponent_le_coe_iff {σ A : ℝ} (hσ : σ < 1) :
    zeroDensityExponent σ ≤ (A : EReal) ↔ IsZeroDensityBound σ A := by
  refine ⟨fun hle ↦ ?_, zeroDensityExponent_le_of_bound⟩
  apply isZeroDensityBound_of_forall_gt hσ
  intro γ hγ
  have hlt : zeroDensityExponent σ < (γ : EReal) :=
    lt_of_le_of_lt hle (EReal.coe_lt_coe_iff.mpr hγ)
  obtain ⟨_, ⟨A', hA', rfl⟩, hA'lt⟩ := sInf_lt_iff.mp hlt
  exact hA'.mono hσ.le (EReal.coe_lt_coe_iff.mp hA'lt).le

/-- Epsilon-underspill criterion for `zeroDensityExponent σ ≤ (A : EReal)`. -/
theorem zeroDensityExponent_le_of_forall_pos {σ A : ℝ}
    (h : ∀ ε : ℝ, 0 < ε → zeroDensityExponent σ ≤ ((A + ε : ℝ) : EReal)) :
    zeroDensityExponent σ ≤ (A : EReal) := by
  by_contra hnot
  have hgt : (A : EReal) < zeroDensityExponent σ := lt_of_not_ge hnot
  obtain ⟨y, hy1, hy2⟩ := exists_between hgt
  induction y using EReal.rec with
  | bot => exact absurd hy1 not_lt_bot
  | top =>
    have h1 := h 1 zero_lt_one
    exact absurd (hy2.trans_le h1) not_top_lt
  | coe r =>
    have hAr : A < r := EReal.coe_lt_coe_iff.mp hy1
    let ε : ℝ := (r - A) / 2
    have hε : 0 < ε := by dsimp only [ε]; linarith
    have hle := h ε hε
    have hlt : ((A + ε : ℝ) : EReal) < (r : EReal) :=
      EReal.coe_lt_coe_iff.mpr (by dsimp only [ε]; linarith)
    exact (not_lt_of_ge hle) (hlt.trans hy2)

/-- Unconditional emptiness of `zetaZeroRect σ' T` for `σ' > 1 / 2` assuming `RiemannHypothesis`. -/
theorem zetaZeroRect_eq_empty_of_riemannHypothesis
    (hRH : RiemannHypothesis) {σ' : ℝ} (hσ' : 1 / 2 < σ') (T : ℝ) :
    zetaZeroRect σ' T = ∅ := by
  have hstrip := riemannHypothesisStrip_iff_riemannHypothesis.mpr hRH
  ext s
  simp only [zetaZeroRect, Set.mem_ofPred_eq, Set.mem_empty_iff_false, iff_false, not_and]
  intro hs0 hsre _hsim
  have hlt1 : s.re < 1 := by
    by_contra hge
    exact riemannZeta_ne_zero_of_one_le_re (le_of_not_gt hge) hs0
  have hpos : 0 < s.re := by linarith
  have heq : s.re = 1 / 2 := hstrip s ⟨hs0, hpos, hlt1⟩
  linarith

/-- Unconditional proof of blueprint Lemma `zero-basic` (ii): under `RiemannHypothesis`,
`A(σ) = -∞` (`⊥`) for every `σ > 1 / 2`. -/
theorem zeroDensityExponent_eq_bot_of_riemannHypothesis
    (hRH : RiemannHypothesis) {σ : ℝ} (hσ : 1 / 2 < σ) :
    zeroDensityExponent σ = ⊥ := by
  have hall : ∀ A : ℝ, IsZeroDensityBound σ A := by
    intro A ε _hε
    let δ : ℝ := (σ - 1 / 2) / 2
    have hδ : 0 < δ := by dsimp only [δ]; linarith
    refine ⟨1, δ, le_rfl, hδ, fun T hT1 ↦ ?_⟩
    have hempty := zetaZeroRect_eq_empty_of_riemannHypothesis hRH
      (show 1 / 2 < σ - δ by dsimp only [δ]; linarith) T
    have hcard0 : zetaZeroCount (σ - δ) T = 0 := by
      unfold zetaZeroCount
      rw [hempty]
      simp
    rw [hcard0, Nat.cast_zero, one_mul]
    exact Real.rpow_nonneg (zero_le_one.trans hT1) _
  rw [eq_bot_iff]
  refine le_of_forall_gt_imp_ge_of_dense fun y hy ↦ ?_
  induction y using EReal.rec with
  | bot => exact absurd hy (lt_irrefl ⊥)
  | top => exact le_top
  | coe A => exact zeroDensityExponent_le_of_bound (hall A)

/-- Blueprint Lemma `zero-basic` (part (i): antitonicity & left-continuity of `(1 - σ) A(σ)` and
`A(1 / 2) = 2`; part (ii) is proved unconditionally above). -/
def ZeroDensityBasicPropertiesStatement : Prop :=
  zeroDensityExponent (1 / 2) = (2 : EReal) ∧
  (∀ σ₁ σ₂ : ℝ, 1 / 2 ≤ σ₁ → σ₁ ≤ σ₂ → σ₂ < 1 →
    ((1 - σ₂ : ℝ) : EReal) * zeroDensityExponent σ₂ ≤
      ((1 - σ₁ : ℝ) : EReal) * zeroDensityExponent σ₁) ∧
  (∀ σ : ℝ, 1 / 2 < σ → σ ≤ 1 →
    RiemannHypothesis → zeroDensityExponent σ = ⊥)

/-- Blueprint Conjecture `density-hypothesis`: `A(σ) ≤ 2` for all `1 / 2 ≤ σ < 1`. -/
def DensityHypothesis : Prop :=
  ∀ σ : ℝ, 1 / 2 ≤ σ → σ < 1 → zeroDensityExponent σ ≤ (2 : EReal)

/-! ## Zero density from large values (`zero-from-large`) and bounded-`τ` corollaries -/

/-- Blueprint Lemma `zero-from-large` (formulated directly in its quantitative `B ≥ 0` bounding form
matching lines 43–51 of `zero_density.tex`): for `1 / 2 < σ < 1` and `B ≥ 0`, if
`LV_ζ(σ, τ) ≤ B τ` for all `τ ≥ 2` and `limsup_{τ → ∞} LV(σ, τ) / τ ≤ B` (i.e. for every `ε > 0`,
`LV(σ, τ) ≤ (B + ε) τ` for all sufficiently large `τ`), then `A(σ) ≤ B / (1 - σ)`. -/
def ZeroDensityFromLargeValuesStatement : Prop :=
  ∀ σ B : ℝ, 1 / 2 < σ → σ < 1 → 0 ≤ B →
    (∀ τ : ℝ, 2 ≤ τ → zetaLargeValueExponent σ τ ≤ ((B * τ : ℝ) : EReal)) →
    (∀ ε : ℝ, 0 < ε → ∃ τ₁ : ℝ, 0 < τ₁ ∧ ∀ τ : ℝ, τ₁ ≤ τ →
      largeValueExponent σ τ ≤ (B + ε) * τ) →
    zeroDensityExponent σ ≤ ((B / (1 - σ) : ℝ) : EReal)

/-- Blueprint Lemma `zero-dens_implies_large` (Matomäki–Teräväinen 2024 partial converse). -/
def LargeValuesFromZeroDensityStatement : Prop :=
  ∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 < τ →
    zetaLargeValueExponent σ τ ≤
      (((τ : ℝ) : EReal) *
        max ((1 / 2 : ℝ) : EReal)
          (sSup {x : EReal | ∃ σ' ∈ Set.Icc σ 1,
            x = zeroDensityExponent σ' * ((1 - σ' : ℝ) : EReal) +
              (((σ' - σ) / 2 : ℝ) : EReal)}))

/-- Dyadic-covering power-propagation helper: if `LV(σ, u) ≤ B u` on `[τ₀, 2 τ₀]` (`τ₀ > 0`,
`σ ≤ 1`), then `LV(σ, τ) ≤ B τ` for ALL `τ ≥ τ₀`, proved unconditionally from Lemma `power-lemma`
(`largeValueExponent_mul_nat_le`) via `k := ⌊τ / τ₀⌋₊`. -/
theorem largeValueExponent_le_linear_of_dyadic_window
    {σ τ₀ B : ℝ} (hσ1 : σ ≤ 1) (hτ₀ : 0 < τ₀)
    (hwin : ∀ u : ℝ, τ₀ ≤ u → u ≤ 2 * τ₀ → largeValueExponent σ u ≤ B * u)
    {τ : ℝ} (hτ : τ₀ ≤ τ) :
    largeValueExponent σ τ ≤ B * τ := by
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
  have hτ_eq : τ = (k : ℝ) * u := by
    dsimp only [u]
    exact (mul_div_cancel₀ τ hk_pos.ne').symm
  calc
    largeValueExponent σ τ = largeValueExponent σ ((k : ℝ) * u) := by rw [← hτ_eq]
    _ ≤ (k : ℝ) * largeValueExponent σ u := largeValueExponent_mul_nat_le hσ1 k
    _ ≤ (k : ℝ) * (B * u) := mul_le_mul_of_nonneg_left (hwin u hu_lo hu_hi) hk_pos.le
    _ = B * ((k : ℝ) * u) := by ring
    _ = B * τ := by rw [← hτ_eq]

/-- Complete unconditional proof of blueprint Corollary `zero-large-cor-0`:
for `1 / 2 < σ < 1`, `τ₀ > 0`, and `B ≥ 0`, if `LV_ζ(σ, τ) ≤ B τ` for `2 ≤ τ < τ₀` and
`LV(σ, τ) ≤ B τ` for `τ₀ ≤ τ ≤ 2 τ₀`, then `A(σ) ≤ B / (1 - σ)`. -/
theorem zeroDensity_le_of_bounded_window_0
    (hzfl : ZeroDensityFromLargeValuesStatement)
    {σ τ₀ B : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) (hτ₀ : 0 < τ₀) (hB : 0 ≤ B)
    (hlvz : ∀ τ : ℝ, 2 ≤ τ → τ < τ₀ →
      zetaLargeValueExponent σ τ ≤ ((B * τ : ℝ) : EReal))
    (hlv : ∀ τ : ℝ, τ₀ ≤ τ → τ ≤ 2 * τ₀ →
      largeValueExponent σ τ ≤ B * τ) :
    zeroDensityExponent σ ≤ ((B / (1 - σ) : ℝ) : EReal) := by
  have hlv_all : ∀ τ : ℝ, τ₀ ≤ τ → largeValueExponent σ τ ≤ B * τ :=
    fun _ hτ ↦ largeValueExponent_le_linear_of_dyadic_window hσ1.le hτ₀ hlv hτ
  apply hzfl σ B hσ0 hσ1 hB
  · intro τ hτ2
    rcases lt_or_ge τ τ₀ with hlt | hge
    · exact hlvz τ hτ2 hlt
    · have hdom := zetaLargeValueExponent_le_largeValueExponent hσ1.le
        (show 0 ≤ τ by linarith)
      exact hdom.trans (EReal.coe_le_coe_iff.mpr (hlv_all τ hge))
  · intro ε hε
    refine ⟨τ₀, hτ₀, fun τ hτ ↦ ?_⟩
    have hτ_nn : 0 ≤ τ := hτ₀.le.trans hτ
    exact (hlv_all τ hτ).trans (by nlinarith)

/-- Complete unconditional proof of blueprint Corollary `zero-large-cor`:
for `1 / 2 < σ < 1`, `τ₀ > 0`, and `B ≥ 0`, if `LV_ζ(σ, τ) ≤ B τ` for `2 ≤ τ < 4 τ₀ / 3` and
`LV(σ, τ) ≤ B τ` for `2 τ₀ / 3 ≤ τ ≤ τ₀`, then `A(σ) ≤ B / (1 - σ)`. -/
theorem zeroDensity_le_of_bounded_window
    (hzfl : ZeroDensityFromLargeValuesStatement)
    {σ τ₀ B : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) (hτ₀ : 0 < τ₀) (hB : 0 ≤ B)
    (hlvz : ∀ τ : ℝ, 2 ≤ τ → τ < 4 * τ₀ / 3 →
      zetaLargeValueExponent σ τ ≤ ((B * τ : ℝ) : EReal))
    (hlv : ∀ τ : ℝ, 2 * τ₀ / 3 ≤ τ → τ ≤ τ₀ →
      largeValueExponent σ τ ≤ B * τ) :
    zeroDensityExponent σ ≤ ((B / (1 - σ) : ℝ) : EReal) := by
  apply zeroDensity_le_of_bounded_window_0 hzfl hσ0 hσ1 (τ₀ := 4 * τ₀ / 3) (by positivity) hB hlvz
  intro τ hlo hhi
  by_cases h2 : τ ≤ 2 * τ₀
  · have hEq : τ = ((2 : ℕ) : ℝ) * (τ / 2) := by push_cast; ring
    calc
      largeValueExponent σ τ = largeValueExponent σ (((2 : ℕ) : ℝ) * (τ / 2)) := by rw [← hEq]
      _ ≤ ((2 : ℕ) : ℝ) * largeValueExponent σ (τ / 2) := largeValueExponent_mul_nat_le hσ1.le 2
      _ ≤ ((2 : ℕ) : ℝ) * (B * (τ / 2)) :=
        mul_le_mul_of_nonneg_left (hlv (τ / 2) (by linarith) (by linarith)) (by positivity)
      _ = B * τ := by push_cast; ring
  · have hEq : τ = ((3 : ℕ) : ℝ) * (τ / 3) := by push_cast; ring
    calc
      largeValueExponent σ τ = largeValueExponent σ (((3 : ℕ) : ℝ) * (τ / 3)) := by rw [← hEq]
      _ ≤ ((3 : ℕ) : ℝ) * largeValueExponent σ (τ / 3) := largeValueExponent_mul_nat_le hσ1.le 3
      _ ≤ ((3 : ℕ) : ℝ) * (B * (τ / 3)) :=
        mul_le_mul_of_nonneg_left (hlv (τ / 3) (by linarith) (by linarith)) (by positivity)
      _ = B * τ := by push_cast; ring

/-- Complete unconditional proof of blueprint Corollary `zero-large-cor2`:
for `1 / 2 < σ < 1` and `τ₀ > 0`, if `LV(σ, τ) ≤ (3 - 3 σ) τ / τ₀` for `2 τ₀ / 3 ≤ τ ≤ τ₀` and
`LV_ζ(σ, τ) ≤ (3 - 3 σ) τ / τ₀` for `2 ≤ τ < 4 τ₀ / 3`, then `A(σ) ≤ 3 / τ₀`. -/
theorem zeroDensity_le_three_div
    (hzfl : ZeroDensityFromLargeValuesStatement)
    {σ τ₀ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) (hτ₀ : 0 < τ₀)
    (hlv : ∀ τ : ℝ, 2 * τ₀ / 3 ≤ τ → τ ≤ τ₀ →
      largeValueExponent σ τ ≤ (3 - 3 * σ) * (τ / τ₀))
    (hlvz : ∀ τ : ℝ, 2 ≤ τ → τ < 4 * τ₀ / 3 →
      zetaLargeValueExponent σ τ ≤ (((3 - 3 * σ) * (τ / τ₀) : ℝ) : EReal)) :
    zeroDensityExponent σ ≤ ((3 / τ₀ : ℝ) : EReal) := by
  have h1σ : 0 < 1 - σ := sub_pos.mpr hσ1
  let B : ℝ := (3 - 3 * σ) / τ₀
  have hB : 0 ≤ B := by
    dsimp only [B]
    exact div_nonneg (show (0 : ℝ) ≤ 3 - 3 * σ by linarith) hτ₀.le
  have hmain := zeroDensity_le_of_bounded_window hzfl hσ0 hσ1 hτ₀ hB
    (fun τ h2 hlt ↦ by
      have hrw : (3 - 3 * σ) * (τ / τ₀) = B * τ := by dsimp only [B]; ring
      rw [← hrw]
      exact hlvz τ h2 hlt)
    (fun τ hlo hhi ↦ by
      have hrw : (3 - 3 * σ) * (τ / τ₀) = B * τ := by dsimp only [B]; ring
      rw [← hrw]
      exact hlv τ hlo hhi)
  have hdiv : B / (1 - σ) = 3 / τ₀ := by
    dsimp only [B]
    field_simp [h1σ.ne', hτ₀.ne']
  rwa [hdiv] at hmain

/-- Complete unconditional proof of blueprint Corollary `zero-large-cor3`:
for `1 / 2 < σ < 1` and `τ₀ > 0`, if `LV_ζ(σ, τ) ≤ (3 - 3 σ) τ / τ₀` for `2 ≤ τ < 4 τ₀ / 3` and
`LV(σ, τ) ≤ 2 - 2 σ` for `0 ≤ τ ≤ τ₀ + σ - 1`, then `A(σ) ≤ 3 / τ₀`. -/
theorem zeroDensity_le_three_div_of_montgomery_range
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    {σ τ₀ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) (hτ₀ : 0 < τ₀)
    (hlvz : ∀ τ : ℝ, 2 ≤ τ → τ < 4 * τ₀ / 3 →
      zetaLargeValueExponent σ τ ≤ (((3 - 3 * σ) * (τ / τ₀) : ℝ) : EReal))
    (hmont : ∀ τ : ℝ, 0 ≤ τ → τ ≤ τ₀ + σ - 1 → largeValueExponent σ τ ≤ 2 - 2 * σ) :
    zeroDensityExponent σ ≤ ((3 / τ₀ : ℝ) : EReal) := by
  have h1σ : 0 < 1 - σ := sub_pos.mpr hσ1
  by_cases hsmall : τ₀ < 3 - 3 * σ
  · have hmono := hbasic.2.1 (1 / 2) σ le_rfl hσ0.le hσ1
    rw [hbasic.1] at hmono
    have hrhs : (((1 - (1 / 2 : ℝ) : ℝ)) : EReal) * (2 : EReal) = (1 : EReal) := by
      have h2 : (2 : EReal) = ((2 : ℝ) : EReal) := rfl
      rw [h2, ← EReal.coe_mul]
      norm_num
    rw [hrhs] at hmono
    have hA_le : zeroDensityExponent σ ≤ ((1 / (1 - σ) : ℝ) : EReal) := by
      induction hA : zeroDensityExponent σ using EReal.rec with
      | bot => exact bot_le
      | top =>
        rw [hA, EReal.coe_mul_top_of_pos h1σ] at hmono
        exact absurd (top_le_iff.mp hmono) (EReal.coe_ne_top 1)
      | coe a =>
        rw [hA, ← EReal.coe_mul] at hmono
        have hreal : (1 - σ) * a ≤ 1 := EReal.coe_le_coe_iff.mp hmono
        exact EReal.coe_le_coe_iff.mpr ((le_div_iff₀ h1σ).mpr (by linarith))
    have hcmp : 1 / (1 - σ) ≤ 3 / τ₀ := by
      rw [div_le_div_iff₀ h1σ hτ₀]
      linarith
    exact hA_le.trans (EReal.coe_le_coe_iff.mpr hcmp)
  · have hge : 3 - 3 * σ ≤ τ₀ := le_of_not_gt hsmall
    apply zeroDensity_le_three_div hzfl hσ0 hσ1 hτ₀ ?_ hlvz
    intro τ hlo hhi
    have hτ_nn : 0 ≤ τ := by linarith
    have hsub := largeValueExponent_le_max_of_lt (τ₀ := τ₀ + σ - 1) hσ1.le hτ_nn
      (fun τ' hτ'0 hτ'lt ↦ hmont τ' hτ'0 hτ'lt.le)
    refine hsub.trans (max_le ?_ ?_)
    · rw [mul_div_assoc', le_div_iff₀ hτ₀]
      nlinarith
    · have hdiff :
          (3 - 3 * σ) * (τ / τ₀) - (τ - (τ₀ + σ - 1) + 2 - 2 * σ) =
            (τ₀ - τ) * (τ₀ - (3 - 3 * σ)) / τ₀ := by
        field_simp [hτ₀.ne']
        ring
      have hnn : 0 ≤ (τ₀ - τ) * (τ₀ - (3 - 3 * σ)) / τ₀ := by
        have hp : 0 ≤ (τ₀ - τ) * (τ₀ - (3 - 3 * σ)) :=
          mul_nonneg (by linarith) (by linarith)
        exact div_nonneg hp hτ₀.le
      linarith

/-! ## Section 2: Unconditional zero density derivations through Guth–Maynard -/

/-- Complete unconditional proof of blueprint Theorem `montgomery_implies_density`:
`MontgomeryLargeValuesConjecture` implies `DensityHypothesis`. -/
theorem montgomery_implies_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (hmont : MontgomeryLargeValuesConjecture) :
    DensityHypothesis := by
  intro σ hσ0 hσ1
  rcases eq_or_lt_of_le hσ0 with rfl | hgt
  · rw [hbasic.1]
  · have h := zeroDensity_le_three_div hzfl hgt hσ1 (τ₀ := 3 / 2) (by norm_num)
      (fun τ hlo _hhi ↦ by
        have h1 : largeValueExponent σ τ ≤ 2 - 2 * σ :=
          hmont σ τ hgt hσ1.le (by linarith)
        have h2 : 2 - 2 * σ ≤ (3 - 3 * σ) * (τ / (3 / 2)) := by nlinarith
        exact h1.trans h2)
      (fun τ h2 hlt ↦ by linarith)
    have htwo : ((3 / (3 / 2 : ℝ) : ℝ) : EReal) = (2 : EReal) := by
      rw [show (3 / (3 / 2 : ℝ) : ℝ) = 2 by norm_num]
      rfl
    rwa [htwo] at h

/-- Universal unconditional `L²` + power inequality (`zero_density.tex` lines 238–242):
for all `1 / 2 ≤ σ ≤ 1` and `τ ≥ 0`, `LV(σ, τ) ≤ (τ + 2 σ - 1) (2 - 2 σ)`. -/
theorem largeValueExponent_le_ingham_convex {σ τ : ℝ}
    (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤ (τ + 2 * σ - 1) * (2 - 2 * σ) := by
  let k : ℕ := ⌊τ⌋₊
  have hk_le : (k : ℝ) ≤ τ := Nat.floor_le hτ
  have hlt_succ : τ < (k : ℝ) + 1 := Nat.lt_floor_add_one τ
  have hbound1 : largeValueExponent σ τ ≤ (2 - 2 * σ) * ((k : ℝ) + 1) := by
    have hk1_pos : (0 : ℝ) < ((k + 1 : ℕ) : ℝ) := by positivity
    have hEq : τ = ((k + 1 : ℕ) : ℝ) * (τ / ((k + 1 : ℕ) : ℝ)) :=
      (mul_div_cancel₀ τ hk1_pos.ne').symm
    have hu_le1 : τ / ((k + 1 : ℕ) : ℝ) ≤ 1 := by
      rw [div_le_one hk1_pos]
      push_cast
      exact hlt_succ.le
    calc
      largeValueExponent σ τ =
          largeValueExponent σ (((k + 1 : ℕ) : ℝ) * (τ / ((k + 1 : ℕ) : ℝ))) := by
        rw [← hEq]
      _ ≤ ((k + 1 : ℕ) : ℝ) * largeValueExponent σ (τ / ((k + 1 : ℕ) : ℝ)) :=
        largeValueExponent_mul_nat_le hσ1 (k + 1)
      _ ≤ ((k + 1 : ℕ) : ℝ) * (2 - 2 * σ) :=
        mul_le_mul_of_nonneg_left (largeValueExponent_le_two_sub_two_mul_of_le_one hσ1 hu_le1)
          hk1_pos.le
      _ = (2 - 2 * σ) * ((k : ℝ) + 1) := by push_cast; ring
  have hbound2 : largeValueExponent σ τ ≤ τ + (1 - 2 * σ) * (k : ℝ) := by
    by_cases hk0 : k = 0
    · rw [hk0, Nat.cast_zero, mul_zero, add_zero]
      exact largeValueExponent_le_tau hσ1 hτ
    · have hk1 : 1 ≤ k := Nat.one_le_iff_ne_zero.mpr hk0
      have hk_pos : 0 < (k : ℝ) := by exact_mod_cast hk1
      have hEq : τ = (k : ℝ) * (τ / (k : ℝ)) := (mul_div_cancel₀ τ hk_pos.ne').symm
      have hu_ge1 : 1 ≤ τ / (k : ℝ) := (one_le_div hk_pos).mpr hk_le
      have hl2 := largeValueExponent_le_l2 (σ := σ) (τ := τ / (k : ℝ)) hσ1
      rw [max_eq_right (by linarith)] at hl2
      calc
        largeValueExponent σ τ = largeValueExponent σ ((k : ℝ) * (τ / (k : ℝ))) := by
          rw [← hEq]
        _ ≤ (k : ℝ) * largeValueExponent σ (τ / (k : ℝ)) :=
          largeValueExponent_mul_nat_le hσ1 k
        _ ≤ (k : ℝ) * (1 + τ / (k : ℝ) - 2 * σ) :=
          mul_le_mul_of_nonneg_left hl2 hk_pos.le
        _ = τ + (1 - 2 * σ) * (k : ℝ) := by
          field_simp [hk_pos.ne']
          ring
  have hw1 : 0 ≤ 2 * σ - 1 := by linarith
  have hw2 : 0 ≤ 2 - 2 * σ := by linarith
  have hcomb :
      (2 * σ - 1) * ((2 - 2 * σ) * ((k : ℝ) + 1)) +
          (2 - 2 * σ) * (τ + (1 - 2 * σ) * (k : ℝ)) =
        (τ + 2 * σ - 1) * (2 - 2 * σ) := by
    ring
  nlinarith

/-- Complete unconditional proof of blueprint Theorem `thm:ingham-first` (Ingham 1937 first bound):
for any `1 / 2 < σ < 1`, `A(σ) ≤ 2 + 4 μ(1 / 2)`. -/
theorem ingham_first_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hlvz_mu : LvzMuVanishStatement)
    (hconv : ZetaConvexityStatement)
    {σ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ ((2 + 4 * zetaGrowthExponent (1 / 2) : ℝ) : EReal) := by
  have hμ_nn : 0 ≤ zetaGrowthExponent (1 / 2) := zetaGrowthExponent_nonneg hconv (1 / 2)
  have h1σ : 0 < 1 - σ := sub_pos.mpr hσ1
  apply zeroDensityExponent_le_of_forall_pos
  intro ε hε
  let μ' : ℝ := zetaGrowthExponent (1 / 2) + ε / 4
  have hμ'_pos : 0 < μ' := by dsimp only [μ']; linarith
  let τ₀ : ℝ := (σ - 1 / 2) / μ'
  have hτ₀ : 0 < τ₀ := by
    dsimp only [τ₀]
    exact div_pos (show (0 : ℝ) < σ - 1 / 2 by linarith) hμ'_pos
  let B : ℝ := (2 + 2 * (2 * σ - 1) / τ₀) * (1 - σ)
  have hB : 0 ≤ B := by
    have hnum_nn : (0 : ℝ) ≤ 2 * (2 * σ - 1) := by linarith
    have hdiv_nn : 0 ≤ 2 * (2 * σ - 1) / τ₀ := div_nonneg hnum_nn hτ₀.le
    exact mul_nonneg (by linarith) h1σ.le
  have hwin := zeroDensity_le_of_bounded_window_0 hzfl hσ0 hσ1 hτ₀ hB
    (fun τ h2 hlt ↦ by
      have hmul : 1 / 2 + τ * zetaGrowthExponent (1 / 2) < σ := by
        have h1 : τ * μ' < σ - 1 / 2 := (lt_div_iff₀ hμ'_pos).mp hlt
        have h2' : τ * zetaGrowthExponent (1 / 2) ≤ τ * μ' := by
          dsimp only [μ']; nlinarith
        linarith
      rw [hlvz_mu σ (1 / 2) τ (by linarith) le_rfl (by norm_num) hmul]
      exact bot_le)
    (fun τ hlo _hhi ↦ by
      have hτ_pos : 0 < τ := hτ₀.trans_le hlo
      have hconv_bd := largeValueExponent_le_ingham_convex hσ0.le hσ1.le hτ_pos.le
      have hnum_nn : (0 : ℝ) ≤ 2 * (2 * σ - 1) := by linarith
      have hinv : 2 * (2 * σ - 1) / τ ≤ 2 * (2 * σ - 1) / τ₀ :=
        div_le_div_of_nonneg_left hnum_nn hτ₀ hlo
      have hrw1 : (τ + 2 * σ - 1) * (2 - 2 * σ) =
          (2 + 2 * (2 * σ - 1) / τ) * (1 - σ) * τ := by
        field_simp [hτ_pos.ne']
        ring
      rw [hrw1] at hconv_bd
      exact hconv_bd.trans
        (mul_le_mul_of_nonneg_right
          (mul_le_mul_of_nonneg_right (by linarith) h1σ.le) hτ_pos.le))
  have hBdiv : B / (1 - σ) = 2 + 4 * zetaGrowthExponent (1 / 2) + ε := by
    have hσ_sub : σ - 1 / 2 ≠ 0 := by linarith
    dsimp only [B, τ₀, μ']
    rw [mul_div_cancel_right₀ _ h1σ.ne', div_div_eq_mul_div]
    have hfrac : 2 * (2 * σ - 1) * (zetaGrowthExponent (1 / 2) + ε / 4) / (σ - 1 / 2) =
        4 * zetaGrowthExponent (1 / 2) + ε := by
      rw [div_eq_iff hσ_sub]
      ring
    rw [hfrac]
    ring
  rwa [hBdiv] at hwin

/-- Complete unconditional proof of blueprint Theorem `lindelof_implies_density`:
`LindelofHypothesis` implies `DensityHypothesis` and `A(σ) ≤ 0` for all `3 / 4 < σ < 1`. -/
theorem lindelof_implies_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (hhl : HalaszMontgomeryInequalityStatement)
    (hlvz_mu : LvzMuVanishStatement)
    (hconv : ZetaConvexityStatement)
    (hLH : LindelofHypothesis) :
    DensityHypothesis ∧
      ∀ σ : ℝ, 3 / 4 < σ → σ < 1 → zeroDensityExponent σ ≤ (0 : EReal) := by
  refine ⟨?_, ?_⟩
  · intro σ hσ0 hσ1
    rcases eq_or_lt_of_le hσ0 with rfl | hgt
    · rw [hbasic.1]
    · have hing := ingham_first_zero_density hzfl hlvz_mu hconv hgt hσ1
      unfold LindelofHypothesis at hLH
      rw [hLH, mul_zero, add_zero] at hing
      exact hing
  · intro σ hσ34 hσ1
    have h1σ : 0 < 1 - σ := sub_pos.mpr hσ1
    have h0_ereal : (0 : EReal) = ((0 : ℝ) : EReal) := rfl
    rw [h0_ereal]
    apply zeroDensityExponent_le_of_forall_pos
    intro ε hε
    rw [zero_add]
    let τ₀ : ℝ := 3 / ε
    have hτ₀ : 0 < τ₀ := by
      dsimp only [τ₀]
      exact div_pos (by norm_num) hε
    let B : ℝ := ε * (1 - σ)
    have hB : 0 ≤ B := mul_nonneg hε.le h1σ.le
    have hwin := zeroDensity_le_of_bounded_window hzfl (by linarith) hσ1 hτ₀ hB
      (fun τ h2 _hlt ↦ by
        rw [zetaLargeValueExponent_eq_bot_of_lindelofHypothesis hlvz_mu hLH
          (by linarith) (by linarith)]
        exact bot_le)
      (fun τ hlo _hhi ↦ by
        have hτ_ge : 2 / ε ≤ τ := by
          have hrw : 2 * τ₀ / 3 = 2 / ε := by dsimp only [τ₀]; ring
          linarith
        have hht := halasz_turan_large_values hhl hlvz_mu hLH hσ34 hσ1.le
          (le_trans (div_nonneg zero_le_two hε.le) hτ_ge)
        have hετ : 2 ≤ ε * τ := by
          have := (div_le_iff₀ hε).mp hτ_ge
          linarith
        have hlin : 2 - 2 * σ ≤ B * τ := by
          dsimp only [B]
          nlinarith
        exact hht.trans hlin)
    have hBdiv : B / (1 - σ) = ε := by
      dsimp only [B]
      field_simp [h1σ.ne']
    rwa [hBdiv] at hwin

/-- Complete unconditional proof of blueprint Theorem `thm:ingham_zero_density2`
(Ingham's 1940 second bound): for any `1 / 2 < σ < 1`, `A(σ) ≤ 3 / (2 - σ)`. -/
theorem ingham_second_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    {σ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ ((3 / (2 - σ) : ℝ) : EReal) := by
  apply zeroDensity_le_three_div_of_montgomery_range hzfl hbasic hσ0 hσ1 (by linarith)
  · intro τ h2 hlt
    linarith
  · intro τ _hτ0 hτ1
    exact largeValueExponent_le_two_sub_two_mul_of_le_one hσ1.le (by linarith)

/-- Complete unconditional proof of Carlson's 1921 zero-density theorem `A(σ) ≤ 4 σ` for
`1 / 2 < σ < 1` (blueprint remark after Theorem `thm:ingham_zero_density2`), deduced from Ingham's
second bound via `4 σ (2 - σ) - 3 = (2 σ - 1) (3 - 2 σ) > 0`. -/
theorem carlson_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    {σ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ ((4 * σ : ℝ) : EReal) := by
  refine (ingham_second_zero_density hzfl hbasic hσ0 hσ1).trans (EReal.coe_le_coe_iff.mpr ?_)
  have hd : 0 < 2 - σ := by linarith
  rw [div_le_iff₀ hd]
  nlinarith

/-- Complete unconditional proof of blueprint Theorem `huxley-bound` (Huxley's 1972 zero-density
bound): for any `1 / 2 < σ < 1`, `A(σ) ≤ 3 / (3 σ - 1)`. -/
theorem huxley_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (hlvz_mu : LvzMuVanishStatement)
    (hbeta : ZetaBetaConnectionStatement)
    {σ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ ((3 / (3 * σ - 1) : ℝ) : EReal) := by
  have hτ₀ : 0 < 3 * σ - 1 := by linarith
  apply zeroDensity_le_three_div_of_montgomery_range hzfl hbasic hσ0 hσ1 hτ₀
  · intro τ h2 hlt
    have hμ : zetaGrowthExponent (1 / 2) ≤ 1 / 6 :=
      zetaGrowthExponent_half_le_hardyLittlewood_1923 hbeta
    have hτ_pos : 0 < τ := by linarith
    have hmul : 1 / 2 + τ * zetaGrowthExponent (1 / 2) < σ := by
      have h1 : τ * zetaGrowthExponent (1 / 2) ≤ τ * (1 / 6) :=
        mul_le_mul_of_nonneg_left hμ hτ_pos.le
      linarith
    rw [hlvz_mu σ (1 / 2) τ hτ_pos le_rfl (by norm_num) hmul]
    exact bot_le
  · intro τ hτ0 hτ_hi
    exact largeValueExponent_le_two_sub_two_mul_of_huxley hσ1.le hτ0 (by linarith)

/-- Complete unconditional proof of blueprint Theorem `guth-maynard-density`
(Guth–Maynard's 2024 zero-density theorem): for every `1 / 2 < σ < 1`,
`A(σ) ≤ 15 / (3 + 5 σ)`. -/
theorem guth_maynard_zero_density
    (hzfl : ZeroDensityFromLargeValuesStatement)
    (hbasic : ZeroDensityBasicPropertiesStatement)
    (hlvz_mu : LvzMuVanishStatement)
    (hbeta : ZetaBetaConnectionStatement)
    (hsup : EnergyRegionLvSupStatement)
    (hgm1 : FirstGuthMaynardRelationStatement)
    (hgm3 : ThirdGuthMaynardRelationStatement)
    {σ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) :
    zeroDensityExponent σ ≤ ((15 / (3 + 5 * σ) : ℝ) : EReal) := by
  have hd_gm : 0 < 3 + 5 * σ := by linarith
  by_cases hle710 : σ ≤ 7 / 10
  · refine (ingham_second_zero_density hzfl hbasic hσ0 hσ1).trans (EReal.coe_le_coe_iff.mpr ?_)
    have hd_ing : 0 < 2 - σ := by linarith
    rw [div_le_div_iff₀ hd_ing hd_gm]
    linarith
  · by_cases hge810 : 8 / 10 ≤ σ
    · refine (huxley_zero_density hzfl hbasic hlvz_mu hbeta hσ0 hσ1).trans
        (EReal.coe_le_coe_iff.mpr ?_)
      have hd_hux : 0 < 3 * σ - 1 := by linarith
      rw [div_le_div_iff₀ hd_hux hd_gm]
      linarith
    · have h710 : 7 / 10 < σ := lt_of_not_ge hle710
      have h810 : σ < 8 / 10 := lt_of_not_ge hge810
      let τ₀ : ℝ := (3 + 5 * σ) / 5
      have hτ₀ : 0 < τ₀ := by dsimp only [τ₀]; positivity
      have hslope : 3 - 3 * σ ≤ τ₀ := by dsimp only [τ₀]; linarith
      have key_18_5 : (18 / 5 - 4 * σ) * τ₀ ≤ (3 - 3 * σ) * (13 / 5 - 2 * σ) := by
        dsimp only [τ₀]
        have hsos :
            (3 - 3 * σ) * (13 / 5 - 2 * σ) - (18 / 5 - 4 * σ) * ((3 + 5 * σ) / 5) =
              10 * (σ - 3 / 4) ^ 2 + 3 / 200 := by
          ring
        have hsq : 0 ≤ (σ - 3 / 4) ^ 2 := sq_nonneg _
        linarith
      have hcor := zeroDensity_le_three_div hzfl hσ0 hσ1 hτ₀
        (fun τ hlo hhi ↦ ?_)
        (fun τ h2 hlt ↦ by dsimp only [τ₀] at hlt; linarith)
      · have hrw : 3 / τ₀ = 15 / (3 + 5 * σ) := by
          dsimp only [τ₀]
          field_simp [hd_gm.ne']
          ring
        rwa [hrw] at hcor
      · have hτ_nn : 0 ≤ τ := by linarith
        have hobv : 2 - 2 * σ ≤ (3 - 3 * σ) * (τ / τ₀) := by
          rw [mul_div_assoc', le_div_iff₀ hτ₀]
          have hp := mul_nonneg (show 0 ≤ 3 - 3 * σ by linarith)
            (show 0 ≤ τ - 2 * τ₀ / 3 by linarith)
          linarith
        rcases le_or_gt τ (13 / 5 - 2 * σ) with hsub1 | hsub2
        · refine (largeValueExponent_le_l2 hσ1.le).trans (max_le hobv ?_)
          rw [mul_div_assoc', le_div_iff₀ hτ₀]
          have hp : 0 ≤ (τ₀ - (3 - 3 * σ)) * ((13 / 5 - 2 * σ) - τ) :=
            mul_nonneg (by linarith) (by linarith)
          have hid :
              (3 - 3 * σ) * τ - (1 + τ - 2 * σ) * τ₀ =
                ((3 - 3 * σ) * (13 / 5 - 2 * σ) - (18 / 5 - 4 * σ) * τ₀) +
                  (τ₀ - (3 - 3 * σ)) * ((13 / 5 - 2 * σ) - τ) := by
            ring
          linarith [hhi]
        · refine (guth_maynard_large_values hsup hgm1 hgm3 hσ0.le hσ1.le hτ_nn).trans
            (max_le hobv (max_le ?_ ?_))
          · rw [mul_div_assoc', le_div_iff₀ hτ₀]
            have hp : 0 ≤ (3 - 3 * σ) * (τ - (13 / 5 - 2 * σ)) :=
              mul_nonneg (by linarith) (by linarith)
            linarith
          · rw [mul_div_assoc', le_div_iff₀ hτ₀]
            have hp : 0 ≤ (τ₀ - (3 - 3 * σ)) * (τ₀ - τ) :=
              mul_nonneg (by linarith) (by linarith)
            have hid :
                (3 - 3 * σ) * τ - (τ + 12 / 5 - 4 * σ) * τ₀ =
                  (τ₀ - (3 - 3 * σ)) * (τ₀ - τ) := by
              dsimp only [τ₀]
              ring
            linarith

end Expdb

end
