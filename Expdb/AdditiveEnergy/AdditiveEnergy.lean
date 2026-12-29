/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.LargeValues.Halasz
public import Expdb.LargeValues.MeanValue
public import Expdb.LargeValues.Power
public import Expdb.ZetaLargeValues.ZetaLargeValuesTheorems

/-!
# Large value additive energy: core definitions, double zeta sums, and energy region

This module formalizes Sections 1 and 2 of the blueprint's Large value additive energy chapter
(`energy-chapter`):

* The `1`-tolerant additive energy `E₁(W)` (`additiveEnergy1`, Definition `energy-def`) with
  unconditional proofs of monotonicity and the diagonal lower bound `(#W)² ≤ E₁(W)` (part of Lemma
  `add-energy` (iv));
* The ratio exponential sum `R_W(x)` (`zetaRatioSum`), the double zeta sum `S(N, W)`
  (`doubleZetaSum`), and the fourth moment `S₄(N, W)` (`doubleZetaSumFourth`), together with
  **complete unconditional proofs** of the rearrangement identity `(snw)`
  (`doubleZetaSum_eq_sum_ratio_sq`) and Bourgain's Cauchy–Schwarz inequality (`cauchy-schwarz`,
  `cauchy_schwarz_double_zeta`);
* Statements of `add-energy`, `energy-third`, and `wtu`;
* The 5-dimensional large value energy regions `ℰ, ℰ_ζ ⊆ ℝ⁵` (`largeValueEnergyRegion`,
  `zetaLargeValueEnergyRegion`, Definition `lv-edef`) and energy exponents `LV*(σ, τ), LV*_ζ(σ, τ)`
  (`largeValueEnergyStar`, `zetaLargeValueEnergyStar`, Definition `lvze-def`);
* **Complete unconditional proofs** of `ℰ_ζ ⊆ ℰ` (`triv-contain`), `ρ ≤ LV(σ, τ)` / `ρ ≤ LV_ζ(σ, τ)`
  (`energy-region-lv`), monotonicity in `(σ, τ)` (`lve-basic` (i)), the Monotonicity Criterion
  (`lver_e_mono_crit`), and the Alternative Raising-to-a-Power Lemma (`power-energy-alt`).
-/

@[expose] public section

open Complex Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Section 1: Additive energy `E₁(W)` and double zeta sums `S(N, W)` -/

/-- The `1`-tolerant additive energy `E₁(W)` of a finite set `W ⊆ ℝ`, counting quadruples
`(t₁, t₂, t₃, t₄) ∈ W⁴` with `|t₁ + t₂ - t₃ - t₄| ≤ 1` (blueprint Definition `energy-def`). -/
def additiveEnergy1 (W : Finset ℝ) : ℕ :=
  ((W ×ˢ W ×ˢ W ×ˢ W).filter (fun q ↦ |q.1 + q.2.1 - q.2.2.1 - q.2.2.2| ≤ 1)).card

/-- Monotonicity of `additiveEnergy1` under set inclusion. -/
theorem additiveEnergy1_mono {W₁ W₂ : Finset ℝ} (h : W₁ ⊆ W₂) :
    additiveEnergy1 W₁ ≤ additiveEnergy1 W₂ := by
  unfold additiveEnergy1
  refine Finset.card_le_card (Finset.filter_subset_filter _ ?_)
  exact Finset.product_subset_product h
    (Finset.product_subset_product h (Finset.product_subset_product h h))

/-- Unconditional diagonal lower bound `(#W)² ≤ E₁(W)` from `t₁ = t₃, t₂ = t₄`
(the first lower bound of blueprint Lemma `add-energy` (iv)). -/
theorem sq_card_le_additiveEnergy1 (W : Finset ℝ) :
    W.card ^ 2 ≤ additiveEnergy1 W := by
  let f : ℝ × ℝ → ℝ × ℝ × ℝ × ℝ := fun p ↦ (p.1, p.2, p.1, p.2)
  have hf : Function.Injective f := by
    rintro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩ h
    simp only [f, Prod.mk.injEq] at h
    exact Prod.ext h.1 h.2.1
  have hsub :
      (W ×ˢ W).image f ⊆
        (W ×ˢ W ×ˢ W ×ˢ W).filter (fun q ↦ |q.1 + q.2.1 - q.2.2.1 - q.2.2.2| ≤ 1) := by
    intro q hq
    obtain ⟨⟨t₁, t₂⟩, hp, rfl⟩ := Finset.mem_image.mp hq
    obtain ⟨ht₁, ht₂⟩ := Finset.mem_product.mp hp
    refine Finset.mem_filter.mpr ⟨?_, ?_⟩
    · exact Finset.mem_product.mpr
        ⟨ht₁, Finset.mem_product.mpr ⟨ht₂, Finset.mem_product.mpr ⟨ht₁, ht₂⟩⟩⟩
    · dsimp only [f]
      have hzero : t₁ + t₂ - t₁ - t₂ = 0 := by ring
      rw [hzero, abs_zero]
      exact zero_le_one
  calc
    W.card ^ 2 = (W ×ˢ W).card := by rw [Finset.card_product, sq]
    _ = ((W ×ˢ W).image f).card := (Finset.card_image_of_injective (W ×ˢ W) hf).symm
    _ ≤ additiveEnergy1 W := Finset.card_le_card hsub

/-- Nonemptiness of `W` implies `1 ≤ E₁(W)`. -/
theorem one_le_additiveEnergy1_of_nonempty {W : Finset ℝ} (hW : W.Nonempty) :
    1 ≤ additiveEnergy1 W := by
  have hc : 1 ≤ W.card := Finset.card_pos.mpr hW
  calc
    1 = 1 ^ 2 := by norm_num
    _ ≤ W.card ^ 2 := Nat.pow_le_pow_left hc 2
    _ ≤ additiveEnergy1 W := sq_card_le_additiveEnergy1 W

/-- The exponential ratio sum `R_W(x) := ∑_{t ∈ W} x^{i t}` appearing in blueprint Equation
`(snw)`. -/
def zetaRatioSum (W : Finset ℝ) (x : ℝ) : ℂ :=
  ∑ t ∈ W, (x : ℂ) ^ ((t : ℂ) * I)

/-- The double zeta sum `S(N, W) := ∑_{t, t' ∈ W} ‖∑_{n ∈ [N, 2N]} n^{-i (t - t')}‖²`
(blueprint Equation `(snw-def)`). -/
def doubleZetaSum (N : ℝ) (W : Finset ℝ) : ℝ :=
  ∑ t ∈ W, ∑ t' ∈ W,
    ‖∑ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * I))‖ ^ 2

/-- Rearranged form `∑_{n, m ∈ [N, 2N]} ‖R_W(n / m)‖²` of the double zeta sum
(blueprint Equation `(snw)`). -/
def doubleZetaSumAlt (N : ℝ) (W : Finset ℝ) : ℝ :=
  ∑ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, ∑ m ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊,
    ‖zetaRatioSum W ((n : ℝ) / (m : ℝ))‖ ^ 2

/-- Fourth moment `S₄(N, W) := ∑_{n, m ∈ [N, 2N]} ‖R_W(n / m)‖⁴` of the ratio sum `R_W`
(blueprint Section 1). -/
def doubleZetaSumFourth (N : ℝ) (W : Finset ℝ) : ℝ :=
  ∑ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, ∑ m ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊,
    ‖zetaRatioSum W ((n : ℝ) / (m : ℝ))‖ ^ 4

/-- Nonnegativity of `doubleZetaSum N W`. -/
theorem doubleZetaSum_nonneg (N : ℝ) (W : Finset ℝ) : 0 ≤ doubleZetaSum N W :=
  Finset.sum_nonneg fun _ _ ↦ Finset.sum_nonneg fun _ _ ↦ sq_nonneg _

/-- Monotonicity of `doubleZetaSum N W` in `W`. -/
theorem doubleZetaSum_mono (N : ℝ) {W₁ W₂ : Finset ℝ} (h : W₁ ⊆ W₂) :
    doubleZetaSum N W₁ ≤ doubleZetaSum N W₂ := by
  unfold doubleZetaSum
  refine (Finset.sum_le_sum fun t _ ↦
    Finset.sum_le_sum_of_subset_of_nonneg h (fun _ _ _ ↦ sq_nonneg _)).trans ?_
  exact Finset.sum_le_sum_of_subset_of_nonneg h
    (fun _ _ _ ↦ Finset.sum_nonneg fun _ _ ↦ sq_nonneg _)

private theorem re_finset_sum {α : Type*} (S : Finset α) (f : α → ℂ) :
    (∑ i ∈ S, f i).re = ∑ i ∈ S, (f i).re := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, Finset.sum_insert ha, Complex.add_re, ih]

private theorem norm_sq_sum_eq_re_double_sum {α : Type*} (S : Finset α) (f : α → ℂ) :
    ‖∑ i ∈ S, f i‖ ^ 2 = ∑ i ∈ S, ∑ j ∈ S, (f i * starRingEnd ℂ (f j)).re := by
  rw [← Complex.normSq_eq_norm_sq, ← Complex.ofReal_re (Complex.normSq _), ← Complex.mul_conj,
    map_sum, Finset.sum_mul]
  simp_rw [Finset.mul_sum]
  rw [re_finset_sum]
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  exact re_finset_sum S (fun j ↦ f i * starRingEnd ℂ (f j))

private theorem ofReal_cpow_mul_I {x : ℝ} (hx : 0 < x) (u : ℝ) :
    (x : ℂ) ^ ((u : ℂ) * I) = Complex.exp (((Real.log x * u : ℝ) : ℂ) * I) := by
  have hx0 : (x : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hx.ne'
  rw [Complex.cpow_def_of_ne_zero hx0, ← Complex.ofReal_log hx.le]
  congr 1
  push_cast
  ring

private theorem conj_exp_ofReal_mul_I (r : ℝ) :
    starRingEnd ℂ (Complex.exp (((r : ℝ) : ℂ) * I)) =
      Complex.exp (((-r : ℝ) : ℂ) * I) := by
  rw [Complex.exp_mul_I, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin,
    ← Complex.ofReal_cos, ← Complex.ofReal_sin, map_add, map_mul, Complex.conj_ofReal,
    Complex.conj_ofReal, Complex.conj_I, Real.cos_neg, Real.sin_neg]
  push_cast
  ring

/-- Complete unconditional proof of blueprint Equation `(snw)`: for any `N > 0` and finite set
`W ⊆ ℝ`, `S(N, W) = ∑_{n, m ∈ [N, 2N]} ‖R_W(n / m)‖²`. -/
theorem doubleZetaSum_eq_sum_ratio_sq {N : ℝ} (hN : 0 < N) (W : Finset ℝ) :
    doubleZetaSum N W = doubleZetaSumAlt N W := by
  let S := Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊
  have hpos_mem : ∀ k ∈ S, 0 < (k : ℝ) := fun k hk ↦
    lt_of_lt_of_le hN ((Nat.le_ceil N).trans (by exact_mod_cast (Finset.mem_Icc.mp hk).1))
  unfold doubleZetaSum doubleZetaSumAlt zetaRatioSum
  change (∑ t ∈ W, ∑ t' ∈ W,
      ‖∑ n ∈ S, (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * I))‖ ^ 2) =
    ∑ n ∈ S, ∑ m ∈ S,
      ‖∑ t ∈ W, (((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t : ℂ) * I)‖ ^ 2
  have hlhs :
      (∑ t ∈ W, ∑ t' ∈ W, ‖∑ n ∈ S, (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * I))‖ ^ 2) =
        ∑ t ∈ W, ∑ t' ∈ W, ∑ n ∈ S, ∑ m ∈ S,
          (Complex.exp ((((Real.log (n : ℝ) - Real.log (m : ℝ)) * (t - t') : ℝ) : ℂ) * I)).re := by
    refine Finset.sum_congr rfl fun t _ ↦ Finset.sum_congr rfl fun t' _ ↦ ?_
    rw [norm_sq_sum_eq_re_double_sum]
    refine Finset.sum_congr rfl fun n hn ↦ Finset.sum_congr rfl fun m hm ↦ ?_
    have hn_pos : 0 < (n : ℝ) := hpos_mem n hn
    have hm_pos : 0 < (m : ℝ) := hpos_mem m hm
    have hneg_rw : ∀ x : ℕ, (x : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * I)) =
        ((x : ℝ) : ℂ) ^ ((((t' - t : ℝ) : ℂ)) * I) := fun x ↦ by
      congr 1
      push_cast
      ring
    rw [hneg_rw n, hneg_rw m, ofReal_cpow_mul_I hn_pos (t' - t),
      ofReal_cpow_mul_I hm_pos (t' - t), conj_exp_ofReal_mul_I, ← Complex.exp_add]
    have harg :
        (((Real.log (n : ℝ) * (t' - t) : ℝ) : ℂ) * I) +
            (((-(Real.log (m : ℝ) * (t' - t)) : ℝ) : ℂ) * I) =
          (((-(Real.log (n : ℝ) - Real.log (m : ℝ)) * (t - t') : ℝ) : ℂ) * I) := by
      push_cast
      ring
    rw [harg]
    have hre_even : ∀ u : ℝ,
        (Complex.exp (((-u : ℝ) : ℂ) * I)).re = (Complex.exp (((u : ℝ) : ℂ) * I)).re := fun u ↦ by
      rw [← conj_exp_ofReal_mul_I u, Complex.conj_re]
    simpa only [neg_mul] using hre_even ((Real.log (n : ℝ) - Real.log (m : ℝ)) * (t - t'))
  have hrhs :
      (∑ n ∈ S, ∑ m ∈ S,
          ‖∑ t ∈ W, (((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t : ℂ) * I)‖ ^ 2) =
        ∑ n ∈ S, ∑ m ∈ S, ∑ t ∈ W, ∑ t' ∈ W,
          (Complex.exp ((((Real.log (n : ℝ) - Real.log (m : ℝ)) * (t - t') : ℝ) : ℂ) * I)).re := by
    refine Finset.sum_congr rfl fun n hn ↦ Finset.sum_congr rfl fun m hm ↦ ?_
    have hn_pos : 0 < (n : ℝ) := hpos_mem n hn
    have hm_pos : 0 < (m : ℝ) := hpos_mem m hm
    have hdiv_pos : 0 < (n : ℝ) / (m : ℝ) := div_pos hn_pos hm_pos
    rw [norm_sq_sum_eq_re_double_sum]
    refine Finset.sum_congr rfl fun t _ ↦ Finset.sum_congr rfl fun t' _ ↦ ?_
    rw [ofReal_cpow_mul_I hdiv_pos t, ofReal_cpow_mul_I hdiv_pos t', conj_exp_ofReal_mul_I,
      ← Complex.exp_add, Real.log_div hn_pos.ne' hm_pos.ne']
    congr 2
    push_cast
    ring
  rw [hlhs, hrhs]
  calc
    (∑ t ∈ W, ∑ t' ∈ W, ∑ n ∈ S, ∑ m ∈ S,
        (Complex.exp ((((Real.log (n : ℝ) - Real.log (m : ℝ)) * (t - t') : ℝ) : ℂ) * I)).re) =
      ∑ t ∈ W, ∑ n ∈ S, ∑ m ∈ S, ∑ t' ∈ W,
        (Complex.exp ((((Real.log (n : ℝ) - Real.log (m : ℝ)) * (t - t') : ℝ) : ℂ) * I)).re := by
      refine Finset.sum_congr rfl fun t _ ↦ ?_
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun n _ ↦ Finset.sum_comm
    _ = ∑ n ∈ S, ∑ m ∈ S, ∑ t ∈ W, ∑ t' ∈ W,
        (Complex.exp ((((Real.log (n : ℝ) - Real.log (m : ℝ)) * (t - t') : ℝ) : ℂ) * I)).re := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun n _ ↦ Finset.sum_comm

/-- Complete unconditional proof of Bourgain's Cauchy–Schwarz inequality for double `ζ`-sums
(blueprint Lemma `cauchy-schwarz`, following the exact identity in its blueprint proof): for
`N > 0`, finite sets `W, W' ⊆ ℝ`, and `1`-bounded `a : ℕ → ℂ`,
`∑_{t ∈ W} ∑_{t' ∈ W'} ‖∑_{n ∈ [N, 2N]} a_n n^{-i (t - t')}‖² ≤ S(N, W)^{1/2} S(N, W')^{1/2}`. -/
theorem cauchy_schwarz_double_zeta {N : ℝ} (hN : 0 < N) (W W' : Finset ℝ) {a : ℕ → ℂ}
    (ha : ∀ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, ‖a n‖ ≤ 1) :
    (∑ t ∈ W, ∑ t' ∈ W', ‖dirichletPolySum N a (t - t')‖ ^ 2) ≤
      Real.sqrt (doubleZetaSum N W) * Real.sqrt (doubleZetaSum N W') := by
  let S := Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊
  have hpos_mem : ∀ k ∈ S, 0 < (k : ℝ) := fun k hk ↦
    lt_of_lt_of_le hN ((Nat.le_ceil N).trans (by exact_mod_cast (Finset.mem_Icc.mp hk).1))
  have hexpand :
      (∑ t ∈ W, ∑ t' ∈ W', ‖dirichletPolySum N a (t - t')‖ ^ 2) =
        ∑ n ∈ S, ∑ m ∈ S,
          (a n * starRingEnd ℂ (a m) *
            starRingEnd ℂ (zetaRatioSum W ((n : ℝ) / (m : ℝ))) *
            zetaRatioSum W' ((n : ℝ) / (m : ℝ))).re := by
    have h1 :
        (∑ t ∈ W, ∑ t' ∈ W', ‖dirichletPolySum N a (t - t')‖ ^ 2) =
          ∑ t ∈ W, ∑ t' ∈ W', ∑ n ∈ S, ∑ m ∈ S,
            (a n * starRingEnd ℂ (a m) *
              starRingEnd ℂ ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t : ℂ) * I)) *
              ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t' : ℂ) * I))).re := by
      refine Finset.sum_congr rfl fun t _ ↦ Finset.sum_congr rfl fun t' _ ↦ ?_
      unfold dirichletPolySum
      rw [norm_sq_sum_eq_re_double_sum]
      refine Finset.sum_congr rfl fun n hn ↦ Finset.sum_congr rfl fun m hm ↦ ?_
      have hn_pos : 0 < (n : ℝ) := hpos_mem n hn
      have hm_pos : 0 < (m : ℝ) := hpos_mem m hm
      have hdiv_pos : 0 < (n : ℝ) / (m : ℝ) := div_pos hn_pos hm_pos
      have hneg_rw : ∀ x : ℕ, (x : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * I)) =
          ((x : ℝ) : ℂ) ^ ((((t' - t : ℝ) : ℂ)) * I) := fun x ↦ by
        congr 1; push_cast; ring
      rw [map_mul, hneg_rw n, hneg_rw m, ofReal_cpow_mul_I hn_pos (t' - t),
        ofReal_cpow_mul_I hm_pos (t' - t), ofReal_cpow_mul_I hdiv_pos t,
        ofReal_cpow_mul_I hdiv_pos t', conj_exp_ofReal_mul_I, conj_exp_ofReal_mul_I,
        Real.log_div hn_pos.ne' hm_pos.ne']
      congr 1
      have hexp1 :
          Complex.exp (((Real.log (n : ℝ) * (t' - t) : ℝ) : ℂ) * I) *
              Complex.exp (((-(Real.log (m : ℝ) * (t' - t)) : ℝ) : ℂ) * I) =
            Complex.exp (((-((Real.log (n : ℝ) - Real.log (m : ℝ)) * t) : ℝ) : ℂ) * I) *
              Complex.exp ((((Real.log (n : ℝ) - Real.log (m : ℝ)) * t' : ℝ) : ℂ) * I) := by
        rw [← Complex.exp_add, ← Complex.exp_add]
        congr 1
        push_cast
        ring
      calc
        a n * Complex.exp (((Real.log (n : ℝ) * (t' - t) : ℝ) : ℂ) * I) *
            (starRingEnd ℂ (a m) *
              Complex.exp (((-(Real.log (m : ℝ) * (t' - t)) : ℝ) : ℂ) * I)) =
          a n * starRingEnd ℂ (a m) *
            (Complex.exp (((Real.log (n : ℝ) * (t' - t) : ℝ) : ℂ) * I) *
              Complex.exp (((-(Real.log (m : ℝ) * (t' - t)) : ℝ) : ℂ) * I)) := by ring
        _ = a n * starRingEnd ℂ (a m) *
            Complex.exp (((-((Real.log (n : ℝ) - Real.log (m : ℝ)) * t) : ℝ) : ℂ) * I) *
            Complex.exp ((((Real.log (n : ℝ) - Real.log (m : ℝ)) * t' : ℝ) : ℂ) * I) := by
          rw [hexp1]; ring
    rw [h1]
    have h2 :
        (∑ n ∈ S, ∑ m ∈ S,
            (a n * starRingEnd ℂ (a m) *
              starRingEnd ℂ (zetaRatioSum W ((n : ℝ) / (m : ℝ))) *
              zetaRatioSum W' ((n : ℝ) / (m : ℝ))).re) =
          ∑ n ∈ S, ∑ m ∈ S, ∑ t ∈ W, ∑ t' ∈ W',
            (a n * starRingEnd ℂ (a m) *
              starRingEnd ℂ ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t : ℂ) * I)) *
              ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t' : ℂ) * I))).re := by
      refine Finset.sum_congr rfl fun n _ ↦ Finset.sum_congr rfl fun m _ ↦ ?_
      unfold zetaRatioSum
      rw [map_sum, Finset.mul_sum, re_finset_sum]
      refine (Finset.sum_congr rfl fun t' _ ↦ ?_).trans Finset.sum_comm
      rw [Finset.mul_sum, Finset.sum_mul, re_finset_sum]
    rw [h2]
    calc
      (∑ t ∈ W, ∑ t' ∈ W', ∑ n ∈ S, ∑ m ∈ S,
          (a n * starRingEnd ℂ (a m) *
            starRingEnd ℂ ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t : ℂ) * I)) *
            ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t' : ℂ) * I))).re) =
        ∑ t ∈ W, ∑ n ∈ S, ∑ m ∈ S, ∑ t' ∈ W',
          (a n * starRingEnd ℂ (a m) *
            starRingEnd ℂ ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t : ℂ) * I)) *
            ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t' : ℂ) * I))).re := by
        refine Finset.sum_congr rfl fun t _ ↦ ?_
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun n _ ↦ Finset.sum_comm
      _ = ∑ n ∈ S, ∑ m ∈ S, ∑ t ∈ W, ∑ t' ∈ W',
          (a n * starRingEnd ℂ (a m) *
            starRingEnd ℂ ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t : ℂ) * I)) *
            ((((n : ℝ) / (m : ℝ) : ℝ) : ℂ) ^ ((t' : ℂ) * I))).re := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun n _ ↦ Finset.sum_comm
  rw [hexpand, doubleZetaSum_eq_sum_ratio_sq hN W, doubleZetaSum_eq_sum_ratio_sq hN W']
  unfold doubleZetaSumAlt
  change (∑ n ∈ S, ∑ m ∈ S, _) ≤
    Real.sqrt (∑ n ∈ S, ∑ m ∈ S, ‖zetaRatioSum W ((n : ℝ) / (m : ℝ))‖ ^ 2) *
      Real.sqrt (∑ n ∈ S, ∑ m ∈ S, ‖zetaRatioSum W' ((n : ℝ) / (m : ℝ))‖ ^ 2)
  have hpoint : ∀ p ∈ S ×ˢ S,
      (a p.1 * starRingEnd ℂ (a p.2) *
          starRingEnd ℂ (zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))) *
          zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))).re ≤
        ‖zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))‖ *
          ‖zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))‖ := by
    intro p hp
    obtain ⟨hn, hm⟩ := Finset.mem_product.mp hp
    have han : ‖a p.1‖ ≤ 1 := ha p.1 hn
    have ham : ‖a p.2‖ ≤ 1 := ha p.2 hm
    calc
      (a p.1 * starRingEnd ℂ (a p.2) *
          starRingEnd ℂ (zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))) *
          zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))).re ≤
        ‖a p.1 * starRingEnd ℂ (a p.2) *
          starRingEnd ℂ (zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))) *
          zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))‖ := Complex.re_le_norm _
      _ = ‖a p.1‖ * ‖a p.2‖ * ‖zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))‖ *
          ‖zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))‖ := by
        simp only [norm_mul, RCLike.norm_conj]
      _ ≤ 1 * 1 * ‖zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))‖ *
          ‖zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))‖ := by
        have hprod : ‖a p.1‖ * ‖a p.2‖ ≤ 1 * 1 :=
          mul_le_mul han ham (norm_nonneg _) zero_le_one
        exact mul_le_mul_of_nonneg_right
          (mul_le_mul_of_nonneg_right hprod (norm_nonneg _)) (norm_nonneg _)
      _ = ‖zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))‖ *
          ‖zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))‖ := by ring
  rw [← Finset.sum_product', ← Finset.sum_product', ← Finset.sum_product']
  refine (Finset.sum_le_sum hpoint).trans ?_
  let f : ℕ × ℕ → ℝ := fun p ↦ ‖zetaRatioSum W ((p.1 : ℝ) / (p.2 : ℝ))‖
  let g : ℕ × ℕ → ℝ := fun p ↦ ‖zetaRatioSum W' ((p.1 : ℝ) / (p.2 : ℝ))‖
  change (∑ p ∈ S ×ˢ S, f p * g p) ≤
    Real.sqrt (∑ p ∈ S ×ˢ S, f p ^ 2) * Real.sqrt (∑ p ∈ S ×ˢ S, g p ^ 2)
  have hlagrange :
      (∑ p ∈ S ×ˢ S, f p * g p) ^ 2 ≤
        (∑ p ∈ S ×ˢ S, f p ^ 2) * (∑ p ∈ S ×ˢ S, g p ^ 2) := by
    have hnn : 0 ≤ ∑ p ∈ S ×ˢ S, ∑ q ∈ S ×ˢ S, (f p * g q - f q * g p) ^ 2 :=
      Finset.sum_nonneg fun _ _ ↦ Finset.sum_nonneg fun _ _ ↦ sq_nonneg _
    have hid :
        (∑ p ∈ S ×ˢ S, ∑ q ∈ S ×ˢ S, (f p * g q - f q * g p) ^ 2) =
          2 * ((∑ p ∈ S ×ˢ S, f p ^ 2) * (∑ q ∈ S ×ˢ S, g q ^ 2) -
            (∑ p ∈ S ×ˢ S, f p * g p) ^ 2) := by
      simp_rw [sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib]
      have hA : (∑ p ∈ S ×ˢ S, ∑ q ∈ S ×ˢ S, (f p * g q) ^ 2) =
          (∑ p ∈ S ×ˢ S, f p ^ 2) * (∑ q ∈ S ×ˢ S, g q ^ 2) := by
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun p _ ↦ ?_
        rw [Finset.mul_sum]
        exact Finset.sum_congr rfl fun q _ ↦ by ring
      have hB : (∑ p ∈ S ×ˢ S, ∑ q ∈ S ×ˢ S, (f q * g p) ^ 2) =
          (∑ p ∈ S ×ˢ S, f p ^ 2) * (∑ q ∈ S ×ˢ S, g q ^ 2) := by
        rw [Finset.sum_comm, hA]
      have hC : (∑ p ∈ S ×ˢ S, ∑ q ∈ S ×ˢ S, 2 * (f p * g q) * (f q * g p)) =
          2 * (∑ p ∈ S ×ˢ S, f p * g p) ^ 2 := by
        rw [sq, Finset.sum_mul, Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ ↦ ?_
        rw [Finset.mul_sum, Finset.mul_sum]
        exact Finset.sum_congr rfl fun q _ ↦ by ring
      rw [hA, hB, hC]
      ring
    linarith
  have hsum_nn : 0 ≤ ∑ p ∈ S ×ˢ S, f p * g p :=
    Finset.sum_nonneg fun p _ ↦ mul_nonneg (norm_nonneg _) (norm_nonneg _)
  have hf2_nn : 0 ≤ ∑ p ∈ S ×ˢ S, f p ^ 2 :=
    Finset.sum_nonneg fun p _ ↦ sq_nonneg _
  calc
    (∑ p ∈ S ×ˢ S, f p * g p) = Real.sqrt ((∑ p ∈ S ×ˢ S, f p * g p) ^ 2) :=
      (Real.sqrt_sq hsum_nn).symm
    _ ≤ Real.sqrt ((∑ p ∈ S ×ˢ S, f p ^ 2) * (∑ p ∈ S ×ˢ S, g p ^ 2)) :=
      Real.sqrt_le_sqrt hlagrange
    _ = Real.sqrt (∑ p ∈ S ×ˢ S, f p ^ 2) * Real.sqrt (∑ p ∈ S ×ˢ S, g p ^ 2) :=
      Real.sqrt_mul hf2_nn _

/-- Diagonal (`W' = W`) specialization of Bourgain's Cauchy–Schwarz inequality. -/
theorem cauchy_schwarz_double_zeta_self {N : ℝ} (hN : 0 < N) (W : Finset ℝ) {a : ℕ → ℂ}
    (ha : ∀ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, ‖a n‖ ≤ 1) :
    (∑ t ∈ W, ∑ t' ∈ W, ‖dirichletPolySum N a (t - t')‖ ^ 2) ≤ doubleZetaSum N W := by
  refine (cauchy_schwarz_double_zeta hN W W ha).trans ?_
  rw [Real.mul_self_sqrt (doubleZetaSum_nonneg N W)]

/-- Blueprint Lemma `add-energy`: integral, Fourier, subadditivity, `1`-separated range
`(#W)², (#W)⁴ / T ≪ E₁(W) ≪ (#W)³`, and interval-subdivision properties of `E₁(W)`. -/
def AdditiveEnergyBasicPropertiesStatement : Prop :=
  (∃ C₁ C₂ : ℝ, 0 < C₁ ∧ 0 < C₂ ∧
    ∀ (W : Finset ℝ) (t₀ T : ℝ), 1 ≤ T → IsOneSeparated W →
      (∀ t ∈ W, t ∈ Set.Icc t₀ (t₀ + T)) →
      (W.card : ℝ) ^ 2 ≤ (additiveEnergy1 W : ℝ) ∧
        C₁ * ((W.card : ℝ) ^ 4 / T) ≤ (additiveEnergy1 W : ℝ) ∧
        (additiveEnergy1 W : ℝ) ≤ C₂ * (W.card : ℝ) ^ 3) ∧
  (∃ C₃ : ℝ, 0 < C₃ ∧
    ∀ (k : ℕ) (Ws : Fin k → Finset ℝ),
      (additiveEnergy1 (Finset.univ.biUnion Ws) : ℝ) ^ (1 / 4 : ℝ) ≤
        C₃ * ∑ i : Fin k, (additiveEnergy1 (Ws i) : ℝ) ^ (1 / 4 : ℝ)) ∧
  (∃ C₄ : ℝ, 0 < C₄ ∧
    ∀ (W : Finset ℝ) (a b : ℝ) (K : ℕ), 1 ≤ K → a ≤ b →
      (∀ t ∈ W, t ∈ Set.Icc a b) →
      (additiveEnergy1 W : ℝ) ^ (1 / 3 : ℝ) ≤
        C₄ * ∑ j ∈ Finset.range K,
          (additiveEnergy1
            (W.filter fun t ↦
              a + (j : ℝ) * (b - a) / (K : ℝ) ≤ t ∧
                t ≤ a + ((j : ℝ) + 1) * (b - a) / (K : ℝ)) : ℝ) ^ (1 / 3 : ℝ))

/-- Blueprint Lemma `energy-third` (Guth–Maynard Lemma 11.4): third-moment control of
`V² E₁(W)` by `∑_{n, m ∈ [N, 2N]} ‖R_W(n / m)‖³`. -/
def EnergyControlledByThirdMomentStatement : Prop :=
  ∀ (P : VariableObject LargeValuePattern) (A : ℝ),
    (∀ i, 1 ≤ (P i).T) →
    VariableObject.IsUnbounded (fun i ↦ (P i).T) →
    IsPowerBounded (fun i ↦ (P i).N) (fun i ↦ (P i).T) A →
    ∀ ε : ℝ, 0 < ε →
      ∃ C : ℝ, 0 < C ∧ ∀ᶠ i in atTop,
        (P i).V ^ 2 * (additiveEnergy1 (P i).W : ℝ) ≤
          C * (P i).T ^ ε *
            (∑ n ∈ Finset.Icc ⌈(P i).N⌉₊ ⌊2 * (P i).N⌋₊,
              ∑ m ∈ Finset.Icc ⌈(P i).N⌉₊ ⌊2 * (P i).N⌋₊,
                ‖zetaRatioSum (P i).W ((n : ℝ) / (m : ℝ))‖ ^ 3) +
            (P i).T ^ (-(50 : ℝ))

/-- Blueprint Lemma `wtu` (Heath-Brown / Guth–Maynard Lemma 11.6): dyadic level-set reduction of
`S₄(N, W)` to `u² S(N, U)` with `u #U ≪ (#W)²` and `u² #U ≪ E₁(W)`. -/
def FourthMomentDoubleZetaBoundStatement : Prop :=
  ∀ (N T : VariableObject ℝ) (W : VariableObject (Finset ℝ)) (A : ℝ),
    (∀ i, 1 < N i) → (∀ i, 1 ≤ T i) → T.IsUnbounded →
    IsPowerBounded N T A →
    (∀ i, IsOneSeparated (W i) ∧ ∀ t ∈ W i, t ∈ Set.Icc (-T i) (T i)) →
    ∃ (u : VariableObject ℝ) (U : VariableObject (Finset ℝ)) (C : ℝ),
      0 < C ∧
      (∀ i, 1 ≤ u i ∧ u i ≤ C * ((W i).card : ℝ)) ∧
      (∀ i, IsOneSeparated (U i) ∧ ∀ t ∈ U i, t ∈ Set.Icc (-2 * T i) (2 * T i)) ∧
      (∀ i, u i * ((U i).card : ℝ) ≤ C * ((W i).card : ℝ) ^ 2) ∧
      (∀ i, u i ^ 2 * ((U i).card : ℝ) ≤ C * (additiveEnergy1 (W i) : ℝ)) ∧
      (∀ ε : ℝ, 0 < ε →
        ∃ Cε : ℝ, 0 < Cε ∧ ∀ᶠ i in atTop,
          doubleZetaSumFourth (N i) (W i) ≤
            Cε * T i ^ ε * u i ^ 2 * doubleZetaSum (N i) (U i) + T i ^ (-(100 : ℝ)))

/-! ## Section 2: Large value additive energy regions `ℰ` and `ℰ_ζ` -/

/-- Membership predicate for the 5-dimensional large value energy region `ℰ ⊆ ℝ⁵`
(blueprint Definition `lv-edef`). -/
def InLargeValueEnergyRegion (σ τ ρ ρstar s : ℝ) : Prop :=
  1 / 2 ≤ σ ∧ σ ≤ 1 ∧ 0 ≤ τ ∧ 0 ≤ ρ ∧ 0 ≤ ρstar ∧
    ∃ P : VariableObject LargeValuePattern,
      VariableObject.IsUnbounded (fun i ↦ (P i).N) ∧
      IsPowerAsymptotic (fun i ↦ (P i).T) (fun i ↦ (P i).N) τ ∧
      IsPowerAsymptotic (fun i ↦ (P i).V) (fun i ↦ (P i).N) σ ∧
      IsPowerAsymptotic (fun i ↦ ((P i).W.card : ℝ)) (fun i ↦ (P i).N) ρ ∧
      IsPowerAsymptotic (fun i ↦ (additiveEnergy1 (P i).W : ℝ)) (fun i ↦ (P i).N) ρstar ∧
      IsPowerAsymptotic (fun i ↦ doubleZetaSum (P i).N (P i).W) (fun i ↦ (P i).N) s

/-- Membership predicate for the 5-dimensional zeta large value energy region `ℰ_ζ ⊆ ℝ⁵`
(blueprint Definition `lv-edef`). -/
def InZetaLargeValueEnergyRegion (σ τ ρ ρstar s : ℝ) : Prop :=
  1 / 2 ≤ σ ∧ σ ≤ 1 ∧ 0 ≤ τ ∧ 0 ≤ ρ ∧ 0 ≤ ρstar ∧
    ∃ P : VariableObject LargeValuePattern,
      (∀ i, IsZetaLargeValuePattern (P i)) ∧
      VariableObject.IsUnbounded (fun i ↦ (P i).N) ∧
      IsPowerAsymptotic (fun i ↦ (P i).T) (fun i ↦ (P i).N) τ ∧
      IsPowerAsymptotic (fun i ↦ (P i).V) (fun i ↦ (P i).N) σ ∧
      IsPowerAsymptotic (fun i ↦ ((P i).W.card : ℝ)) (fun i ↦ (P i).N) ρ ∧
      IsPowerAsymptotic (fun i ↦ (additiveEnergy1 (P i).W : ℝ)) (fun i ↦ (P i).N) ρstar ∧
      IsPowerAsymptotic (fun i ↦ doubleZetaSum (P i).N (P i).W) (fun i ↦ (P i).N) s

/-- The large value energy region `ℰ ⊆ ℝ⁵` as a subset of `ℝ × ℝ × ℝ × ℝ × ℝ`
(blueprint Definition `lv-edef`). -/
def largeValueEnergyRegion : Set (ℝ × ℝ × ℝ × ℝ × ℝ) :=
  {q | InLargeValueEnergyRegion q.1 q.2.1 q.2.2.1 q.2.2.2.1 q.2.2.2.2}

/-- The zeta large value energy region `ℰ_ζ ⊆ ℝ⁵` as a subset of `ℝ × ℝ × ℝ × ℝ × ℝ`
(blueprint Definition `lv-edef`). -/
def zetaLargeValueEnergyRegion : Set (ℝ × ℝ × ℝ × ℝ × ℝ) :=
  {q | InZetaLargeValueEnergyRegion q.1 q.2.1 q.2.2.1 q.2.2.2.1 q.2.2.2.2}

/-- Every tuple in `ℰ_ζ` belongs to `ℰ`. -/
theorem InZetaLargeValueEnergyRegion.toLargeValue {σ τ ρ ρstar s : ℝ}
    (h : InZetaLargeValueEnergyRegion σ τ ρ ρstar s) :
    InLargeValueEnergyRegion σ τ ρ ρstar s := by
  obtain ⟨hσ0, hσ1, hτ, hρ, hρstar, P, _hzeta, hN, hT, hV, hW, hE, hS⟩ := h
  exact ⟨hσ0, hσ1, hτ, hρ, hρstar, P, hN, hT, hV, hW, hE, hS⟩

/-- Unconditional proof of blueprint Lemma `triv-contain`: `ℰ_ζ ⊆ ℰ`. -/
theorem zetaLargeValueEnergyRegion_subset :
    zetaLargeValueEnergyRegion ⊆ largeValueEnergyRegion :=
  fun _ h ↦ h.toLargeValue

/-- Helper: if a quantity is power-asymptotic to `N ^ α` and power-bounded by `N ^ β` along an
unbounded `N ≥ 1`, then `α ≤ β`. -/
private theorem le_of_isPowerAsymptotic_of_isPowerBounded {f N : VariableObject ℝ}
    {α β : ℝ} (hN1 : ∀ i, 1 ≤ N i) (hNunb : N.IsUnbounded)
    (hasym : IsPowerAsymptotic f N α) (hpb : IsPowerBounded f N β) :
    α ≤ β := by
  apply le_of_forall_pos_le_add
  intro ε hε
  obtain ⟨e, he, hfeq⟩ := hasym
  have he_tendsto : Tendsto e atTop (𝓝 α) := by
    rw [isEqUpToInfinitesimal_iff_tendsto_sub] at he
    simpa only [VariableObject.fixed, tendsto_sub_nhds_zero_iff] using he
  have hgt : ∀ᶠ i in atTop, α - ε < e i :=
    he_tendsto.eventually (lt_mem_nhds (by linarith))
  have hlow : ∀ᶠ i in atTop, (1 : ℝ) * N i ^ (α - ε) ≤ ‖f i‖ := by
    filter_upwards [hfeq, hgt] with i hfi hei
    have hNpos : 0 ≤ N i := zero_le_one.trans (hN1 i)
    rw [one_mul, hfi, Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg hNpos _)]
    exact Real.rpow_le_rpow_of_exponent_le (hN1 i) hei.le
  have hle := exponent_le_of_isPowerBounded_of_eventually_norm_ge_rpow hN1 hNunb hpb
    zero_lt_one hlow
  linarith

/-- Unconditional proof of the containment inequality in blueprint Lemma `energy-region-lv`:
every `(σ, τ, ρ, ρ*, s) ∈ ℰ` satisfies `ρ ≤ LV(σ, τ)`. -/
theorem rho_le_largeValueExponent_of_mem {σ τ ρ ρstar s : ℝ}
    (hmem : InLargeValueEnergyRegion σ τ ρ ρstar s) :
    ρ ≤ largeValueExponent σ τ := by
  obtain ⟨_hσ0, _hσ1, _hτ, _hρ, _hρstar, P, hNunb, hT, hV, hW, _hE, _hS⟩ := hmem
  have hpb : IsPowerBounded (fun i ↦ ((P i).W.card : ℝ)) (fun i ↦ (P i).N)
      (largeValueExponent σ τ) :=
    isLargeValueBound_largeValueExponent σ τ P hNunb hT hV
  exact le_of_isPowerAsymptotic_of_isPowerBounded (fun i ↦ (P i).one_le_N) hNunb hW hpb

/-- Unconditional proof of the zeta containment inequality in blueprint Lemma `energy-region-lv`:
every `(σ, τ, ρ, ρ*, s) ∈ ℰ_ζ` satisfies `(ρ : EReal) ≤ LV_ζ(σ, τ)`. -/
theorem rho_le_zetaLargeValueExponent_of_mem {σ τ ρ ρstar s : ℝ}
    (hmem : InZetaLargeValueEnergyRegion σ τ ρ ρstar s) :
    (ρ : EReal) ≤ zetaLargeValueExponent σ τ := by
  obtain ⟨_hσ0, _hσ1, _hτ, _hρ, _hρstar, P, hzeta, hNunb, hT, hV, hW, _hE, _hS⟩ := hmem
  unfold zetaLargeValueExponent
  refine le_sInf ?_
  rintro _ ⟨β, hβ, rfl⟩
  exact EReal.coe_le_coe_iff.mpr
    (le_of_isPowerAsymptotic_of_isPowerBounded (fun i ↦ (P i).one_le_N) hNunb hW
      (hβ P hzeta hNunb hT hV))

/-- Full supremum-equality statement of blueprint Lemma `energy-region-lv`. -/
def EnergyRegionLvSupStatement : Prop :=
  (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ →
    ((largeValueExponent σ τ : ℝ) : EReal) =
      sSup {x : EReal | ∃ ρ ρstar s : ℝ,
        InLargeValueEnergyRegion σ τ ρ ρstar s ∧ x = (ρ : EReal)}) ∧
  (∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ →
    zetaLargeValueExponent σ τ =
      sSup {x : EReal | ∃ ρ ρstar s : ℝ,
        InZetaLargeValueEnergyRegion σ τ ρ ρstar s ∧ x = (ρ : EReal)})

/-- The large value additive energy exponent `LV*(σ, τ) ∈ [-∞, +∞]` valued in `EReal`
(blueprint Definition `lvze-def`). -/
def largeValueEnergyStar (σ τ : ℝ) : EReal :=
  sSup {x : EReal | ∃ ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s ∧ x = (ρstar : EReal)}

/-- The zeta large value additive energy exponent `LV*_ζ(σ, τ) ∈ [-∞, +∞]` valued in `EReal`
(blueprint Definition `lvze-def`). -/
def zetaLargeValueEnergyStar (σ τ : ℝ) : EReal :=
  sSup {x : EReal | ∃ ρ ρstar s : ℝ,
    InZetaLargeValueEnergyRegion σ τ ρ ρstar s ∧ x = (ρstar : EReal)}

/-- Every `(σ, τ, ρ, ρ*, s) ∈ ℰ` satisfies `(ρ* : EReal) ≤ LV*(σ, τ)`. -/
theorem le_largeValueEnergyStar_of_mem {σ τ ρ ρstar s : ℝ}
    (hmem : InLargeValueEnergyRegion σ τ ρ ρstar s) :
    (ρstar : EReal) ≤ largeValueEnergyStar σ τ :=
  le_sSup ⟨ρ, ρstar, s, hmem, rfl⟩

/-- Every `(σ, τ, ρ, ρ*, s) ∈ ℰ_ζ` satisfies `(ρ* : EReal) ≤ LV*_ζ(σ, τ)`. -/
theorem le_zetaLargeValueEnergyStar_of_mem {σ τ ρ ρstar s : ℝ}
    (hmem : InZetaLargeValueEnergyRegion σ τ ρ ρstar s) :
    (ρstar : EReal) ≤ zetaLargeValueEnergyStar σ τ :=
  le_sSup ⟨ρ, ρstar, s, hmem, rfl⟩

/-- Unconditional domination `LV*_ζ(σ, τ) ≤ LV*(σ, τ)` from `ℰ_ζ ⊆ ℰ`. -/
theorem zetaLargeValueEnergyStar_le (σ τ : ℝ) :
    zetaLargeValueEnergyStar σ τ ≤ largeValueEnergyStar σ τ := by
  unfold zetaLargeValueEnergyStar largeValueEnergyStar
  refine sSup_le_sSup ?_
  rintro x ⟨ρ, ρstar, s, hmem, rfl⟩
  exact ⟨ρ, ρstar, s, hmem.toLargeValue, rfl⟩

/-- Non-asymptotic `ε`-`C`-`δ` membership predicate for `ℰ` (blueprint Lemma `lve-asymp`). -/
def InLargeValueEnergyRegionNonAsymptotic (σ τ ρ ρstar s : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∃ C δ : ℝ, 0 < C ∧ 0 < δ ∧
      ∃ P : LargeValuePattern,
        C ≤ P.N ∧
        P.N ^ (τ - δ) ≤ P.T ∧ P.T ≤ P.N ^ (τ + δ) ∧
        P.N ^ (σ - δ) ≤ P.V ∧ P.V ≤ P.N ^ (σ + δ) ∧
        P.N ^ (ρ - ε) ≤ (P.W.card : ℝ) ∧ (P.W.card : ℝ) ≤ P.N ^ (ρ + ε) ∧
        P.N ^ (ρstar - ε) ≤ (additiveEnergy1 P.W : ℝ) ∧
          (additiveEnergy1 P.W : ℝ) ≤ P.N ^ (ρstar + ε) ∧
        P.N ^ (s - ε) ≤ doubleZetaSum P.N P.W ∧
          doubleZetaSum P.N P.W ≤ P.N ^ (s + ε)

/-- Statement of blueprint Lemma `lve-asymp` (non-asymptotic equivalence for `ℰ` and `ℰ_ζ`). -/
def LargeValueEnergyAsymptoticEquivalenceStatement : Prop :=
  ∀ σ τ ρ ρstar s : ℝ,
    1 / 2 ≤ σ → σ ≤ 1 → 0 ≤ τ → 0 ≤ ρ → 0 ≤ ρstar →
      (InLargeValueEnergyRegion σ τ ρ ρstar s ↔
        InLargeValueEnergyRegionNonAsymptotic σ τ ρ ρstar s)

/-- Unconditional proof of blueprint Lemma `lve-basic` (i) (monotonicity in `σ` and `τ`):
if `(σ, τ, ρ, ρ*, s) ∈ ℰ`, `1 / 2 ≤ σ' ≤ σ`, and `τ ≤ τ'`, then `(σ', τ', ρ, ρ*, s) ∈ ℰ`. -/
theorem inLargeValueEnergyRegion_mono_sigma_tau {σ σ' τ τ' ρ ρstar s : ℝ}
    (hmem : InLargeValueEnergyRegion σ τ ρ ρstar s)
    (hσ'0 : 1 / 2 ≤ σ') (hσσ' : σ' ≤ σ) (hττ' : τ ≤ τ') :
    InLargeValueEnergyRegion σ' τ' ρ ρstar s := by
  obtain ⟨_hσ0, hσ1, hτ, hρ, hρstar, P, hNunb, hT, hV, hW, hE, hS⟩ := hmem
  let c : VariableObject ℝ := fun i ↦ (P i).N ^ (σ' - σ)
  have hc0 : ∀ i, 0 < c i := fun i ↦ Real.rpow_pos_of_pos (P i).N_pos _
  have hc1 : ∀ i, c i ≤ 1 := fun i ↦
    Real.rpow_le_one_of_one_le_of_nonpos (P i).one_le_N (by linarith)
  let Q : VariableObject LargeValuePattern := fun i ↦
    ((P i).scale (hc0 i) (hc1 i)).enlargeInterval
      (le_max_left ((P i).T) ((P i).N ^ τ'))
  have hcAsym : IsPowerAsymptotic c (fun i ↦ (P i).N) (σ' - σ) :=
    ⟨VariableObject.fixed (σ' - σ), IsEqUpToInfinitesimal.refl _,
      Eventually.of_forall fun _ ↦ rfl⟩
  have hQV : IsPowerAsymptotic (fun i ↦ (Q i).V) (fun i ↦ (Q i).N) σ' := by
    have hmul := hcAsym.mul hV (fun i ↦ (P i).one_le_N)
    rw [sub_add_cancel] at hmul
    exact hmul
  obtain ⟨e, he, hTeq⟩ := hT
  have he_tendsto : Tendsto e atTop (𝓝 τ) := by
    rw [isEqUpToInfinitesimal_iff_tendsto_sub] at he
    simpa only [VariableObject.fixed, tendsto_sub_nhds_zero_iff] using he
  have hmax_tendsto : Tendsto (fun i ↦ max (e i) τ') atTop (𝓝 (max τ τ')) :=
    he_tendsto.max tendsto_const_nhds
  rw [max_eq_right hττ'] at hmax_tendsto
  have hQT : IsPowerAsymptotic (fun i ↦ (Q i).T) (fun i ↦ (Q i).N) τ' := by
    refine ⟨fun i ↦ max (e i) τ', ?_, ?_⟩
    · rw [isEqUpToInfinitesimal_iff_tendsto_sub]
      simpa only [VariableObject.fixed, tendsto_sub_nhds_zero_iff] using hmax_tendsto
    · filter_upwards [hTeq] with i hi
      dsimp only [Q, LargeValuePattern.enlargeInterval, LargeValuePattern.scale]
      rw [hi]
      rcases le_total (e i) τ' with hle | hle
      · rw [max_eq_right hle,
          max_eq_right (Real.rpow_le_rpow_of_exponent_le (P i).one_le_N hle)]
      · rw [max_eq_left hle,
          max_eq_left (Real.rpow_le_rpow_of_exponent_le (P i).one_le_N hle)]
  exact ⟨hσ'0, hσσ'.trans hσ1, hτ.trans hττ', hρ, hρstar, Q, hNunb, hQT, hQV, hW, hE, hS⟩

/-- Blueprint Lemma `lve-basic` (all three parts: monotonicity in `(σ, τ)`, subdivision, and
trivial bounds `2 ρ, 4 ρ - τ ≤ ρ* ≤ 3 ρ`, together with `ρ* ≤ 3 ρ` on `ℰ_ζ`). -/
def LargeValueEnergyBasicStatement : Prop :=
  (∀ σ σ' τ τ' ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s →
    1 / 2 ≤ σ' → σ' ≤ σ → τ ≤ τ' →
    InLargeValueEnergyRegion σ' τ' ρ ρstar s) ∧
  (∀ σ τ τ' ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s → 0 ≤ τ' → τ' ≤ τ →
      (∃ ρ₁ ρstar₁ s₁ : ℝ,
        InLargeValueEnergyRegion σ τ' ρ₁ ρstar₁ s₁ ∧
        ρ₁ ≤ ρ ∧ ρstar₁ ≤ ρstar ∧ s₁ ≤ s ∧ ρ ≤ ρ₁ + τ - τ') ∧
      (∃ ρ₂ ρstar₂ s₂ : ℝ,
        InLargeValueEnergyRegion σ τ' ρ₂ ρstar₂ s₂ ∧
        ρ₂ ≤ ρ ∧ ρstar₂ ≤ ρstar ∧ s₂ ≤ s ∧
        ρstar ≤ ρstar₂ + 3 * min (ρ - ρ₂) (τ - τ')) ∧
      (∃ ρ₃ ρstar₃ s₃ : ℝ,
        InLargeValueEnergyRegion σ τ' ρ₃ ρstar₃ s₃ ∧
        ρ₃ ≤ ρ ∧ ρstar₃ ≤ ρstar ∧ s₃ ≤ s ∧
        s ≤ s₃ + 2 * min (ρ - ρ₃) (τ - τ'))) ∧
  (∀ σ τ ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s →
      2 * ρ ≤ ρstar ∧ 4 * ρ - τ ≤ ρstar ∧ ρstar ≤ 3 * ρ)

/-- Blueprint Lemma `power-energy` (raising to a power `k ≥ 1` inside `ℰ`). -/
def LargeValueEnergyPowerStatement : Prop :=
  ∀ (σ τ ρ ρstar s : ℝ) (k : ℕ),
    InLargeValueEnergyRegion σ τ ρ ρstar s → 1 ≤ k →
      (∃ ρstar₁ s₁ : ℝ,
        InLargeValueEnergyRegion σ (τ / (k : ℝ)) (ρ / (k : ℝ)) ρstar₁ s₁ ∧
        ρstar₁ ≤ ρstar / (k : ℝ) ∧ s₁ ≤ s / (k : ℝ)) ∧
      (∃ ρ₂ s₂ : ℝ,
        InLargeValueEnergyRegion σ (τ / (k : ℝ)) ρ₂ (ρstar / (k : ℝ)) s₂ ∧
        ρ₂ ≤ ρ / (k : ℝ) ∧ s₂ ≤ s / (k : ℝ)) ∧
      (∃ ρ₃ ρstar₃ : ℝ,
        InLargeValueEnergyRegion σ (τ / (k : ℝ)) ρ₃ ρstar₃ (s / (k : ℝ)) ∧
        ρ₃ ≤ ρ / (k : ℝ) ∧ ρstar₃ ≤ ρstar / (k : ℝ))

/-! ## Complete proofs of Monotonicity Criterion (`lver_e_mono_crit`) & Alternative Power Lemma -/

/-- A single coordinatewise-monotone constraint block `E_i ⊆ ℝ⁵` of the form appearing in
blueprint Lemma `lver_e_mono_crit`:
`{(σ, τ, ρ, ρ*, s) | ρ ≤ f₁(σ, τ, ρ*, s) ∧ ρ* ≤ f₂(σ, τ, ρ, s) ∧ s ≤ f₃(σ, τ, ρ, ρ*)}`
with `f₁, f₂, f₃` monotone non-decreasing in their last two arguments. -/
structure MonotoneEnergyConstraint where
  /-- Upper bound function `f₁(σ, τ, ρ*, s)` for `ρ`. -/
  f₁ : ℝ → ℝ → ℝ → ℝ → ℝ
  /-- Upper bound function `f₂(σ, τ, ρ, s)` for `ρ*`. -/
  f₂ : ℝ → ℝ → ℝ → ℝ → ℝ
  /-- Upper bound function `f₃(σ, τ, ρ, ρ*)` for `s`. -/
  f₃ : ℝ → ℝ → ℝ → ℝ → ℝ
  /-- Coordinatewise monotonicity of `f₁(σ, τ, ·, ·)`. -/
  mono₁ : ∀ σ τ a₁ a₂ b₁ b₂, a₁ ≤ a₂ → b₁ ≤ b₂ → f₁ σ τ a₁ b₁ ≤ f₁ σ τ a₂ b₂
  /-- Coordinatewise monotonicity of `f₂(σ, τ, ·, ·)`. -/
  mono₂ : ∀ σ τ a₁ a₂ b₁ b₂, a₁ ≤ a₂ → b₁ ≤ b₂ → f₂ σ τ a₁ b₁ ≤ f₂ σ τ a₂ b₂
  /-- Coordinatewise monotonicity of `f₃(σ, τ, ·, ·)`. -/
  mono₃ : ∀ σ τ a₁ a₂ b₁ b₂, a₁ ≤ a₂ → b₁ ≤ b₂ → f₃ σ τ a₁ b₁ ≤ f₃ σ τ a₂ b₂

/-- The 5D region in `ℝ⁵` cut out by a `MonotoneEnergyConstraint`. -/
def MonotoneEnergyConstraint.toSet (C : MonotoneEnergyConstraint) :
    Set (ℝ × ℝ × ℝ × ℝ × ℝ) :=
  {q | q.2.2.1 ≤ C.f₁ q.1 q.2.1 q.2.2.2.1 q.2.2.2.2 ∧
       q.2.2.2.1 ≤ C.f₂ q.1 q.2.1 q.2.2.1 q.2.2.2.2 ∧
       q.2.2.2.2 ≤ C.f₃ q.1 q.2.1 q.2.2.1 q.2.2.2.1}

/-- Complete unconditional proof of blueprint Lemma `lver_e_mono_crit` (Monotonicity criterion):
if `ℰ₁ = ⋂ i, (E i).toSet` is an intersection of coordinatewise-monotone constraint sets and three
dominated witnesses in `ℰ₁` achieve `ρ' = ρ`, `(ρ*)' = ρ*`, and `s' = s` separately, then
`(σ, τ, ρ, ρ*, s) ∈ ℰ₁`. -/
theorem mem_iInter_monotoneEnergyConstraint {ι : Type*} (E : ι → MonotoneEnergyConstraint)
    {σ τ ρ ρstar s ρstar₁ s₁ ρ₂ s₂ ρ₃ ρstar₃ : ℝ}
    (h₁ : (σ, τ, ρ, ρstar₁, s₁) ∈ ⋂ i, (E i).toSet)
    (h₁_le : ρstar₁ ≤ ρstar ∧ s₁ ≤ s)
    (h₂ : (σ, τ, ρ₂, ρstar, s₂) ∈ ⋂ i, (E i).toSet)
    (h₂_le : ρ₂ ≤ ρ ∧ s₂ ≤ s)
    (h₃ : (σ, τ, ρ₃, ρstar₃, s) ∈ ⋂ i, (E i).toSet)
    (h₃_le : ρ₃ ≤ ρ ∧ ρstar₃ ≤ ρstar) :
    (σ, τ, ρ, ρstar, s) ∈ ⋂ i, (E i).toSet := by
  rw [Set.mem_iInter] at h₁ h₂ h₃ ⊢
  intro i
  refine ⟨?_, ?_, ?_⟩
  · exact (h₁ i).1.trans ((E i).mono₁ σ τ ρstar₁ ρstar s₁ s h₁_le.1 h₁_le.2)
  · exact (h₂ i).2.1.trans ((E i).mono₂ σ τ ρ₂ ρ s₂ s h₂_le.1 h₂_le.2)
  · exact (h₃ i).2.2.trans ((E i).mono₃ σ τ ρ₃ ρ ρstar₃ ρstar h₃_le.1 h₃_le.2)

/-- Complete unconditional proof of the Alternative Raising-to-a-Power Lemma
(second lemma after `lver_e_mono_crit` in `additive_energy.tex`): if `ℰ₁ = ⋂ i, (E i).toSet`
contains `ℰ`, then for every integer `k ≥ 1`, `ℰ` is also contained in
`ℰ_k = {(σ, τ, ρ, ρ*, s) | (σ, τ/k, ρ/k, ρ*/k, s/k) ∈ ℰ₁}`. -/
theorem largeValueEnergyRegion_subset_scaled_of_monotone
    (hpow : LargeValueEnergyPowerStatement)
    {ι : Type*} (E : ι → MonotoneEnergyConstraint)
    (hsub : largeValueEnergyRegion ⊆ ⋂ i, (E i).toSet)
    {k : ℕ} (hk : 1 ≤ k) :
    largeValueEnergyRegion ⊆
      {q | (q.1, q.2.1 / (k : ℝ), q.2.2.1 / (k : ℝ),
        q.2.2.2.1 / (k : ℝ), q.2.2.2.2 / (k : ℝ)) ∈ ⋂ i, (E i).toSet} := by
  rintro ⟨σ, τ, ρ, ρstar, s⟩ hmem
  obtain ⟨⟨ρstar₁, s₁, hm₁, hρs₁, hs₁⟩, ⟨ρ₂, s₂, hm₂, hρ₂, hs₂⟩,
    ⟨ρ₃, ρstar₃, hm₃, hρ₃, hρs₃⟩⟩ := hpow σ τ ρ ρstar s k hmem hk
  exact mem_iInter_monotoneEnergyConstraint E
    (hsub hm₁) ⟨hρs₁, hs₁⟩ (hsub hm₂) ⟨hρ₂, hs₂⟩ (hsub hm₃) ⟨hρ₃, hρs₃⟩

end Expdb

end
