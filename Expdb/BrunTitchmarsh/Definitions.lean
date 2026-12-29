/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Mathlib.Analysis.Asymptotics.Defs
public import Mathlib.Analysis.Asymptotics.Lemmas
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.NumberTheory.PrimeCounting
public import Mathlib.Order.Interval.Finset.Nat

/-!
# Prime counting on arithmetic progressions and the offset logarithmic integral

This module formalizes the foundational definitions at the start of the blueprint's
Brun–Titchmarsh type theorems chapter (`brun-titchmarsh-chapter`):

- `Expdb.primeCountingAP`: the prime counting function `π(x; q, a)` counting primes `p ≤ x`
  with `q ∣ (p - a)`, together with `Expdb.primeCountingAP_one_one` recovering `π(x) = π(x; 1, 1)`.
- `Expdb.offsetLogIntegral`: the offset logarithmic integral `Li(x) = ∫ u in 2..x, 1 / log u`,
  together with `Expdb.isEquivalent_offsetLogIntegral` proving `Li(x) ~ x / log x`.
-/

@[expose] public section

open Asymptotics Filter MeasureTheory Topology

noncomputable section

namespace Expdb

/-! ## Prime counting on arithmetic progressions -/

/-- The prime counting function `π(x; q, a)` on arithmetic progressions, counting prime natural
numbers `p ≤ x` such that `q ∣ (p - a)` (blueprint Definition `prime-counting-ap-def`). -/
def primeCountingAP (x : ℝ) (q a : ℤ) : ℕ :=
  if x < 0 then 0
  else ((Finset.range (⌊x⌋₊ + 1)).filter fun p ↦ Nat.Prime p ∧ q ∣ ((p : ℤ) - a)).card

/-- For `x < 0`, `π(x; q, a) = 0`. -/
@[simp]
theorem primeCountingAP_of_neg {x : ℝ} (hx : x < 0) (q a : ℤ) :
    primeCountingAP x q a = 0 := by
  simp [primeCountingAP, hx]

/-- For `0 ≤ x`, `π(x; q, a)` is the cardinality of primes `p ≤ ⌊x⌋₊` congruent to `a`
modulo `q`. -/
theorem primeCountingAP_of_nonneg {x : ℝ} (hx : 0 ≤ x) (q a : ℤ) :
    primeCountingAP x q a =
      ((Finset.range (⌊x⌋₊ + 1)).filter fun p ↦ Nat.Prime p ∧ q ∣ ((p : ℤ) - a)).card := by
  rw [primeCountingAP, ite_eq_right (not_lt.mpr hx)]

/-- The prime counting function `π(x; q, a)` is monotone in `x`. -/
theorem primeCountingAP_mono {x y : ℝ} (hxy : x ≤ y) (q a : ℤ) :
    primeCountingAP x q a ≤ primeCountingAP y q a := by
  by_cases hx : x < 0
  · rw [primeCountingAP_of_neg hx]
    exact Nat.zero_le _
  · have hx0 : 0 ≤ x := not_lt.mp hx
    have hy0 : 0 ≤ y := hx0.trans hxy
    rw [primeCountingAP_of_nonneg hx0, primeCountingAP_of_nonneg hy0]
    refine Finset.card_le_card (Finset.filter_subset_filter _ ?_)
    exact Finset.range_mono (Nat.add_le_add_right (Nat.floor_mono hxy) 1)

/-- For `0 ≤ x` and `0 ≤ y`, `π(x + y; q, a) - π(x; q, a)` counts primes `p ∈ (⌊x⌋₊, ⌊x + y⌋₊]`
with `q ∣ (p - a)`. -/
theorem primeCountingAP_sub_eq_card_Ioc {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (q a : ℤ) :
    primeCountingAP (x + y) q a - primeCountingAP x q a =
      ((Finset.Ioc ⌊x⌋₊ ⌊x + y⌋₊).filter fun p ↦ Nat.Prime p ∧ q ∣ ((p : ℤ) - a)).card := by
  have hxy : 0 ≤ x + y := add_nonneg hx hy
  have hfl : ⌊x⌋₊ ≤ ⌊x + y⌋₊ := Nat.floor_mono (le_add_of_nonneg_right hy)
  rw [primeCountingAP_of_nonneg hxy, primeCountingAP_of_nonneg hx]
  let P : ℕ → Prop := fun p ↦ Nat.Prime p ∧ q ∣ ((p : ℤ) - a)
  have hsub : (Finset.range (⌊x⌋₊ + 1)).filter P ⊆ (Finset.range (⌊x + y⌋₊ + 1)).filter P :=
    Finset.filter_subset_filter P (Finset.range_mono (Nat.add_le_add_right hfl 1))
  rw [← Finset.card_sdiff_of_subset hsub]
  congr 1
  ext p
  simp only [Finset.mem_sdiff, Finset.mem_filter, Finset.mem_range, Finset.mem_Ioc, P]
  constructor
  · rintro ⟨⟨hlt, hp⟩, hnot⟩
    have hge : ¬ p < ⌊x⌋₊ + 1 := fun h ↦ hnot ⟨h, hp⟩
    exact ⟨⟨by omega, by omega⟩, hp⟩
  · rintro ⟨⟨hgt, hle⟩, hp⟩
    exact ⟨⟨by omega, hp⟩, fun ⟨hlt, _⟩ ↦ by omega⟩

/-- The ordinary prime counting function is recovered at modulus `1` by `π(x) = π(x; 1, 1)`
(blueprint Definition `prime-counting-ap-def`). -/
theorem primeCountingAP_one_one {x : ℝ} (hx : 0 ≤ x) :
    primeCountingAP x 1 1 = Nat.primeCounting ⌊x⌋₊ := by
  rw [primeCountingAP_of_nonneg hx, Nat.primeCounting, Nat.primeCounting',
    Nat.count_eq_card_filter_range]
  simp only [one_dvd, and_true]

/-! ## Offset logarithmic integral -/

/-- The offset logarithmic integral `Li(x) = ∫ u in 2..x, 1 / log u`
(blueprint Definition `offset-li-def`). -/
def offsetLogIntegral (x : ℝ) : ℝ :=
  ∫ u in (2 : ℝ)..x, 1 / Real.log u

private theorem log_le_mul_rpow_of_ge {α c x : ℝ} (hα : 0 < α) (hc : 0 < c)
    (hx1 : 1 ≤ x) (hx_big : (2 / (α * c)) ^ (2 / α) ≤ x) :
    Real.log x ≤ c * x ^ α := by
  have hx_pos : 0 < x := zero_lt_one.trans_le hx1
  have hhalf : 0 < α / 2 := half_pos hα
  have h1 : Real.log x * (α / 2) + 1 ≤ x ^ (α / 2) := by
    rw [Real.rpow_def_of_pos hx_pos]
    exact Real.add_one_le_exp (Real.log x * (α / 2))
  have hmul1 : α * Real.log x ≤ 2 * x ^ (α / 2) := by linarith
  have hpow_ge : 2 / (α * c) ≤ x ^ (α / 2) := by
    calc
      2 / (α * c) = ((2 / (α * c)) ^ (2 / α)) ^ (α / 2) := by
        rw [← Real.rpow_mul (by positivity),
          show (2 / α) * (α / 2) = 1 by field_simp [hα.ne'], Real.rpow_one]
      _ ≤ x ^ (α / 2) := Real.rpow_le_rpow (by positivity) hx_big hhalf.le
  have hmul2 : 2 ≤ (α * c) * x ^ (α / 2) := by
    linarith [(div_le_iff₀ (mul_pos hα hc)).mp hpow_ge]
  have hxα : x ^ (α / 2) * x ^ (α / 2) = x ^ α := by
    rw [← Real.rpow_add hx_pos]
    congr 1
    ring
  have hprod : α * Real.log x ≤ α * (c * x ^ α) := by
    calc
      α * Real.log x ≤ 2 * x ^ (α / 2) := hmul1
      _ ≤ ((α * c) * x ^ (α / 2)) * x ^ (α / 2) :=
        mul_le_mul_of_nonneg_right hmul2 (Real.rpow_nonneg hx_pos.le _)
      _ = (α * c) * (x ^ (α / 2) * x ^ (α / 2)) := by ring
      _ = α * (c * x ^ α) := by rw [hxα]; ring
  exact le_of_mul_le_mul_left hprod hα

private theorem continuousOn_one_div_log {a b : ℝ} (ha : 2 ≤ a) (hab : a ≤ b) :
    ContinuousOn (fun u : ℝ ↦ 1 / Real.log u) (Set.uIcc a b) := by
  rw [Set.uIcc_of_le hab]
  refine ContinuousOn.div continuousOn_const ?_ ?_
  · exact Real.continuousOn_log.mono fun u hu ↦ ne_of_gt (by linarith [hu.1])
  · intro u hu
    exact ne_of_gt (Real.log_pos (by linarith [hu.1]))

/-- The offset logarithmic integral satisfies `Li(x) ~ x / log x` as `x → ∞`
(blueprint Definition `offset-li-def`). -/
theorem isEquivalent_offsetLogIntegral :
    offsetLogIntegral ~[atTop] fun x ↦ x / Real.log x := by
  rw [Asymptotics.IsEquivalent, Asymptotics.isLittleO_iff]
  intro c hc
  let δ : ℝ := min (c / 4) (1 / 2)
  have hδ_pos : 0 < δ := by positivity
  have hδ_half : δ ≤ 1 / 2 := min_le_right _ _
  have hδ_c4 : δ ≤ c / 4 := min_le_left _ _
  have h1δ_pos : 0 < 1 - δ := by linarith
  have h1δ_inv : 1 / (1 - δ) ≤ 1 + c / 2 := by
    rw [div_le_iff₀ h1δ_pos]
    have h1 : (c / 2) * (1 / 2) ≤ (c / 2) * (1 - δ) :=
      mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    linarith
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  let X_log : ℝ := (2 / (δ * ((c / 2) * Real.log 2))) ^ (2 / δ)
  filter_upwards [eventually_ge_atTop (max (max (16 : ℝ) (4 / c)) X_log)] with x hx_big
  have hx16 : (16 : ℝ) ≤ x := ((le_max_left _ _).trans (le_max_left _ _)).trans hx_big
  have hx4c : 4 / c ≤ x := ((le_max_right _ _).trans (le_max_left _ _)).trans hx_big
  have hx_Xlog : X_log ≤ x := (le_max_right _ _).trans hx_big
  have hx2 : (2 : ℝ) ≤ x := by linarith
  have hx_pos : 0 < x := by linarith
  have hlogx_pos : 0 < Real.log x := Real.log_pos (by linarith)
  have hxdiv_pos : 0 < x / Real.log x := div_pos hx_pos hlogx_pos
  -- Lower bound: (x - 2) / log x ≤ Li(x)
  have hlower_int : (x - 2) * (1 / Real.log x) ≤ offsetLogIntegral x := by
    have hconst : ∫ _u in (2 : ℝ)..x, (1 / Real.log x) = (x - 2) * (1 / Real.log x) := by
      simp [intervalIntegral.integral_const, smul_eq_mul]
    rw [← hconst, offsetLogIntegral]
    refine intervalIntegral.integral_mono_on hx2 intervalIntegrable_const
      (continuousOn_one_div_log le_rfl hx2).intervalIntegrable fun u hu ↦ ?_
    exact one_div_le_one_div_of_le (Real.log_pos (by linarith [hu.1]))
      (Real.log_le_log (by linarith [hu.1]) hu.2)
  have hlower : x / Real.log x - offsetLogIntegral x ≤ c * (x / Real.log x) := by
    have h2cx : (2 : ℝ) ≤ c * x := by
      linarith [(div_le_iff₀ hc).mp hx4c]
    have h2div : 2 / Real.log x ≤ c * (x / Real.log x) := by
      rw [mul_div_assoc']
      exact div_le_div_of_nonneg_right h2cx hlogx_pos.le
    have hrew : (x - 2) * (1 / Real.log x) = x / Real.log x - 2 / Real.log x := by ring
    linarith
  -- Upper bound via split at m = x ^ (1 - δ)
  let m : ℝ := x ^ (1 - δ)
  have hm2 : (2 : ℝ) ≤ m := by
    have h24 : (2 : ℝ) = (4 : ℝ) ^ (1 / 2 : ℝ) := by
      rw [show (4 : ℝ) = (2 : ℝ) ^ (2 : ℕ) by norm_num, ← Real.rpow_natCast,
        ← Real.rpow_mul (by norm_num)]
      norm_num
    calc
      (2 : ℝ) = (4 : ℝ) ^ (1 / 2 : ℝ) := h24
      _ ≤ x ^ (1 / 2 : ℝ) := Real.rpow_le_rpow (by norm_num) (by linarith) (by norm_num)
      _ ≤ x ^ (1 - δ) := Real.rpow_le_rpow_of_exponent_le (by linarith) (by linarith)
  have hmx : m ≤ x := by
    calc
      x ^ (1 - δ) ≤ x ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le (by linarith) (by linarith)
      _ = x := Real.rpow_one x
  have hsplit : offsetLogIntegral x =
      (∫ u in (2 : ℝ)..m, 1 / Real.log u) + (∫ u in m..x, 1 / Real.log u) := by
    unfold offsetLogIntegral
    exact (intervalIntegral.integral_add_adjacent_intervals
      (continuousOn_one_div_log le_rfl hm2).intervalIntegrable
      (continuousOn_one_div_log hm2 hmx).intervalIntegrable).symm
  have hpart1 : (∫ u in (2 : ℝ)..m, 1 / Real.log u) ≤ m / Real.log 2 := by
    have hconst : ∫ _u in (2 : ℝ)..m, (1 / Real.log 2) = (m - 2) * (1 / Real.log 2) := by
      simp [intervalIntegral.integral_const, smul_eq_mul]
    have hmono : (∫ u in (2 : ℝ)..m, 1 / Real.log u) ≤ (m - 2) * (1 / Real.log 2) := by
      rw [← hconst]
      refine intervalIntegral.integral_mono_on hm2
        (continuousOn_one_div_log le_rfl hm2).intervalIntegrable intervalIntegrable_const
        fun u hu ↦ ?_
      exact one_div_le_one_div_of_le hlog2_pos (Real.log_le_log (by norm_num) hu.1)
    have h2pos : 0 ≤ 2 / Real.log 2 := by positivity
    have hrew : (m - 2) * (1 / Real.log 2) = m / Real.log 2 - 2 / Real.log 2 := by ring
    linarith
  have hm_small : m / Real.log 2 ≤ (c / 2) * (x / Real.log x) := by
    have hxδ_pos : 0 < x ^ δ := Real.rpow_pos_of_pos hx_pos δ
    have hlog_bd : Real.log x ≤ ((c / 2) * Real.log 2) * x ^ δ :=
      log_le_mul_rpow_of_ge hδ_pos (by positivity) (by linarith) hx_Xlog
    have hm_eq : m = x / x ^ δ := by
      dsimp [m]
      rw [Real.rpow_sub hx_pos, Real.rpow_one]
    rw [hm_eq, div_div, div_le_iff₀ (mul_pos hxδ_pos hlog2_pos)]
    have hmul : x * Real.log x ≤ (c / 2) * x * (x ^ δ * Real.log 2) := by
      calc
        x * Real.log x ≤ x * (((c / 2) * Real.log 2) * x ^ δ) :=
          mul_le_mul_of_nonneg_left hlog_bd hx_pos.le
        _ = (c / 2) * x * (x ^ δ * Real.log 2) := by ring
    exact (mul_le_mul_iff_of_pos_right hlogx_pos).mp (by
      calc
        x * Real.log x ≤ (c / 2) * x * (x ^ δ * Real.log 2) := hmul
        _ = (c / 2) * (x / Real.log x) * (x ^ δ * Real.log 2) * Real.log x := by
          field_simp [hlogx_pos.ne'])
  have hpart2 : (∫ u in m..x, 1 / Real.log u) ≤ (1 + c / 2) * (x / Real.log x) := by
    have hlogm : Real.log m = (1 - δ) * Real.log x := Real.log_rpow hx_pos (1 - δ)
    have hlogm_pos : 0 < Real.log m := by rw [hlogm]; exact mul_pos h1δ_pos hlogx_pos
    have hconst : ∫ _u in m..x, (1 / Real.log m) = (x - m) * (1 / Real.log m) := by
      simp [intervalIntegral.integral_const, smul_eq_mul]
    have hmono : (∫ u in m..x, 1 / Real.log u) ≤ (x - m) * (1 / Real.log m) := by
      rw [← hconst]
      refine intervalIntegral.integral_mono_on hmx
        (continuousOn_one_div_log hm2 hmx).intervalIntegrable intervalIntegrable_const
        fun u hu ↦ ?_
      exact one_div_le_one_div_of_le hlogm_pos (Real.log_le_log (by linarith) hu.1)
    have hm_pos : 0 ≤ m := by linarith
    have hxm_le : (x - m) * (1 / Real.log m) ≤ x * (1 / Real.log m) :=
      mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    have hx_eq : x * (1 / Real.log m) = (1 / (1 - δ)) * (x / Real.log x) := by
      rw [hlogm]
      field_simp [h1δ_pos.ne', hlogx_pos.ne']
    have h1δ_mul : (1 / (1 - δ)) * (x / Real.log x) ≤ (1 + c / 2) * (x / Real.log x) :=
      mul_le_mul_of_nonneg_right h1δ_inv hxdiv_pos.le
    linarith
  have hupper : offsetLogIntegral x - x / Real.log x ≤ c * (x / Real.log x) := by linarith
  change ‖offsetLogIntegral x - x / Real.log x‖ ≤ c * ‖x / Real.log x‖
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos hxdiv_pos, abs_le]
  exact ⟨by linarith, hupper⟩

end Expdb

end
